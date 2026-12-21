"""Detach, supervise, and independently accept the adaptive recovery campaign."""
import fcntl
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import recover_nucleoveq as base
from watch_recovery import stop_sessions


def watch(root):
    with (root / 'adaptive-watch.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        plan = json.loads((root / 'adaptive-watch-plan.json').read_text())
        for name, digest in plan['files_sha256'].items():
            assert base.sha(root / name) == digest
        args = [sys.executable, '-B', str(root / 'ops/adaptive_nucleoveq.py'), str(root)]
        with (root / 'adaptive-run.log').open('ab', buffering=0) as log:
            runner = subprocess.Popen(args, stdin=subprocess.DEVNULL, stdout=log, stderr=log, start_new_session=True)
        base.write(root / 'adaptive-launch.json', dict(pid=runner.pid, watch_pid=os.getpid(), args=args, unix=time.time()))

        def status(stage, **extra):
            base.write(root / 'adaptive-watch-status.json', dict(stage=stage, pid=os.getpid(), runner_pid=runner.pid,
                                                                unix=time.time(), **extra))

        while runner.poll() is None:
            path = root / 'adaptive-status.json'
            state = json.loads(path.read_text()) if path.exists() else {}
            if state.get('pid') == runner.pid and time.time()-state['updated_unix'] > 180:
                os.killpg(runner.pid, signal.SIGTERM)
                try:
                    runner.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    os.killpg(runner.pid, signal.SIGKILL)
                    runner.wait()
                status('halted_stale_runner', stopped_matlab=stop_sessions(root))
                return
            status('supervising', recovery=state)
            time.sleep(5)
        if runner.returncode:
            status('needs_review', exit_code=runner.returncode, stopped_matlab=stop_sessions(root))
            return
        state = json.loads((root / 'adaptive-status.json').read_text())
        assert state['stage'] == 'complete' and state['statuses'] == {'completed': 20880}
        original = Path(json.loads((root / 'recovery-plan.json').read_text())['original_root'])
        assert base.sha(original / 'accept_full_shard.py') == plan['acceptor_sha256']
        status('independent_acceptance')
        with (root / 'adaptive-acceptance.log').open('ab') as log:
            accepted = subprocess.run([sys.executable, '-B', str(original / 'accept_full_shard.py'),
                                       '--root', str(root), '--node', 'p8', '--method', 'Nucleoveq'], stdout=log, stderr=log)
        if accepted.returncode:
            status('acceptance_failed', exit_code=accepted.returncode)
            return
        base.write(root / 'pipeline-status.json', dict(stage='complete', node='p8', accepted=['ARC', 'Nucleoveq'],
                                                      adaptive_plan_sha256=base.sha(root / 'adaptive-plan.json'), unix=time.time()))
        status('waiting_for_i9_or_merging')
        with (root / 'adaptive-finalization.log').open('ab') as log:
            final = subprocess.run([sys.executable, '-B', str(root / 'ops/finish_adaptive.py'), '--node', 'p8'],
                                   stdin=subprocess.DEVNULL, stdout=log, stderr=log)
        status('complete' if final.returncode == 0 else 'finalization_failed', exit_code=final.returncode)


def launch(root):
    with (root / 'adaptive-watch-launch.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert not (root / 'adaptive-watch-launch.json').exists(), 'Do not duplicate an adaptive queue'
        assert (root / 'adaptive-transition.json').exists()
        with (root / 'recovery.lock').open('a') as queue_lock:
            fcntl.flock(queue_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        finalizer = (root / 'ops/finish_recovery.py').read_text()
        anchor = 'persistent_matlab_workers=4'
        assert finalizer.count(anchor) == 1
        replacement = "adaptive_plan_sha256=sha(root/'adaptive-plan.json'),adaptive_watch_plan_sha256=sha(root/'adaptive-watch-plan.json'),adaptive_workers_max=json.loads((root/'adaptive-status.json').read_text())['max_workers_observed'],all_recovery_attempts_sha256=sha(root/'adaptive-attempts.jsonl')"
        (root / 'ops/finish_adaptive.py').write_text(finalizer.replace(anchor, replacement))
        original = Path(json.loads((root / 'recovery-plan.json').read_text())['original_root'])
        files = ['ops/adaptive_nucleoveq.py', 'ops/watch_adaptive.py', 'ops/finish_adaptive.py',
                 'ops/recover_nucleoveq.py', 'ops/recovery_worker.m', 'ops/watch_recovery.py', 'adaptive-plan.json']
        base.write(root / 'adaptive-watch-plan.json', dict(unix=time.time(), acceptor_sha256=base.sha(original / 'accept_full_shard.py'),
                    files_sha256={name: base.sha(root / name) for name in files}))
        args = [sys.executable, '-B', str(root / 'ops/watch_adaptive.py'), 'watch', str(root)]
        with (root / 'adaptive-watch.log').open('ab', buffering=0) as log:
            watcher = subprocess.Popen(args, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                       start_new_session=True, close_fds=True)
        receipt = dict(pid=watcher.pid, args=args, unix=time.time(), watch_plan_sha256=base.sha(root / 'adaptive-watch-plan.json'))
        base.write(root / 'adaptive-watch-launch.json', receipt)
        print(json.dumps(receipt))


if __name__ == '__main__':
    if sys.argv[1] == 'launch':
        launch(Path(sys.argv[2]))
    else:
        watch(Path(sys.argv[2]))

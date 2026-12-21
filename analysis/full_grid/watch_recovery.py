"""Detached recovery supervision and independent post-run acceptance."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time


def write(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stop_sessions(root):
    stopped = []
    for entry in Path('/proc').iterdir():
        if not entry.name.isdigit():
            continue
        try:
            command = (entry / 'cmdline').read_bytes()
            if (entry / 'comm').read_text().strip() != 'MATLAB':
                continue
            if str(root / 'ops').encode() not in command or b'recovery_worker' not in command:
                continue
            process = int(entry.name)
            assert os.getpgid(process) == process
            os.killpg(process, signal.SIGTERM)
            stopped.append(process)
        except (FileNotFoundError, ProcessLookupError):
            continue
    return stopped


def watch(root):
    with (root / 'watch.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = json.loads((root / 'watch-plan.json').read_text())
        for name, digest in manifest['files_sha256'].items():
            assert sha(root / name) == digest, name
        args = [sys.executable, '-B', str(root / 'ops/recover_nucleoveq.py'), 'run', '--root', str(root)]
        with (root / 'run-recovery.log').open('ab', buffering=0) as log:
            runner = subprocess.Popen(args, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                      start_new_session=True)
        write(root / 'recovery-launch.json', dict(pid=runner.pid, command=args, unix=time.time(),
                                                 watch_pid=os.getpid(), watch_plan_sha256=sha(root / 'watch-plan.json')))

        def status(stage, **extra):
            write(root / 'watch-status.json', dict(stage=stage, pid=os.getpid(), runner_pid=runner.pid,
                                                  unix=time.time(), **extra))

        while runner.poll() is None:
            path = root / 'recovery-status.json'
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
            status('halted_runner_failure', exit_code=runner.returncode, stopped_matlab=stop_sessions(root))
            return
        state = json.loads((root / 'recovery-status.json').read_text())
        assert state['stage'] == 'complete' and state['finished'] == 20880
        assert state['statuses'] == {'completed': 20880}
        original = Path(manifest['original_root'])
        assert sha(original / 'accept_full_shard.py') == manifest['original_acceptor_sha256']
        recovery_plan = json.loads((root / 'recovery-plan.json').read_text())
        assert sha(original / 'results-Nucleoveq.jsonl') == recovery_plan['original_results_sha256']
        status('independent_acceptance')
        args = [sys.executable, '-B', str(original / 'accept_full_shard.py'), '--root', str(root),
                '--node', 'p8', '--method', 'Nucleoveq']
        with (root / 'acceptance.log').open('ab') as log:
            accepted = subprocess.run(args, stdout=log, stderr=log)
        if accepted.returncode:
            status('acceptance_failed', exit_code=accepted.returncode)
            return
        write(root / 'pipeline-status.json', dict(stage='complete', node='p8', accepted=['ARC', 'Nucleoveq'],
                                                  recovery_plan_sha256=sha(root / 'recovery-plan.json'), unix=time.time()))
        status('waiting_for_i9_or_merging')
        with (root / 'finalization.log').open('ab') as log:
            completed = subprocess.run([sys.executable, '-B', str(root / 'ops/finish_recovery.py'), '--node', 'p8'],
                                       stdin=subprocess.DEVNULL, stdout=log, stderr=log)
        status('complete' if completed.returncode == 0 else 'finalization_failed', exit_code=completed.returncode)


def launch(root):
    with (root / 'watch-launch.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert not (root / 'watch-launch.json').exists(), 'Never duplicate a detached queue'
        state = json.loads((root / 'recovery-status.json').read_text())
        assert state['stage'] == 'pilot_complete' and state['new_results'] >= 8
        assert json.loads((root / 'pilot-qa.json').read_text())['status'] == 'passed'
        with (root / 'recovery.lock').open('a') as runner_lock:
            fcntl.flock(runner_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        original = Path(json.loads((root / 'recovery-plan.json').read_text())['original_root'])
        finalizer = (original / 'finish_full_grid.py').read_text()
        source = "root=Path.home()/'research-work/main-grid-20261103'"
        assert finalizer.count(source) == 1
        finalizer = finalizer.replace(source, 'root=Path(' + repr(str(root)) + ')')
        anchor = "write(root/'full-grid-summary.json',result);status("
        assert finalizer.count(anchor) == 1
        provenance = "result['execution_recovery']=dict(plan_sha256=sha(root/'recovery-plan.json'),watch_plan_sha256=sha(root/'watch-plan.json'),original_infrastructure_attempts_retained=True,persistent_matlab_workers=4,clock_ties_unchanged=True);"
        (root / 'ops/finish_recovery.py').write_text(finalizer.replace(anchor, provenance + anchor))
        for name in ['results-ARC.jsonl', 'acceptance-ARC.json']:
            (root / name).symlink_to(original / name)
        (root / 'collected').symlink_to(original / 'collected', target_is_directory=True)
        files = ['ops/watch_recovery.py', 'ops/finish_recovery.py', 'ops/recover_nucleoveq.py',
                 'ops/recovery_worker.m', 'recovery-plan.json']
        write(root / 'watch-plan.json', dict(original_root=str(original), unix=time.time(),
                                            original_acceptor_sha256=sha(original / 'accept_full_shard.py'),
                                            files_sha256={name: sha(root / name) for name in files}))
        args = [sys.executable, '-B', str(root / 'ops/watch_recovery.py'), 'watch', '--root', str(root)]
        with (root / 'watch.log').open('ab', buffering=0) as log:
            watcher = subprocess.Popen(args, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                       start_new_session=True, close_fds=True)
        receipt = dict(pid=watcher.pid, command=args, unix=time.time(),
                       watch_plan_sha256=sha(root / 'watch-plan.json'))
        write(root / 'watch-launch.json', receipt)
        print(json.dumps(receipt))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['launch', 'watch'])
    parser.add_argument('--root', type=Path, required=True)
    arguments = parser.parse_args()
    if arguments.action == 'launch':
        launch(arguments.root)
    else:
        watch(arguments.root)

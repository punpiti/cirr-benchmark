"""Detached bounded recovery and acceptance for the frozen 4X/8X plan."""
import fcntl
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import run_4x8x_threshold_factorial as runner


def main():
    root = Path(__file__).resolve().parents[1]
    lock = (root/'.controller.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    bridge = json.loads((root/'bridge.json').read_text())
    assert bridge['status'] == 'passed'
    assert bridge['plan_sha256'] == runner.sha(root/'plan.json')
    base = [sys.executable, str(root/'code/run_4x8x_threshold_factorial.py'),
        '--root', str(root),
        '--source-root', '/home/benchmark/research-work/comparators-20261103/base',
        '--data-root', '/home/benchmark/research-work/main-grid-20261103']
    for attempt, workers in enumerate((32, 24, 16), 1):
        runner.write_json(root/'controller-status.json', dict(
            stage='running', pid=os.getpid(), attempt=attempt, workers=workers,
            plan_sha256=bridge['plan_sha256'], updated_unix=time.time()))
        with (root/f'run-attempt-{attempt}.log').open('a') as log:
            result = subprocess.run(base+['--workers', str(workers), 'run'],
                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
        with (root/'attempts.jsonl').open('a') as handle:
            handle.write(json.dumps(dict(attempt=attempt, workers=workers,
                returncode=result.returncode, finished_unix=time.time()))+'\n')
            handle.flush()
            os.fsync(handle.fileno())
        if result.returncode == 0:
            with (root/'acceptance.log').open('a') as log:
                check = subprocess.run(base+['accept'], stdin=subprocess.DEVNULL,
                    stdout=log, stderr=subprocess.STDOUT)
            accepted = json.loads((root/'acceptance.json').read_text()) if check.returncode == 0 else {}
            runner.write_json(root/'controller-status.json', dict(
                stage='complete' if check.returncode == 0 else 'acceptance_failed',
                pid=os.getpid(), attempt=attempt, workers=workers,
                acceptance=accepted, updated_unix=time.time()))
            return
    runner.write_json(root/'controller-status.json', dict(
        stage='execution_failed', pid=os.getpid(), attempts=3, updated_unix=time.time()))


if __name__ == '__main__':
    main()

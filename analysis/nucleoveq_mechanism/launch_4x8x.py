"""Launch exactly one detached controller after bridge acceptance."""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import run_4x8x_threshold_factorial as runner


def main():
    root = Path(__file__).resolve().parents[1]
    assert not (root/'launch.json').exists(), 'Existing launch retained; inspect its controller.'
    bridge = json.loads((root/'bridge.json').read_text())
    assert bridge['status'] == 'passed'
    assert bridge['plan_sha256'] == runner.sha(root/'plan.json')
    with (root/'controller.log').open('ab') as log:
        process = subprocess.Popen([sys.executable, str(root/'code/control_4x8x.py')],
            stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
            start_new_session=True, cwd=root)
    receipt = dict(pid=process.pid, sid=os.getsid(process.pid), launched_unix=time.time(),
        root=str(root), plan_sha256=bridge['plan_sha256'],
        logical_cpus=os.cpu_count(), initial_workers=32,
        bridge='bridge.json', controller_sha256=runner.sha(root/'code/control_4x8x.py'),
        runner_sha256=runner.sha(root/'code/run_4x8x_threshold_factorial.py'))
    runner.write_json(root/'launch.json', receipt)
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()

"""Graceful, separately pinned transition to process-based evaluation."""
import ast
import fcntl
import hashlib
import json
import os
from pathlib import Path
import signal
import sys
import time

import recover_nucleoveq as base


def begin(root):
    assert not (root / 'scoring-transition-start.json').exists()
    launch = json.loads((root / 'adaptive-launch.json').read_text())
    runner, watcher = launch['pid'], launch['watch_pid']
    assert b'ops/adaptive_nucleoveq.py' in Path(f'/proc/{runner}/cmdline').read_bytes()
    assert b'ops/watch_adaptive.py' in Path(f'/proc/{watcher}/cmdline').read_bytes()
    qa = json.loads((root / 'score-pool-qa.json').read_text())
    assert qa['status'] == 'passed' and qa['every_metric_exactly_equal']
    assert all(base.sha(root / 'ops' / name) == digest for name, digest in qa['source_sha256'].items())
    data = (root / 'results-Nucleoveq.jsonl').read_bytes()
    assert data.endswith(b'\n')
    receipt = dict(unix=time.time(), old_runner=runner, old_watcher=watcher,
                   checkpoint_bytes=len(data), checkpoint_prefix_sha256=hashlib.sha256(data).hexdigest(),
                   recorded=len(data.splitlines()), authorization='Author explicitly requested efficiency improvement after measured evaluation bottleneck',
                   transition='Graceful SIGINT drains in-flight jobs; durable result.json salvaged without MATLAB re-execution')
    base.write(root / 'scoring-transition-start.json', receipt)
    os.kill(watcher, signal.SIGTERM)
    os.kill(runner, signal.SIGINT)
    print(json.dumps(receipt))


def finish(root):
    receipt = json.loads((root / 'scoring-transition-start.json').read_text())
    process = Path(f'/proc/{receipt["old_runner"]}/status')
    if process.exists():
        assert '\nState:\tZ' in process.read_text(), 'Previous coordinator still draining; do not overlap queues'
    with (root / 'recovery.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        data = (root / 'results-Nucleoveq.jsonl').read_bytes()
        assert data.endswith(b'\n')
        assert hashlib.sha256(data[:receipt['checkpoint_bytes']]).hexdigest() == receipt['checkpoint_prefix_sha256']
        seen = {json.loads(line)['key'] for line in data.splitlines()}
        unindexed = []
        for result in (root / 'jobs-Nucleoveq-MATLAB').glob('*/result.json'):
            row = json.loads(result.read_text())
            if row['key'] not in seen:
                assert row['status'] == 'completed', 'Unexpected attempt retained for review'
                unindexed.append(row['key'])
        source = (root / 'ops/watch_adaptive.py').read_text()
        replacements = [
            ('adaptive-watch', 'scoring-watch'),
            ('adaptive-launch.json', 'scoring-launch.json'),
            ('adaptive-run.log', 'scoring-run.log'),
            ('adaptive-transition.json', 'scoring-transition.json'),
            ('ops/adaptive_nucleoveq.py', 'ops/scored_nucleoveq.py'),
            ('ops/watch_adaptive.py', 'ops/watch_scored.py'),
            ('ops/finish_adaptive.py', 'ops/finish_scored.py'),
        ]
        for original, replacement in replacements:
            assert original in source, original
            source = source.replace(original, replacement)
        anchor = "files = ['ops/scored_nucleoveq.py',"
        assert source.count(anchor) == 1
        source = source.replace(anchor, "files = ['ops/score_pool.py', 'ops/adaptive_nucleoveq.py', 'scoring-plan.json', 'ops/scored_nucleoveq.py',")
        anchor = "adaptive_plan_sha256=sha(root/'adaptive-plan.json'),"
        assert source.count(anchor) == 1
        source = source.replace(anchor, anchor + "scoring_plan_sha256=sha(root/'scoring-plan.json'),parallel_scoring_workers=8,")
        anchor = '        if runner.returncode:\n'
        assert source.count(anchor) == 1
        source = source.replace(anchor, anchor + '            try:\n                os.killpg(runner.pid, signal.SIGTERM)\n            except ProcessLookupError:\n                pass\n')
        ast.parse(source)
        (root / 'ops/watch_scored.py').write_text(source)
        files = ['ops/scored_nucleoveq.py', 'ops/score_pool.py', 'ops/watch_scored.py',
                 'ops/adaptive_nucleoveq.py', 'ops/recover_nucleoveq.py', 'ops/recovery_worker.m']
        plan = dict(unix=time.time(), authorization=receipt['authorization'],
                    scoring_workers=8, initial_matlab_workers=32,
                    checkpoint_bytes=len(data), checkpoint_prefix_sha256=hashlib.sha256(data).hexdigest(),
                    scientific_plan_sha256=base.sha(root / 'plan.json'),
                    operations_sha256={name: base.sha(root / name) for name in files},
                    evaluator='Original frozen common.evaluate_theta_vs_target in independent spawned Python processes; exact same arguments and return dictionary',
                    scientific_parameters_unchanged=True, score_pool_qa_sha256=base.sha(root / 'score-pool-qa.json'),
                    policy='Preserve all completed results and existing adaptive archive/retry/backoff policies. No completed MATLAB job is re-executed. CPU timing remains uncontrolled and is not scientific speed evidence.')
        base.write(root / 'scoring-plan.json', plan)
        receipt.update(finished_unix=time.time(), canonical_rows=len(seen), durable_unindexed_completed=unindexed,
                       scoring_plan_sha256=base.sha(root / 'scoring-plan.json'))
        base.write(root / 'scoring-transition.json', receipt)
        print(json.dumps(receipt))


if __name__ == '__main__':
    root = Path(sys.argv[2])
    if sys.argv[1] == 'begin':
        begin(root)
    else:
        finish(root)

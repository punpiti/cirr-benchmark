"""Compare process evaluation with exact serial scores on retained outputs."""
import gzip
import json
from pathlib import Path
import sys
import time

import recover_nucleoveq as base
from score_pool import ScorePool


def main(root):
    module, plan = base.load_runner(root)
    rows = [json.loads(line) for line in (root / 'results-Nucleoveq.jsonl').read_text().splitlines()]
    selected = [rows[-1], rows[-10], rows[-20], rows[-30]]
    inputs = []
    for row in selected:
        with gzip.open(root / 'jobs-Nucleoveq-MATLAB' / row['key'] / 'theta.fasta.gz', 'rt') as source:
            sequence = ''.join(source.read().splitlines()[1:])
        inputs.append((sequence, module.M['fu'].seq(row['target'])))
    options = dict(normalize_strand=True, normalize_circular_origin=True)
    started = time.monotonic()
    serial = [module.M['common'].evaluate_theta_vs_target(sequence, target, **options) for sequence, target in inputs]
    serial_seconds = time.monotonic()-started
    pool = ScorePool(root, 4)
    try:
        from score_pool import score
        started = time.monotonic()
        futures = [pool.executor.submit(score, sequence, target, options) for sequence, target in inputs]
        parallel = [future.result(timeout=120) for future in futures]
        parallel_seconds = time.monotonic()-started
    finally:
        pool.close()
    assert serial == parallel
    for row, metrics in zip(selected, parallel):
        assert all(row[name] == metrics[name] for name in ['f1', 'identity_pct', 'precision', 'recall', 'c_theta', 'w_theta', 'u_t'])
    receipt = dict(status='passed', unix=time.time(), keys=[row['key'] for row in selected],
                   every_metric_exactly_equal=True, normalization_options=options,
                   serial_seconds=serial_seconds, four_process_seconds=parallel_seconds,
                   observation='Timing under live competing load is diagnostic, not a scientific performance benchmark',
                   source_sha256={name: base.sha(root / 'ops' / name) for name in ['score_pool.py', 'scored_nucleoveq.py']})
    base.write(root / 'score-pool-qa.json', receipt)
    print(json.dumps(receipt))


if __name__ == '__main__':
    main(Path(sys.argv[1]))

"""Verify exact accepted inputs and strict-arm replay before production."""
import argparse
import collections
import functools
import gzip
import json
from pathlib import Path

import run_4x8x_threshold_factorial as run


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--source-root', type=Path, required=True)
    parser.add_argument('--data-root', type=Path, required=True)
    parser.add_argument('--accepted-grid', type=Path, required=True)
    args = parser.parse_args()
    run.init(args.source_root, args.data_root)
    plan = run.verify_plan(args.root)
    jobs = plan['jobs']
    grid = {}
    with gzip.open(args.accepted_grid, 'rt') as handle:
        for line in handle:
            row = json.loads(line)
            if row['method'] in ('CIRR', 'CIRR-Hybrid') and int(row['depth']) in (4, 8):
                key = (row['reference'], row['target'], int(row['depth']), int(row['replicate']), row['method'])
                assert key not in grid
                grid[key] = row
    assert len(grid) == 10440
    for job in jobs:
        method = 'CIRR' if job['arm'] == 'CIRR_tau025' else 'CIRR-Hybrid'
        old = grid[job['reference'], job['target'], job['depth'], job['replicate'], method]
        reads = run.load_reads(job['target'], job['depth'], job['replicate'])
        import hashlib
        assert old['reads_sha256'] == hashlib.sha256('\n'.join(reads).encode()).hexdigest()
    records = []
    for tier in sorted({j['divergence'] for j in jobs}):
        for depth in (4, 8):
            job = min((j for j in jobs if j['divergence'] == tier and j['depth'] == depth),
                      key=lambda j: (j['reference'], j['target'], j['replicate'], j['arm']))
            reads = run.load_reads(job['target'], depth, job['replicate'])
            reference = run.M['followup'].seq(job['reference'])
            for method in ('CIRR', 'CIRR-Hybrid'):
                if method == 'CIRR':
                    out = run.M['run_asem'](reference, reads, tau=0.5, max_iterations=6, n_workers=1)
                else:
                    from cirr_placement import _align_read_cirr
                    out = run.M['run_hybrid'](reference, reads,
                        align_read_fn=functools.partial(_align_read_cirr, tau=0.5),
                        contig_tau=0.25, min_anchor_len=300, boundary_flank=150,
                        max_iterations=6, n_workers=1)
                old = grid[job['reference'], job['target'], depth, job['replicate'], method]
                digest = hashlib.sha256(out.theta.upper().encode()).hexdigest()
                assert digest == old['theta_sha256'], (job, method, digest, old['theta_sha256'])
                scores = run.M['common'].evaluate_theta_vs_target(out.theta.upper(),
                    run.M['followup'].seq(job['target']), normalize_strand=False,
                    normalize_circular_origin=False)
                for metric in ('f1', 'identity_pct'):
                    assert abs(scores[metric] - old[metric]) < 1e-7
                records.append(dict(reference=job['reference'], target=job['target'],
                    divergence=tier, depth=depth, replicate=job['replicate'], method=method,
                    theta_sha256=digest, **scores))
    receipt = dict(status='passed', plan_sha256=run.sha(args.root/'plan.json'),
        exact_input_jobs_checked=len(jobs), distinct_input_lists=180,
        strict_replay_jobs=len(records), records=records,
        accepted_grid_sha256=run.sha(args.accepted_grid))
    run.write_json(args.root/'bridge.json', receipt)
    print(json.dumps({k:v for k,v in receipt.items() if k!='records'}, indent=2))


if __name__ == '__main__':
    main()

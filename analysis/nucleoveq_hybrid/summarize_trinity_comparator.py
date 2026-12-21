"""Summarize the accepted Trinity-plus-Nucleoveq full grid without editing the paper."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics


KEYS = ('reference', 'target', 'depth', 'replicate')
TIERS = ('same-genus', 'same-family', 'same-order', 'different-order')
CORE = ('CIRR-Hybrid', 'Nucleoveq', 'CIRR', 'Pilon', 'SRSC')
METRICS = ('f1', 'identity_pct', 'precision', 'recall')


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def key(row):
    return tuple(row[name] for name in KEYS)


def mean(values):
    values = list(values)
    return math.fsum(values) / len(values) if values else None


def wtl(values, tolerance=1e-12):
    values = list(values)
    return dict(wins=sum(x > tolerance for x in values),
                ties=sum(abs(x) <= tolerance for x in values),
                losses=sum(x < -tolerance for x in values))


def pair_means(rows, field):
    grouped = defaultdict(list)
    for row in rows:
        grouped[(row['reference'], row['target'])].append(row[field])
    return {pair: mean(values) for pair, values in grouped.items()}


def paired_summary(new, comparator, field='f1'):
    differences = defaultdict(list)
    for k, row in new.items():
        other = comparator[k]
        if other['status'] == 'completed':
            differences[k[:2]].append(row[field] - other[field])
    means = {pair: mean(values) for pair, values in differences.items()}
    species = sorted({name for pair in means for name in pair})
    deletions = []
    for omitted in species:
        values = [value for pair, value in means.items() if omitted not in pair]
        deletions.append(mean(values))
    return dict(shared_jobs=sum(map(len, differences.values())), ordered_pairs=len(means),
                mean_difference=mean(means.values()), **wtl(means.values()),
                loso_min=min(deletions) if deletions else None,
                loso_max=max(deletions) if deletions else None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--new', type=Path, required=True)
    parser.add_argument('--accepted-grid', type=Path, required=True)
    parser.add_argument('--accepted-summary', type=Path, required=True)
    parser.add_argument('--acceptance', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    acceptance = json.loads(args.acceptance.read_text())
    assert acceptance['status'] == 'passed' and sha(args.new) == acceptance['results_sha256']
    old_summary = json.loads(args.accepted_summary.read_text())
    assert old_summary['status'] == 'complete'
    assert sha(args.accepted_grid) == old_summary['source_sha256']['combined_results']

    new_rows = [json.loads(line) for line in args.new.read_text().splitlines()]
    assert len(new_rows) == 20880 and Counter(row['status'] for row in new_rows) == {'completed': 20880}
    new = {key(row): row for row in new_rows}
    assert len(new) == 20880
    old = defaultdict(dict)
    with gzip.open(args.accepted_grid, 'rt') as source:
        for line in source:
            row = json.loads(line)
            old[row['method']][key(row)] = row
    assert len(old) == 10 and all(set(rows) == set(new) for rows in old.values())
    for k, row in new.items():
        assert all(rows[k]['reads_sha256'] == row['reads_sha256'] for rows in old.values())

    overall = {}
    for method, rows in [('Nucleoveq-Trinity', new), *sorted(old.items())]:
        valid = [row for row in rows.values() if row['status'] == 'completed']
        overall[method] = dict(attempted=len(rows), outputs=len(valid),
                               output_rate=len(valid) / len(rows),
                               **{metric: mean(row[metric] for row in valid) for metric in METRICS})
    complete = [method for method, values in overall.items() if values['outputs'] == 20880]
    rank = sorted(complete, key=lambda method: overall[method]['f1'], reverse=True)

    paired = {}
    for method in old:
        paired[method] = {metric: paired_summary(new, old[method], metric)
                          for metric in ('f1', 'identity_pct')}

    depth = []
    for d in range(1, 9):
        selected = [row for row in new_rows if row['depth'] == d]
        record = dict(depth=d, method='Nucleoveq-Trinity', outputs=len(selected),
                      contig_count=mean(row['contig_count'] for row in selected),
                      total_contig_bases=mean(sum(row['contig_lengths']) for row in selected),
                      max_contig_length=mean(max(row['contig_lengths']) for row in selected),
                      theta_len=mean(row['theta_len'] for row in selected),
                      c_theta=mean(row['c_theta'] for row in selected),
                      w_theta=mean(row['w_theta'] for row in selected),
                      u_t=mean(row['u_t'] for row in selected),
                      **{metric: mean(row[metric] for row in selected) for metric in METRICS})
        depth.append(record)
        for method in CORE:
            valid = [row for row in old[method].values()
                     if row['depth'] == d and row['status'] == 'completed']
            depth.append(dict(depth=d, method=method, outputs=len(valid),
                              **{metric: mean(row[metric] for row in valid) for metric in METRICS}))

    tier = []
    for divergence in TIERS:
        selected = [row for row in new_rows if row['divergence'] == divergence]
        tier.append(dict(divergence=divergence, jobs=len(selected),
                         **{metric: mean(row[metric] for row in selected) for metric in METRICS}))

    by_pair_depth = defaultdict(list)
    for row in new_rows:
        by_pair_depth[(row['reference'], row['target'], row['depth'])].append(row['f1'])
    pair_depth = {k: mean(values) for k, values in by_pair_depth.items()}
    depth_change = [pair_depth[(reference, target, 8)] - pair_depth[(reference, target, 2)]
                    for reference, target, d in pair_depth if d == 2]
    assert len(depth_change) == 870

    result = dict(
        status='passed', new_results_sha256=sha(args.new),
        accepted_grid_sha256=sha(args.accepted_grid), jobs=20880, ordered_pairs=870,
        exact_key_and_read_hash_match=True, overall=overall,
        complete_method_f1_rank=rank, new_complete_method_rank=rank.index('Nucleoveq-Trinity') + 1,
        paired_new_minus_comparator=paired, depth=depth, divergence=tier,
        depth_8_minus_2=dict(mean_difference=mean(depth_change), **wtl(depth_change),
                             minimum=min(depth_change), maximum=max(depth_change)),
        interpretation_limits=[
            'Error-free original forward-read main grid only.',
            'Ordered pairs, reciprocal directions, and technical replicates share species and are dependent.',
            'LOSO ranges are descriptive sensitivity ranges, not confidence intervals.',
            'The depth decline is an observed pipeline-level result; this analysis does not isolate Trinity from Nucleoveq or contig-order effects.',
            'Conditional means for methods with missing outputs are not directly comparable to complete-method means.',
            'Concurrent execution time is not a controlled runtime comparison.',
        ])
    (args.out / 'summary.json').write_text(json.dumps(result, indent=2) + '\n')

    with (args.out / 'depth.csv').open('w', newline='') as output:
        fields = sorted({field for row in depth for field in row})
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader(); writer.writerows(depth)
    with (args.out / 'paired.csv').open('w', newline='') as output:
        rows = [dict(comparator=method, metric=metric, **values)
                for method, metrics in paired.items() for metric, values in metrics.items()]
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)

    print(json.dumps({
        'status': result['status'], 'new_overall': overall['Nucleoveq-Trinity'],
        'complete_method_rank': result['new_complete_method_rank'],
        'rank_order': rank, 'depth_8_minus_2': result['depth_8_minus_2'],
        'hybrid_f1': paired['CIRR-Hybrid']['f1'],
        'nucleoveq_f1': paired['Nucleoveq']['f1'],
        'cirr_f1': paired['CIRR']['f1'],
    }, indent=2))


if __name__ == '__main__':
    main()

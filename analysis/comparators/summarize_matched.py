"""Descriptive matched-subset analysis; never replace missing scores with zero."""
import collections
import hashlib
import json
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / 'accepted-20261103'
BASE = Path('/tmp/genome-full-grid-20261103/robustness-controls-20261102/results.jsonl')
FIELDS = ['reference', 'target', 'depth', 'replicate', 'profile']
key = lambda x: tuple(x[k] for k in FIELDS)
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
read = lambda p: [json.loads(s) for s in p.read_text().splitlines() if s.strip()]
nuc = read(DATA / 'results-Nucleoveq-MATLAB.jsonl')
arc = read(DATA / 'results-ARC.jsonl')
assert len(nuc) == len(arc) == 288
keys = {key(x) for x in nuc}
assert len(keys) == 288 and keys == {key(x) for x in arc}
labels = {'ASEM': 'CIRR', 'ASEM_Hybrid': 'CIRR-Hybrid', 'Reference': 'Reference'}
groups = {'Nucleoveq': nuc, 'ARC': arc}
for raw, label in labels.items():
    groups[label] = [x for x in read(BASE) if x['stage'] == 'noise'
                     and x['method'] == raw and key(x) in keys]
    assert len(groups[label]) == 288
maps = {m: {key(x): x for x in rows} for m, rows in groups.items()}
for k in keys:
    assert len({rows[k]['reads_sha256'] for rows in maps.values()}) == 1

def summary(rows):
    valid = [x for x in rows if x['status'] == 'completed']
    out = {'attempted': len(rows), 'outputs': len(valid),
           'statuses': dict(collections.Counter(x['status'] for x in rows))}
    for field in ['f1', 'identity_pct', 'recall', 'precision', 'theta_len', 'runtime_s']:
        values = [x[field] for x in valid if x.get(field) is not None]
        out[field + '_conditional_mean'] = statistics.mean(values) if values else None
    return out

result = {'overall': {m: summary(r) for m, r in groups.items()}, 'by_depth_profile': [],
          'paired': [], 'source_sha256': {str(p): sha(p) for p in
          [BASE, DATA / 'results-Nucleoveq-MATLAB.jsonl', DATA / 'results-ARC.jsonl']}}
for profile in ['clean', 'novaseq']:
    for depth in [1, 2, 4, 8]:
        result['by_depth_profile'].append({'profile': profile, 'depth': depth,
            'methods': {m: summary([x for x in rows if x['profile'] == profile and x['depth'] == depth])
                        for m, rows in groups.items()}})
for a in ['Nucleoveq', 'ARC']:
    for b in ['CIRR', 'CIRR-Hybrid', 'Reference']:
        shared = [k for k in sorted(keys) if maps[a][k]['status'] == maps[b][k]['status'] == 'completed']
        diffs = [maps[a][k]['f1'] - maps[b][k]['f1'] for k in shared]
        pairmeans = collections.defaultdict(list)
        for k, d in zip(shared, diffs):
            pairmeans[k[:2]].append(d)
        result['paired'].append({'a': a, 'b': b, 'n': len(shared),
            'mean_f1_a_minus_b': statistics.mean(diffs) if diffs else None,
            'wins_ties_losses': [sum(d > 1e-10 for d in diffs), sum(abs(d) <= 1e-10 for d in diffs), sum(d < -1e-10 for d in diffs)],
            'pair_mean_f1_differences': {'->'.join(k): statistics.mean(v) for k, v in sorted(pairmeans.items())}})
result['limits'] = ['Twelve preselected ordered pairs, three per tier; descriptive results only.',
 'ARC scores conditional on returned sequences; never compare unmatched surviving subsets as a noise effect.',
 'Nucleoveq standalone single-root learner, not published Trinity-plus-learning pipeline.',
 'Upstream Nucleoveq clock-based tie behavior preserved; no exact replay guarantee.',
 'Runtime is observed under different concurrent workloads, not a controlled speed benchmark.']
out = HERE.parent.parent / 'provenance/matched-summary-20261103.json'
out.write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps({'overall': result['overall'], 'paired': result['paired']}, indent=2))

"""Audit retained forward-read replays and panel units; execute no methods."""
import collections
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
WORK = Path('/home/benchmark/research-work')
OUT = ROOT / 'generated/snapshot_bridge_20261108'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    bridge_path = WORK / 'threshold-factorial-4x8x-20261108/bridge.json'
    replay_path = WORK / 'hybrid-evidence-profile-20261108/measurements.json'
    grid_path = WORK / 'full-grid-accepted-20261104/main-grid-10-methods.jsonl.gz'
    bridge = json.loads(bridge_path.read_text())
    replay = json.loads(replay_path.read_text())
    assert bridge['status'] == 'passed' and bridge['strict_replay_jobs'] == 16
    assert sha(grid_path) == bridge['accepted_grid_sha256']
    profile_qa = json.loads((ROOT / 'generated/hybrid_evidence_profile_20261108/qa.json').read_text())
    assert sha(replay_path) == profile_qa['sources']['measurements.json']
    key = lambda r: (r['reference'], r['target'], int(r['depth']), int(r['replicate']), r['method'])
    records = {}
    for r in bridge['records']:
        records[key(r)] = dict(r, evidence='strict_prelaunch_bridge')
    for r in replay:
        j = r['job']
        if j['read_tau'] != .5:
            continue
        assert r['baseline_hash_checked']
        row = dict(j, method='CIRR-Hybrid', theta_sha256=r['theta_sha256'],
                   reads_sha256=r['reads_sha256'], evidence='instrumented_forward_replay')
        k = key(row)
        if k in records:
            assert records[k]['theta_sha256'] == row['theta_sha256']
            records[k]['reads_sha256'] = row['reads_sha256']
            records[k]['evidence'] += ';instrumented_forward_replay'
        else:
            records[k] = row
    assert len(records) == 50
    pools = collections.defaultdict(dict)
    pairs = set()
    grid_completed = 0
    matched = set()
    with gzip.open(grid_path, 'rt') as handle:
        for line in handle:
            r = json.loads(line)
            grid_completed += r['status'] == 'completed'
            if r['method'] == 'CIRR':
                p = (r['target'], int(r['replicate']))
                depth = int(r['depth'])
                prior = pools[depth].setdefault(p, r['reads_sha256'])
                assert prior == r['reads_sha256']
                pairs.add((r['reference'], r['target']))
            if r['method'] not in ('CIRR', 'CIRR-Hybrid'):
                continue
            k = key(r)
            if k not in records:
                continue
            out = records[k]
            assert r['theta_sha256'] == out['theta_sha256']
            if 'reads_sha256' in out:
                assert r['reads_sha256'] == out['reads_sha256']
            for field in ('identity_pct', 'f1'):
                if field in out:
                    assert abs(out[field] - r[field]) < 1e-7
            out.update(reads_sha256=r['reads_sha256'], divergence=r['divergence'],
                       identity_pct=r['identity_pct'], f1=r['f1'],
                       reference_sha256=r.get('reference_sha256', ''),
                       output_hash_matched=True, input_hash_matched=True)
            matched.add(k)
    assert matched == set(records)
    assert all(len(v) == 90 for v in pools.values()) and len(pairs) == 870
    taxonomy_path = ROOT / 'supporting/S1_Table.tex'
    taxonomy = {}
    for line in taxonomy_path.read_text().splitlines():
        match = re.match(r'\\textit\{([^}]+)\}\s*&[^&]+&\s*([^&]+)&[^&]+&\s*grid', line)
        if match:
            taxonomy[match[1].replace(' ', '_')] = match[2].strip()
    assert len(taxonomy) == 30 and pairs == set(itertools.permutations(taxonomy, 2))
    primates = {name for name, order in taxonomy.items() if order == 'Primates'}
    different_order = {(a,b) for a,b in pairs if taxonomy[a] != taxonomy[b]}
    at_least_one = sum(a in primates or b in primates for a,b in pairs)
    mixed_order = sum((a in primates) != (b in primates) for a,b in different_order)
    assert (len(primates), at_least_one, len(different_order), mixed_order) == (25,850,270,250)
    trinity_path = ROOT / 'generated/nucleoveq_trinity_comparison/summary.json'
    trinity = json.loads(trinity_path.read_text())
    assert trinity['status'] == 'passed' and trinity['jobs'] == 20880
    assert trinity['overall']['Nucleoveq-Trinity']['outputs'] == 20880
    OUT.mkdir(exist_ok=True)
    fields = ['reference', 'target', 'depth', 'replicate', 'method', 'divergence',
              'evidence', 'reads_sha256', 'theta_sha256', 'identity_pct', 'f1',
              'output_hash_matched', 'input_hash_matched']
    with (OUT / 'records.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({f: row.get(f) for f in fields} for _, row in sorted(records.items()))
    qa = dict(status='passed', existing_replays=50,
              default_method_jobs_per_depth={str(d):sum(k[2]==d for k in records) for d in (1,4,8)},
              methods=dict(collections.Counter(k[4] for k in records)),
              input_keys=len({k[:4] for k in records}),
              distinct_pairs=len({k[:2] for k in records}),
              read_pools_per_depth={str(d):len(v) for d,v in sorted(pools.items())},
              reference_conditioned_jobs_per_method_per_depth=2610,
              primate_species=25, pairs_with_primate=at_least_one,
              nonprimate_only_pairs=870-at_least_one,
              different_order_pairs=270, primate_nonprimate_different_order_pairs=mixed_order,
              original_ten_method_completed=grid_completed,
              combined_eleven_method_completed=grid_completed+trinity['overall']['Nucleoveq-Trinity']['outputs'],
              source_sha256={'bridge.json':sha(bridge_path), 'measurements.json':sha(replay_path),
                             'accepted_grid.jsonl.gz':sha(grid_path), 'S1_Table.tex':sha(taxonomy_path),
                             'Trinity_summary.json':sha(trinity_path)},
              output_sha256=sha(OUT / 'records.csv'),
              limitation='Existing selected forward replays only, all replicate0; no full-panel same-snapshot forward factorial. Cross-snapshot threshold and interaction contrasts remain conditional on this limited bridge. No scientific method was run by this audit.')
    (OUT / 'qa.json').write_text(json.dumps(qa, indent=2) + '\n')
    print(json.dumps(qa, indent=2))


if __name__ == '__main__':
    main()

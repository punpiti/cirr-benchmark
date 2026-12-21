"""Compare accepted strand-aware mixed-input outcomes with the frozen forward grid.

Postprocessing only. The comparison changes both source snapshot and read
orientation, so unequal outputs cannot identify either change in isolation.
"""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

FIELDS = ['method', 'reference', 'target', 'depth', 'replicate']
METRICS = ['f1', 'identity_pct', 'precision', 'recall']
NAMES = {'ASEM': 'CIRR', 'ASEM_Hybrid': 'CIRR-Hybrid'}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def key(x):
    return tuple(int(x[k]) if k in ['depth', 'replicate'] else x[k] for k in FIELDS)

def summarize(rows):
    result = {'attempted': len(rows), 'completed': len(rows),
              'identical_sequences': sum(x['same_sequence'] for x in rows)}
    for m in METRICS:
        ds = [x['delta_' + m] for x in rows]
        result[m] = {'old_mean': mean(x['old_' + m] for x in rows),
                     'mixed_mean': mean(x[m] for x in rows), 'mean_difference': mean(ds),
                     'higher': sum(d > 1e-12 for d in ds), 'lower': sum(d < -1e-12 for d in ds),
                     'equal': sum(abs(d) <= 1e-12 for d in ds), 'min': min(ds), 'max': max(ds)}
    return result

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', type=Path, required=True)
    ap.add_argument('--postprocess', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    acceptance = json.loads((a.root/'acceptance.json').read_text())
    assert acceptance['stages']['grid']['status'] == 'passed'
    raw = a.root/'results.jsonl'
    new = [json.loads(s) for s in raw.read_text().splitlines() if s.strip()]
    new = [x for x in new if x['stage'] == 'grid']
    oldpath = a.postprocess/'source/panel30-export-20261101/results.csv'
    with oldpath.open(newline='') as h:
        old = [x for x in csv.DictReader(h) if x['method'] in NAMES]
    assert len(old) == len(new) == 41760
    old = {key(x): x for x in old}
    assert len(old) == len({key(x) for x in new}) == 41760
    assert set(old) == {key(x) for x in new}
    plan = json.loads((a.root/'plan.json').read_text())
    assert sha(a.root/'code/run_revision.py') == plan['runner_sha256']
    assert sha(a.root/'frozen-followup/followup_snapshot.json') == plan['source_manifest_sha256']
    assert sha(a.root/'accepted-grid.json') == acceptance['stages']['grid']['summary_sha256']
    rows = []
    for x in new:
        o = old[key(x)]
        assert o['status'] == x['status'] == 'completed'
        assert x['profile'] == 'grid' and x['orientation'] == 'mixed' and x['variant'] == 'default'
        assert int(o['n_reads']) == x['n_reads'] and x['read_bases'] == x['n_reads']*150
        c,w,u = (x[k] for k in ['c_theta','w_theta','u_t'])
        assert math.isclose(x['f1'], 2*c/(2*c+w+u), abs_tol=1e-10)
        assert math.isclose(x['identity_pct'], 100*c/(x['theta_len']+u), abs_tol=1e-7)
        row = {**x, 'divergence': o['divergence'], 'same_sequence': x['theta_sha256'] == o['theta_sha256']}
        for m in METRICS:
            row['old_'+m] = float(o[m])
            row['delta_'+m] = x[m]-float(o[m])
        row['old_theta_sha256'] = o['theta_sha256']
        rows.append(row)
    assert Counter(x['method'] for x in rows) == Counter({m:20880 for m in NAMES})
    # Both methods must receive the same mixed sequence list at every key.
    inputs = defaultdict(set)
    for x in rows:
        inputs[key(x)[1:]].add(x['reads_sha256'])
    assert len(inputs) == 20880 and all(len(v)==1 for v in inputs.values())
    overall = {NAMES[m]: summarize([x for x in rows if x['method']==m]) for m in NAMES}
    groups = defaultdict(list)
    for x in rows:
        groups[(x['method'], x['divergence'], x['depth'])].append(x)
    detail = [dict(method=NAMES[m], divergence=t, depth=d, **summarize(g)) for (m,t,d),g in sorted(groups.items())]
    by_depth = [dict(method=NAMES[m], depth=d, **summarize([x for x in rows if x['method']==m and x['depth']==d])) for m in NAMES for d in range(1,9)]
    index = {key(x):x for x in rows}
    hybrid = []
    for x in rows:
        if x['method'] != 'ASEM_Hybrid': continue
        c = index[('ASEM', *key(x)[1:])]
        y = {**x, 'same_sequence': x['theta_sha256']==c['theta_sha256']}
        for m in METRICS:
            y['old_'+m] = c[m]
            y['delta_'+m] = x[m]-c[m]
        hybrid.append(y)
    species = sorted({x['target'] for x in rows})
    assert len(species)==30
    loso = [dict(omitted=s, **summarize([x for x in hybrid if s not in [x['reference'],x['target']]])) for s in species]
    a.out.mkdir(parents=True, exist_ok=True)
    changed = [{k:x[k] for k in [*FIELDS,'key','theta_sha256','old_theta_sha256',*METRICS,*['old_'+m for m in METRICS],*['delta_'+m for m in METRICS]]} for x in rows if not x['same_sequence']]
    receipt = {'overall':overall,'by_depth':by_depth,'tier_depth':detail,'changed_jobs':changed,
        'mixed_hybrid_minus_cirr':summarize(hybrid),'mixed_hybrid_loso':loso,
        'source_hashes':{str(p):sha(p) for p in [raw,oldpath,a.root/'plan.json',a.root/'acceptance.json',a.root/'code/run_revision.py',a.root/'frozen-followup/followup_snapshot.json',Path(__file__)]},
        'scope':'Two methods, 870 ordered pairs, 8 depths, 3 technical replicates. Same original simulator/seeds with reproducible strand flips. Source snapshot and orientation both change; no full-panel same-code forward control. Descriptive comparisons, no independent-species intervals or causal attribution. External forward-grid results are not matched mixed-input comparators.'}
    (a.out/'full-grid-summary.json').write_text(json.dumps(receipt,indent=2)+'\n')
    from openpyxl import Workbook
    wb = Workbook(write_only=True)
    ws = wb.create_sheet('README')
    for line in [['S10 Table','Full-panel strand-aware CIRR and CIRR-Hybrid'],['Design',receipt['scope']],['Differences','mixed strand-aware minus original forward snapshot; positive values favor mixed. No equivalence margin or hypothesis test.'],['Acceptance','41760 completed outputs; exact keys, input/output hashes and F1 arithmetic accepted on P8.'],['Archive','These executions postdate benchmark archive v1.5.0. Existing raw identifiers and hashes are retained.']]: ws.append(line)
    ws=wb.create_sheet('jobs')
    fields=[*FIELDS,'divergence','status','key','n_reads','source_manifest_sha256','reads_sha256','theta_sha256','old_theta_sha256','same_sequence',*METRICS,*['old_'+m for m in METRICS],*['delta_'+m for m in METRICS],'c_theta','w_theta','u_t','theta_len']
    ws.append(fields)
    for x in sorted(rows,key=key): ws.append([NAMES[x[k]] if k=='method' else x.get(k) for k in fields])
    for name, data in [('tier_depth',detail),('by_depth',by_depth),('hybrid_loso',loso)]:
        ws=wb.create_sheet(name)
        flat=[]
        for x in data:
            y={k:v for k,v in x.items() if k not in METRICS}
            for m in METRICS:
                y.update({m+'_'+k:v for k,v in x[m].items()})
            flat.append(y)
        fields=list(flat[0]); ws.append(fields)
        for x in flat: ws.append([x[k] for k in fields])
    wb.save(a.out/'S10_Table.xlsx')
    # Small main-text table retains all depths, pooled across the 870 pairs.
    table=[r'\begin{tabular}{@{}rrrrrrr@{}}',r'\toprule',r'& \multicolumn{3}{c}{CIRR} & \multicolumn{3}{c}{CIRR-Hybrid} \\',r'Depth & F1 & Id. (\%) & Same & F1 & Id. (\%) & Same \\',r'\midrule']
    for d in range(1,9):
        cells=[str(d)+'X']
        for m in NAMES.values():
            x=next(x for x in by_depth if x['method']==m and x['depth']==d)
            cells += [f"{x['f1']['mixed_mean']:.4f}", f"{x['identity_pct']['mixed_mean']:.2f}", str(x['identical_sequences'])]
        table.append(' & '.join(cells)+r' \\')
    table += [r'\bottomrule',r'\end{tabular}']
    (a.out/'full_grid_strand.tex').write_text('\n'.join(table)+'\n')
    print(json.dumps({'overall':overall,'mixed_hybrid_minus_cirr':receipt['mixed_hybrid_minus_cirr']}))

if __name__=='__main__': main()

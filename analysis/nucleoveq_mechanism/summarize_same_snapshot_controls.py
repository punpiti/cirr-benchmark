"""Automatic exact-key same-snapshot factorial and exhaustive snapshot audit."""
import argparse
import collections
import gzip
import json
from pathlib import Path
import statistics

import run_same_snapshot_controls as run
import summarize_4x8x_threshold_factorial as stats

ARMS = {'CIRR_tau050':'C0','Hybrid_read_tau050':'H0',
        'CIRR_tau025':'C1','Hybrid_read_tau025':'Hread25','Nucleoveq':'Nucleoveq'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True)
    root=parser.parse_args().root
    plan=run.verify(root)
    accepted=json.loads((root/'acceptance.json').read_text())
    assert accepted['status']=='passed' and accepted['recorded']==15660
    assert run.sha(root/'results.jsonl')==accepted['results_sha256']
    assert run.sha(root/'plan.json')==accepted['plan_sha256']
    jobs=collections.defaultdict(dict)
    def add(row):
        arm=ARMS[row.get('arm',row.get('method'))]
        key=stats.key(row)
        assert row['status']=='completed' and key not in jobs[arm]
        c,w,u=row['c_theta'],row['w_theta'],row['u_t']
        assert abs(row['f1']-2*c/(2*c+w+u))<1e-12
        assert abs(row['identity_pct']-100*c/(row['theta_len']+u))<1e-7
        row=dict(row,correct_pct=100*c/(c+w+u),wrong_pct=100*w/(c+w+u),
                 missing_pct=100*u/(c+w+u),excess_pct=100*(row['theta_len']-c-w)/(c+w+u))
        jobs[arm][key]=row
    new=[]
    for line in (root/'results.jsonl').open():
        row=json.loads(line);add(row);new.append(row)
    for prior in (run.ONE,run.EXT):
        receipt=json.loads((prior/'acceptance.json').read_text())
        assert receipt['status']=='passed' and run.sha(prior/'results.jsonl')==receipt['results_sha256']
        for line in (prior/'results.jsonl').open():add(json.loads(line))
    original={}
    with gzip.open(run.GRID,'rt') as handle:
        for line in handle:
            row=json.loads(line)
            if int(row['depth']) not in run.DEPTHS:continue
            if row['method']=='Nucleoveq':add(row)
            elif row['method'] in ('CIRR','CIRR-Hybrid'):
                original[row['method'],stats.key(row)]=row
    keys=set(jobs['C0'])
    assert len(keys)==7830 and len(original)==15660
    assert set(jobs)=={'C0','C1','H0','Hread25','Nucleoveq'}
    assert all(set(v)==keys for v in jobs.values())
    assert all(len({values[k]['reads_sha256'] for values in jobs.values()})==1 for k in keys)
    expected={run.job_id(j):j for j in plan['jobs']}
    assert len(new)==len(expected)==15660
    for row in new:
        assert row['plan_sha256']==accepted['plan_sha256']
        assert all(row[k]==v for k,v in expected[row['key']].items())
    metrics=('identity_pct','f1','correct_pct','wrong_pct','missing_pct','excess_pct')
    arms=[];contrasts=[]
    for depth in run.DEPTHS:
        for tier in ['overall',*sorted({jobs['C0'][k]['divergence'] for k in keys})]:
            selected=sorted(k for k in keys if k[2]==depth and (tier=='overall' or jobs['C0'][k]['divergence']==tier))
            pairs={k[:2] for k in selected}
            assert len(selected)==len(pairs)*3
            for arm,values in jobs.items():
                arms.append(dict(depth=depth,tier=tier,arm=arm,jobs=len(selected),ordered_pairs=len(pairs),
                    **{m:statistics.mean(values[k][m] for k in selected) for m in metrics}))
            for name,coeffs in stats.CONTRASTS.items():
                for metric in metrics:
                    grouped=collections.defaultdict(list)
                    for k in selected:
                        grouped[k[:2]].append(sum(sign*jobs[arm][k][metric] for arm,sign in coeffs.items()))
                    means={p:statistics.mean(v) for p,v in grouped.items()}
                    species={s for p in means for s in p}
                    deletions=[statistics.mean(v for p,v in means.items() if omit not in p) for omit in species if any(omit not in p for p in means)]
                    contrasts.append(dict(depth=depth,tier=tier,contrast=name,metric=metric,
                        jobs=len(selected),ordered_pairs=len(means),mean_difference=statistics.mean(means.values()),
                        **stats.wtl(list(means.values())),minimum_pair_difference=min(means.values()),
                        maximum_pair_difference=max(means.values()),loso_min=min(deletions),loso_max=max(deletions)))
    differences=[]
    for arm,method in [('C0','CIRR'),('H0','CIRR-Hybrid')]:
        for k in sorted(keys):
            old=original[method,k];row=jobs[arm][k]
            assert old['reads_sha256']==row['reads_sha256']
            differences.append(dict(arm=arm,reference=k[0],target=k[1],depth=k[2],replicate=k[3],
                divergence=row['divergence'],reads_sha256=row['reads_sha256'],
                old_theta_sha256=old['theta_sha256'],new_theta_sha256=row['theta_sha256'],
                sequence_identical=old['theta_sha256']==row['theta_sha256'],
                identity_difference=row['identity_pct']-old['identity_pct'],
                f1_difference=row['f1']-old['f1'],length_difference=row['theta_len']-old['theta_len']))
    snapshot=[]
    for arm in ('C0','H0'):
        for depth in run.DEPTHS:
            rows=[r for r in differences if r['arm']==arm and r['depth']==depth]
            snapshot.append(dict(arm=arm,depth=depth,jobs=len(rows),
                sequence_identical=sum(r['sequence_identical'] for r in rows),
                identity_changed=sum(abs(r['identity_difference'])>1e-12 for r in rows),
                mean_identity_difference=statistics.mean(r['identity_difference'] for r in rows),
                min_identity_difference=min(r['identity_difference'] for r in rows),
                max_identity_difference=max(r['identity_difference'] for r in rows),
                mean_f1_difference=statistics.mean(r['f1_difference'] for r in rows)))
    out=root/'analysis';out.mkdir(exist_ok=True)
    for name,rows in [('arms.csv',arms),('contrasts.csv',contrasts),('snapshot_jobs.csv',differences),('snapshot_summary.csv',snapshot)]:
        stats.write_csv(out/name,rows)
    receipt=dict(status='passed',new_controls=15660,combined_arm_rows=39150,exact_shared_keys=7830,
        distinct_read_pools=270,ordered_pairs=870,depths=list(run.DEPTHS),
        same_snapshot_four_arm_factorial=True,snapshot_checks=15660,
        sequence_identical_to_original=sum(r['sequence_identical'] for r in differences),
        source_sha256={str(p):run.sha(p) for p in [root/'plan.json',root/'results.jsonl',root/'acceptance.json',
            run.ONE/'results.jsonl',run.EXT/'results.jsonl',run.GRID]},
        outputs={name:run.sha(out/name) for name in ('arms.csv','contrasts.csv','snapshot_jobs.csv','snapshot_summary.csv')},
        scope='Same-snapshot CIRR/Hybrid comparisons on identical error-free forward reads; Nucleoveq remains external. Descriptive paired and species-deletion effects; no component isolation beyond the complete Hybrid module or independent-pair population tests.')
    run.write_json(out/'qa.json',receipt)
    lines=['# Same-snapshot factorial and original-snapshot comparison','',
        f"All 15,660 new default controls completed and passed acceptance. {receipt['sequence_identical_to_original']:,}/15,660 sequences match the original main snapshot.",'',
        '| Depth | C0 identity | C1 identity | H0 identity | Hread25 identity | Nucleoveq identity |',
        '|---|---:|---:|---:|---:|---:|']
    for depth in run.DEPTHS:
        byarm={r['arm']:r['identity_pct'] for r in arms if r['tier']=='overall' and r['depth']==depth}
        lines.append(f'| {depth}X | '+' | '.join(f'{byarm[a]:.5f}' for a in ('C0','C1','H0','Hread25','Nucleoveq'))+' |')
    lines+=['','Threshold contrasts and the interaction now use the same frozen source snapshot for all four CIRR/Hybrid cells. Original main-grid records remain preserved. Consult snapshot_jobs.csv for every change; do not infer correctness from agreement between implementations.','',receipt['scope']]
    (out/'RESULTS.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps({k:v for k,v in receipt.items() if k not in ('source_sha256','outputs')},indent=2))


if __name__=='__main__':main()

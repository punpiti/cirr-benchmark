"""Accept and summarize exact-key 1X/4X/8X admission-by-Hybrid contrasts."""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
import statistics


DEPTHS=(1,4,8)
ARMS={'CIRR':'C0','CIRR-Hybrid':'H0','Nucleoveq':'Nucleoveq',
      'CIRR_tau025':'C1','Hybrid_read_tau025':'Hread25'}
CONTRASTS={'C1-C0':{'C1':1,'C0':-1},
           'Hread25-H0':{'Hread25':1,'H0':-1},
           'H0-C0':{'H0':1,'C0':-1},
           'Hread25-C1':{'Hread25':1,'C1':-1},
           'H0-C1':{'H0':1,'C1':-1},
           'Hread25-Nucleoveq':{'Hread25':1,'Nucleoveq':-1},
           'interaction':{'Hread25':1,'C1':-1,'H0':-1,'C0':1}}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def key(row):return (row['reference'],row['target'],int(row['depth']),int(row['replicate']))


def write_csv(path,rows):
    with path.open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def wtl(values):
    return dict(wins=sum(x>1e-12 for x in values),ties=sum(abs(x)<=1e-12 for x in values),
                losses=sum(x < -1e-12 for x in values))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--one-x',type=Path,required=True)
    parser.add_argument('--grid',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    accepted=json.loads((args.run/'acceptance.json').read_text())
    assert accepted['status']=='passed' and accepted['recorded']==10440
    assert sha(args.run/'results.jsonl')==accepted['results_sha256']
    assert sha(args.run/'plan.json')==accepted['plan_sha256']
    bridge=json.loads((args.run/'bridge.json').read_text())
    assert sha(args.grid)==bridge['accepted_grid_sha256']
    old_accept=json.loads((args.one_x/'acceptance.json').read_text())
    assert old_accept['status']=='passed'
    assert sha(args.one_x/'results.jsonl')==old_accept['results_sha256']
    jobs=collections.defaultdict(dict)
    def add(row):
        arm=ARMS[row.get('arm',row.get('method'))]
        k=key(row);assert k not in jobs[arm]
        assert row['status']=='completed'
        c,w,u=row['c_theta'],row['w_theta'],row['u_t']
        assert abs(row['f1']-2*c/(2*c+w+u))<1e-12
        assert abs(row['identity_pct']-100*c/(row['theta_len']+u))<1e-7
        row=dict(row)
        row.update(correct_pct=100*c/(c+w+u),wrong_pct=100*w/(c+w+u),
                   missing_pct=100*u/(c+w+u),excess_pct=100*(row['theta_len']-c-w)/(c+w+u))
        jobs[arm][k]=row
    for root in (args.run,args.one_x):
        for line in (root/'results.jsonl').open():add(json.loads(line))
    with gzip.open(args.grid,'rt') as handle:
        for line in handle:
            row=json.loads(line)
            if row['method'] in ('CIRR','CIRR-Hybrid','Nucleoveq') and row['depth'] in DEPTHS:add(row)
    keys=set(jobs['C0'])
    assert len(keys)==7830
    assert set(jobs)=={'C0','C1','H0','Hread25','Nucleoveq'}
    assert all(set(values)==keys for values in jobs.values())
    assert all(len({records[k]['reads_sha256'] for records in jobs.values()})==1 for k in keys)
    pairs={k[:2] for k in keys};assert len(pairs)==870
    plan=json.loads((args.run/'plan.json').read_text())
    expected={hashlib.sha256(json.dumps(j,sort_keys=True).encode()).hexdigest()[:24]:j for j in plan['jobs']}
    new=[row for arm in ('C1','Hread25') for k,row in jobs[arm].items() if k[2] in (4,8)]
    assert len(new)==len(expected)==10440
    for row in new:
        assert row['plan_sha256']==accepted['plan_sha256']
        assert all(row[name]==value for name,value in expected[row['key']].items())
    metrics=('identity_pct','f1','correct_pct','wrong_pct','missing_pct','excess_pct')
    arms=[];contrasts=[]
    for depth in DEPTHS:
        for tier in ['overall',*sorted({jobs['C0'][k]['divergence'] for k in keys})]:
            chosen=sorted(k for k in keys if k[2]==depth and (tier=='overall' or jobs['C0'][k]['divergence']==tier))
            tierpairs={k[:2] for k in chosen}
            assert len(chosen)==len(tierpairs)*3
            for arm in jobs:
                rows=[jobs[arm][k] for k in chosen]
                arms.append(dict(depth=depth,tier=tier,arm=arm,jobs=len(rows),ordered_pairs=len(tierpairs),
                    **{metric:statistics.mean(r[metric] for r in rows) for metric in metrics}))
            for name,coeffs in CONTRASTS.items():
                for metric in metrics:
                    bypair=collections.defaultdict(list)
                    individual=[]
                    for k in chosen:
                        value=sum(sign*jobs[arm][k][metric] for arm,sign in coeffs.items())
                        bypair[k[:2]].append(value);individual.append(value)
                    means={p:statistics.mean(v) for p,v in bypair.items()}
                    equal=statistics.mean(means.values())
                    assert abs(equal-statistics.mean(individual))<1e-10
                    species={s for p in means for s in p}
                    deletions=[statistics.mean(v for p,v in means.items() if omit not in p)
                               for omit in species if any(omit not in p for p in means)]
                    contrasts.append(dict(depth=depth,tier=tier,contrast=name,metric=metric,
                        jobs=len(chosen),ordered_pairs=len(means),mean_difference=equal,
                        **wtl(list(means.values())),minimum_pair_difference=min(means.values()),
                        maximum_pair_difference=max(means.values()),
                        loso_min=min(deletions),loso_max=max(deletions)))
    write_csv(args.output/'arms.csv',arms)
    write_csv(args.output/'contrasts.csv',contrasts)
    launch=json.loads((args.run/'launch.json').read_text())
    status=json.loads((args.run/'status.json').read_text())
    receipt=dict(status='passed',new_outcomes=10440,completed=10440,
        combined_arm_rows=sum(map(len,jobs.values())),ordered_pairs=870,depths=list(DEPTHS),
        exact_shared_inputs_checked=len(keys),plan_jobs_checked=len(new),
        new_run_elapsed_seconds=status['updated_unix']-launch['launched_unix'],
        checks=['Complete five-arm exact keys at all three depths',
                'All read hashes identical within each five-arm key',
                'All F1 and identity values recomputed from integer counts',
                'All new keys/settings match frozen plan',
                'Equal-pair and job means reconcile under three complete replicates per pair',
                'Species-deletion ranges computed by removing both roles'],
        source_sha256={str(p):sha(p) for p in [args.run/'plan.json',args.run/'results.jsonl',
            args.run/'acceptance.json',args.one_x/'results.jsonl',args.one_x/'acceptance.json',args.grid]},
        outputs={p.name:sha(p) for p in [args.output/'arms.csv',args.output/'contrasts.csv']},
        scope='Error-free original forward-read panel; descriptive paired contrasts, with reused species and technical replicates; no population p-values.')
    (args.output/'qa.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:v for k,v in receipt.items() if k not in ('source_sha256','outputs')},indent=2))
    for row in contrasts:
        if row['metric']=='identity_pct' and row['contrast'] in ('H0-C1','Hread25-C1','Hread25-H0','interaction'):
            print(json.dumps(row))


if __name__=='__main__':main()

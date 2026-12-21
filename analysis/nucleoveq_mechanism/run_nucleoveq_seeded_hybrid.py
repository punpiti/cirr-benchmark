"""Frozen selected-pair pilot: accepted Nucleoveq sequence -> default Hybrid.

The original reference and permissive Hybrid controls are replayed from the
same read lists. All outputs receive both common-normalized and fixed-policy
external scoring. Target truth is never used to construct the starting seed.
"""
from __future__ import annotations

import argparse
import collections
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import functools
import gzip
import hashlib
import json
import os
from pathlib import Path
import statistics
import sys
import time

for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'

import run_4x8x_threshold_factorial as base

ARMS=('H0','Hread25','Nucleoveq_then_H0')


def key(row):return (row['reference'],row['target'],int(row['depth']),int(row['replicate']))
def ident(job):return hashlib.sha256(json.dumps(key(job)).encode()).hexdigest()[:24]


def sequence(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as handle:return ''.join(l.strip() for l in handle if not l.startswith('>')).upper()


def make_plan(root,source,data,grid,nuc_root,one_x,extension):
    assert not (root/'plan.json').exists(),'Retain existing plan'
    base.init(source,data)
    pairs=base.M['followup'].select_pairs()
    assert len(pairs)==12
    desired={(ref,target,d,rep):tier for tier,ref,target in pairs for d in (1,4,8) for rep in range(3)}
    old=collections.defaultdict(dict)
    with gzip.open(grid,'rt') as handle:
        for line in handle:
            row=json.loads(line)
            if key(row) in desired and row['method'] in ('CIRR-Hybrid','Nucleoveq'):
                old[row['method']][key(row)]=row
    permissive={}
    for p in (one_x/'results.jsonl',extension/'results.jsonl'):
        for line in p.open():
            row=json.loads(line)
            if row['arm']=='Hybrid_read_tau025' and key(row) in desired:permissive[key(row)]=row
    assert all(len(d)==108 for d in [old['CIRR-Hybrid'],old['Nucleoveq'],permissive])
    jobs=[]
    for k,tier in sorted(desired.items()):
        ref,target,depth,rep=k
        nuc=old['Nucleoveq'][k];h0=old['CIRR-Hybrid'][k];hp=permissive[k]
        seed_path=nuc_root/'jobs-Nucleoveq-MATLAB'/nuc['source_job_key']/'theta.fasta.gz'
        seed=sequence(seed_path)
        assert hashlib.sha256(seed.encode()).hexdigest()==nuc['theta_sha256']
        reads=base.load_reads(target,depth,rep)
        reads_hash=hashlib.sha256('\n'.join(reads).encode()).hexdigest()
        assert nuc['reads_sha256']==h0['reads_sha256']==hp['reads_sha256']==reads_hash
        assert all(r['status']=='completed' for r in [nuc,h0,hp])
        jobs.append(dict(reference=ref,target=target,divergence=tier,depth=depth,replicate=rep,
            reads_sha256=reads_hash,n_reads=len(reads),seed_path=str(seed_path),
            seed_sha256=nuc['theta_sha256'],seed_file_sha256=base.sha(seed_path),
            expected_h0_sha256=h0['theta_sha256'],expected_hread25_sha256=hp['theta_sha256'],
            accepted_nucleoveq_metrics={m:nuc[m] for m in ('identity_pct','f1','c_theta','w_theta','u_t')}))
    pins=[Path(__file__),Path(base.__file__),source/'frozen-followup/followup_snapshot.json',
          source/'frozen-followup/run_followup.py',data/'inputs-manifest.json',grid,
          one_x/'results.jsonl',extension/'results.jsonl']
    base.write_json(root/'plan.json',dict(created_unix=time.time(),jobs=jobs,source=str(source),data=str(data),
        source_sha256={str(p):base.sha(p) for p in pins},
        question='Does the accepted standalone Nucleoveq sequence improve subsequent default-Hybrid refinement?',
        design='12 pre-existing control pairs x depths1/4/8 x3 replicates =108inputs;3Hybrid arms =324method calls; accepted Nucleoveq seeds reused.',
        settings=dict(H0=dict(read_tau=.5),Hread25=dict(read_tau=.25),
                      Nucleoveq_then_H0=dict(read_tau=.5,starting_sequence='raw accepted Nucleoveq output')),
        shared_hybrid_settings=dict(contig_tau=.25,min_anchor_len=300,boundary_flank=150,max_iterations=6,n_workers=1),
        primary_metric='identity_pct',secondary_metrics=['f1','correct_pct','wrong_pct','missing_pct','excess_pct'],
        primary_evaluation='neutral evaluator with both orientation and circular-origin normalization for every arm',
        sensitivity_evaluation='same neutral evaluator with fixed orientation/origin for every arm',
        constraints=['No Nucleoveq re-execution or outcome selection',
                     'No truth-guided modification, orientation, rotation, extension or padding of input seeds',
                     'Nucleoveq trimming and errors remain part of the tested pipeline',
                     'Same original read list is reused at stage two; this supplies no independent additional molecules',
                     'Output fixed before target truth is accessed for external scoring',
                     'Selected-pair descriptive pilot, without independent-pair population tests',
                     'Accepted controls and public releases are unchanged'] ))


def verify(root):
    plan=json.loads((root/'plan.json').read_text())
    for path,digest in plan['source_sha256'].items():assert base.sha(Path(path))==digest,path
    return plan


def scores(theta,target):
    fixed=base.M['common'].evaluate_theta_vs_target(theta,target,
        normalize_strand=False,normalize_circular_origin=False)
    normalized=base.M['common'].evaluate_theta_vs_target(theta,target,
        normalize_strand=True,normalize_circular_origin=True)
    return dict(fixed=fixed,normalized=normalized)


def refine(initial,reads,tau):
    import asem_hybrid as hybrid
    from cirr_placement import _align_read_cirr
    import numpy as np
    original=hybrid.has_uncovered_gap
    direct=[]
    def observe(depths,minimum):
        zero=depths==0
        transitions=np.diff(np.concatenate(([False],zero,[False])).astype(np.int8))
        lengths=np.flatnonzero(transitions==-1)-np.flatnonzero(transitions==1)
        direct.append(dict(reference_length=len(depths),zero_depth_fraction=float(zero.mean()),
                           longest_zero_run=int(lengths.max()) if len(lengths) else 0))
        return original(depths,minimum)
    hybrid.has_uncovered_gap=observe
    start=time.perf_counter()
    try:
        result=hybrid.run_asem_hybrid_loop(initial,reads,
            align_read_fn=functools.partial(_align_read_cirr,tau=tau),
            contig_tau=.25,min_anchor_len=300,boundary_flank=150,max_iterations=6,n_workers=1)
    finally:hybrid.has_uncovered_gap=original
    assert len(direct)==len(result.history)
    return result,direct,time.perf_counter()-start


def execute(root,job,plan_hash):
    work=root/'jobs'/ident(job);work.mkdir(parents=True,exist_ok=True)
    if (work/'result.json').exists():return json.loads((work/'result.json').read_text())
    reads=base.load_reads(job['target'],job['depth'],job['replicate'])
    assert hashlib.sha256('\n'.join(reads).encode()).hexdigest()==job['reads_sha256']
    seed_path=Path(job['seed_path']);assert base.sha(seed_path)==job['seed_file_sha256']
    seed=sequence(seed_path);assert hashlib.sha256(seed.encode()).hexdigest()==job['seed_sha256']
    ref=base.M['followup'].seq(job['reference'])
    outputs={};details={}
    for arm in ARMS:
        initial=seed if arm=='Nucleoveq_then_H0' else ref
        result,direct,duration=refine(initial,reads,.25 if arm=='Hread25' else .5)
        theta=result.theta.upper();assert theta
        digest=hashlib.sha256(theta.encode()).hexdigest()
        if arm in ('H0','Hread25'):
            expected=job['expected_h0_sha256'] if arm=='H0' else job['expected_hread25_sha256']
            assert digest==expected,(job,arm,digest,expected)
        path=work/f'{arm}.fasta.gz'
        with gzip.GzipFile(path,'wb',mtime=0) as handle:handle.write(f'>{arm}\n{theta}\n'.encode())
        outputs[arm]=theta
        details[arm]=dict(theta_sha256=digest,theta_len=len(theta),initial_length=len(initial),
            stage_two_runtime_s=duration,history=[dict(vars(h),**d) for h,d in zip(result.history,direct)])
    # All sequences have been fixed and retained before truth is accessed.
    target=base.M['followup'].seq(job['target'])
    for arm,theta in outputs.items():details[arm]['scores']=scores(theta,target)
    seed_scores=scores(seed,target)
    for metric,value in job['accepted_nucleoveq_metrics'].items():
        assert abs(seed_scores['normalized'][metric]-value)<1e-7,(job,metric)
    row=dict(reference=job['reference'],target=job['target'],depth=job['depth'],replicate=job['replicate'],
        divergence=job['divergence'],key=ident(job),status='completed',plan_sha256=plan_hash,
        n_reads=len(reads),reads_sha256=job['reads_sha256'],original_reference_length=len(ref),
        seed_length=len(seed),seed_sha256=job['seed_sha256'],seed_scores=seed_scores,
        arms=details,finished_unix=time.time())
    base.write_json(work/'result.json',row)
    return row


def bridge(root):
    plan=verify(root);base.init(plan['source'],plan['data'])
    chosen=[next(j for j in plan['jobs'] if j['depth']==depth and j['divergence']==tier)
            for depth,tier in [(1,'same-order'),(8,'different-order')]]
    rows=[execute(root,j,base.sha(root/'plan.json')) for j in chosen]
    base.write_json(root/'bridge.json',dict(status='passed',inputs=len(rows),
        control_hashes_checked=2*len(rows),seed_scores_reconciled=len(rows),
        plan_sha256=base.sha(root/'plan.json'),keys=[r['key'] for r in rows]))


def run(root,workers):
    plan=verify(root)
    lock=(root/'.runner.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    bridge_receipt=json.loads((root/'bridge.json').read_text());assert bridge_receipt['status']=='passed'
    assert bridge_receipt['plan_sha256']==base.sha(root/'plan.json')
    output=root/'results.jsonl';done={}
    if output.exists():
        raw=output.read_bytes();assert not raw or raw.endswith(b'\n')
        for line in raw.splitlines():
            row=json.loads(line);assert row['key'] not in done;done[row['key']]=row
    pending=[j for j in plan['jobs'] if ident(j) not in done]
    def status(stage):base.write_json(root/'status.json',dict(stage=stage,finished=len(done),planned=108,
        method_calls_finished=len(done)*3,method_calls_planned=324,workers=workers,pid=os.getpid(),updated_unix=time.time()))
    status('running')
    with output.open('a') as handle,ProcessPoolExecutor(max_workers=workers,initializer=base.init,
            initargs=(plan['source'],plan['data'])) as pool:
        futures=[pool.submit(execute,root,j,base.sha(root/'plan.json')) for j in pending]
        for future in as_completed(futures):
            row=future.result();assert row['key'] not in done
            handle.write(json.dumps(row,sort_keys=True)+'\n');handle.flush();os.fsync(handle.fileno())
            done[row['key']]=row;status('running')
    status('complete')


def accept(root):
    plan=verify(root)
    rows=[json.loads(line) for line in (root/'results.jsonl').read_text().splitlines()]
    assert len(rows)==len({r['key'] for r in rows})==108
    assert {r['key'] for r in rows}=={ident(j) for j in plan['jobs']}
    for row in rows:
        assert row['status']=='completed' and row['plan_sha256']==base.sha(root/'plan.json')
        for arm,detail in row['arms'].items():
            theta=sequence(root/'jobs'/row['key']/f'{arm}.fasta.gz')
            assert hashlib.sha256(theta.encode()).hexdigest()==detail['theta_sha256']
            for metrics in detail['scores'].values():
                c,w,u=metrics['c_theta'],metrics['w_theta'],metrics['u_t']
                assert abs(metrics['f1']-2*c/(2*c+w+u))<1e-12
                assert abs(metrics['identity_pct']-100*c/(len(theta)+u))<1e-7
    base.write_json(root/'acceptance.json',dict(status='passed',inputs=108,new_seeded_outputs=108,
        control_outputs_replayed=216,scoring_policies=['normalized','fixed'],output_hashes_checked=324,
        plan_sha256=base.sha(root/'plan.json'),results_sha256=base.sha(root/'results.jsonl')))


def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['plan','bridge','run','accept'])
    p.add_argument('--root',type=Path,required=True);p.add_argument('--source',type=Path)
    p.add_argument('--data',type=Path);p.add_argument('--grid',type=Path);p.add_argument('--nuc-root',type=Path)
    p.add_argument('--one-x',type=Path);p.add_argument('--extension',type=Path);p.add_argument('--workers',type=int,default=32)
    a=p.parse_args();a.root.mkdir(parents=True,exist_ok=True)
    if a.action=='plan':make_plan(a.root,a.source,a.data,a.grid,a.nuc_root,a.one_x,a.extension)
    elif a.action=='bridge':bridge(a.root)
    elif a.action=='run':run(a.root,a.workers)
    else:accept(a.root)


if __name__=='__main__':main()

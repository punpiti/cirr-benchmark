"""Frozen same-snapshot C0/H0 controls, short waves and durable recovery.

Scientific implementations and the input loader are imported unchanged from
the source used for accepted permissive arms. No native online updater is used.
"""
from __future__ import annotations
import argparse
import collections
import fcntl
import functools
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import run_4x8x_threshold_factorial as base

SOURCE = Path('/home/benchmark/research-work/comparators-20261103/base')
DATA = Path('/home/benchmark/research-work/main-grid-20261103')
WORK = Path('/home/benchmark/research-work')
GRID = WORK / 'main-grid-recovery-20261103/main-grid-10-methods.jsonl.gz'
ONE = WORK / 'nucleoveq-mechanism-1x-20261106'
EXT = WORK / 'threshold-factorial-4x8x-20261108'
ARMS = ('CIRR_tau050', 'Hybrid_read_tau050')
DEPTHS = (1, 4, 8)
sha = base.sha
write_json = base.write_json
job_id = base.job_id


def init():
    base.init(SOURCE, DATA)
    from cirr_placement import _align_read_cirr
    base.M['strict_align'] = functools.partial(_align_read_cirr, tau=.5)


def verify(root):
    plan = json.loads((root / 'plan.json').read_text())
    assert sha(Path(__file__)) == plan['runner_sha256']
    for path, digest in plan['source_sha256'].items():
        assert sha(Path(path)) == digest, path
    return plan


def make_plan(root):
    assert not (root / 'plan.json').exists(), 'Immutable plan already exists'
    init()
    old_plans = [json.loads((p/'plan.json').read_text()) for p in (ONE, EXT)]
    # Prove that the same snapshot/input source pins underlie both old campaigns.
    common = SOURCE / 'frozen-followup/followup_snapshot.json'
    for old in old_plans:
        assert old['source_sha256'][str(common)] == sha(common)
        for path, digest in old['source_sha256'].items():
            assert sha(Path(path)) == digest, path
    seeds = [r for r in json.loads((DATA/'base-jobs.json').read_text()) if int(r['depth']) in DEPTHS]
    assert len(seeds) == 7830
    jobs = [dict(arm=arm, reference=r['reference'], target=r['target'],
                 depth=int(r['depth']), replicate=int(r['replicate']),
                 divergence=r['divergence'], orientation='forward')
            for r in seeds for arm in ARMS]
    assert len(jobs) == len({job_id(j) for j in jobs}) == 15660
    pins = [common, SOURCE/'frozen-followup/run_followup.py',
            DATA/'inputs-manifest.json', DATA/'base-jobs.json', GRID,
            ONE/'plan.json', ONE/'results.jsonl', ONE/'acceptance.json',
            EXT/'plan.json', EXT/'results.jsonl', EXT/'acceptance.json',
            Path(base.__file__), Path(__file__).with_name('summarize_same_snapshot_controls.py'),
            Path(__file__).with_name('summarize_4x8x_threshold_factorial.py')]
    write_json(root/'plan.json', dict(
        created_unix=time.time(), jobs=jobs, runner_sha256=sha(Path(__file__)),
        source_sha256={str(p):sha(p) for p in pins},
        question='Close the snapshot confound in the admission-by-module factorial on identical original forward reads.',
        settings={'read_tau':.5, 'contig_tau':.25, 'min_anchor_len':300,
                  'boundary_flank':150, 'max_iterations':6, 'n_workers_per_job':1},
        design='Run all C0/H0 controls at1X/4X/8X with the identical strand-aware snapshot used for accepted C1/Hread25. Retain old main-grid counterparts for snapshot-change assessment.',
        inputs='270 target/depth/replicate pools; each reused across29 references,7830 reference-conditioned keys;870 ordered pairs.',
        policy='All15660 controls rerun; no outcome-selected replacements. Target truth only scored after output is fixed. Short256-job waves, fsync each terminal outcome, atomic per-job receipts. Infrastructure restarts retain completed work; semantic errors remain visible.',
        analysis='Complete four-arm same-snapshot factorial plus external accepted Nucleoveq; paired changes average replicates within pair, equal pair weights; species deletion descriptive; no population p-values. Report all strict-arm changes versus original snapshot.'))


def execute(root, plan_hash, job):
    slug = job_id(job)
    work = root/'jobs'/slug
    work.mkdir(parents=True, exist_ok=True)
    cached = work/'result.json'
    if cached.exists():
        record = json.loads(cached.read_text())
        assert record['plan_sha256'] == plan_hash and record['key'] == slug
        assert all(record[k] == v for k,v in job.items())
        return record
    reads = base.load_reads(job['target'], job['depth'], job['replicate'])
    reference = base.M['followup'].seq(job['reference'])
    row = dict(job, key=slug, plan_sha256=plan_hash, host=platform.node(),
               reads_sha256=hashlib.sha256('\n'.join(reads).encode()).hexdigest(),
               reference_sha256=hashlib.sha256(reference.encode()).hexdigest(),
               n_reads=len(reads), start_unix=time.time())
    started = time.monotonic()
    try:
        if job['arm'] == 'CIRR_tau050':
            result = base.M['run_asem'](reference, reads, tau=.5, max_iterations=6, n_workers=1)
        elif job['arm'] == 'Hybrid_read_tau050':
            result = base.M['run_hybrid'](reference, reads,
                align_read_fn=base.M['strict_align'], contig_tau=.25,
                min_anchor_len=300, boundary_flank=150, max_iterations=6, n_workers=1)
        else:
            raise ValueError(job['arm'])
        theta = result.theta.upper()
        write_json(work/'iteration_history.json', [vars(h) for h in result.history])
        if not theta:
            row['status'] = 'no_output'
        else:
            temporary = work/'theta.fasta.gz.tmp'
            with gzip.GzipFile(temporary, 'wb', mtime=0) as handle:
                handle.write(f">{job['arm']}\n{theta}\n".encode())
            temporary.replace(work/'theta.fasta.gz')
            row.update(status='completed', theta_len=len(theta),
                       theta_sha256=hashlib.sha256(theta.encode()).hexdigest())
            # Target truth is first accessed after the learned sequence exists.
            row.update(base.M['common'].evaluate_theta_vs_target(theta,
                base.M['followup'].seq(job['target']), normalize_strand=False,
                normalize_circular_origin=False))
    except Exception as exc:
        row.update(status='error', error=repr(exc))
    if row['status'] != 'completed':
        for field in ('f1','identity_pct','precision','recall','c_theta','w_theta','u_t'):
            row[field] = None
    row.update(runtime_s=time.monotonic()-started, finished_unix=time.time())
    write_json(cached, row)
    return row


def preflight(root):
    plan = verify(root)
    init()
    old = {}
    with gzip.open(GRID, 'rt') as handle:
        for line in handle:
            r = json.loads(line)
            if r['method'] in ('CIRR','CIRR-Hybrid') and int(r['depth']) in DEPTHS:
                old[r['reference'],r['target'],int(r['depth']),int(r['replicate']),r['method']] = r
    assert len(old) == 15660
    digests = {}
    for job in plan['jobs']:
        key = (job['target'],job['depth'],job['replicate'])
        if key not in digests:
            reads = base.load_reads(*key)
            digests[key] = hashlib.sha256('\n'.join(reads).encode()).hexdigest()
        method = 'CIRR' if job['arm']=='CIRR_tau050' else 'CIRR-Hybrid'
        r = old[job['reference'],job['target'],job['depth'],job['replicate'],method]
        assert digests[key] == r['reads_sha256']
    assert len(digests) == 270
    expected = {}
    for r in json.loads((EXT/'bridge.json').read_text())['records']:
        expected[r['reference'],r['target'],r['depth'],r['replicate'],r['method']] = r['theta_sha256']
    records = []
    plan_hash = sha(root/'plan.json')
    for tier in sorted({j['divergence'] for j in plan['jobs']}):
        for depth in DEPTHS:
            seed = min((j for j in plan['jobs'] if j['divergence']==tier and j['depth']==depth),
                       key=lambda j:(j['reference'],j['target'],j['replicate'],j['arm']))
            for arm in ARMS:
                job = dict(seed,arm=arm)
                row = execute(root, plan_hash, job)
                assert row['status'] == 'completed', row
                method = 'CIRR' if arm=='CIRR_tau050' else 'CIRR-Hybrid'
                key = row['reference'],row['target'],depth,row['replicate'],method
                known = expected.get(key)
                if known is not None:
                    assert row['theta_sha256'] == known, (key, 'previous strict bridge mismatch')
                records.append(dict(reference=row['reference'],target=row['target'],
                    depth=depth,replicate=row['replicate'],arm=arm,key=row['key'],
                    known_bridge_checked=known is not None,
                    original_main_hash_equal=row['theta_sha256']==old[key]['theta_sha256'],
                    theta_sha256=row['theta_sha256']))
    assert len(records)==24 and sum(r['known_bridge_checked'] for r in records)==16
    write_json(root/'preflight.json',dict(status='passed',plan_sha256=plan_hash,
        exact_input_jobs_checked=15660,distinct_read_pools=270,
        completed_control_jobs=24,known_bridge_matches=16,records=records,
        note='Original-main differences are observations, not an acceptance gate; known identical-source replay failures stop launch.'))


def recover_aggregate(path):
    if not path.exists():
        return {}
    raw = path.read_bytes()
    done = {}
    offset = 0
    chunks = raw.splitlines(keepends=True)
    for index,line in enumerate(chunks):
        try:
            row = json.loads(line)
        except json.JSONDecodeError:
            assert index == len(chunks)-1, 'Non-tail corruption requires investigation'
            path.with_name(f'torn-tail-{time.time_ns()}.bin').write_bytes(line)
            with path.open('r+b') as handle:
                handle.truncate(offset); handle.flush(); os.fsync(handle.fileno())
            break
        assert row['key'] not in done, 'Duplicate terminal key'
        done[row['key']] = row
        offset += len(line)
    else:
        if raw and not raw.endswith(b'\n'):
            with path.open('ab') as handle:
                handle.write(b'\n'); handle.flush(); os.fsync(handle.fileno())
    return done


def run(root, workers):
    plan = verify(root)
    lock = (root/'.runner.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    plan_hash = sha(root/'plan.json')
    output = root/'results.jsonl'
    done = recover_aggregate(output)
    expected = {job_id(j):j for j in plan['jobs']}
    assert set(done) <= set(expected)
    for key,row in done.items():
        assert row['plan_sha256'] == plan_hash
        assert all(row[k]==v for k,v in expected[key].items())
    pending = [j for j in plan['jobs'] if job_id(j) not in done]
    def status(stage):
        write_json(root/'status.json',dict(stage=stage,host=platform.node(),pid=os.getpid(),
            workers=workers,planned=15660,finished=len(done),wave_jobs=256,
            statuses=dict(collections.Counter(r['status'] for r in done.values())),updated_unix=time.time()))
    status('running')
    with output.open('a') as handle:
        for offset in range(0,len(pending),256):
            with ProcessPoolExecutor(max_workers=workers,initializer=init) as pool:
                futures = [pool.submit(execute,root,plan_hash,j) for j in pending[offset:offset+256]]
                for future in as_completed(futures):
                    row = future.result()
                    assert row['key'] not in done
                    handle.write(json.dumps(row,sort_keys=True)+'\n');handle.flush();os.fsync(handle.fileno())
                    done[row['key']]=row
                    if len(done)%16==0:status('running')
            status('running')
    status('complete')


def accept(root):
    plan = verify(root)
    init()
    rows = list(recover_aggregate(root/'results.jsonl').values())
    expected={job_id(j):j for j in plan['jobs']}
    assert len(rows)==len(expected)==15660 and {r['key'] for r in rows}==set(expected)
    assert all(r['status']=='completed' for r in rows), 'Retain and investigate non-completed outcomes'
    plan_hash = sha(root/'plan.json')
    for row in rows:
        assert row['plan_sha256']==plan_hash
        assert all(row[k]==v for k,v in expected[row['key']].items())
        reads=base.load_reads(row['target'],row['depth'],row['replicate'])
        assert hashlib.sha256('\n'.join(reads).encode()).hexdigest()==row['reads_sha256']
        path=root/'jobs'/row['key']/'theta.fasta.gz'
        with gzip.open(path,'rt') as handle:theta=''.join(handle.read().splitlines()[1:])
        assert len(theta)==row['theta_len'] and hashlib.sha256(theta.encode()).hexdigest()==row['theta_sha256']
        c,w,u=row['c_theta'],row['w_theta'],row['u_t']
        assert abs(row['f1']-2*c/(2*c+w+u))<1e-12
        assert abs(row['identity_pct']-100*c/(len(theta)+u))<1e-7
    write_json(root/'acceptance.json',dict(status='passed',planned=15660,recorded=len(rows),
        completed_outputs_checked=len(rows),all_inputs_rehashed=True,
        plan_sha256=sha(root/'plan.json'),results_sha256=sha(root/'results.jsonl'),
        scope='Complete same-snapshot default arms; exact keys/input/output hashes and metric arithmetic. Scientific summary is separate.'))


def control(root):
    verify(root)
    lock=(root/'.controller.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    pre=json.loads((root/'preflight.json').read_text())
    assert pre['status']=='passed' and pre['plan_sha256']==sha(root/'plan.json')
    command=[sys.executable,str(Path(__file__)), '--root',str(root)]
    for attempt,workers in enumerate((32,24,16),1):
        write_json(root/'controller-status.json',dict(stage='running',pid=os.getpid(),attempt=attempt,workers=workers,updated_unix=time.time()))
        with (root/f'run-attempt-{attempt}.log').open('a') as log:
            result=subprocess.run(command+['--workers',str(workers),'run'],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
        with (root/'attempts.jsonl').open('a') as handle:
            handle.write(json.dumps(dict(attempt=attempt,workers=workers,returncode=result.returncode,finished_unix=time.time()))+'\n');handle.flush();os.fsync(handle.fileno())
        if result.returncode:
            continue
        with (root/'acceptance.log').open('a') as log:
            check=subprocess.run(command+['accept'],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
        stage='acceptance_failed'
        if check.returncode==0:
            write_json(root/'controller-status.json',dict(stage='summarizing',pid=os.getpid(),updated_unix=time.time()))
            with (root/'summary.log').open('a') as log:
                summary=subprocess.run([sys.executable,str(Path(__file__).with_name('summarize_same_snapshot_controls.py')),
                    '--root',str(root)],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
            stage='complete' if summary.returncode==0 else 'summary_failed'
        write_json(root/'controller-status.json',dict(stage=stage,pid=os.getpid(),attempt=attempt,workers=workers,updated_unix=time.time()))
        return
    write_json(root/'controller-status.json',dict(stage='execution_failed',pid=os.getpid(),updated_unix=time.time()))


def launch(root):
    verify(root)
    assert not (root/'launch.json').exists(), 'Inspect existing launch; never duplicate it'
    pre=json.loads((root/'preflight.json').read_text())
    assert pre['status']=='passed' and pre['plan_sha256']==sha(root/'plan.json')
    with (root/'controller.log').open('ab') as log:
        process=subprocess.Popen([sys.executable,str(Path(__file__)), '--root',str(root),'control'],
            stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,cwd=root)
    receipt=dict(pid=process.pid,sid=os.getsid(process.pid),root=str(root),
        launched_unix=time.time(),initial_workers=32,wave_jobs=256,
        plan_sha256=sha(root/'plan.json'),runner_sha256=sha(Path(__file__)))
    write_json(root/'launch.json',receipt)
    print(json.dumps(receipt,indent=2))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=32)
    parser.add_argument('action',choices=('plan','preflight','run','accept','control','launch'))
    args=parser.parse_args();args.root.mkdir(parents=True,exist_ok=True)
    if args.action=='plan':make_plan(args.root)
    elif args.action=='preflight':preflight(args.root)
    elif args.action=='run':run(args.root,args.workers)
    elif args.action=='accept':accept(args.root)
    elif args.action=='control':control(args.root)
    else:launch(args.root)


if __name__=='__main__':main()

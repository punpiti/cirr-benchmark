"""Resumable robustness controls; preserves all accepted experiments.

Uses the already archived strand-aware snapshot without algorithm edits.
Plans are immutable; completed/error/no-output jobs are not silently retried.
"""
from __future__ import annotations
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
import fcntl
import functools
import gzip
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import platform
import random
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

M = {}
METHODS = ['Reference','ASEM','ASEM_Hybrid','SRSC','Pilon','MIA','NOVOPlasty','GetOrganelle','BWA_kindel']
VARIANTS = {
    'default': {}, 'flank75': {'boundary_flank':75}, 'flank300': {'boundary_flank':300},
    'anchor150': {'min_anchor_len':150}, 'anchor450': {'min_anchor_len':450},
    'overlap40': {'min_overlap':40}, 'overlap30': {'min_overlap':30},
    'contig015': {'contig_tau':.15}, 'contig035': {'contig_tau':.35}}

def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def write_json(p, value):
    tmp = p.with_suffix(p.suffix+'.tmp')
    with tmp.open('w') as h:
        json.dump(value,h,indent=2); h.write('\n'); h.flush(); os.fsync(h.fileno())
    tmp.replace(p)

def init(root):
    root = Path(root)
    sys.path.insert(0,str(root/'deps'))
    spec = importlib.util.spec_from_file_location('frozen_followup',root/'frozen-followup/run_followup.py')
    fu = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fu)
    fu.load(root/'frozen-followup')
    from asem_hybrid import run_asem_hybrid_loop
    from cirr_placement import _align_read_cirr
    M.update(root=root,fu=fu,common=fu.M['common'],hybrid=run_asem_hybrid_loop,
             align=functools.partial(_align_read_cirr,tau=.5))

def job_id(job):
    return hashlib.sha256(json.dumps(job,sort_keys=True).encode()).hexdigest()[:24]

def reference_sequence(name):
    if name=='Pan_troglodytes':
        return M['common'].read_fasta(M['root']/'frozen-followup/snapshot/data/refs/chimp_NC_001643.fasta')[1]
    return M['fu'].seq(name)

def plan(root):
    init(root)
    p = root/'plan.json'
    if p.exists():
        raise SystemExit('Existing plan retained; refusing replacement')
    pairs = M['fu'].select_pairs()
    jobs = []
    def add(stage,method,ref,target,depth,rep,profile='clean',variant='default',orientation='mixed'):
        jobs.append(dict(stage=stage,method=method,reference=ref,target=target,depth=depth,
            replicate=rep,profile=profile,variant=variant,orientation=orientation))
    # Original/stored orientation of the SAME selected human read records.
    for ref in ['Pan_troglodytes','Varecia_variegata']:
        for depth in range(1,9):
            for rep in range(3):
                for orient in ['stored','original']:
                    for method in ['ASEM','ASEM_Hybrid','BWA_kindel']:
                        add('empirical',method,ref,'NA07000',depth,rep,'empirical',orientation=orient)
    for _,ref,target in pairs:
        for depth in [1,2,4,8]:
            for rep in range(3):
                for profile in ['clean','novaseq']:
                    for method in METHODS:
                        add('noise',method,ref,target,depth,rep,profile)
                    for variant in list(VARIANTS)[1:]:
                        add('sensitivity','ASEM_Hybrid',ref,target,depth,rep,profile,variant)
    for ref,target in M['fu'].M['species'].ordered_pairs():
        for depth in range(1,9):
            for rep in range(3):
                for method in ['ASEM','ASEM_Hybrid']:
                    add('grid',method,ref,target,depth,rep,'grid')
    assert len({job_id(j) for j in jobs}) == len(jobs)
    from importlib.metadata import version
    profile = root/'deps/iss/profiles/NovaSeq'
    write_json(p,dict(created_unix=time.time(),pairs=pairs,jobs=jobs,
        stage_order=['empirical','noise','sensitivity','grid'],
        source_manifest_sha256=digest(root/'frozen-followup/followup_snapshot.json'),
        runner_sha256=digest(__file__), simulator='InSilicoSeq '+version('InSilicoSeq'),
        profile_sha256=digest(profile), variants=VARIANTS,
        notes=['No target truth provided to methods. No parameter selection on scores.',
            'Clean/noisy controls use identical pre-error templates from ISS NovaSeq (151 bp), truncated to 150 bp after generation.',
            'Both members of each pair enter all methods as single-end reads; pairing information is discarded.',
            'Quality profiles generate sequence errors; method wrappers retain synthetic-quality settings, including BWA-kindel Phred40.',
            'Full grid uses original uniform linear-target simulator and seeds, with reproducible p=0.5 strand flips.',
            'Empirical orientation restores FLAG16 for selected BAM records; selection bias remains.',
            'BWA-kindel is an adapted BWA-aln iterative workflow, not exact aITE replication: kindel1.2.1, cap30, min-depth3, mapq20.',
            'Full-grid new outputs cover CIRR/Hybrid only and cannot replace the matched eight-method forward grid.']))
    print(json.dumps({'jobs':len(jobs),'by_stage':{s:sum(j['stage']==s for j in jobs) for s in ['empirical','noise','sensitivity','grid']}}))

def dataset(root,job):
    common = M['common']; fu = M['fu']
    target,depth,rep = job['target'],job['depth'],job['replicate']
    seed = common.stable_seed(target,depth,rep)
    if job['profile'] == 'grid':
        reads = common.simulate_shotgun_reads(fu.seq(target),depth,150,seed)
        flip = random.Random(common.stable_seed(target,depth,rep,'mixed'))
        reads = [common.reverse_complement(r) if flip.random()<.5 else r for r in reads]
        return reads
    if job['profile'] == 'empirical':
        cache = root/'inputs'/f'empirical_{depth}_{rep}.json.gz'
        with gzip.open(cache,'rt') as h:
            return json.load(h)[job['orientation']]
    cache = root/'inputs'/f'{target}_{depth}_{rep}.json.gz'
    with gzip.open(cache,'rt') as h:
        return json.load(h)[job['profile']]

def prepare(root):
    init(root)
    plan_data=json.loads((root/'plan.json').read_text())
    inputs=root/'inputs';inputs.mkdir(exist_ok=True)
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from iss.error_models.kde import KDErrorModel
    from iss.generator import simulate_read
    import numpy as np
    model=KDErrorModel(str(root/'deps/iss/profiles/NovaSeq'),store_mutations=True)
    assert int(model.read_length)==151
    done=set()
    for job in plan_data['jobs']:
        if job['profile'] not in ['clean','novaseq']:
            continue
        target,depth,rep=job['target'],job['depth'],job['replicate']
        cache=inputs/f'{target}_{depth}_{rep}.json.gz'
        if cache in done or cache.exists():
            continue
        done.add(cache)
        seq=M['fu'].seq(target)
        seed=M['common'].stable_seed(target,depth,rep,'ISS-NovaSeq')
        random.seed(seed);np.random.seed(seed)
        clean=[];noisy=[]
        for i in range(math.ceil(depth*len(seq)/300)):
            f,r,_=simulate_read(SeqRecord(Seq(seq),id=target),model,i,0,'metagenomics')
            for record in [f,r]:
                clean.append(record.annotations['original'][:150])
                noisy.append(str(record.seq)[:150])
        assert len(clean)==len(noisy) and all(len(r)==150 for r in clean+noisy)
        with gzip.open(cache.with_suffix('.tmp'),'wt') as h:
            json.dump({'clean':clean,'novaseq':noisy},h)
        cache.with_suffix('.tmp').replace(cache)
    # Extract records with flags intact once, preserving the established pool.
    empirical_jobs=[j for j in plan_data['jobs'] if j['stage']=='empirical']
    if not all((inputs/f"empirical_{j['depth']}_{j['replicate']}.json.gz").exists() for j in empirical_jobs):
        samtools=Path.home()/'.local/share/mamba/envs/pilon-benchmark/bin/samtools'
        bam=root/'frozen-followup/snapshot/data/NA07000_chrM.bam'
        proc=subprocess.Popen([str(samtools),'view','-F','3332',str(bam)],stdout=subprocess.PIPE,text=True)
        pool=[]
        for line in proc.stdout:
            fields=line.split('\t')
            if len(fields[9])==150:
                pool.append((int(fields[1]),fields[9]))
        assert proc.wait()==0
        rcrs=M['common'].read_fasta(root/'frozen-followup/snapshot/data/refs/chrM_rCRS.fasta')[1]
        for depth in range(1,9):
            for rep in range(3):
                n=min(round(depth*len(rcrs)/150),len(pool))
                chosen=random.Random(M['common'].stable_seed('NA07000_real',depth,rep)).sample(pool,n)
                stored=[seq for flag,seq in chosen]
                original=[M['common'].reverse_complement(seq) if flag&16 else seq for flag,seq in chosen]
                cache=inputs/f'empirical_{depth}_{rep}.json.gz'
                with gzip.open(cache,'wt') as h:
                    json.dump({'stored':stored,'original':original},h)
        write_json(inputs/'empirical_pool.json',{'bam_sha256':digest(bam),'eligible_records':len(pool),
            'flag16_records':sum(bool(f&16) for f,s in pool),'selection_bias_retained':True})
    write_json(root/'inputs_manifest.json',{p.name:digest(p) for p in inputs.iterdir() if p.is_file()})
    print(json.dumps({'input_files':len(list(inputs.iterdir())),'status':'prepared'}))

def bwa_kindel(reference,reads,work):
    bwa=Path.home()/'.local/share/mamba/envs/pilon-benchmark/bin/bwa'
    samtools=Path.home()/'.local/share/mamba/envs/pilon-benchmark/bin/samtools'
    env={**os.environ,'PYTHONPATH':str(M['root']/'deps'),
         'PATH':str(samtools.parent)+os.pathsep+os.environ.get('PATH','')}
    cmds=[]
    def run(args,output=None):
        cmds.append([str(a) for a in args])
        with (work/'baseline.log').open('a') as log:
            if output:
                with output.open('w') as h:
                    subprocess.run(cmds[-1],stdout=h,stderr=log,env=env,check=True,timeout=3600)
            else:
                subprocess.run(cmds[-1],stdout=log,stderr=log,env=env,check=True,timeout=3600)
    reads_path=work/'reads.fastq'
    reads_path.write_text(''.join(f'@r{i}\n{s}\n+\n'+('I'*len(s))+'\n' for i,s in enumerate(reads)))
    current=reference;previous_n=None;history=[]
    for iteration in range(1,31):
        ref=work/'reference.fa';ref.write_text('>reference\n'+current+'\n')
        run([bwa,'index',ref])
        sai=work/'reads.sai';run([bwa,'aln','-l','999','-n','.001','-o','2','-t','1',ref,reads_path],sai)
        sam=work/'reads.sam';run([bwa,'samse',ref,sai,reads_path],sam)
        bam=work/'mapped.bam';run([samtools,'view','-F','4','-q','20','-b','-o',bam,sam])
        sorted_bam=work/'sorted.bam';run([samtools,'sort','-@','1','-o',sorted_bam,bam])
        dedup=work/'dedup.bam';run([samtools,'rmdup','-S',sorted_bam,dedup])
        run([samtools,'index',dedup])
        count=work/'count.txt';run([samtools,'view','-c',dedup],count)
        n=int(count.read_text())
        consensus=work/'consensus.fa'
        run([sys.executable,M['root']/'deps/bin/kindel','consensus','--min-depth','3',dedup],consensus)
        records=[];seq=''
        for line in consensus.read_text().splitlines():
            if line.startswith('>'):
                if seq:records.append(seq)
                seq=''
            else:seq+=line.strip()
        if seq:records.append(seq)
        if not records:
            raise ValueError('BWA-kindel produced no sequence')
        theta=max(records,key=len).upper()
        history.append({'iteration':iteration,'mapped_after_duplicate_removal':n,'theta_len':len(theta)})
        if n==previous_n or theta==current:
            current=theta;break
        current=theta;previous_n=n
    write_json(work/'baseline_commands.json',cmds)
    write_json(work/'baseline_history.json',history)
    return current

def masked_empirical(theta,target,normalize):
    common=M['common']
    from skbio.sequence import DNA
    candidates=[theta]
    if normalize:candidates.append(common.reverse_complement(theta))
    best=None
    for candidate in candidates:
        offset,score=common._rotation_offset_and_score(candidate,target) if normalize else (0,0)
        if best is None or score>best[0]:best=(score,candidate,offset)
    _,theta,offset=best
    rotated=target[offset:]+target[:offset]
    aligned=common.pair_align_nucl(DNA(theta),DNA(rotated),mode='global').paths[0].to_aligned([DNA(theta),DNA(rotated)])
    mask_rcrs={7230}|set(range(303,318))|set(range(16180,16196))
    mask={p-1 if p<3107 else p-2 for p in mask_rcrs}
    c=w=u=length=0;pos=-1
    for a,b in zip(str(aligned[0]),str(aligned[1])):
        if b!='-':pos+=1
        original=(pos+offset)%len(target) if pos>=0 else (offset-1)%len(target)
        if original in mask:continue
        length+=1
        if a=='-':u+=1
        elif b=='-':pass
        elif a==b:c+=1
        else:w+=1
    return dict(f1=2*c/(2*c+w+u) if 2*c+w+u else 0,identity_pct=100*c/length if length else 0,
        precision=c/(c+w) if c+w else 0,recall=c/(c+u) if c+u else 0,c_theta=c,w_theta=w,u_t=u)

def one(job):
    root=M['root'];common=M['common'];fu=M['fu'];slug=job_id(job)
    work=root/'jobs'/slug;work.mkdir(parents=True,exist_ok=True)
    row={**job,'key':slug,'host':platform.node()}
    reads=dataset(root,job)
    row['reads_sha256']=hashlib.sha256('\n'.join(reads).encode()).hexdigest()
    row['n_reads']=len(reads)
    row['read_bases']=sum(map(len,reads))
    row['source_manifest_sha256']=digest(root/'frozen-followup/followup_snapshot.json')
    started=time.monotonic()
    try:
        reference=reference_sequence(job['reference'])
        method=job['method'];external=method in ['Pilon','MIA','NOVOPlasty','GetOrganelle','BWA_kindel']
        if method=='BWA_kindel':theta=bwa_kindel(reference,reads,work)
        elif method=='ASEM_Hybrid':
            result=M['hybrid'](reference,reads,align_read_fn=M['align'],max_iterations=6,n_workers=1,**VARIANTS[job['variant']])
            theta=result.theta
            write_json(work/'iteration_history.json',[vars(h) for h in result.history])
        else:
            theta=fu.M['methods'][method][0](reference,reads,common.stable_seed(job['target'],job['depth'],job['replicate']),slug)
        row['runtime_s']=time.monotonic()-started
        if not theta:raise ValueError('empty output')
        theta=theta.upper()
        with gzip.open(work/'theta.fasta.gz','wt') as h:h.write('>'+slug+'\n'+theta+'\n')
        row.update(theta_sha256=hashlib.sha256(theta.encode()).hexdigest(),theta_len=len(theta),status='completed')
        if job['stage']=='empirical':
            truth=common.read_fasta(root/'NA07000_truth.fasta')[1].replace('-','')
            row.update(masked_empirical(theta,truth,external))
        else:
            row.update(common.evaluate_theta_vs_target(theta,fu.seq(job['target']),normalize_strand=external,normalize_circular_origin=external))
    except subprocess.TimeoutExpired as exc:
        row.update(status='timeout',error=str(exc),runtime_s=time.monotonic()-started)
    except Exception as exc:
        message=str(exc).lower()
        status='timeout' if 'timed out' in message else ('no_output' if any(s in message for s in ['no scaffold','no sequence','empty output']) else 'error')
        row.update(status=status,error=repr(exc),runtime_s=time.monotonic()-started)
    # Failed evaluations are failures, not completed outputs with stale scores.
    if row['status']!='completed':
        for name in ['f1','identity_pct','precision','recall','c_theta','w_theta','u_t']:row.pop(name,None)
    return row

def run(root,workers,limit):
    root.mkdir(parents=True,exist_ok=True)
    lock=(root/'.runner.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    plan_data=json.loads((root/'plan.json').read_text())
    assert plan_data['runner_sha256']==digest(__file__),'runner changed after plan; freeze a new run instead'
    init(root)
    assert digest(root/'frozen-followup/followup_snapshot.json')==plan_data['source_manifest_sha256']
    manifest=json.loads((root/'inputs_manifest.json').read_text())
    for name,expected in manifest.items():assert digest(root/'inputs'/name)==expected,name
    output=root/'results.jsonl';done={}
    if output.exists():
        # Recover a torn final write only; refuse corruption in earlier records.
        content=output.read_bytes();offset=0
        for i,line in enumerate(content.splitlines(keepends=True)):
            try:r=json.loads(line)
            except ValueError:
                assert offset+len(line)==len(content),'corrupt nonterminal result'
                with output.open('r+b') as h:h.truncate(offset)
                break
            assert r['key'] not in done,'duplicate result'
            done[r['key']]=r;offset+=len(line)
    todo=[j for j in plan_data['jobs'] if job_id(j) not in done]
    if limit:todo=todo[:limit]
    errors=sum(r['status']=='error' for r in done.values())
    with output.open('a') as h,ProcessPoolExecutor(workers,initializer=init,initargs=(str(root),)) as pool:
        # Work one stage at a time so early controls can be accepted separately.
        for stage in plan_data['stage_order']:
            jobs=[j for j in todo if j['stage']==stage]
            pending={pool.submit(one,j):j for j in jobs}
            for future in as_completed(pending):
                row=future.result();h.write(json.dumps(row)+'\n');h.flush();os.fsync(h.fileno())
                done[row['key']]=row
                errors+=row['status']=='error'
                if len(done)%10==0 or future==next(iter(pending),None):
                    write_json(root/'status.json',dict(pid=os.getpid(),host=platform.node(),stage=stage,
                        finished=len(done),planned=len(plan_data['jobs']),updated_unix=time.time(),errors=errors))
            write_json(root/'status.json',dict(pid=os.getpid(),host=platform.node(),stage=stage+'_complete',
                finished=len(done),planned=len(plan_data['jobs']),updated_unix=time.time(),errors=errors))
    print(json.dumps({'finished':len(done),'planned':len(plan_data['jobs'])}))

def smoke(root):
    init(root)
    common=M['common'];ref=M['fu'].seq('Homo_sapiens')
    reads=common.simulate_shotgun_reads(ref,8,150,12345)
    work=root/'smoke-baseline';work.mkdir(exist_ok=True)
    theta=bwa_kindel(ref,reads,work)
    assert len(theta)>1000
    example=reads[:5]
    mixed=[common.reverse_complement(r) if i%2 else r for i,r in enumerate(example)]
    cirr=M['fu'].M['methods']['ASEM'][0](ref,example,123,'smoke')
    flipped=M['fu'].M['methods']['ASEM'][0](ref,mixed,123,'smoke')
    assert cirr==flipped
    # Verify the simulator records expose a clean template before their errors.
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from iss.error_models.kde import KDErrorModel
    from iss.generator import simulate_read
    model=KDErrorModel(str(root/'deps/iss/profiles/NovaSeq'),store_mutations=True)
    f,r,_=simulate_read(SeqRecord(Seq(ref),id='smoke'),model,0,0,'metagenomics')
    assert all(len(x.annotations['original'])==151 and len(x.seq)==151 for x in [f,r])
    assert reference_sequence('Pan_troglodytes')
    write_json(root/'smoke.json',{'baseline_output_length':len(theta),'cirr_orientation_invariant':True,
        'iss_templates_present':True,'runner_sha256':digest(__file__),'status':'passed'})
    print(json.dumps({'smoke':'passed','baseline_length':len(theta)}))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    ap.add_argument('command',choices=['plan','prepare','run','smoke']);ap.add_argument('--workers',type=int,default=12)
    ap.add_argument('--limit',type=int,default=0);a=ap.parse_args()
    if a.command=='plan':plan(a.root)
    elif a.command=='prepare':prepare(a.root)
    elif a.command=='smoke':smoke(a.root)
    else:run(a.root,a.workers,a.limit)

if __name__=='__main__':main()

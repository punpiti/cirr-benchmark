"""Pinned, disjoint P8/i9 comparator subset; no existing result is overwritten."""
import os
for _name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_name]='1'
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import random
import signal
import subprocess
import sys
import time

M={}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def jid(x):return hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:24]
def write(p,x):
    q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(x,indent=2)+'\n');q.replace(p)
def init(root):
    root=Path(root);base=root/'base'
    os.environ['BENCH_SCRIPTS']=str(base/'frozen-followup/snapshot/scripts')
    spec=importlib.util.spec_from_file_location('pinned_revision',base/'code/run_revision.py')
    rev=importlib.util.module_from_spec(spec);spec.loader.exec_module(rev);rev.init(base)
    M.update(root=root,base=base,rev=rev,common=rev.M['common'],fu=rev.M['fu'])
def source_hashes(root):
    paths=[root/'code/run_comparators.py',root/'code/nucleoveq_job.m',root/'base/code/run_revision.py',root/'base/inputs_manifest.json',root/'base/frozen-followup/followup_snapshot.json',root/'tool-bin/spades.py',root/'software/ARC/bin/ARC']
    for folder,exts in [('software/ARC',{'.py'}),('software/nucleoveq',{'.m','.c'})]:
        paths.extend(p for p in (root/folder).rglob('*') if p.is_file() and p.suffix in exts)
    return {str(p.relative_to(root)):sha(p) for p in sorted(paths)}
def plan(root):
    init(root);p=root/'plan.json'
    if p.exists():raise SystemExit('Refusing to replace immutable plan')
    original=json.loads((root/'base/plan.json').read_text())
    pairs=original['pairs'];assert len(pairs)==12
    jobs=[]
    for tier,ref,target in pairs:
        for depth in [1,2,4,8]:
            for rep in range(3):
                for profile in ['clean','novaseq']:
                    for method in ['ARC','Nucleoveq']:
                        jobs.append(dict(method=method,reference=ref,target=target,depth=depth,replicate=rep,profile=profile,divergence=tier))
    assert len(jobs)==576 and len({jid(x) for x in jobs})==576
    manifest=json.loads((root/'base/inputs_manifest.json').read_text())
    for name,digest in manifest.items():assert sha(root/'base/inputs'/name)==digest
    write(p,{'created_unix':time.time(),'pairs':pairs,'jobs':jobs,'source_sha256':source_hashes(root),
        'upstream_commits':{s:subprocess.check_output(['git','-C',str(root/'software'/s),'rev-parse','HEAD'],text=True).strip() for s in ['ARC','nucleoveq']},
        'original_plan_sha256':sha(root/'base/plan.json'),'inputs_manifest_sha256':sha(root/'base/inputs_manifest.json'),
        'sharding':'global job index mod 5 == 4: i9; all other jobs: P8',
        'ARC':{'mapper':'bowtie2','assembler':'SPAdes 3.15.5','format':'fasta','numcycles':10,'nprocs':1,'assemblytimeout_minutes':10,'SPAdes_memory_GB':4,'other_settings':'upstream defaults; FASTA forces --only-assembler; logs retained'},
        'Nucleoveq':{'entrypoint':'alignreadsvq','setsize':0,'mapping':None,'weight':0,'indel_cost':1.3,'indel_weight':0.09,'trimend':0.05,'read_order':'fixed stable-seeded permutation supplied via rindex','qualities':'synthetic Phred40, matching sequence-only benchmark wrappers','runtime':'Octave, official C MEX compiled without source edits'},
        'timeout_seconds':3600,'scoring':'longest output record, without target-guided selection; external orientation/origin normalization with frozen N-neutral evaluator',
        'scope':'Same prespecified 12 pairs, matched clean/NovaSeq sequence lists, 1/2/4/8X, three technical replicates. CIRR/Hybrid comparisons reuse accepted default S8 outcomes. No empirical or full-panel extrapolation. Standalone Nucleoveq learning only; not a replication of the paper\'s Trinity-plus-learning pipeline. No target truth passed to tools. Terminal errors/no-output/timeouts retained; no retries to replace outcomes.'})
    print(json.dumps({'jobs':len(jobs),'plan_sha256':sha(p)}))
def command(args,cwd,log,env):
    with log.open('ab') as h:
        p=subprocess.Popen(args,cwd=cwd,stdout=h,stderr=h,env=env,start_new_session=True)
        try:rc=p.wait(timeout=3600)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid,signal.SIGTERM)
            try:p.wait(timeout=5)
            except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait()
            raise TimeoutError('External method exceeded 3600 seconds')
    return rc
def read_fasta(p):
    records=[];name=None;seq=[]
    for line in p.read_text().splitlines():
        if line.startswith('>'):
            if name is not None:records.append((name,''.join(seq).upper()))
            name=line[1:];seq=[]
        else:seq.append(line.strip())
    if name is not None:records.append((name,''.join(seq).upper()))
    return [(n,s) for n,s in records if s]
def one(job,diagnostic=False):
    root=M['root'];key=jid(job);work=root/('bridge' if diagnostic else 'jobs')/key
    work.mkdir(parents=True,exist_ok=True)
    if (work/'result.json').exists():return json.loads((work/'result.json').read_text())
    rev=M['rev'];common=M['common'];fu=M['fu']
    reads=rev.dataset(M['base'],job);reference=fu.seq(job['reference'])
    row={**job,'key':key,'host':platform.node(),'reads_sha256':hashlib.sha256('\n'.join(reads).encode()).hexdigest(),'n_reads':len(reads),'reference_sha256':hashlib.sha256(reference.encode()).hexdigest(),'plan_sha256':sha(root/'plan.json')}
    (work/'reference.fa').write_text('>reference\n'+reference+'\n')
    (work/'reads.fa').write_text(''.join('>r'+str(i)+'\n'+s+'\n' for i,s in enumerate(reads)))
    env={**os.environ,'PATH':str(root/'tool-bin')+os.pathsep+str(Path.home()/'.local/share/mamba/envs/getorganelle/bin')+os.pathsep+os.environ.get('PATH','')}
    log=work/'method.log';t=time.monotonic();start=time.time()
    metrics=['f1','identity_pct','precision','recall','c_theta','w_theta','u_t']
    try:
        if job['method']=='ARC':
            cfg=['# reference='+str(work/'reference.fa'),'# numcycles=10','# mapper=bowtie2','# assembler=spades','# nprocs=1','# format=fasta','# verbose=True','# keepassemblies=True','# assemblytimeout=10','Sample_ID\tFileName\tFileType','sample\t'+str(work/'reads.fa')+'\tSE']
            (work/'ARC_config.txt').write_text('\n'.join(cfg)+'\n')
            env['PYTHONPATH']=str(root/'software/ARC')
            args=[str(root/'runtime/arc/bin/python'),str(root/'software/ARC/bin/ARC')]
            rc=command(args,work,log,env)
            if rc:raise RuntimeError('ARC exit '+str(rc))
            outputs=list(work.glob('finished_*/contigs.fasta'))
            records=[r for p in outputs for r in read_fasta(p)]
            if any(s in log.read_text(errors='replace') for s in ['Traceback (most recent call last)','Cannot find ','ImportError:','command not found','ModuleNotFoundError:']):raise RuntimeError('Infrastructure/python error in ARC log; inspect retained log')
            row['arc_summary']=[p.read_text() for p in work.glob('finished_*/target_summary_table.tsv')]
        else:
            order=list(range(1,len(reads)+1));random.Random(common.stable_seed(job['target'],job['depth'],job['replicate'],job['profile'],'Nucleoveq-order')).shuffle(order)
            (work/'read_order.txt').write_text(' '.join(map(str,order)))
            octave=root/'runtime/octave/bin/octave-cli'
            args=[str(octave),'--no-gui','--quiet',str(root/'code/nucleoveq_job.m'),str(root/'software/nucleoveq'),str(work)]
            rc=command(args,work,log,env)
            if rc:raise RuntimeError('Nucleoveq exit '+str(rc))
            output=work/'nucleoveq.fasta';records=read_fasta(output) if output.exists() else []
        row['command']=args
        row['record_lengths']=[(n,len(s)) for n,s in records]
        if not records:row['status']='no_output'
        else:
            header,theta=max(records,key=lambda x:len(x[1]))
            assert set(theta)<=set('ACGTNRYWSKMBDHV'),set(theta)
            row.update(status='completed',selected_header=header,theta_len=len(theta),theta_sha256=hashlib.sha256(theta.encode()).hexdigest())
            with gzip.open(work/'theta.fasta.gz','wt') as h:h.write('>theta\n'+theta+'\n')
            row.update(common.evaluate_theta_vs_target(theta,fu.seq(job['target']),normalize_strand=True,normalize_circular_origin=True))
    except TimeoutError as e:row.update(status='timeout',error=str(e))
    except Exception as e:row.update(status='error',error=repr(e))
    row.update(runtime_s=time.monotonic()-t,start_unix=start,finished_unix=time.time())
    if row['status']!='completed':row.update({k:None for k in metrics})
    write(work/'result.json',row);return row
def verify(root):
    p=json.loads((root/'plan.json').read_text())
    for name,h in p['source_sha256'].items():assert sha(root/name)==h,name
    return p
def run(root,node,method,workers,bridge):
    p=verify(root);init(root)
    jobs=[j for i,j in enumerate(p['jobs']) if j['method']==method and ((i%5==4)==(node=='i9'))]
    if bridge:
        # Fixed before scores: first and last pair, 1X clean and 8X noisy.
        pairs=[p['pairs'][0],p['pairs'][-1]]
        jobs=[j for j in p['jobs'] if j['method']==method and j['replicate']==0 and (j['reference'],j['target']) in [(x[1],x[2]) for x in pairs] and ((j['depth'],j['profile']) in [(1,'clean'),(8,'novaseq')])]
        result=[one(j,True) for j in jobs];write(root/('bridge-'+method+'.json'),result);print(json.dumps(result));return
    lock=(root/('runner-'+method+'.lock')).open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    target=root/('results-'+method+'.jsonl');seen={}
    if target.exists():
        data=target.read_bytes();complete=data[:data.rfind(b'\n')+1] if b'\n' in data else b''
        if complete!=data:
            (root/('torn-tail-'+method+'-'+str(time.time_ns())+'.bin')).write_bytes(data[len(complete):]);target.write_bytes(complete)
        for line in complete.splitlines():
            x=json.loads(line);assert x['key'] not in seen;seen[x['key']]=x
    expected={jid(j) for j in jobs};assert set(seen)<=expected
    pending=[j for j in jobs if jid(j) not in seen]
    def status():write(root/('status-'+method+'.json'),dict(node=node,pid=os.getpid(),host=platform.node(),method=method,finished=len(seen),planned=len(jobs),statuses=dict(Counter(x['status'] for x in seen.values())),updated_unix=time.time(),stage='complete' if len(seen)==len(jobs) else 'running'))
    status()
    with target.open('a') as out,ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(str(root),)) as pool:
        futures={pool.submit(one,j):j for j in pending}
        for future in as_completed(futures):
            x=future.result();out.write(json.dumps(x)+'\n');out.flush();os.fsync(out.fileno());seen[x['key']]=x;status()
    status();print(json.dumps({'finished':len(seen),'method':method,'node':node}))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('action',choices=['plan','run','bridge']);ap.add_argument('--node',choices=['p8','i9'],default='p8');ap.add_argument('--method',choices=['ARC','Nucleoveq'],default='ARC');ap.add_argument('--workers',type=int,default=1);a=ap.parse_args()
    if a.action=='plan':plan(a.root)
    else:run(a.root,a.node,a.method,a.workers,a.action=='bridge')
if __name__=='__main__':main()

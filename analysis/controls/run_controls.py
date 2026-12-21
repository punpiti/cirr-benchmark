"""Immutable matched follow-up controls, separate from accepted outcomes."""
import os
for n in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[n]='1'
import argparse,collections,fcntl,functools,gzip,hashlib,importlib.util,json,math,platform,random,subprocess,sys,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
M={}
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
jid=lambda x:hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:24]
key=lambda x:tuple(x[k] for k in ['reference','target','depth','replicate','profile'])
def write(p,x):
    q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(x,indent=2)+'\n');q.replace(p)
def init(root):
    root=Path(root);old=root.parent/'comparators-20261103'
    spec=importlib.util.spec_from_file_location('parent',old/'code/run_comparators.py');p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p);p.verify(old);p.init(old)
    from cirr_placement import run_asem
    M.update(root=root,old=old,p=p,rev=p.M['rev'],base=p.M['base'],fu=p.M['fu'],common=p.M['common'],cirr=run_asem)

def prepare(root):
    init(root);deps=root.parent/'robustness-controls-20261102/deps';sys.path.insert(0,str(deps))
    import numpy as np
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from iss.error_models.kde import KDErrorModel
    from iss.generator import simulate_read
    model=KDErrorModel(str(deps/'iss/profiles/NovaSeq'),store_mutations=True)
    # The model's insert-size distribution is a gap between original 151-bp mates.
    cdf=np.asarray(model.i_size_cdf);pmf=np.diff(np.r_[0,cdf]);mean_fragment=float(np.dot(np.arange(len(cdf)),pmf)+302)
    records=[];seen=set();jobs=json.loads((M['old']/'plan.json').read_text())['jobs']
    for j in jobs:
        triple=(j['target'],j['depth'],j['replicate'])
        if triple in seen:continue
        seen.add(triple);seq=M['fu'].seq(j['target']);seed=M['common'].stable_seed(*triple,'ISS-NovaSeq')
        random.seed(seed);np.random.seed(seed);actual={'clean':[],'novaseq':[]};ids=[]
        for i in range(math.ceil(j['depth']*len(seq)/300)):
            f,r,_=simulate_read(SeqRecord(Seq(seq),id=j['target']),model,i,0,'metagenomics')
            assert f.id.endswith('/1') and r.id.endswith('/2') and f.id[:-2]==r.id[:-2]
            ids.append(f.id[:-2])
            for rec in [f,r]:actual['clean'].append(rec.annotations['original'][:150]);actual['novaseq'].append(str(rec.seq)[:150])
        for profile in actual:
            cached=M['rev'].dataset(M['base'],dict(j,profile=profile))
            assert cached==actual[profile],(triple,profile)
            assert [s for pair in zip(cached[::2],cached[1::2]) for s in pair]==cached
            records.append(dict(target=j['target'],depth=j['depth'],replicate=j['replicate'],profile=profile,n_pairs=len(ids),reads_sha256=hashlib.sha256('\n'.join(cached).encode()).hexdigest(),pair_ids_sha256=hashlib.sha256('\n'.join(ids).encode()).hexdigest()))
    write(root/'pairing-check.json',dict(status='passed',datasets=records,original_mate_length=151,retained_mate_length=150,insert_definition='Original ISS fragment length = sampled gap + 302; trimming both 3-prime ends leaves fragment endpoints unchanged.',model_fragment_mean=mean_fragment,novoplasty_insert_size=round(mean_fragment),profile_sha256=sha(deps/'iss/profiles/NovaSeq'),generator_sha256=sha(deps/'iss/generator.py')))
    print(json.dumps(dict(datasets=len(records),fragment_mean=mean_fragment,insert_size=round(mean_fragment))))

def plan(root):
    init(root);assert not (root/'plan.json').exists(),'Existing plan retained'
    pair=json.loads((root/'pairing-check.json').read_text());assert pair['status']=='passed' and len(pair['datasets'])==216
    parent=json.loads((M['old']/'plan.json').read_text());jobs=[]
    for j in parent['jobs']:
        if j['method']!='ARC':continue
        base={k:v for k,v in j.items() if k!='method'}
        for method,variants in [('CIRR',['tau025','tau030']),('NOVOPlasty',['PE23','PE33','SE23']),('BWA-kindel',['masked','retain'])]:
            for variant in variants:jobs.append(dict(base,method=method,variant=variant))
    assert len(jobs)==2016
    pins={str(p.relative_to(root)):sha(p) for p in (root/'code').glob('*.py')}
    pins['pairing-check.json']=sha(root/'pairing-check.json')
    write(root/'plan.json',dict(jobs=jobs,source_sha256=pins,parent_plan_sha256=sha(M['old']/'plan.json'),insert_size=pair['novoplasty_insert_size'],allocation='BWA-kindel P8 only; other job index mod5==4 i9, all other P8.',scope='All 288 same clean/NovaSeq S8 datasets. No truth-based tuning. CIRR tau .25/.30, w .1, cap6; default .5 and Hybrid reused. NOVOPlasty PE23/PE33/SE23 with unchanged SE33 comparator: full2x2 pairing/k factorial. BWA masked instrumentation must bridge original before retained-reference arm; identical mapping/dedup/min-depth/cap30 and stop rules. All first/final sequences retained. No empirical arm. No retries replace terminal outcomes.',timeout=3600,novoplasty_source_sha256=sha(Path.home()/'.local/share/mamba/envs/genome/bin/NOVOPlasty4.3.5.pl'),kindel_source_sha256=sha(root.parent/'robustness-controls-20261102/deps/kindel/kindel.py')))
    print(json.dumps(dict(jobs=len(jobs),sha256=sha(root/'plan.json'))))

def verify(root):
    p=json.loads((root/'plan.json').read_text())
    for n,h in p['source_sha256'].items():assert sha(root/n)==h,n
    assert sha(M['old']/'plan.json')==p['parent_plan_sha256']
    assert sha(Path.home()/'.local/share/mamba/envs/genome/bin/NOVOPlasty4.3.5.pl')==p['novoplasty_source_sha256']
    k=root.parent/'robustness-controls-20261102/deps/kindel/kindel.py'
    if k.exists():assert sha(k)==p['kindel_source_sha256']
    return p

def bwa(reference,reads,work,mode):
    root=M['root'];tools=Path.home()/'.local/share/mamba/envs/pilon-benchmark/bin';deps=root.parent/'robustness-controls-20261102/deps'
    env={**os.environ,'PYTHONPATH':str(deps),'PATH':str(tools)+os.pathsep+os.environ.get('PATH','')}
    commands=[];deadline=time.monotonic()+3600
    def run(args,output=None):
        commands.append([str(a) for a in args])
        with (work/'baseline.log').open('a') as log:
            if output:
                with output.open('w') as out:subprocess.run(commands[-1],cwd=work,stdout=out,stderr=log,env=env,check=True,timeout=max(.1,deadline-time.monotonic()))
            else:subprocess.run(commands[-1],cwd=work,stdout=log,stderr=log,env=env,check=True,timeout=max(.1,deadline-time.monotonic()))
    fq=work/'reads.fastq';fq.write_text(''.join(f'@r{i}\n{s}\n+\n'+('I'*len(s))+'\n' for i,s in enumerate(reads)))
    current=reference;previous=None;history=[]
    try:
        for iteration in range(1,31):
            ref=work/'reference.fa';ref.write_text('>reference\n'+current+'\n')
            run([tools/'bwa','index',ref]);sai=work/'reads.sai';run([tools/'bwa','aln','-l','999','-n','.001','-o','2','-t','1',ref,fq],sai)
            sam=work/'reads.sam';run([tools/'bwa','samse',ref,sai,fq],sam)
            bam=work/'mapped.bam';run([tools/'samtools','view','-F','4','-q','20','-b','-o',bam,sam])
            sorted_bam=work/'sorted.bam';run([tools/'samtools','sort','-@','1','-o',sorted_bam,bam])
            dedup=work/'dedup.bam';run([tools/'samtools','rmdup','-S',sorted_bam,dedup]);run([tools/'samtools','index',dedup])
            count=work/'count.txt';run([tools/'samtools','view','-c',dedup],count);n=int(count.read_text())
            consensus=work/'consensus.fa';trace=work/f'fallback-{iteration}.json'
            run([sys.executable,root/'code/kindel_policy.py',dedup,ref,mode,trace],consensus)
            records=M['p'].read_fasta(consensus)
            if not records:raise ValueError('BWA-kindel produced no sequence')
            theta=max(records,key=lambda x:len(x[1]))[1]
            out=work/f'iteration-{iteration}.fasta.gz'
            with gzip.open(out,'wt') as h:h.write('>consensus\n'+theta+'\n')
            history.append(dict(iteration=iteration,mapped_after_duplicate_removal=n,theta_len=len(theta),theta_sha256=hashlib.sha256(theta.encode()).hexdigest(),fallback_sites=len(json.loads(trace.read_text()))))
            if n==previous or theta==current:current=theta;break
            current=theta;previous=n
        return current
    finally:write(work/'baseline_history.json',history);write(work/'baseline_commands.json',commands)

def novo(reference,reads,work,variant,insert):
    import ext_novoplasty as N
    paired=variant.startswith('PE');kmer=int(variant[2:])
    cfg=N._CONFIG_TEMPLATE.format(project='control').replace('K-mer                  = 33','K-mer                  = '+str(kmer))
    if paired:cfg=cfg.replace('Insert size             = 300','Insert size             = '+str(insert))
    (work/'seed_ref.fasta').write_text('>reference\n'+reference+'\n')
    def fastq(path,sequences,mate=None):path.write_text(''.join(f'@read{i}'+(f'/{mate}' if mate else '')+f'\n{s}\n+\n'+('I'*len(s))+'\n' for i,s in enumerate(sequences)))
    if paired:
        fastq(work/'reads_1.fastq',reads[::2],1);fastq(work/'reads_2.fastq',reads[1::2],2)
        cfg=cfg.replace('Single/Paired           = SE','Single/Paired           = PE').replace('Combined reads          = reads.fastq','Combined reads          =').replace('Forward reads           =','Forward reads           = reads_1.fastq').replace('Reverse reads           =','Reverse reads           = reads_2.fastq')
    else:fastq(work/'reads.fastq',reads)
    (work/'config.txt').write_text(cfg)
    rc=M['p'].command(['perl',N.NOVOPLASTY_PL,'-c','config.txt'],work,work/'method.log',os.environ.copy())
    if rc:raise RuntimeError('NOVOPlasty exit '+str(rc))
    theta=N._read_best_contig(str(work),'control')
    if theta and set(theta)-N._VALID_SEQ_CHARS:raise ValueError('Malformed NOVOPlasty contig')
    return theta

def one(job,bridge=False):
    root=M['root'];p=json.loads((root/'plan.json').read_text());slug=jid(job);work=root/('bridge' if bridge else 'jobs')/slug;work.mkdir(parents=True,exist_ok=True)
    if (work/'result.json').exists():return json.loads((work/'result.json').read_text())
    reads=M['rev'].dataset(M['base'],job);reference=M['fu'].seq(job['reference'])
    expected={(x['target'],x['depth'],x['replicate'],x['profile']):x['reads_sha256'] for x in json.loads((root/'pairing-check.json').read_text())['datasets']}
    assert hashlib.sha256('\n'.join(reads).encode()).hexdigest()==expected[job['target'],job['depth'],job['replicate'],job['profile']]
    row=dict(job,key=slug,host=platform.node(),plan_sha256=sha(root/'plan.json'),reads_sha256=hashlib.sha256('\n'.join(reads).encode()).hexdigest(),n_reads=len(reads),reference_sha256=hashlib.sha256(reference.encode()).hexdigest());start=time.monotonic();row['start_unix']=time.time()
    try:
        if job['method']=='CIRR':
            result=M['cirr'](reference,reads,tau={'tau025':.25,'tau030':.30,'tau050':.50}[job['variant']],w=.1,max_iterations=6,n_workers=1);theta=result.theta
            write(work/'iteration_history.json',[vars(h) for h in result.history])
        elif job['method']=='NOVOPlasty':theta=novo(reference,reads,work,job['variant'],p['insert_size'])
        else:theta=bwa(reference,reads,work,job['variant'])
        if not theta:row['status']='no_output'
        else:
            theta=theta.upper();row.update(status='completed',theta_len=len(theta),theta_sha256=hashlib.sha256(theta.encode()).hexdigest())
            with gzip.open(work/'theta.fasta.gz','wt') as h:h.write('>theta\n'+theta+'\n')
            external=job['method']!='CIRR';row.update(M['common'].evaluate_theta_vs_target(theta,M['fu'].seq(job['target']),normalize_strand=external,normalize_circular_origin=external))
    except TimeoutError as e:row.update(status='timeout',error=str(e))
    except subprocess.TimeoutExpired as e:row.update(status='timeout',error=str(e))
    except Exception as e:
        row.update(status='no_output' if str(e)=='BWA-kindel produced no sequence' else 'error',error=repr(e))
    if row['status']!='completed':row.update({k:None for k in ['f1','identity_pct','precision','recall','c_theta','w_theta','u_t']})
    row.update(runtime_s=time.monotonic()-start,finished_unix=time.time());write(work/'result.json',row);return row

def bridge(root,node):
    p=verify(root);parents=json.loads((M['old']/'plan.json').read_text())['pairs'];selected=[]
    for pair in [parents[0],parents[-1]]:
        for depth,profile in [(1,'clean'),(8,'novaseq')]:
            base=dict(reference=pair[1],target=pair[2],divergence=pair[0],depth=depth,profile=profile,replicate=0)
            for method,variant in [('CIRR','tau050'),('NOVOPlasty','SE33')]+([('BWA-kindel','masked')] if node=='p8' else []):selected.append(dict(base,method=method,variant=variant))
    rows=[one(j,True) for j in selected];write(root/'bridge-results.json',rows);print(json.dumps(dict(rows=len(rows),statuses=dict(collections.Counter(x['status'] for x in rows)))))

def run(root,node,workers):
    p=verify(root);assert json.loads((root/'bridge-acceptance.json').read_text())['status']=='passed';lock=(root/'runner.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    def assigned(i,j):return node=='p8' if j['method']=='BWA-kindel' else ((i%5==4)==(node=='i9'))
    jobs=[j for i,j in enumerate(p['jobs']) if assigned(i,j)];path=root/'results.jsonl';seen={}
    if path.exists():
        data=path.read_bytes();assert data.endswith(b'\n'),'Torn tail retained'
        for line in data.splitlines():
            x=json.loads(line);assert x['key'] not in seen;seen[x['key']]=x
    assert set(seen)<={jid(j) for j in jobs}
    def status():write(root/'status.json',dict(node=node,pid=os.getpid(),finished=len(seen),planned=len(jobs),statuses=dict(collections.Counter(x['status'] for x in seen.values())),updated_unix=time.time(),stage='complete' if len(seen)==len(jobs) else 'running'))
    status()
    with path.open('a') as out,ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(str(root),)) as pool:
        for f in as_completed([pool.submit(one,j) for j in jobs if jid(j) not in seen]):
            x=f.result();out.write(json.dumps(x)+'\n');out.flush();os.fsync(out.fileno());seen[x['key']]=x;status()
    status()
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('action',choices=['prepare','plan','bridge','run']);ap.add_argument('--node',choices=['p8','i9'],default='p8');ap.add_argument('--workers',type=int,default=1);a=ap.parse_args();init(a.root)
    if a.action=='prepare':prepare(a.root)
    elif a.action=='plan':plan(a.root)
    elif a.action=='bridge':bridge(a.root,a.node)
    else:run(a.root,a.node,a.workers)

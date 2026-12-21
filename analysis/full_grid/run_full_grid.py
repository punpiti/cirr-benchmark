"""Add ARC/Nucleoveq to the original 870-pair forward-input main grid.

Imports the accepted wrappers without source edits; redirects only work roots
and deterministic input supply. Original experiments and outcomes stay frozen.
"""
import os
for n in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[n]='1'
import argparse,ast,collections,csv,fcntl,functools,gzip,hashlib,importlib.util,json,math,platform,random,sys,time,zlib
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
M={}
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
jid=lambda x:hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:24]
key=lambda x:tuple(x[k] for k in ['reference','target','depth','replicate'])
def write(p,x):
 q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(x,indent=2)+'\n');q.replace(p)
def module(name,path):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def init(root):
 root=Path(root);old=root.parent/'comparators-20261103'
 p=module('accepted_parent',old/'code/run_comparators.py');p.verify(old);p.init(old)
 p.M['root']=root
 M.update(root=root,old=old,p=p,fu=p.M['fu'],common=p.M['common'])
 if (root/'inputs-manifest.json').exists():M['inputs']=json.loads((root/'inputs-manifest.json').read_text())
 p.M['rev'].dataset=dataset
 # Only immutable plan/source metadata are cached, never output sequences.
 p.sha=functools.lru_cache(None)(p.sha)

def input_name(target,depth,replicate):return f'{target}_{depth}_{replicate}.json.gz'
@functools.lru_cache(48)
def cached_reads(target,depth,replicate):
 name=input_name(target,depth,replicate);path=M['root']/'inputs'/name
 assert sha(path)==M['inputs'][name]['cache_sha256'],name
 with gzip.open(path,'rt') as h:reads=json.load(h)
 assert hashlib.sha256('\n'.join(reads).encode()).hexdigest()==M['inputs'][name]['reads_sha256'],name
 return reads

def dataset(base,job):
 assert job['profile']=='main_forward' and job['orientation']=='forward'
 return cached_reads(job['target'],job['depth'],job['replicate'])

def prepare(root,original):
 init(root);assert not (root/'plan.json').exists(),'Do not alter frozen full-grid inputs'
 with original.open(newline='') as h:rows=list(csv.DictReader(h))
 assert len(rows)==146160
 assert len(collections.Counter(x['method'] for x in rows))==7
 assert all(v==20880 for v in collections.Counter(x['method'] for x in rows).values())
 mito_inputs=original.parent.parent/'mitobim-inputs'
 historical=json.loads((mito_inputs/'manifest.json').read_text())
 original_common=original.parent.parent/'genome-live-handoff-20261030/snapshot/scripts/common.py'
 def functions(path):
  out={}
  for node in ast.parse(path.read_text()).body:
   if isinstance(node,ast.FunctionDef) and node.name in ['stable_seed','simulate_shotgun_reads']:
    if isinstance(node.body[0],ast.Expr) and isinstance(node.body[0].value,ast.Constant) and isinstance(node.body[0].value.value,str):node.body=node.body[1:]
    out[node.name]=ast.dump(node,include_attributes=False)
  return out
 assert functions(original_common)==functions(M['old']/'base/frozen-followup/snapshot/scripts/common.py')
 mito_scored=root.parent/'refresh-20261102/mitobim_scored.csv'
 with mito_scored.open(newline='') as h:mito_rows=list(csv.DictReader(h))
 assert len(mito_rows)==20880 and {key(dict(x,depth=int(x['depth']),replicate=int(x['replicate']))) for x in mito_rows}=={key(dict(x,depth=int(x['depth']),replicate=int(x['replicate']))) for x in rows if x['method']=='ASEM'}
 base=[dict(reference=x['reference'],target=x['target'],depth=int(x['depth']),replicate=int(x['replicate']),divergence=x['divergence']) for x in rows if x['method']=='ASEM']
 assert len(base)==len({key(x) for x in base})==20880
 assert len({(x['reference'],x['target']) for x in base})==870
 counts={}
 for x in rows:
  k=(x['target'],int(x['depth']),int(x['replicate']));n=int(x['n_reads'])
  if k in counts:assert counts[k]==n
  counts[k]=n
 assert len(counts)==720
 inputs={};out=root/'inputs';out.mkdir(exist_ok=True)
 for (target,depth,rep),n in sorted(counts.items()):
  seq=M['fu'].seq(target);common=M['common']
  reads=common.simulate_shotgun_reads(seq,float(depth),150,common.stable_seed(target,depth,rep))
  # Independent source/seed reconstruction of the original linear forward design.
  seed=zlib.crc32('|'.join(map(str,(target,depth,rep))).encode());rng=random.Random(seed)
  independent=[]
  while len(independent)*150<int(round(depth*len(seq))):
   start=rng.randint(0,max(len(seq)-150,0));independent.append(seq[start:start+150])
  assert reads==independent and len(reads)==n,(target,depth,rep)
  historic_name=f'reads/{target}__{depth}X__r{rep}.fastq.gz';historic_file=mito_inputs/historic_name
  assert sha(historic_file)==historical['files_sha256'][historic_name]
  with gzip.open(historic_file,'rt') as h:historic_reads=h.read().splitlines()[1::4]
  assert reads==historic_reads,(target,depth,rep,'MITObim historical mates')
  name=input_name(target,depth,rep);path=out/name
  with gzip.open(path,'wt') as h:json.dump(reads,h)
  inputs[name]=dict(target=target,depth=depth,replicate=rep,n_reads=n,reads_sha256=hashlib.sha256('\n'.join(reads).encode()).hexdigest(),cache_sha256=sha(path),target_sha256=hashlib.sha256(seq.encode()).hexdigest())
 write(root/'inputs-manifest.json',inputs)
 write(root/'main-input-check.json',dict(status='passed',distinct_read_lists=720,original_seven_method_rows_checked=146160,MITObim_rows_checked=20880,base_jobs=20880,pairs=870,original_common_sha256=sha(original_common),MITObim_input_manifest_sha256=sha(mito_inputs/'manifest.json'),MITObim_scored_sha256=sha(mito_scored),all_720_match_actual_historical_MITObim_reads=True,original_csv_sha256=sha(original),original_csv=str(original),common_source_sha256=sha(M['old']/'base/frozen-followup/snapshot/scripts/common.py'),source_grid='original uniform linear-target, error-free, 150bp, forward reads; CRC32(target|integer depth|replicate)',check='All720 lists equal independent CRC32/linear-generator reconstruction and actual SHA-verified historical MITObim FASTQ inputs; original and imported simulator/seed function ASTs agree. n_reads agrees across original seven-method CSV; separate20880MITObim keys cover same grid. Original CSV has no read-hash column, so no fabricated historical CSV read-hash comparison.'))
 write(root/'base-jobs.json',sorted(base,key=key));print(json.dumps(dict(inputs=720,base_jobs=20880,original_sha256=sha(original))))

def plan(root):
 init(root);assert not (root/'plan.json').exists(),'Existing plan retained'
 inputcheck=json.loads((root/'main-input-check.json').read_text());assert inputcheck['status']=='passed'
 base=json.loads((root/'base-jobs.json').read_text());jobs=[]
 for x in base:
  for method in ['ARC','Nucleoveq']:jobs.append(dict(x,stage='main_grid_addition',method=method,profile='main_forward',orientation='forward'))
 assert len(jobs)==41760 and len({jid(x) for x in jobs})==41760
 parent=json.loads((M['old']/'plan.json').read_text());oldmat=json.loads((M['old']/'plan-Nucleoveq-MATLAB.json').read_text())
 assert sha(root/'code/nucleoveq_matlab_job.m')==oldmat['source_sha256']['code/nucleoveq_matlab_job.m']
 assert sha(root/'kernels/matlab/DTWave.mexa64')==oldmat['source_sha256']['kernels/matlab/DTWave.mexa64']
 pins={str(p.relative_to(root)):sha(p) for p in (root/'code').glob('*') if p.suffix in ['.py','.m']}
 for n in ['inputs-manifest.json','main-input-check.json','base-jobs.json']:pins[n]=sha(root/n)
 selected=M['fu'].select_pairs();bridges=[]
 for tier,ref,target in [selected[0],selected[-1]]:
  for depth in [1,8]:
   bridges.append(next(x for x in jobs if x['method']=='ARC' and (x['reference'],x['target'],x['depth'],x['replicate'])==(ref,target,depth,0)))
 full=dict(jobs=jobs,source_sha256=pins,accepted_wrapper_parent_sha256=sha(M['old']/'plan.json'),accepted_matlab_child_sha256=sha(M['old']/'plan-Nucleoveq-MATLAB.json'),
  original_main_csv_sha256=inputcheck['original_csv_sha256'],upstream_commits=parent['upstream_commits'],ARC=parent['ARC'],Nucleoveq=oldmat['parameters'],
  bridge_jobs=bridges,timeout_seconds=3600,allocation='Nucleoveq all P8. ARC enumerate its 20880 jobs: even index P8, odd index i9 (10440 each).',
  scope='Add two methods to the ORIGINAL eight-method 870-pair uniform forward-read grid; 8depths1-8X x3replicates=20880/method. Same exact source/seed reconstructed inputs and frozen evaluator. No ISS input substitution or full mixed-input claim. Standalone Nucleoveq learner only, unchanged clock ties. ARC same fixed Bowtie2/SPAdes FASTA-SE configuration. All terminal outcomes retained, no replacement retries. Production durations under concurrency are not controlled runtimes.')
 write(root/'plan.json',full)
 child={k:v for k,v in oldmat.items() if k not in ['jobs','source_sha256','parent_plan_sha256','allocation','scope']}
 child.update(parent_plan_sha256=sha(root/'plan.json'),job_list_reference='plan.json: Nucleoveq jobs',scope=full['scope'],allocation='P8 only',source_sha256={str(p.relative_to(root)):sha(p) for p in [root/'code/run_full_grid.py',root/'code/nucleoveq_matlab_job.m',root/'kernels/matlab/DTWave.mexa64']})
 write(root/'plan-Nucleoveq-MATLAB.json',child)
 print(json.dumps(dict(jobs=41760,plan_sha256=sha(root/'plan.json'),matlab_child_sha256=sha(root/'plan-Nucleoveq-MATLAB.json'))))

def verify(root,method):
 p=json.loads((root/'plan.json').read_text())
 for n,h in p['source_sha256'].items():assert sha(root/n)==h,n
 assert sha(M['old']/'plan.json')==p['accepted_wrapper_parent_sha256']
 if method=='Nucleoveq':
  old=M['old']/'plan-Nucleoveq-MATLAB.json';assert sha(old)==p['accepted_matlab_child_sha256']
  oldplan=json.loads(old.read_text())
  for n,h in oldplan['source_sha256'].items():assert sha(M['old']/n)==h,n
  child=json.loads((root/'plan-Nucleoveq-MATLAB.json').read_text());assert child['parent_plan_sha256']==sha(root/'plan.json')
  for n,h in child['source_sha256'].items():assert sha(root/n)==h,n
  assert sha(M['old']/'matlab-runtime-check.json')==child['runtime_version_receipt_sha256']
 return p

def one(job,bridge=False):
 if job['method']=='ARC':return M['p'].one(job,diagnostic=bridge)
 if 'nuc' not in M:
  q=module('accepted_matlab',M['old']/'code/run_matlab_nucleoveq.py');q.P=M['p'];M['nuc']=q
 return M['nuc'].one(job,bridge=bridge)

def bridge(root,node):
 p=verify(root,'Nucleoveq' if node=='p8' else 'ARC');rows=[one(j,True) for j in p['bridge_jobs']]
 if node=='p8':
  # Two fixed forwarded-grid MATLAB IO checks; no exact replay assertion.
  js=[dict(p['bridge_jobs'][0],method='Nucleoveq'),dict(p['bridge_jobs'][-1],method='Nucleoveq',replicate=2)]
  rows += [one(j,True) for j in js]
 write(root/f'bridge-{node}.json',rows);print(json.dumps(dict(node=node,rows=len(rows),statuses=dict(collections.Counter(x['status'] for x in rows)))))

def run(root,node,method,workers):
 p=verify(root,method);assert json.loads((root/f'bridge-acceptance-{node}.json').read_text())['status']=='passed'
 assert method!='Nucleoveq' or node=='p8'
 lock=(root/f'runner-{method}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 jobs=[x for x in p['jobs'] if x['method']==method]
 if method=='ARC':jobs=[x for i,x in enumerate(jobs) if (i%2==0)==(node=='p8')]
 path=root/f'results-{method}.jsonl';seen={}
 if path.exists():
  data=path.read_bytes();assert not data or data.endswith(b'\n'),'Torn tail retained; explicit recovery needed'
  for line in data.splitlines():
   x=json.loads(line);assert x['key'] not in seen;seen[x['key']]=x
 expected={jid(j) for j in jobs};assert set(seen)<=expected
 def status():write(root/f'status-{method}.json',dict(node=node,method=method,pid=os.getpid(),finished=len(seen),planned=len(jobs),statuses=dict(collections.Counter(x['status'] for x in seen.values())),updated_unix=time.time(),stage='complete' if len(seen)==len(jobs) else 'running'))
 status()
 with path.open('a') as out,ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(str(root),)) as pool:
  for f in as_completed([pool.submit(one,j) for j in jobs if jid(j) not in seen]):
   x=f.result();out.write(json.dumps(x)+'\n');out.flush();os.fsync(out.fileno());seen[x['key']]=x;status()
 status()
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('action',choices=['prepare','plan','bridge','run']);ap.add_argument('--original-main',type=Path);ap.add_argument('--node',choices=['p8','i9'],default='p8');ap.add_argument('--method',choices=['ARC','Nucleoveq'],default='ARC');ap.add_argument('--workers',type=int,default=1);a=ap.parse_args();init(a.root)
 if a.action=='prepare':prepare(a.root,a.original_main)
 elif a.action=='plan':plan(a.root)
 elif a.action=='bridge':bridge(a.root,a.node)
 else:run(a.root,a.node,a.method,a.workers)

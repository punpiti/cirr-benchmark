"""MATLAB execution of the parent's prespecified Nucleoveq subset.

The parent ARC/Octave plan remains immutable. This child pins the MATLAB
adapter, compiled kernel and runtime before any production Nucleoveq scores.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor,as_completed
import fcntl,gzip,hashlib,importlib.util,json,platform,random,subprocess,time
from pathlib import Path
P=None
def init(root):
 global P
 root=Path(root);spec=importlib.util.spec_from_file_location('parent_runner',root/'code/run_comparators.py')
 P=importlib.util.module_from_spec(spec);spec.loader.exec_module(P);P.verify(root);P.init(root)
def spec(root):
 parent=P.verify(root);matlab=root/'runtime/matlab/R2026b/bin/matlab';kernel=root/'kernels/matlab'
 files=[Path(__file__),root/'code/nucleoveq_matlab_job.m',kernel/'DTWave.mexa64']
 assert all(p.is_file() for p in files)
 p=root/'plan-Nucleoveq-MATLAB.json'
 if p.exists():raise SystemExit('Existing MATLAB plan retained')
 P.write(p,{'parent_plan_sha256':P.sha(root/'plan.json'),'jobs':[j for j in parent['jobs'] if j['method']=='Nucleoveq'],
 'runtime':'MATLAB R2026b on P8, licensed KU account; credentials excluded',
 'matlab':str(matlab),'kernel':str(kernel),'source_sha256':{str(p.relative_to(root)):P.sha(p) for p in files},
 'runtime_version_receipt_sha256':P.sha(root/'matlab-runtime-check.json'),
 'upstream_tie_rule':'mincost chooses equal-cost paths from time(NULL) parity; preserved unchanged. Fixed read permutation does not guarantee exact output replay.',
 'parameters':parent['Nucleoveq']|{'runtime':'MATLAB R2026b, unchanged upstream C source recompiled as MEX'},
 'scope':parent['scope'],'allocation':'All 288 Nucleoveq jobs on P8; i9 ran its disjoint ARC shard. MATLAB installed on P8 only by author instruction.'})
 print(json.dumps({'jobs':288,'sha256':P.sha(p)}))
def one(job,bridge=False):
 root=P.M['root'];kid=P.jid(job);work=root/('bridge-MATLAB' if bridge else 'jobs-Nucleoveq-MATLAB')/kid
 work.mkdir(parents=True,exist_ok=True)
 if (work/'result.json').exists():return json.loads((work/'result.json').read_text())
 reads=P.M['rev'].dataset(P.M['base'],job);ref=P.M['fu'].seq(job['reference']);common=P.M['common']
 (work/'reference.fa').write_text('>reference\n'+ref+'\n');(work/'reads.fa').write_text(''.join(f'>r{i}\n{s}\n' for i,s in enumerate(reads)))
 order=list(range(1,len(reads)+1));random.Random(common.stable_seed(job['target'],job['depth'],job['replicate'],job['profile'],'Nucleoveq-order')).shuffle(order)
 (work/'read_order.txt').write_text(' '.join(map(str,order)))
 plan=json.loads((root/'plan-Nucleoveq-MATLAB.json').read_text())
 row={**job,'key':kid,'host':platform.node(),'reads_sha256':hashlib.sha256('\n'.join(reads).encode()).hexdigest(),'reference_sha256':hashlib.sha256(ref.encode()).hexdigest(),'n_reads':len(reads),'parent_plan_sha256':plan['parent_plan_sha256'],'execution_plan_sha256':P.sha(root/'plan-Nucleoveq-MATLAB.json'),'runtime':'MATLAB R2026b'}
 q=lambda p:str(p).replace("'","''")
 expression=f"addpath('{q(root/'code')}');nucleoveq_matlab_job('{q(root/'software/nucleoveq')}','{q(root/'kernels/matlab')}','{q(work)}');"
 args=[plan['matlab'],'-licmode','onlinelicensing','-nodisplay','-singleCompThread','-batch',expression]
 env={**os.environ,'MATLAB_PREFDIR':str(work/'preferences')}
 start=time.monotonic();row['start_unix']=time.time()
 try:
  rc=P.command(args,work,work/'method.log',env)
  if rc:raise RuntimeError('MATLAB exit '+str(rc))
  records=P.read_fasta(work/'nucleoveq.fasta');row['record_lengths']=[(n,len(s)) for n,s in records]
  if not records:row['status']='no_output'
  else:
   name,theta=max(records,key=lambda x:len(x[1]));row.update(status='completed',theta_len=len(theta),theta_sha256=hashlib.sha256(theta.encode()).hexdigest(),selected_header=name)
   with gzip.open(work/'theta.fasta.gz','wt') as h:h.write('>theta\n'+theta+'\n')
   row.update(common.evaluate_theta_vs_target(theta,P.M['fu'].seq(job['target']),normalize_strand=True,normalize_circular_origin=True))
 except TimeoutError as e:row.update(status='timeout',error=str(e))
 except Exception as e:row.update(status='error',error=repr(e))
 row['runtime_s']=time.monotonic()-start;row['finished_unix']=time.time()
 if row['status']!='completed':row.update({k:None for k in ['f1','identity_pct','precision','recall','c_theta','w_theta','u_t']})
 P.write(work/'result.json',row);return row
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('action',choices=['plan','bridge','run']);ap.add_argument('--workers',type=int,default=1);a=ap.parse_args();init(a.root)
 if a.action=='plan':spec(a.root);return
 p=json.loads((a.root/'plan-Nucleoveq-MATLAB.json').read_text())
 for name,h in p['source_sha256'].items():assert P.sha(a.root/name)==h,name
 assert P.sha(a.root/'plan.json')==p['parent_plan_sha256']
 if a.action=='bridge':
  jobs=[p['jobs'][0],p['jobs'][-1]];rows=[one(j,True) for j in jobs];P.write(a.root/'bridge-Nucleoveq-MATLAB.json',rows);print(json.dumps(rows));return
 lock=(a.root/'runner-Nucleoveq-MATLAB.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 path=a.root/'results-Nucleoveq-MATLAB.jsonl';seen={}
 if path.exists():
  data=path.read_bytes();assert data.endswith(b'\n'),'Torn tail retained; recover explicitly before resume'
  for line in data.splitlines():
   x=json.loads(line);assert x['key'] not in seen;seen[x['key']]=x
 expected={P.jid(j) for j in p['jobs']};assert set(seen)<=expected
 def status():P.write(a.root/'status-Nucleoveq-MATLAB.json',dict(host=platform.node(),pid=os.getpid(),finished=len(seen),planned=288,statuses=dict(Counter(x['status'] for x in seen.values())),updated_unix=time.time(),stage='complete' if len(seen)==288 else 'running'))
 status()
 with path.open('a') as out,ProcessPoolExecutor(max_workers=a.workers,initializer=init,initargs=(str(a.root),)) as pool:
  for f in as_completed([pool.submit(one,j) for j in p['jobs'] if P.jid(j) not in seen]):
   x=f.result();out.write(json.dumps(x)+'\n');out.flush();os.fsync(out.fileno());seen[x['key']]=x;status()
 status()
if __name__=='__main__':main()

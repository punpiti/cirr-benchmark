"""Detached capacity-aware launch and acceptance, after earlier work completes."""
import argparse,fcntl,hashlib,json,os,shutil,subprocess,sys,time
from pathlib import Path
ap=argparse.ArgumentParser();ap.add_argument('--node',choices=['p8','i9'],required=True);a=ap.parse_args();node=a.node
root=Path.home()/'research-work/main-grid-20261103';prior=root.parent/'controls-20261103'
lock=(root/'pipeline.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(x):
 p=root/'pipeline-status.json';q=p.with_suffix('.tmp');q.write_text(json.dumps(x,indent=2)+'\n');q.replace(p)
def cpu():return list(map(int,Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
def capacity():
 c=cpu();time.sleep(1);d=cpu();v=[y-x for x,y in zip(c,d)];busy=100*(1-(v[3]+v[4])/sum(v))
 mem={s.split(':')[0]:int(s.split()[1]) for s in Path('/proc/meminfo').read_text().splitlines()}
 quota=Path('/sys/fs/cgroup/cpu.max')
 return dict(affinity_cpus=len(os.sched_getaffinity(0)),cpu_busy_pct=busy,available_GiB=mem['MemAvailable']/1024**2,disk_free_GiB=shutil.disk_usage(root).free/1024**3,cpu_quota=quota.read_text().strip() if quota.exists() else 'not present',updated_unix=time.time())
assert not (root/f'launch-{node}.json').exists(),'Existing launch receipt; do not duplicate'
assert json.loads((root/f'bridge-acceptance-{node}.json').read_text())['status']=='passed'
while True:
 s=json.loads((prior/'acceptance-watch-status.json').read_text())
 if s['stage']=='complete':break
 if node=='p8' and s['stage']=='scoring_retained_BWA_iterations' and json.loads((prior/'acceptance.json').read_text())['status']=='passed':break
 if 'failed' in s['stage'] or s['stage']=='runner_exited_incomplete':write(dict(stage='prior_work_needs_review',node=node,prior=s));raise SystemExit(1)
 write(dict(stage='waiting_for_prior_controls',node=node,prior=s,updated_unix=time.time()));time.sleep(15)
while True:
 cap=capacity()
 if cap['cpu_busy_pct']<20 and cap['available_GiB']>(60 if node=='p8' else 18) and cap['disk_free_GiB']>(70 if node=='p8' else 30):break
 write(dict(stage='waiting_for_capacity',node=node,capacity=cap));time.sleep(30)
assert cap['affinity_cpus'] >= (28 if node=='p8' else 4)
workers={'Nucleoveq':24,'ARC':4} if node=='p8' else {'ARC':4}
launches=[]
for method,n in workers.items():
 args=['nice','-n','10',sys.executable,'-B',str(root/'code/run_full_grid.py'),'--root',str(root),'run','--node',node,'--method',method,'--workers',str(n)]
 with (root/f'run-{method}.log').open('ab',buffering=0) as log:p=subprocess.Popen(args,stdin=subprocess.DEVNULL,stdout=log,stderr=log,start_new_session=True,close_fds=True)
 launches.append(dict(method=method,pid=p.pid,workers=n,command=args))
r=dict(node=node,launches=launches,capacity=cap,plan_sha256=sha(root/'plan.json'),created_unix=time.time());(root/f'launch-{node}.json').write_text(json.dumps(r,indent=2)+'\n');write(dict(stage='running',**r));print(json.dumps(r),flush=True)
accepted=set()
while len(accepted)<len(launches):
 for item in launches:
  method=item['method']
  if method in accepted:continue
  status=root/f'status-{method}.json'
  if not status.exists():continue
  s=json.loads(status.read_text())
  if s['stage']=='complete':
   write(dict(stage='accepting',node=node,method=method))
   result=subprocess.run([sys.executable,'-B',str(root/'accept_full_shard.py'),'--root',str(root),'--node',node,'--method',method])
   if result.returncode:write(dict(stage='acceptance_failed',node=node,method=method,exit_code=result.returncode));raise SystemExit(result.returncode)
   accepted.add(method)
  else:
   try:os.kill(s['pid'],0)
   except ProcessLookupError:write(dict(stage='runner_exited_incomplete',node=node,method=method,status=s));raise SystemExit(1)
 write(dict(stage='running' if len(accepted)<len(launches) else 'complete',node=node,accepted=sorted(accepted),updated_unix=time.time()))
 if len(accepted)<len(launches):time.sleep(30)

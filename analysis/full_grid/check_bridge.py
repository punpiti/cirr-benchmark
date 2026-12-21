"""Bridge new main-grid work roots to original forward-grid controls."""
import argparse,csv,gzip,hashlib,importlib.util,json,math
from pathlib import Path
ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--node',choices=['p8','i9'],required=True);ap.add_argument('--original-main',type=Path);ap.add_argument('--remote-bridge',type=Path);a=ap.parse_args();root=a.root
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
spec=importlib.util.spec_from_file_location('runner',root/'code/run_full_grid.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);m.init(root);p=m.verify(root,'Nucleoveq' if a.node=='p8' else 'ARC')
rows=json.loads((root/f'bridge-{a.node}.json').read_text());assert len(rows)==(6 if a.node=='p8' else 4)
for x in rows:
 assert x['status'] in ['completed','no_output'],x
 entry=m.M['inputs'][m.input_name(x['target'],x['depth'],x['replicate'])]
 assert x['reads_sha256']==entry['reads_sha256']
 if x['status']=='completed':
  c,w,u=(x[k] for k in ['c_theta','w_theta','u_t']);assert math.isclose(x['f1'],2*c/(2*c+w+u),abs_tol=1e-12)
if a.node=='p8':
 assert all(x['status']=='completed' for x in rows if x['method']=='Nucleoveq')
 assert sha(a.original_main)==p['original_main_csv_sha256']
 with a.original_main.open(newline='') as h:old={(x['method'],x['reference'],x['target'],int(x['depth']),int(x['replicate'])):x for x in csv.DictReader(h) if x['method'] in ['ASEM','ASEM_Hybrid']}
 checked=[]
 for j in p['bridge_jobs']:
  reads=m.dataset(None,j);reference=m.M['fu'].seq(j['reference']);target=m.M['fu'].seq(j['target'])
  for method in ['ASEM','ASEM_Hybrid']:
   theta=m.M['fu'].M['methods'][method][0](reference,reads,m.M['common'].stable_seed(j['target'],j['depth'],j['replicate']),'main_bridge')
   y=old[method,j['reference'],j['target'],j['depth'],j['replicate']]
   assert hashlib.sha256(theta.encode()).hexdigest()==y['theta_sha256'],(method,j)
   scores=m.M['common'].evaluate_theta_vs_target(theta,target,normalize_strand=False,normalize_circular_origin=False)
   for f in ['f1','identity_pct','precision','recall']:assert scores[f]==float(y[f]),(method,j,f)
   checked.append(dict(method=method,reference=j['reference'],target=j['target'],depth=j['depth'],replicate=j['replicate'],theta_sha256=y['theta_sha256']))
 write=dict(status='passed',node='p8',original_CIRR_Hybrid_exact_forward_bridges=checked,external_bridge_rows=rows,plan_sha256=sha(root/'plan.json'),scope='New main-grid input supply and work-root adapter checks; not production results or exact Nucleoveq replay proof.')
else:
 other=[x for x in json.loads(a.remote_bridge.read_text()) if x['method']=='ARC']
 assert len(other)==4
 for x in rows:
  y=next(y for y in other if y['key']==x['key'])
  for f in ['reads_sha256','status','theta_sha256','theta_len','f1','identity_pct','precision','recall']:assert x.get(f)==y.get(f),(x['key'],f)
 write=dict(status='passed',node='i9',ARC_cross_host_outcomes=4,external_bridge_rows=rows,plan_sha256=sha(root/'plan.json'),scope='ARC exact input/output hash, outcome and score agreement with P8 on the prespecified forward inputs.')
(root/f'bridge-acceptance-{a.node}.json').write_text(json.dumps(write,indent=2)+'\n');print(json.dumps(dict(status=write['status'],node=a.node,checked=len(rows))))

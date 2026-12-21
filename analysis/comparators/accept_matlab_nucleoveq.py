"""Accept complete MATLAB Nucleoveq subset; no algorithm runs or outcome edits."""
import gzip,hashlib,json,math
from pathlib import Path
from collections import Counter
root=Path.home()/'research-work/comparators-20261103'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
planpath=root/'plan-Nucleoveq-MATLAB.json';plan=json.loads(planpath.read_text())
assert sha(root/'plan.json')==plan['parent_plan_sha256']
assert sha(root/'matlab-runtime-check.json')==plan['runtime_version_receipt_sha256']
parent=json.loads((root/'plan.json').read_text())
for name,h in parent['source_sha256'].items():assert sha(root/name)==h,name
for name,h in plan['source_sha256'].items():assert sha(root/name)==h,name
jid=lambda x:hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:24]
expected={jid(j):j for j in plan['jobs']}
path=root/'results-Nucleoveq-MATLAB.jsonl'
if not path.exists():raise SystemExit('Pending: no results')
data=path.read_bytes();assert data.endswith(b'\n'),'Incomplete tail; wait for writer'
rows=[json.loads(s) for s in data.splitlines() if s.strip()]
if len(rows)!=288:raise SystemExit('Pending: '+str(len(rows))+'/288')
assert len({x['key'] for x in rows})==288 and {x['key'] for x in rows}==set(expected)
prior=root.parent/'robustness-controls-20261102/results.jsonl'
old={}
for line in prior.open():
 x=json.loads(line)
 if x['stage']=='noise' and x['method']=='ASEM':old[tuple(x[k] for k in ['reference','target','depth','replicate','profile'])]=x
checked=0;errors=[]
for x in rows:
 assert all(x[k]==v for k,v in expected[x['key']].items())
 assert x['execution_plan_sha256']==sha(planpath)
 assert x['reads_sha256']==old[tuple(x[k] for k in ['reference','target','depth','replicate','profile'])]['reads_sha256']
 work=root/'jobs-Nucleoveq-MATLAB'/x['key']
 log=(work/'method.log').read_text(errors='replace')
 for term in ['Licensing Error','Sign-in failed','Unable to find a license','Undefined function','Invalid MEX-file','Error using mex','command not found']:
  assert term not in log,(x['key'],term)
 if x['status']=='completed':
  seq=''.join(gzip.open(work/'theta.fasta.gz','rt').read().splitlines()[1:])
  assert len(seq)==x['theta_len'] and hashlib.sha256(seq.encode()).hexdigest()==x['theta_sha256']
  c,w,u=(x[k] for k in ['c_theta','w_theta','u_t']);assert min(c,w,u)>=0
  assert math.isclose(x['f1'],2*c/(2*c+w+u),abs_tol=1e-10)
  assert math.isclose(x['identity_pct'],100*c/(x['theta_len']+u),abs_tol=1e-7)
  checked+=1
 else:
  assert all(x.get(k) is None for k in ['f1','identity_pct','precision','recall'])
  errors.append({k:x.get(k) for k in ['key','status','error']})
receipt={'status':'passed','planned':288,'recorded':len(rows),'statuses':dict(Counter(x['status'] for x in rows)),'output_hashes_checked':checked,'all_inputs_match_accepted_S8':True,'all_source_pins_passed':True,'no_license_or_MEX_failure_in_logs':True,'errors':errors,'plan_sha256':sha(planpath),'results_sha256':sha(path),'accepted_S8_source_sha256':sha(prior),'analysis_sha256':sha(Path(__file__)),'scope':'Technical key/input/output/hash/arithmetic checks only; scientific comparison pending. Upstream clock-based ties are unchanged. Standalone single-reference Nucleoveq, not Trinity-plus-learning.'}
(root/'acceptance-Nucleoveq-MATLAB.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))

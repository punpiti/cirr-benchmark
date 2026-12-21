"""Accept full-grid add-on outputs without rerunning any scientific job."""
import argparse,collections,functools,gzip,hashlib,importlib.util,json,math
from pathlib import Path
ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--node',choices=['p8','i9'],required=True);ap.add_argument('--method',choices=['ARC','Nucleoveq'],required=True);a=ap.parse_args();root=a.root
@functools.lru_cache(None)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
spec=importlib.util.spec_from_file_location('runner',root/'code/run_full_grid.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);m.init(root);plan=m.verify(root,a.method)
jobs=[j for j in plan['jobs'] if j['method']==a.method]
if a.method=='ARC':jobs=[j for i,j in enumerate(jobs) if (i%2==0)==(a.node=='p8')]
expected={m.jid(j):j for j in jobs};path=root/f'results-{a.method}.jsonl';data=path.read_bytes();assert data.endswith(b'\n'),'Torn tail retained'
rows=[json.loads(s) for s in data.splitlines() if s.strip()]
if len(rows)!=len(expected):raise SystemExit(f'Pending {len(rows)}/{len(expected)}')
assert len(rows)==len({x['key'] for x in rows}) and {x['key'] for x in rows}==set(expected)
input_manifest=json.loads((root/'inputs-manifest.json').read_text());checks=0;errors=[]
for name,meta in input_manifest.items():assert sha(root/'inputs'/name)==meta['cache_sha256']
for x in rows:
 assert all(x[k]==v for k,v in expected[x['key']].items())
 entry=input_manifest[m.input_name(x['target'],x['depth'],x['replicate'])]
 assert x['reads_sha256']==entry['reads_sha256'] and x['n_reads']==entry['n_reads']
 assert x['reference_sha256']==hashlib.sha256(m.M['fu'].seq(x['reference']).encode()).hexdigest()
 if a.method=='Nucleoveq':
  assert x['execution_plan_sha256']==sha(root/'plan-Nucleoveq-MATLAB.json') and x['parent_plan_sha256']==sha(root/'plan.json')
  work=root/'jobs-Nucleoveq-MATLAB'/x['key']
 else:
  assert x['plan_sha256']==sha(root/'plan.json');work=root/'jobs'/x['key']
 log=(work/'method.log').read_text(errors='replace')
 for term in ['Licensing Error','Sign-in failed','Unable to find a license','Undefined function','Invalid MEX-file','command not found','ModuleNotFoundError:','ImportError:']:
  assert term not in log,(x['key'],term)
 if x['status']=='completed':
  seq=''.join(gzip.open(work/'theta.fasta.gz','rt').read().splitlines()[1:]);assert len(seq)==x['theta_len'] and hashlib.sha256(seq.encode()).hexdigest()==x['theta_sha256']
  c,w,u=(x[k] for k in ['c_theta','w_theta','u_t']);assert min(c,w,u)>=0
  assert math.isclose(x['f1'],2*c/(2*c+w+u),abs_tol=1e-12)
  assert math.isclose(x['identity_pct'],100*c/(x['theta_len']+u),abs_tol=1e-10);checks+=1
 else:
  assert all(x.get(k) is None for k in ['f1','identity_pct','precision','recall'])
  if x['status'] in ['error','timeout']:errors.append(dict(key=x['key'],status=x['status'],error=x.get('error')))
r=dict(status='passed',node=a.node,method=a.method,planned=len(expected),recorded=len(rows),statuses=dict(collections.Counter(x['status'] for x in rows)),outputs_hashed=checks,all_720_input_caches_hashed=True,all_inputs_match_original_main_reconstruction_and_actual_historical_MITObim_reads=True,source_and_reference_pins_passed=True,errors=errors,results_sha256=sha(path),plan_sha256=sha(root/'plan.json'),analysis_sha256=sha(Path(__file__)),scope='Technical acceptance only. Scientific comparisons use original forward-grid rows; no ISS or mixed-input substitutions. Errors/timeouts need separate review, all outcomes retained.')
(root/f'acceptance-{a.method}.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))

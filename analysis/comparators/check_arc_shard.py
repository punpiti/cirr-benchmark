"""Read-only source/result/output acceptance; writes a separate receipt."""
import json,gzip,hashlib,math,platform
from pathlib import Path
from collections import Counter
root=Path.home()/'research-work/comparators-20261103'
plan=json.loads((root/'plan.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for p,h in plan['source_sha256'].items():assert sha(root/p)==h,p
node='p8' if 'P8' in platform.node() else 'i9'
jid=lambda x:hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:24]
expected={jid(j):j for i,j in enumerate(plan['jobs']) if j['method']=='ARC' and ((i%5==4)==(node=='i9'))}
rows=[json.loads(s) for s in (root/'results-ARC.jsonl').read_text().splitlines() if s.strip()]
assert len(rows)==len(expected)==len({x['key'] for x in rows})
assert {x['key'] for x in rows}==set(expected)
diagnostics=Counter();bad=[]
for x in rows:
 assert all(x[k]==v for k,v in expected[x['key']].items())
 assert x['plan_sha256']==sha(root/'plan.json')
 job=root/'jobs'/x['key']
 seqs=[''.join(gzip.open(p,'rt').read().splitlines()[1:]) for p in job.glob('theta.fasta.gz')]
 if x['status']=='completed':
  assert len(seqs)==1
  assert hashlib.sha256(seqs[0].encode()).hexdigest()==x['theta_sha256']
  c,w,u=(x[k] for k in ['c_theta','w_theta','u_t'])
  assert math.isclose(x['f1'],2*c/(2*c+w+u),abs_tol=1e-10)
  assert math.isclose(x['identity_pct'],100*c/(x['theta_len']+u),abs_tol=1e-7)
 else:assert all(x.get(k) is None for k in ['f1','identity_pct','precision','recall'])
 for p in list(job.glob('method.log'))+list(job.glob('working_*/*/assembly.log')):
  text=p.read_text(errors='replace')
  for term in ['ImportError:','command not found','error while loading shared libraries','Permission denied','No such file or directory']:
   if term in text:bad.append((x['key'],str(p.relative_to(job)),term))
  if 'Invalid kmer coverage histogram' in text:diagnostics['SPAdes_invalid_coverage_log']+=1
assert not bad,bad[:10]
receipt={'node':node,'rows':len(rows),'statuses':dict(Counter(x['status'] for x in rows)),'source_pins_checked':len(plan['source_sha256']),'result_sha256':sha(root/'results-ARC.jsonl'),'plan_sha256':sha(root/'plan.json'),'output_hash_and_metric_arithmetic_passed':True,'nested_log_infrastructure_screen_passed':True,'diagnostics':dict(diagnostics),'scope':'Technical acceptance of this ARC shard only. SPAdes coverage failures are retained in original logs; conditional accuracy is not a score for absent outputs. Nucleoveq remains pending runtime.'}
(root/'acceptance-ARC.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))

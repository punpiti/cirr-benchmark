"""Independent shard acceptance: keys, source/data pins, outputs and masked bridge."""
import argparse,collections,gzip,hashlib,json,math
from pathlib import Path
ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--node',choices=['p8','i9'],required=True);ap.add_argument('--baseline',type=Path,required=True);a=ap.parse_args();root=a.root
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
jid=lambda x:hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:24]
key=lambda x:tuple(x[k] for k in ['reference','target','depth','replicate','profile'])
p=json.loads((root/'plan.json').read_text())
for n,h in p['source_sha256'].items():assert sha(root/n)==h,n
assigned=lambda i,j:(a.node=='p8' if j['method']=='BWA-kindel' else ((i%5==4)==(a.node=='i9')))
expected={jid(j):j for i,j in enumerate(p['jobs']) if assigned(i,j)}
data=(root/'results.jsonl').read_bytes();assert data.endswith(b'\n'),'Torn tail; do not edit'
rows=[json.loads(s) for s in data.splitlines() if s.strip()]
if len(rows)!=len(expected):raise SystemExit(f'Pending {len(rows)}/{len(expected)}')
assert len({x['key'] for x in rows})==len(rows) and {x['key'] for x in rows}==set(expected)
old={(x['method'],key(x)):x for x in map(json.loads,a.baseline.read_text().splitlines()) if x['stage']=='noise'}
outputs=0;masked=0;retained_first=0
for x in rows:
 assert all(x[k]==v for k,v in expected[x['key']].items())
 assert x['plan_sha256']==sha(root/'plan.json')
 assert x['reads_sha256']==old['ASEM',key(x)]['reads_sha256']
 work=root/'jobs'/x['key']
 if x['status']=='completed':
  seq=''.join(gzip.open(work/'theta.fasta.gz','rt').read().splitlines()[1:])
  assert len(seq)==x['theta_len'] and hashlib.sha256(seq.encode()).hexdigest()==x['theta_sha256']
  c,w,u=(x[k] for k in ['c_theta','w_theta','u_t'])
  assert math.isclose(x['f1'],2*c/(2*c+w+u),abs_tol=1e-12)
  assert math.isclose(x['identity_pct'],100*c/(x['theta_len']+u),abs_tol=1e-10)
  outputs+=1
 else:assert all(x.get(k) is None for k in ['f1','identity_pct','precision','recall'])
 if x['method']=='BWA-kindel':
  history=json.loads((work/'baseline_history.json').read_text())
  for h in history:
   seq=''.join(gzip.open(work/f"iteration-{h['iteration']}.fasta.gz",'rt').read().splitlines()[1:])
   assert len(seq)==h['theta_len'] and hashlib.sha256(seq.encode()).hexdigest()==h['theta_sha256']
   if h['iteration']==1:retained_first+=1
  if x['variant']=='masked':
   y=old['BWA_kindel',key(x)];status=y['status']
   if status=='error' and 'BWA-kindel produced no sequence' in y.get('error',''):status='no_output'
   assert x['status']==status,(x['key'],x['status'],status,x.get('error'))
   if status=='completed':
    for f in ['theta_sha256','theta_len','f1','identity_pct','precision','recall']:assert x[f]==y[f],(x['key'],f)
   masked+=1
r=dict(status='passed',node=a.node,planned=len(expected),recorded=len(rows),statuses=dict(collections.Counter(x['status'] for x in rows)),outputs_hashed=outputs,all_inputs_match_S8=True,masked_BWA_exact_original_outcomes_checked=masked,BWA_first_sequences_hashed=retained_first,results_sha256=sha(root/'results.jsonl'),plan_sha256=sha(root/'plan.json'),baseline_sha256=sha(a.baseline),analysis_sha256=sha(Path(__file__)),scope='Technical acceptance only; failed/no-output/time-limited outcomes preserved. Scientific analysis pending.')
(root/'acceptance.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))

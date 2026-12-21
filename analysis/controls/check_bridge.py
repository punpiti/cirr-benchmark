"""Compare instrumentation/default bridges to immutable accepted S8 results."""
import argparse,hashlib,json
from pathlib import Path
ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--baseline',type=Path,required=True);a=ap.parse_args()
key=lambda x:tuple(x[k] for k in ['reference','target','depth','replicate','profile'])
rows=[json.loads(s) for s in a.baseline.read_text().splitlines()]
old={(x['method'],key(x)):x for x in rows if x['stage']=='noise'}
bridge=json.loads((a.root/'bridge-results.json').read_text());checked=[]
for x in bridge:
 method={'CIRR':'ASEM','BWA-kindel':'BWA_kindel','NOVOPlasty':'NOVOPlasty'}[x['method']];y=old[method,key(x)]
 ys=y['status']
 if ys=='error' and ('no contig produced' in y.get('error','') or 'BWA-kindel produced no sequence' in y.get('error','')):ys='no_output'
 assert x['reads_sha256']==y['reads_sha256'],x
 assert x['status']==ys,(x['method'],key(x),x['status'],ys,x.get('error'))
 if ys=='completed':
  for f in ['theta_sha256','theta_len','f1','identity_pct','precision','recall']:assert x[f]==y[f],(x['method'],key(x),f,x[f],y[f])
 checked.append(dict(method=x['method'],key=x['key'],status=x['status']))
assert any(x['method']=='CIRR' and x['status']=='completed' for x in bridge)
if any(x['method']=='BWA-kindel' for x in bridge):assert any(x['method']=='BWA-kindel' and x['status']=='completed' for x in bridge),'Need a positive masked BWA bridge'
r=dict(status='passed',rows=len(bridge),checked=checked,baseline_sha256=hashlib.sha256(a.baseline.read_bytes()).hexdigest(),scope='Default CIRR, SE33 and masked instrumentation only, not a scientific comparison of new arms.')
(a.root/'bridge-acceptance.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))

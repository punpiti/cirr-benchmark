"""Descriptive comparisons of accepted prespecified control arms."""
import argparse,collections,hashlib,json,statistics
from pathlib import Path
HERE=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--baseline',type=Path,required=True);a=ap.parse_args();data=HERE/'accepted-20261103'
load=lambda p:[json.loads(s) for s in p.read_text().splitlines() if s.strip()]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
key=lambda x:tuple(x[k] for k in ['reference','target','depth','replicate','profile'])
plan=json.loads((data/'plan.json').read_text());rows=[]
for node in ['p8','i9']:
 p=data/(node+'-results.jsonl');r=json.loads((data/(node+'-acceptance.json')).read_text());assert r['status']=='passed' and sha(p)==r['results_sha256'] and r['plan_sha256']==sha(data/'plan.json');rows+=load(p)
assert len(rows)==2016 and len({x['key'] for x in rows})==2016
expected={hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:24] for x in plan['jobs']};assert {x['key'] for x in rows}==expected
keys={key(x) for x in rows};assert len(keys)==288
tiers={key(x):x['divergence'] for x in rows}
groups=collections.defaultdict(list)
for x in rows:groups[x['method']+'/'+x['variant']].append(x)
labels={'ASEM':'CIRR/tau050','ASEM_Hybrid':'CIRR-Hybrid/default','NOVOPlasty':'NOVOPlasty/SE33','Reference':'Reference'}
for x in load(a.baseline):
 if x['stage']!='noise' or x['method'] not in labels or key(x) not in keys:continue
 x=dict(x)
 if x['method']=='NOVOPlasty' and x['status']=='error' and 'no contig produced' in x.get('error',''):x['status']='no_output'
 groups[labels[x['method']]].append(x)
assert all(len(g)==len({key(x) for x in g})==288 for g in groups.values())
maps={m:{key(x):x for x in g} for m,g in groups.items()}
for k in keys:assert len({g[k]['reads_sha256'] for g in maps.values()})==1

def summary(group):
 valid=[x for x in group if x['status']=='completed'];out=dict(attempted=len(group),outputs=len(valid),statuses=dict(collections.Counter(x['status'] for x in group)))
 for f in ['f1','identity_pct','precision','recall','theta_len']:
  v=[x[f] for x in valid];out[f+'_conditional_mean']=statistics.mean(v) if v else None
 return out
comparisons=[]
for arm in ['CIRR/tau025','CIRR/tau030','NOVOPlasty/PE23','NOVOPlasty/PE33','NOVOPlasty/SE23','BWA-kindel/retain']:
 refs=['CIRR/tau050','CIRR-Hybrid/default']
 if arm.startswith('NOVO'):refs+=['NOVOPlasty/SE33']
 if arm=='NOVOPlasty/PE23':refs+=['NOVOPlasty/PE33','NOVOPlasty/SE23']
 if arm=='BWA-kindel/retain':refs+=['BWA-kindel/masked']
 for ref in refs:
  shared=[k for k in sorted(keys) if maps[arm][k]['status']==maps[ref][k]['status']=='completed']
  d=[maps[arm][k]['f1']-maps[ref][k]['f1'] for k in shared]
  pairs=collections.defaultdict(list)
  for k,v in zip(shared,d):pairs[k[:2]].append(v)
  comparisons.append(dict(a=arm,b=ref,shared_outputs=len(shared),f1_a_minus_b_mean=statistics.mean(d) if d else None,
   wins_ties_losses=[sum(v>1e-10 for v in d),sum(abs(v)<=1e-10 for v in d),sum(v< -1e-10 for v in d)],
   a_only_output=sum(maps[arm][k]['status']=='completed' and maps[ref][k]['status']!='completed' for k in keys),
   b_only_output=sum(maps[arm][k]['status']!='completed' and maps[ref][k]['status']=='completed' for k in keys),
   pair_means={'->'.join(k):dict(shared=len(v),f1_a_minus_b_mean=statistics.mean(v)) for k,v in sorted(pairs.items())}))
iterations=load(data/'iteration-scores.jsonl');assert len(iterations)==576
it=[]
for mode in ['masked','retain']:
 g=[x for x in iterations if x['variant']==mode];v=[x for x in g if x['final_minus_first_f1'] is not None]
 it.append(dict(variant=mode,attempted=len(g),first_outputs=sum(x['first_sha256'] is not None for x in g),final_outputs=sum(x['status']=='completed' for x in g),shared_first_final=len(v),
  mean_final_minus_first_f1=statistics.mean(x['final_minus_first_f1'] for x in v) if v else None,
  final_f1_improved=sum(x['final_minus_first_f1']>1e-10 for x in v),final_f1_tied=sum(abs(x['final_minus_first_f1'])<=1e-10 for x in v),final_f1_declined=sum(x['final_minus_first_f1']< -1e-10 for x in v),
  final_mapped_reads_decreased=sum(x['last_mapped_reads']<x['first_mapped_reads'] for x in v),
  final_N_fraction_conditional_mean=statistics.mean(x['final_N_fraction'] for x in v) if v else None))
result=dict(planned_new_jobs=2016,recorded_new_jobs=len(rows),new_statuses=dict(collections.Counter(x['status'] for x in rows)),overall={m:summary(g) for m,g in sorted(groups.items())},paired=comparisons,BWA_first_final=it,
 by_depth_profile=[dict(depth=d,profile=p,methods={m:summary([x for x in g if x['depth']==d and x['profile']==p]) for m,g in sorted(groups.items())}) for p in ['clean','novaseq'] for d in [1,2,4,8]],
 by_tier=[dict(tier=t,methods={m:summary([x for x in g if tiers[key(x)]==t]) for m,g in sorted(groups.items())}) for t in ['same-genus','same-family','same-order','different-order']],
 source_sha256=dict(baseline=sha(a.baseline),plan=sha(data/'plan.json'),p8=sha(data/'host-p-results.jsonl'),i9=sha(data/'i9-results.jsonl'),iteration_scores=sha(data/'iteration-scores.jsonl'),analysis=sha(Path(__file__))),
 limits=['12 prespecified ordered pairs, related species and technical replicates; descriptive effects, no independent-species test.',
 'Conditional accuracy and shared-output differences omit missing scores; output availability is separate.',
 'CIRR read-threshold controls retain full-read normalization and do not isolate every difference from Hybrid contig anchoring/voting.',
 'NOVOPlasty pairing configurations include genuine mate input and model-informed fragment length, with insert-size auto enabled; these settings do not imply optimal performance at untested coverage.',
 'BWA retention is a declared coordinate-aware low-depth policy variant of adapted BWA-kindel, not an exact published aITE replication.',
 'First/final BWA accuracy uses retained actual sequences; read-count changes alone do not demonstrate accuracy or a unique causal mechanism.',
 'Concurrent production timings are not controlled speed benchmarks.'])
(HERE.parents[1]/'provenance/controls-summary-20261103.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'statuses':result['new_statuses'],'overall':result['overall'],'BWA_first_final':it},indent=2))

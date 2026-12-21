"""One matched 11-row-method dataset: ten methods plus unchanged reference."""
import argparse,collections,hashlib,json,math,statistics,functools
from pathlib import Path
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];DATA=HERE/'accepted-20261103'
ap=argparse.ArgumentParser();ap.add_argument('--baseline',type=Path,required=True);a=ap.parse_args()
@functools.lru_cache(None)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
load=lambda p:[json.loads(s) for s in p.read_text().splitlines() if s.strip()]
key=lambda x:tuple(x[k] for k in ['reference','target','depth','replicate','profile'])
receipt=json.loads((DATA/'acceptance-Nucleoveq-MATLAB.json').read_text());assert receipt['status']=='passed'
assert sha(a.baseline)==receipt['accepted_S8_source_sha256']
assert sha(DATA/'results-Nucleoveq-MATLAB.jsonl')==receipt['results_sha256']
prior=json.loads((ROOT/'provenance/matched-summary-20261103.json').read_text())
assert sha(DATA/'results-ARC.jsonl')==next(v for k,v in prior['source_sha256'].items() if k.endswith('results-ARC.jsonl'))
nuc=load(DATA/'results-Nucleoveq-MATLAB.jsonl');keys={key(x) for x in nuc};tiers={key(x):x['divergence'] for x in nuc}
labels={'ASEM':'CIRR','ASEM_Hybrid':'CIRR-Hybrid','Reference':'Reference','SRSC':'SRSC','Pilon':'Pilon','MIA':'MIA','NOVOPlasty':'NOVOPlasty','GetOrganelle':'GetOrganelle','BWA_kindel':'BWA-kindel'}
rows=[]
fields=['reference','target','depth','replicate','profile','reads_sha256','theta_sha256','theta_len','c_theta','w_theta','u_t','f1','identity_pct','precision','recall','n_reads','runtime_s']
def add(x,label,source):
 status=x['status']
 if label=='NOVOPlasty' and status=='error' and 'no contig produced' in x.get('error',''):status='no_output'
 r=dict(method=label,variant='default',divergence=tiers[key(x)],source_job_key=x['key'],source_file_sha256=sha(source),raw_status=x['status'],status=status,
    evaluation_policy='fixed' if label in ['CIRR','CIRR-Hybrid','Reference','SRSC'] else 'external_normalized',**{k:x.get(k) for k in fields})
 if x.get('error'):r['error']=x['error']
 if status=='completed':
  c,w,u=(r[k] for k in ['c_theta','w_theta','u_t']);assert math.isclose(r['f1'],2*c/(2*c+w+u),abs_tol=1e-12)
  assert math.isclose(r['identity_pct'],100*c/(r['theta_len']+u),abs_tol=1e-10)
 else:assert all(r[f] is None for f in ['f1','identity_pct','precision','recall'])
 rows.append(r)
for x in load(a.baseline):
 if x['stage']=='noise' and key(x) in keys:add(x,labels[x['method']],a.baseline)
for name in ['results-Nucleoveq-MATLAB.jsonl','results-ARC.jsonl']:
 for x in load(DATA/name):add(x,x['method'],DATA/name)
assert len(rows)==3168 and len({(x['method'],key(x)) for x in rows})==3168
by_method=collections.defaultdict(list)
for x in rows:by_method[x['method']].append(x)
assert len(by_method)==11 and all(len(v)==288 for v in by_method.values())
by_input=collections.defaultdict(set)
for x in rows:by_input[key(x)].add(x['reads_sha256'])
assert len(by_input)==288 and all(len(v)==1 for v in by_input.values())
def summarize(group):
 valid=[x for x in group if x['status']=='completed'];r=dict(attempted=len(group),outputs=len(valid),statuses=dict(collections.Counter(x['status'] for x in group)))
 for f in ['f1','identity_pct','precision','recall','theta_len']:r[f+'_conditional_mean']=statistics.mean(x[f] for x in valid) if valid else None
 return r
rows.sort(key=lambda x:(x['method'],key(x)))
out=DATA/'unified-matched-results.jsonl';out.write_text(''.join(json.dumps(x)+'\n' for x in rows))
r=dict(rows=len(rows),input_keys=288,methods=11,scope='Ten reconstruction/refinement methods plus unchanged-reference control; exact existing S8 matched clean/NovaSeq input lists. MITObim has no S8 run and is not included. Separate from the uniform-read 870-pair main grid.',all_input_hashes_match=True,overall={m:summarize(g) for m,g in sorted(by_method.items())},by_depth_profile=[dict(depth=d,profile=p,methods={m:summarize([x for x in g if x['depth']==d and x['profile']==p]) for m,g in sorted(by_method.items())}) for p in ['clean','novaseq'] for d in [1,2,4,8]],results_sha256=sha(out),analysis_sha256=sha(Path(__file__)),pending='2016 additional configuration/policy/threshold controls are running separately and will join this same matched dataset as declared variants after acceptance. No manuscript layout changes until results complete.')
(ROOT/'provenance/unified-matched-summary-20261103.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(dict(rows=r['rows'],inputs=288,overall=r['overall']),indent=2))

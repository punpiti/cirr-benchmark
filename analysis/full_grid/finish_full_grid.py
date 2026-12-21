"""Publish i9 scores internally and merge accepted additions with the old main grid."""
import argparse,collections,csv,fcntl,gzip,hashlib,json,os,shlex,statistics,subprocess,tarfile,time
from pathlib import Path
ap=argparse.ArgumentParser();ap.add_argument('--node',choices=['p8','i9'],required=True);a=ap.parse_args();node=a.node
root=Path.home()/'research-work/main-grid-20261103'
lock=(root/'finalizer.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(path,x):
 q=path.with_suffix(path.suffix+'.tmp');q.write_text(json.dumps(x,indent=2)+'\n');q.replace(path)
def status(stage,**x):write(root/'finalization-status.json',dict(stage=stage,node=node,updated_unix=time.time(),**x))
while True:
 s=json.loads((root/'pipeline-status.json').read_text())
 if s['stage']=='complete':break
 if s['stage'] in ['acceptance_failed','runner_exited_incomplete','prior_work_needs_review']:status('pipeline_needs_review',pipeline=s);raise SystemExit(1)
 status('waiting_for_node_pipeline',pipeline=s);time.sleep(30)
if node=='i9':
 files=['results-ARC.jsonl','acceptance-ARC.json','status-ARC.json','launch-i9.json','scheduler-launch-i9.json','bridge-i9.json','bridge-acceptance-i9.json']
 manifest={p:sha(root/p) for p in files};write(root/'transfer-manifest.json',dict(plan_sha256=sha(root/'plan.json'),files_sha256=manifest));files.append('transfer-manifest.json')
 bundle=root/'score-export.tar.gz'
 with tarfile.open(bundle,'w:gz') as t:
  for name in files:t.add(root/name,arcname=name)
 dest=root/'collected/i9';cmd='mkdir -p '+shlex.quote(str(dest))+' && tar -xzf - -C '+shlex.quote(str(dest))+' && touch '+shlex.quote(str(dest/'RECEIVED'))
 while True:
  with bundle.open('rb') as h:r=subprocess.run(['ssh','-o','BatchMode=yes','worker-p',cmd],stdin=h)
  if r.returncode==0:break
  status('waiting_to_transfer_i9_scores',exit_code=r.returncode);time.sleep(30)
 status('complete',transferred_to='P8 collected/i9',files_sha256=manifest);raise SystemExit(0)

collected=root/'collected/i9'
while not (collected/'RECEIVED').exists():status('waiting_for_i9_scores');time.sleep(30)
transfer=json.loads((collected/'transfer-manifest.json').read_text());assert transfer['plan_sha256']==sha(root/'plan.json')
for n,h in transfer['files_sha256'].items():assert sha(collected/n)==h,n
plan=json.loads((root/'plan.json').read_text());additions=[]
for path,receipt in [(root/'results-Nucleoveq.jsonl',root/'acceptance-Nucleoveq.json'),(root/'results-ARC.jsonl',root/'acceptance-ARC.json'),(collected/'results-ARC.jsonl',collected/'acceptance-ARC.json')]:
 r=json.loads(receipt.read_text());assert r['status']=='passed' and sha(path)==r['results_sha256'] and r['plan_sha256']==sha(root/'plan.json')
 additions += [json.loads(s) for s in path.read_text().splitlines() if s.strip()]
jid=lambda x:hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:24]
expected={jid(x) for x in plan['jobs']};assert len(additions)==41760 and len({x['key'] for x in additions})==41760 and {x['key'] for x in additions}==expected
status('merging_and_analyzing',accepted_additions=len(additions))
inputs=json.loads((root/'inputs-manifest.json').read_text());input_entry=lambda x:inputs[f"{x['target']}_{int(x['depth'])}_{int(x['replicate'])}.json.gz"]
check=json.loads((root/'main-input-check.json').read_text());original=Path(check['original_csv']);mito=root.parent/'refresh-20261102/mitobim_scored.csv'
assert sha(original)==plan['original_main_csv_sha256'] and sha(mito)==check['MITObim_scored_sha256']
labels={'ASEM':'CIRR','ASEM_Hybrid':'CIRR-Hybrid','MITObim':'MITObim','SRSC':'SRSC','MIA':'MIA','Pilon':'Pilon','NOVOPlasty':'NOVOPlasty','GetOrganelle':'GetOrganelle','ARC':'ARC','Nucleoveq':'Nucleoveq'}
fields=['theta_len','c_theta','w_theta','u_t','n_ambiguous','f1','identity_pct','precision','recall','runtime_s']
intfields={'theta_len','c_theta','w_theta','u_t','n_ambiguous'}
allrows=[]
def normalize(x,origin,source_sha):
 entry=input_entry(x);method=labels[x['method']]
 r=dict(method=method,reference=x['reference'],target=x['target'],divergence=x['divergence'],depth=int(x['depth']),replicate=int(x['replicate']),status=x['status'],n_reads=entry['n_reads'],reads_sha256=entry['reads_sha256'],input_policy='original uniform linear-target forward 150bp',evaluation_policy='fixed' if method in ['CIRR','CIRR-Hybrid','SRSC'] else 'external_normalized',origin=origin,source_file_sha256=source_sha,source_job_key=x.get('key'),theta_sha256=x.get('theta_sha256'),assembly_sha256=x.get('assembly_sha256'),error=x.get('error'))
 for f in fields:
  v=x.get(f);r[f]=None if v is None or v=='' else (int(v) if f in intfields else float(v))
 if origin=='new_addition':assert x['reads_sha256']==r['reads_sha256'] and x['n_reads']==r['n_reads']
 if r['status']=='completed':
  c,w,u=(r[k] for k in ['c_theta','w_theta','u_t']);assert abs(r['f1']-2*c/(2*c+w+u))<1e-10
 else:assert all(r[f] is None for f in ['f1','identity_pct','precision','recall'])
 return r
for source in [original,mito]:
 h=sha(source)
 with source.open(newline='') as f:
  allrows += [normalize(x,'original_main',h) for x in csv.DictReader(f)]
for path in [root/'results-Nucleoveq.jsonl',root/'results-ARC.jsonl',collected/'results-ARC.jsonl']:
 h=sha(path);allrows += [normalize(json.loads(s),'new_addition',h) for s in path.read_text().splitlines() if s.strip()]
key=lambda x:tuple(x[k] for k in ['reference','target','depth','replicate'])
assert len(allrows)==208800 and len({(x['method'],key(x)) for x in allrows})==208800
by=collections.defaultdict(list)
for x in allrows:by[x['method']].append(x)
assert len(by)==10 and all(len(g)==20880 for g in by.values())
out=root/'main-grid-10-methods.jsonl.gz'
with gzip.open(out,'wt') as f:
 for x in sorted(allrows,key=lambda x:(x['method'],key(x))):f.write(json.dumps(x)+'\n')
def summary(g):
 valid=[x for x in g if x['status']=='completed'];r=dict(attempted=len(g),outputs=len(valid),statuses=dict(collections.Counter(x['status'] for x in g)))
 for f in ['f1','identity_pct','precision','recall','theta_len']:r[f+'_conditional_mean']=statistics.mean(x[f] for x in valid) if valid else None
 return r
paired=[];maps={m:{key(x):x for x in g} for m,g in by.items()};species=sorted({x['target'] for x in allrows})
for comparator in ['Nucleoveq','ARC']:
 pairdiff=collections.defaultdict(list)
 for k,x in maps['CIRR-Hybrid'].items():
  y=maps[comparator][k]
  if x['status']==y['status']=='completed':pairdiff[k[:2]].append(x['f1']-y['f1'])
 means={k:statistics.mean(v) for k,v in pairdiff.items()}
 loso=[]
 for s in species:
  v=[v for k,v in means.items() if s not in k]
  loso.append(dict(omitted_species=s,usable_pairs=len(v),mean_f1_hybrid_minus_comparator=statistics.mean(v) if v else None))
 paired.append(dict(anchor='CIRR-Hybrid',comparator=comparator,shared_outputs=sum(len(v) for v in pairdiff.values()),usable_ordered_pairs=len(means),mean_pair_f1_difference=statistics.mean(means.values()) if means else None,positive_pair_means=sum(v>1e-10 for v in means.values()),negative_pair_means=sum(v< -1e-10 for v in means.values()),species_deletions=loso))
result=dict(status='complete',rows=208800,methods=10,original_rows=167040,new_rows=41760,all_720_read_lists_match_historical_MITObim=True,overall={m:summary(g) for m,g in sorted(by.items())},tier_depth=[dict(method=m,divergence=t,depth=d,**summary([x for x in g if x['depth']==d and x['divergence']==t])) for m,g in sorted(by.items()) for t in ['same-genus','same-family','same-order','different-order'] for d in range(1,9)],paired_hybrid_new_methods=paired,source_sha256=dict(original_seven_method_csv=sha(original),MITObim_csv=sha(mito),full_plan=sha(root/'plan.json'),combined_results=sha(out),analysis=sha(Path(__file__))),limits=['Original forward grid only, not ISS or mixed-input replacements.','Standalone single-root Nucleoveq; no published Trinity-plus-learning replication; unchanged clock-dependent ties.','ARC fixed FASTA-SE/Bowtie2/SPAdes configuration. Missing outputs separate from conditional accuracy.','Shared species and technical replicates; species-deletion ranges descriptive, no population confidence intervals.','Concurrent runtimes are not controlled speed measurements.'],manuscript='No manuscript reflow or publication performed by this finalizer; consolidate into existing main results after scientific review.')
write(root/'full-grid-summary.json',result);status('complete',rows=208800,combined_results_sha256=sha(out),summary_sha256=sha(root/'full-grid-summary.json'))

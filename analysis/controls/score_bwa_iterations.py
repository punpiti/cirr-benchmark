"""Score retained first/final BWA sequences; never infer sequence accuracy from counts."""
import gzip,hashlib,importlib.util,json
from pathlib import Path
root=Path.home()/'research-work/controls-20261103'
assert json.loads((root/'acceptance.json').read_text())['status']=='passed'
spec=importlib.util.spec_from_file_location('runner',root/'code/run_controls.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);m.init(root)
rows=[json.loads(s) for s in (root/'results.jsonl').read_text().splitlines()]
out=[]
for x in rows:
 if x['method']!='BWA-kindel':continue
 work=root/'jobs'/x['key'];history=json.loads((work/'baseline_history.json').read_text())
 row={k:x[k] for k in ['key','reference','target','depth','replicate','profile','variant','status','reads_sha256']}
 row['iterations_with_sequence']=len(history)
 row['first_mapped_reads']=history[0]['mapped_after_duplicate_removal'] if history else None
 row['last_mapped_reads']=history[-1]['mapped_after_duplicate_removal'] if history else None
 first=work/'iteration-1.fasta.gz'
 if first.exists():
  seq=''.join(gzip.open(first,'rt').read().splitlines()[1:]);row['first_sha256']=hashlib.sha256(seq.encode()).hexdigest();assert row['first_sha256']==history[0]['theta_sha256']
  scores=m.M['common'].evaluate_theta_vs_target(seq,m.M['fu'].seq(x['target']),normalize_strand=True,normalize_circular_origin=True)
  row.update({'first_'+k:v for k,v in scores.items()});row['first_N_fraction']=seq.count('N')/len(seq)
 else:row.update(first_sha256=None,first_f1=None,first_identity_pct=None,first_N_fraction=None)
 for field in ['f1','identity_pct','recall','precision']:row['final_'+field]=x.get(field)
 if x['status']=='completed':
  seq=''.join(gzip.open(work/'theta.fasta.gz','rt').read().splitlines()[1:]);row['final_N_fraction']=seq.count('N')/len(seq);row['final_sha256']=x['theta_sha256']
 else:row.update(final_N_fraction=None,final_sha256=None)
 for field in ['f1','identity_pct']:row['final_minus_first_'+field]=row['final_'+field]-row['first_'+field] if row['final_'+field] is not None and row['first_'+field] is not None else None
 out.append(row)
assert len(out)==576
(root/'iteration-scores.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in out));print(json.dumps(dict(rows=len(out),first_sequences=sum(x['first_sha256'] is not None for x in out))))

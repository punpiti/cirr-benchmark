"""Independent arithmetic/hash acceptance of each completed P8 revision stage.

This checks reproducibility and arithmetic, not scientific novelty or validity.
Incomplete stages produce no accepted summary and exit with pending status.
"""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import math
import statistics

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def job_id(job):
    return hashlib.sha256(json.dumps(job,sort_keys=True).encode()).hexdigest()[:24]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);a=ap.parse_args()
    root=a.root;plan=json.loads((root/'plan.json').read_text())
    jobs={job_id(j):j for j in plan['jobs']}
    assert plan['runner_sha256']==sha(root/'code/run_revision.py')
    assert plan['source_manifest_sha256']==sha(root/'frozen-followup/followup_snapshot.json')
    inputs=json.loads((root/'inputs_manifest.json').read_text())
    for name,digest in inputs.items():assert sha(root/'inputs'/name)==digest,name
    rows=[]
    if (root/'results.jsonl').exists():
        data=(root/'results.jsonl').read_bytes()
        # A live writer may be between write and fsync; inspect complete lines.
        complete=data[:data.rfind(b'\n')+1].decode()
        for line in complete.splitlines():
            if line.strip():rows.append(json.loads(line))
    assert len(rows)==len({r['key'] for r in rows}),'duplicate jobs'
    # Preserve raw events; harmonize no-output wrapper exceptions with the
    # original main-grid classifier in an explicit derived ledger, never rerun.
    reclassified=[]
    derived=[]
    for original in rows:
        row=dict(original)
        message=row.get('error','').lower()
        if row['status']=='error' and any(s in message for s in ['no scaffold','no contig','empty output','no final']):
            reclassified.append({'key':row['key'],'raw_status':'error','derived_status':'no_output','reason':row['error']})
            row['status']='no_output'
        derived.append(row)
    (root/'outcome_classification.json').write_text(json.dumps(reclassified,indent=2)+'\n')
    results={r['key']:r for r in derived}
    assert set(results)<=set(jobs),'unplanned jobs'
    receipt={'total_planned':len(jobs),'total_recorded':len(rows),'stages':{},
        'no_output_wrapper_exceptions_reclassified':len(reclassified),
        'classification_ledger_sha256':sha(root/'outcome_classification.json'),
        'scope':'Key/input/output hash and metric arithmetic acceptance; method configuration and source histories remain explicit.'}
    for stage in plan['stage_order']:
        expected={k:j for k,j in jobs.items() if j['stage']==stage}
        actual={k:r for k,r in results.items() if r['stage']==stage}
        record={'planned':len(expected),'recorded':len(actual)}
        if set(expected)!=set(actual):
            record['status']='pending';receipt['stages'][stage]=record;continue
        groups=defaultdict(list);read_hashes=defaultdict(set);metrics_checked=0
        infrastructure=[]
        for key,row in actual.items():
            assert all(row[k]==v for k,v in expected[key].items()),key
            assert row['status'] in ['completed','no_output','error','timeout']
            assert row['source_manifest_sha256']==plan['source_manifest_sha256']
            assert row['runtime_s']>=0
            # Every method/parameter variant receives the exact same sequence list.
            input_key=tuple(row[k] for k in ['reference','target','depth','replicate','profile','orientation'])
            read_hashes[input_key].add(row['reads_sha256'])
            if any(x in row.get('error','') for x in ['FileNotFoundError','ModuleNotFoundError','snapshot mismatch','PermissionError']):
                infrastructure.append(key)
            if row['status']=='completed':
                with gzip.open(root/'jobs'/key/'theta.fasta.gz','rt') as h:
                    seq=''.join(h.read().splitlines()[1:])
                assert hashlib.sha256(seq.encode()).hexdigest()==row['theta_sha256'],key
                assert len(seq)==row['theta_len']
                c,w,u=(row[n] for n in ['c_theta','w_theta','u_t'])
                assert min(c,w,u)>=0
                expected_f1=2*c/(2*c+w+u) if 2*c+w+u else 0
                assert math.isclose(row['f1'],expected_f1,abs_tol=1e-10),key
                assert 0<=row['f1']<=1 and 0<=row['identity_pct']<=100
                metrics_checked+=1
            else:
                assert all(row.get(n) is None for n in ['f1','identity_pct','precision','recall']),key
            groups[(row['method'],row['profile'],row['variant'],row['orientation'],row['depth'])].append(row)
        assert all(len(h)==1 for h in read_hashes.values()),'unequal inputs'
        assert not infrastructure,{'infrastructure_errors':infrastructure[:10]}
        summary=[]
        for key,group in sorted(groups.items()):
            ok=[r for r in group if r['status']=='completed']
            summary.append(dict(zip(['method','profile','variant','orientation','depth'],key))|
                {'attempted':len(group),'completed':len(ok),'statuses':dict(Counter(r['status'] for r in group)),
                 'mean_f1':statistics.mean(r['f1'] for r in ok) if ok else None,
                 'mean_identity_pct':statistics.mean(r['identity_pct'] for r in ok) if ok else None})
        output=root/f'accepted-{stage}.json'
        output.write_text(json.dumps({'summary':summary,'status':'passed','rows':len(actual)},indent=2)+'\n')
        record.update(status='passed',output_hashes_checked=metrics_checked,summary_sha256=sha(output),
            statuses=dict(Counter(r['status'] for r in actual.values())))
        receipt['stages'][stage]=record
    (root/'acceptance.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt))

if __name__=='__main__':main()

"""Summarize complete controls on P8; retain every terminal outcome.

Accuracy is conditional on output; error effects use identical input templates
and completed pairs. Technical replicates are averaged within ordered pairs.
This script never modifies the frozen runner, inputs, or results.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import gzip
import json
from pathlib import Path
from statistics import mean
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill

NAMES={'ASEM':'CIRR','ASEM_Hybrid':'Hybrid','BWA_kindel':'BWA--kindel'}
ORDER=['Reference','ASEM','ASEM_Hybrid','SRSC','Pilon','MIA','NOVOPlasty','GetOrganelle','BWA_kindel']
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def key(x): return tuple(x[k] for k in ['reference','target','depth','replicate'])
def paired(a,b):
    aa={key(x):x for x in a if x['status']=='completed'}
    bb={key(x):x for x in b if x['status']=='completed'}
    keys=sorted(aa.keys() & bb.keys()); assert keys
    out={'matched_jobs':len(keys)}
    for metric in ['f1','identity_pct']:
        d=[aa[k][metric]-bb[k][metric] for k in keys]
        groups=defaultdict(list)
        for k,v in zip(keys,d):groups[k[:2]].append(v)
        out[metric]={'mean_pair_difference':mean(mean(v) for v in groups.values()),
            'pair_count':len(groups),'min_job_difference':min(d),'max_job_difference':max(d),
            'higher_jobs':sum(v>1e-12 for v in d),'lower_jobs':sum(v< -1e-12 for v in d)}
    out['different_sequences']=sum(aa[k]['theta_sha256']!=bb[k]['theta_sha256'] for k in keys)
    return out
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);a=ap.parse_args();r=a.root
    acc=json.loads((r/'acceptance.json').read_text());plan=json.loads((r/'plan.json').read_text())
    for s in ['empirical','noise','sensitivity']:assert acc['stages'][s]['status']=='passed'
    # Slice complete lines so a live grid writer cannot leave a torn JSON record.
    raw=(r/'results.jsonl').read_bytes();raw=raw[:raw.rfind(b'\n')+1]
    rows=[json.loads(x) for x in raw.splitlines() if x.strip()]
    rows=[x for x in rows if x['stage'] in ['empirical','noise','sensitivity']]
    assert len(rows)==5184 and len({x['key'] for x in rows})==5184
    ledger={x['key']:x for x in json.loads((r/'outcome_classification.json').read_text())}
    for x in rows:
        x['raw_status']=x['status']
        if x['key'] in ledger:x['status']=ledger[x['key']]['derived_status']
    noise=[x for x in rows if x['stage']=='noise'];sens=[x for x in rows if x['stage']=='sensitivity']
    empirical=[x for x in rows if x['stage']=='empirical']
    errors=[x for x in noise if x['status']=='error']
    assert len(errors)==5 and all(x['method']=='MIA' and 'buffer overflow detected' in x['error'] for x in errors)
    summary=[]
    for method in ORDER:
        for profile in ['clean','novaseq']:
            for depth in [1,2,4,8]:
                group=[x for x in noise if (x['method'],x['profile'],x['depth'])==(method,profile,depth)]
                ok=[x for x in group if x['status']=='completed']; assert len(group)==36
                summary.append(dict(method=method,profile=profile,depth=depth,attempted=36,completed=len(ok),
                    statuses=dict(Counter(x['status'] for x in group)),
                    f1=mean(x['f1'] for x in ok) if ok else None,
                    identity_pct=mean(x['identity_pct'] for x in ok) if ok else None))
    effects={}
    for method in ORDER:
        a=[x for x in noise if x['method']==method and x['profile']=='novaseq']
        b=[x for x in noise if x['method']==method and x['profile']=='clean']
        if any(x['status']=='completed' for x in a) and any(x['status']=='completed' for x in b):effects[method]=paired(a,b)
    sensitivity=[]
    for variant in plan['variants']:
        for profile in ['clean','novaseq']:
            default=[x for x in noise if (x['method'],x['profile'])==('ASEM_Hybrid',profile)]
            group=default if variant=='default' else [x for x in sens if (x['variant'],x['profile'])==(variant,profile)]
            assert len(group)==144 and all(x['status']=='completed' for x in group)
            assert {key(x):x['reads_sha256'] for x in group}=={key(x):x['reads_sha256'] for x in default}
            sensitivity.append(dict(variant=variant,profile=profile,completed=144,
                f1=mean(x['f1'] for x in group),identity_pct=mean(x['identity_pct'] for x in group),paired_difference=paired(group,default)))
    baseline={}
    for profile in ['clean','novaseq']:
        b=[x for x in noise if x['method']=='BWA_kindel' and x['profile']==profile]
        baseline[profile]={m:paired([x for x in noise if x['method']==m and x['profile']==profile],b) for m in ['ASEM','ASEM_Hybrid']}
    empirical_summary=[]
    for ref in sorted({x['reference'] for x in empirical}):
        for method in ['ASEM','ASEM_Hybrid','BWA_kindel']:
            g=[x for x in empirical if x['reference']==ref and x['method']==method and x['orientation']=='original']
            ok=[x for x in g if x['status']=='completed']
            empirical_summary.append(dict(reference=ref,method=method,attempted=len(g),completed=len(ok),
                mean_f1=mean(x['f1'] for x in ok) if ok else None,
                mean_identity_pct=mean(x['identity_pct'] for x in ok) if ok else None))
    out=r/'controls-summary';out.mkdir(exist_ok=True)
    baseline_diagnostics=[]
    for x in rows:
        if x['method']!='BWA_kindel' or x['status']!='completed':continue
        p=r/'jobs'/x['key']
        seq=''.join(gzip.open(p/'theta.fasta.gz','rt').read().splitlines()[1:])
        assert hashlib.sha256(seq.encode()).hexdigest()==x['theta_sha256']
        hist=json.loads((p/'baseline_history.json').read_text())
        baseline_diagnostics.append(dict(key=x['key'],stage=x['stage'],profile=x['profile'],reference=x['reference'],target=x['target'],depth=x['depth'],replicate=x['replicate'],orientation=x['orientation'],n_fraction=seq.count('N')/len(seq),iterations=len(hist),initial_mapped=hist[0]['mapped_after_duplicate_removal'],final_mapped=hist[-1]['mapped_after_duplicate_removal']))
    receipt=dict(rows=len(rows),noise_summary=summary,noise_minus_clean=effects,sensitivity=sensitivity,
        internal_minus_bwa_on_joint_outputs=baseline,empirical_original=empirical_summary,
        errors=[{k:x[k] for k in ['key','method','reference','target','depth','replicate','profile','error']} for x in errors],
        bwa_diagnostics=baseline_diagnostics,
        plan_sha256=sha(r/'plan.json'),runner_sha256=sha(r/'code/run_revision.py'),
        analysis_sha256=sha(Path(__file__)),accepted_stage_hashes={s:sha(r/f'accepted-{s}.json') for s in ['empirical','noise','sensitivity']},
        scope='Conditional accuracy. Matched differences average technical replicates/depths within ordered pairs; descriptive, no independent-species interval. Five MIA buffer-overflow exits retained as errors; no retries.')
    (out/'controls-summary.json').write_text(json.dumps(receipt,indent=2)+'\n')
    lookup={(x['method'],x['profile'],x['depth']):x for x in summary}
    table=[r'\begin{tabular}{@{}lrrr@{\quad}rrr@{}}',r'\toprule',
        r'& \multicolumn{3}{c}{Clean} & \multicolumn{3}{c}{NovaSeq} \\',
        r'Method & $n/36$ & F1 & Id. (\%) & $n/36$ & F1 & Id. (\%) \\',r'\midrule']
    for method in ORDER:
        cells=[NAMES.get(method,method)]
        for profile in ['clean','novaseq']:
            x=lookup[method,profile,8];cells += [str(x['completed']),f"{x['f1']:.4f}" if x['f1'] is not None else '---',f"{x['identity_pct']:.2f}" if x['identity_pct'] is not None else '---']
        table.append(' & '.join(cells)+r' \\')
    table += [r'\bottomrule',r'\end{tabular}'];(out/'noise_8x.tex').write_text('\n'.join(table)+'\n')
    labels={'default':'Default','flank75':'Flank 75 bp','flank300':'Flank 300 bp','anchor150':'Gap/anchor 150 bp','anchor450':'Gap/anchor 450 bp','overlap30':'Overlap 30 bp','overlap40':'Overlap 40 bp','contig015':r'$\tau_c=0.15$','contig035':r'$\tau_c=0.35$'}
    tab=[r'\begin{tabular}{@{}lrrrr@{}}',r'\toprule',r'& \multicolumn{2}{c}{Clean} & \multicolumn{2}{c}{NovaSeq} \\',r'Setting & F1 & Id. (\%) & F1 & Id. (\%) \\',r'\midrule']
    for v in plan['variants']:
        cells=[labels[v]]
        for p in ['clean','novaseq']:
            x=next(x for x in sensitivity if (x['variant'],x['profile'])==(v,p));cells += [f"{x['f1']:.4f}",f"{x['identity_pct']:.2f}"]
        tab.append(' & '.join(cells)+r' \\')
    tab += [r'\bottomrule',r'\end{tabular}'];(out/'hybrid_sensitivity.tex').write_text('\n'.join(tab)+'\n')
    wb=Workbook();ws=wb.active;ws.title='README'
    for line in [['S8 Table','Matched NovaSeq errors, iterative BWA-kindel, Hybrid sensitivity and empirical baseline'],
        ['Scope',receipt['scope']],['Profiles','ISS 2.0.1 bundled NovaSeq; 151-bp paired templates truncated to 150; mates used single-end; identical clean/noisy molecules'],
        ['Coverage','12 prespecified ordered pairs, depths 1/2/4/8X, three technical replicates; all 5184 terminal outcomes retained'],
        ['Empirical','288 selected human-chrM jobs; original/stored orientation; primary truth mask. Selection bias remains'],
        ['Classification','raw_status preserved; NOVOPlasty no-contig wrapper exceptions derived as no_output; errors have missing accuracy'],
        ['BWA-kindel','Adapted workflow, not exact aITE: BWA aln .7.19; MAPQ20, rmdup -S; kindel1.2.1 min-depth3; cap30; synthetic Q40'],
        ['Sensitivity','Default flank150, joint gap/anchor300, overlap20, tauc.25. The joint parameter changes both the assembly gate and anchor threshold; other alternatives change one factor. No truth-based setting selection'],
        ['Plan SHA256',receipt['plan_sha256']],['Runner SHA256',receipt['runner_sha256']],['Analysis SHA256',receipt['analysis_sha256']]]:ws.append(line)
    fields=['key','stage','method','reference','target','depth','replicate','profile','variant','orientation','raw_status','status','f1','identity_pct','precision','recall','c_theta','w_theta','u_t','theta_len','theta_sha256','reads_sha256','n_reads','read_bases','source_manifest_sha256','error']
    for stage in ['noise','sensitivity','empirical']:
        ws=wb.create_sheet(stage);ws.append(fields)
        for x in sorted((x for x in rows if x['stage']==stage),key=lambda x:x['key']):ws.append([x.get(f) for f in fields])
    for name,data in [('noise_summary',summary),('sensitivity_summary',sensitivity),('empirical_summary',empirical_summary),('bwa_diagnostics',baseline_diagnostics)]:
        ws=wb.create_sheet(name);fields2=list(data[0]);ws.append(fields2)
        for x in data:ws.append([json.dumps(x[f],sort_keys=True) if isinstance(x[f],dict) else x[f] for f in fields2])
    for ws in wb:
        ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
        for cell in ws[1]:cell.font=Font(bold=True,color='FFFFFF');cell.fill=PatternFill('solid',fgColor='264653')
        for col in ws.columns:ws.column_dimensions[col[0].column_letter].width=22
    wb.save(out/'S8_Table.xlsx')
    # Verify the delivered workbook has one row per retained job, including failures.
    from openpyxl import load_workbook
    check=load_workbook(out/'S8_Table.xlsx',read_only=True,data_only=True)
    assert sum(check[s].max_row-1 for s in ['noise','sensitivity','empirical'])==5184
    (out/'files-sha256.json').write_text(json.dumps({p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name!='files-sha256.json'},indent=2)+'\n')
    print(json.dumps({'rows':5184,'output':str(out),'errors':len(errors)}))
if __name__=='__main__':main()

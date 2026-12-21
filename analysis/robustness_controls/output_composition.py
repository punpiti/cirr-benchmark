"""Derive target correctness/completeness and excess length on P8.

No assemblies or alignments are rerun. Exact count/length identities are checked
for every completed main-grid job before any new aggregate is emitted.
"""
import argparse,csv,hashlib,json,math
from collections import defaultdict,Counter
from pathlib import Path
from openpyxl import Workbook
NAMES={'ASEM':'CIRR','ASEM_Hybrid':'CIRR-Hybrid'}
METHODS=['ASEM','ASEM_Hybrid','SRSC','Pilon','MIA','MITObim','NOVOPlasty','GetOrganelle']
METRICS=['identity_pct','target_correct_pct','missing_pct','mismatch_pct','excess_pct','length_ratio']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--postprocess',type=Path,required=True);ap.add_argument('--mitobim',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    sources=[a.postprocess/'source/panel30-export-20261101/results.csv',a.mitobim]
    rows=[]
    for p in sources:
        with p.open(newline='') as h:rows.extend(csv.DictReader(h))
    assert len(rows)==167040
    assert Counter(x['method'] for x in rows)==Counter({m:20880 for m in METHODS})
    keys=[tuple(x[k] for k in ['method','reference','target','depth','replicate']) for x in rows];assert len(set(keys))==len(keys)
    groups=defaultdict(list);pooled=defaultdict(list);lengths=defaultdict(set)
    a.out.mkdir(exist_ok=True,parents=True)
    wb=Workbook(write_only=True);readme=wb.create_sheet('README')
    for line in [['S9 Table','Main-grid output composition'],['Design','All 167040 main-grid attempts; missing outputs retain missing accuracy. Conditional means by method/tier/depth.'],['Definitions','T=c+m+u; target-correct=100c/T; missing=100u/T; mismatch=100m/T; excess=100(theta_len-c-m)/T; length ratio=theta_len/T.'],['Validation','Every completed output must satisfy identity=100c/(theta_len+u), F1=2q/(1+q), nonnegative excess and consistent T per target.'],['Interpretation','Counts describe the evaluation alignment. Excess-output bases are not the same as biological insertion errors. Retained reference agreement is not read support.'],['Dependence','Genomes recur in ordered pairs; these are descriptive means, without independent-species confidence intervals.']]:readme.append(line)
    jobs=wb.create_sheet('jobs');fields=['method','reference','target','divergence','depth','replicate','status','target_len','theta_len','c_theta','w_theta','u_t',*METRICS];jobs.append(fields)
    completed=0
    for x in rows:
        out={k:x[k] for k in ['method','reference','target','divergence','depth','replicate','status']};out['method']=NAMES.get(x['method'],x['method'])
        if x['status']=='completed':
            c,m,u=(int(float(x[k])) for k in ['c_theta','w_theta','u_t']);n=int(float(x['theta_len']));t=c+m+u;e=n-c-m
            assert min(c,m,u,n,e)>=0 and t>0 and n+u>0,(keys[0],x)
            assert math.isclose(float(x['identity_pct']),100*c/(n+u),abs_tol=1e-7),x
            q=c/t;assert math.isclose(float(x['f1']),2*q/(1+q),abs_tol=1e-10),x
            lengths[x['target']].add(t);completed+=1
            out.update(target_len=t,theta_len=n,c_theta=c,w_theta=m,u_t=u,identity_pct=float(x['identity_pct']),target_correct_pct=100*q,missing_pct=100*u/t,mismatch_pct=100*m/t,excess_pct=100*e/t,length_ratio=n/t)
        jobs.append([out.get(k) for k in fields])
        groups[(out['method'],x['divergence'],int(x['depth']))].append(out)
        if int(x['depth'])==8:pooled[out['method']].append(out)
    assert len(lengths)==30 and all(len(v)==1 for v in lengths.values()),dict(lengths)
    def aggregate(key,g):
        ok=[x for x in g if 'target_len' in x]
        return {**key,'attempted':len(g),'completed':len(ok),**{m:sum(x[m] for x in ok)/len(ok) if ok else None for m in METRICS}}
    summary=[aggregate(dict(method=m,divergence=t,depth=d),g) for (m,t,d),g in sorted(groups.items())]
    p8=[aggregate(dict(method=NAMES.get(m,m)),pooled[NAMES.get(m,m)]) for m in METHODS]
    for name,data in [('tier_depth',summary),('pooled_8X',p8)]:
        ws=wb.create_sheet(name);names=list(data[0]);ws.append(names)
        for x in data:ws.append([x[k] for k in names])
    wb.save(a.out/'S9_Table.xlsx')
    table=[r'\begin{tabular}{@{}lrrrrrr@{}}',r'\toprule',r'Method & $n$ & Id. & Correct & Missing & Excess & Length \\',r'& & (\%) & (\%) & (\%) & (\%) & ratio \\',r'\midrule']
    for x in p8:
        table.append(' & '.join([x['method'],str(x['completed']),*(f'{x[m]:.2f}' for m in ['identity_pct','target_correct_pct','missing_pct','excess_pct']),f"{x['length_ratio']:.3f}"])+r' \\')
    table += [r'\bottomrule',r'\end{tabular}'];(a.out/'output_composition_8x.tex').write_text('\n'.join(table)+'\n')
    receipt={'input_sha256':{str(p):sha(p) for p in sources},'script_sha256':sha(Path(__file__)),'attempts':len(rows),'completed':completed,'target_length_consistency_checked':30,'all_metric_and_length_identities_passed':True,'summary':summary,'pooled_8x':p8}
    (a.out/'output-composition.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({'attempts':len(rows),'completed':completed,'pooled_8x':p8}))
if __name__=='__main__':main()

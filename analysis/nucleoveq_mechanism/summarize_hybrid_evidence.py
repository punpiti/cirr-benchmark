"""Summarize observed evidence compression and export inspected research figures."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import statistics

os.environ.setdefault('MPLCONFIGDIR','/tmp/genome-evidence-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def write_csv(path, rows):
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in row.items()})


def q(values,p):
    return float(np.quantile(values,p)) if values else None


def lengths_summary(group,field):
    values=[v for row in group for v in row.get(field,[])]
    return dict(contigs=len(values),mean=float(np.mean(values)) if values else None,
                p10=q(values,.1),p25=q(values,.25),median=q(values,.5),
                p75=q(values,.75),p90=q(values,.9),p95=q(values,.95),
                maximum=max(values) if values else None,
                equal_150=sum(v==150 for v in values),below_300=sum(v<300 for v in values),
                at_least_1000=sum(v>=1000 for v in values))


def summary(rows):
    output=[]
    for cohort in sorted({r['cohort'] for r in rows}):
        for depth in sorted({r['depth'] for r in rows if r['cohort']==cohort}):
            for arm in sorted({r['arm'] for r in rows if r['cohort']==cohort and r['depth']==depth}):
                subset=[r for r in rows if (r['cohort'],r['depth'],r['arm'])==(cohort,depth,arm)]
                for phase in ('first','all','last'):
                    final={}
                    for r in subset:
                        k=(r['reference'],r['target'],r['replicate'])
                        if k not in final or r['iteration']>final[k]:final[k]=r['iteration']
                    part=[r for r in subset if phase=='all' or
                          (phase=='first' and r['iteration']==1) or
                          (phase=='last' and r['iteration']==final[r['reference'],r['target'],r['replicate']])]
                    rec=dict(cohort=cohort,depth=depth,arm=arm,phase=phase,
                             jobs=len(final),iterations=len(part))
                    for field in ('n_reads','n_placed','n_unplaced','n_boundary_reads','n_contigs',
                                  'n_contigs_anchored','consensus_rows','placed_plus_all_contigs','aligned_objects',
                                  'consensus_rows_over_reads','assembly_pool_reads','candidate_verifications',
                                  'seed_hits','positive_overlap_edges','total_contig_bases','dp_base_work_ratio',
                                  'successful_merges','redundant_overlap_bases','mean_join_overlap_bp'):
                        vals=[r[field] for r in part if field in r]
                        if vals:
                            rec[field+'_mean']=float(np.mean(vals))
                            rec[field+'_median']=q(vals,.5)
                    for field in ('all_contig_lengths','anchored_lengths'):
                        if any(field in r for r in part):
                            rec.update({field+'_'+k:v for k,v in lengths_summary(part,field).items()})
                    rec['consensus_ratio_p10']=q([r['consensus_rows_over_reads'] for r in part],.1)
                    rec['consensus_ratio_p90']=q([r['consensus_rows_over_reads'] for r in part],.9)
                    rec['consensus_more_than_input']=sum(r['consensus_rows']>r['n_reads'] for r in part)
                    active=[r for r in part if r.get('assembly_called')]
                    rec['assembly_active_iterations']=len(active) if cohort=='instrumented_selected' else None
                    rec['assembly_pool_to_contigs_ratio']=float(np.mean([
                        r['n_contigs']/r['assembly_pool_reads'] for r in active if r['assembly_pool_reads']])) if active else None
                    output.append(rec)
    return output


def figures(rows,out):
    rows=[r for r in rows if r['cohort']=='instrumented_selected']
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42})
    colors={'H0':'#0072B2','Hread25':'#D55E00'}
    fig,axes=plt.subplots(2,3,figsize=(9.0,4.7))
    for column,depth in enumerate((1,4,8)):
        for line,field in enumerate(('all_contig_lengths','anchored_lengths')):
            ax=axes[line,column]
            for arm in ('H0','Hread25'):
                values=sorted(v for r in rows if r['depth']==depth and r['arm']==arm for v in r.get(field,[]))
                if values:
                    ax.step(values,np.arange(1,len(values)+1)/len(values),where='post',
                            color=colors[arm],linestyle='-' if arm=='H0' else '--',
                            label=f'{arm} (n={len(values):,})',linewidth=1.5)
            ax.set_xscale('log')
            ax.set_xlim(100,20000)
            ax.set_ylim(0,1.03)
            ax.grid(axis='y',color='#dddddd',linewidth=.5)
            ax.spines[['top','right']].set_visible(False)
            ax.legend(frameon=False,fontsize=7,loc='lower right')
            ax.set_title(f'{depth}X — '+('all assembled' if line==0 else 'anchored'))
            ax.set_xlabel('Contig length (bp, log scale)')
            if column==0:ax.set_ylabel('Cumulative fraction of contigs')
    fig.suptitle('Twelve selected pairs; replicate 0; all executed iterations',fontsize=10)
    fig.tight_layout(rect=(0,0,1,.96))
    fig.savefig(out/'contig_length_distribution.pdf',bbox_inches='tight')
    fig.savefig(out/'contig_length_distribution.png',dpi=220,bbox_inches='tight')
    plt.close(fig)

    fig,ax=plt.subplots(figsize=(9,3.3))
    labels=[];series=[[],[],[]]
    for depth in (1,4,8):
        for arm in ('H0','Hread25'):
            first=[r for r in rows if r['depth']==depth and r['arm']==arm and r['iteration']==1]
            assert len(first)==12
            labels.append(f'{depth}X\n{arm}')
            for i,field in enumerate(('n_placed','consensus_rows','aligned_objects')):
                series[i].append(np.mean([r[field]/r['n_reads'] for r in first]))
    x=np.arange(len(labels));width=.24
    for offset,values,label,color in zip((-1,0,1),series,
            ('Placed read rows / N','Consensus rows (P + A) / N','Alignment inputs (N + C) / N'),
            ('#a6cee3','#0072B2','#D55E00')):
        bars=ax.bar(x+offset*width,values,width,label=label,color=color,edgecolor='#333333',linewidth=.4)
        ax.bar_label(bars,fmt='%.2f',fontsize=7,padding=2)
    ax.axhline(1,color='#333333',linewidth=.8,linestyle=':')
    ax.set_xticks(x,labels);ax.set_ylabel('Objects relative to input reads N')
    ax.set_ylim(0,1.65);ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False,ncol=3,loc='upper center',fontsize=7.5)
    ax.set_title('First iteration: consensus evidence versus alignment workload',fontsize=10)
    fig.tight_layout()
    fig.savefig(out/'read_contig_counts.pdf',bbox_inches='tight')
    fig.savefig(out/'read_contig_counts.png',dpi=220,bbox_inches='tight')
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    records=json.loads((args.input/'measurements.json').read_text())
    assert len(records)==72
    assert len({tuple(sorted(r['job'].items())) for r in records})==72
    rows=[dict(row) for record in records for row in record['iterations']]
    for row in rows:
        pool=row.get('assembly_pool_reads',0)
        row['successful_merges']=pool-row['n_contigs']
        row['redundant_overlap_bases']=pool*150-row['total_contig_bases']
        assert 0<=row['total_contig_bases']<=pool*150<=row['n_reads']*150
        if row['successful_merges']:
            row['mean_join_overlap_bp']=row['redundant_overlap_bases']/row['successful_merges']
            assert 20<=row['mean_join_overlap_bp']<=150
        else:assert row['redundant_overlap_bases']==0
    for path in sorted((args.input/'extracts').glob('*.jsonl.gz')):
        with gzip.open(path,'rt') as handle:rows.extend(json.loads(line) for line in handle)
    for r in rows:
        assert r['n_placed']+r['n_unplaced']==r['n_reads']
        assert r['consensus_rows']==r['n_placed']+r['n_contigs_anchored']
        assert len(r['anchored_lengths'])==r['n_contigs_anchored']
    summaries=summary(rows)
    write_csv(args.output/'iteration_measurements.csv',rows)
    write_csv(args.output/'count_and_length_summary.csv',summaries)
    lengths=[dict(cohort=r['cohort'],reference=r['reference'],target=r['target'],depth=r['depth'],
                  arm=r['arm'],iteration=r['iteration'],stage=stage,length_bp=value)
             for r in rows for stage,field in [('assembled','all_contig_lengths'),('anchored','anchored_lengths')]
             for value in r.get(field,[])]
    write_csv(args.output/'contig_lengths.csv',lengths)
    if not (args.output/'contig_length_distribution.pdf').exists():
        figures(rows,args.output)
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    receipt=dict(status='passed',instrumented_jobs=len(records),
        baseline_hashes_checked=sum(r['baseline_hash_checked'] for r in records),
        cohorts={c:dict(iterations=sum(r['cohort']==c for r in rows),
                       jobs=len({(r['reference'],r['target'],r['depth'],r['replicate'],r['arm']) for r in rows if r['cohort']==c}))
                 for c in sorted({r['cohort'] for r in rows})},
        sources={str(p.name):digest(p) for p in [args.input/'measurements.json',*sorted((args.input/'extracts').glob('*'))]},
        outputs={p.name:digest(p) for p in sorted(args.output.iterdir()) if p.suffix in ('.csv','.pdf','.png')},
        caveats=['The 4X/8X full-panel extraction is a completion-selected partial snapshot, excluded from balanced depth comparisons.',
                 'Contig lengths pool executed iterations; contigs may recur across iterations and do not represent independent molecules.',
                 'Observer stage timings share CPU with production and include observer overhead; they are not controlled runtime evidence.'])
    (args.output/'qa.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))
    print('FIRST ITERATION SUMMARY')
    for r in summaries:
        if r['phase']=='first' and r['cohort']!='partial_4x8x':
            print(json.dumps(r))


if __name__=='__main__':main()

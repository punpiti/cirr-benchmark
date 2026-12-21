"""Plot accepted pair-level gains against reference identity; run on P8.

No method is rerun. Missing outputs remain missing. The predictor is always
fixed-orientation reference identity; deltas use each method's scoring policy.
"""
import os
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
os.environ.setdefault('MPLCONFIGDIR', '/tmp/matplotlib-cache')
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

METHODS = ['ASEM', 'ASEM_Hybrid', 'SRSC', 'Pilon', 'MIA', 'MITObim', 'NOVOPlasty', 'GetOrganelle']
NAMES = ['CIRR', 'CIRR-Hybrid', 'SRSC', 'Pilon', 'MIA', 'MITObim', 'NOVOPlasty', 'GetOrganelle']
COLORS = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#332288', '#777777']

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    a = ap.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    source = a.root/'source'
    raw_paths = [source/'panel30-export-20261101/results.csv', source/'mitobim-final/mitobim_scored.csv']
    # The accepted P8 input layout may store MITObim alongside its assemblies.
    if not raw_paths[1].is_file():
        raw_paths[1] = a.root.parent/'refresh-20261102/mitobim_scored.csv'
    raw = pd.concat([pd.read_csv(p) for p in raw_paths], ignore_index=True)
    baseline_path = a.root/'results/reference_baseline.csv'
    baseline = pd.read_csv(baseline_path)
    assert len(raw) == 167040
    assert not raw.duplicated(['method', 'reference', 'target', 'depth', 'replicate']).any()
    raw['policy'] = np.where(raw.method.isin(['ASEM', 'ASEM_Hybrid', 'SRSC']), 'fixed', 'normalized')
    fixed = baseline[baseline.policy.eq('fixed')][['reference', 'target', 'identity_pct']].rename(columns={'identity_pct': 'baseline_identity_fixed'})
    data = raw.merge(baseline[['reference', 'target', 'policy', 'f1', 'identity_pct']],
        on=['reference', 'target', 'policy'], validate='many_to_one', suffixes=('', '_reference'))
    data = data.merge(fixed, on=['reference', 'target'], validate='many_to_one')
    assert len(data) == len(raw)
    data['output'] = data.status.eq('completed').astype(int)
    for m in ['f1', 'identity_pct']:
        data['delta_'+m] = (data[m]-data[m+'_reference']).where(data.output.eq(1))
    pair = data.groupby(['method', 'reference', 'target', 'divergence', 'depth'], as_index=False).agg(
        baseline_identity_fixed=('baseline_identity_fixed', 'first'), delta_f1=('delta_f1', 'mean'),
        delta_identity_pct=('delta_identity_pct', 'mean'), completed=('output', 'sum'), attempted=('output', 'size'))
    assert len(pair) == 8*870*8 and pair.attempted.eq(3).all()
    pair.to_csv(a.output/'continuous_identity_pairs.csv', index=False)
    plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9,
                         'xtick.labelsize': 8, 'ytick.labelsize': 8, 'pdf.fonttype': 42})
    xmin = 5*np.floor(pair.baseline_identity_fixed.min()/5)
    fig, axes = plt.subplots(2, 4, figsize=(8.5, 5.2), sharex=True, sharey=True)
    for ax, method, label, color in zip(axes.flat, METHODS, NAMES, COLORS):
        d = pair[pair.method.eq(method)&pair.depth.eq(8)]
        ok = d[d.completed.gt(0)]
        ax.scatter(ok.baseline_identity_fixed, ok.delta_identity_pct, s=4, alpha=.35, color=color, rasterized=True)
        ax.axhline(0, color='#444444', linewidth=.7, linestyle='--')
        ax.set_title(f'{label}\npairs: {len(ok)}/870\noutputs: {d.completed.sum()}/2610')
        ax.set_xlim(xmin, 100)
        ax.set_ylim(-100, 40)
        ax.spines[['top', 'right']].set_visible(False)
        ax.grid(axis='y', alpha=.15, linewidth=.5)
    for ax in axes[-1]:
        ax.set_xlabel('Reference identity (%)')
    for ax in axes[:, 0]:
        ax.set_ylabel('Identity gain (pp)')
    fig.tight_layout(pad=.8)
    fig.savefig(a.output/'fig_continuous_identity.pdf')
    fig.savefig(a.output/'fig_continuous_identity.png', dpi=160)
    plt.close(fig)
    with PdfPages(a.output/'S2_Fig.pdf') as pdf:
        for method, label, color in zip(METHODS, NAMES, COLORS):
            fig, axes = plt.subplots(3, 4, figsize=(10.5, 7.2), sharex=True, sharey='row')
            for col, depth in enumerate([1, 2, 4, 8]):
                d = pair[pair.method.eq(method)&pair.depth.eq(depth)]
                ok = d[d.completed.gt(0)]
                for row, (metric, ylim) in enumerate([('delta_f1', (-1, .35)), ('delta_identity_pct', (-100, 40))]):
                    axes[row, col].scatter(ok.baseline_identity_fixed, ok[metric], color=color, s=5, alpha=.35, rasterized=True)
                    axes[row, col].axhline(0, color='#444444', linewidth=.7, linestyle='--')
                    axes[row, col].set_ylim(*ylim)
                axes[2, col].scatter(d.baseline_identity_fixed, d.completed/3, color=color, s=5, alpha=.35, rasterized=True)
                axes[2, col].set_ylim(-.05, 1.05)
                axes[2, col].set_yticks([0, 1/3, 2/3, 1], ['0/3','1/3','2/3','3/3'])
                axes[0, col].set_title(f'{depth}X: {len(ok)}/870 pairs\n{d.completed.sum()}/2610 outputs')
                axes[2, col].set_xlabel('Reference identity (%)')
            for ax in axes.flat:
                ax.set_xlim(xmin, 100)
                ax.spines[['top', 'right']].set_visible(False)
                ax.grid(axis='y', alpha=.15, linewidth=.5)
            axes[0,0].set_ylabel('F1 gain')
            axes[1,0].set_ylabel('Identity gain (pp)')
            axes[2,0].set_ylabel('Outputs / attempts')
            fig.suptitle(label+' — continuous reference identity', fontsize=12)
            fig.text(.5, .01, 'One point per ordered pair; gains average completed replicates only. No output is shown only in the bottom row.\nFixed-orientation reference identity on every x axis; method-matched scoring policy for gains. Reused species are dependent.', ha='center', fontsize=8)
            fig.tight_layout(rect=(0,.055,1,.96))
            pdf.savefig(fig)
            plt.close(fig)
    # Descriptive bins provide inspectable values, not fitted operating cutoffs.
    pair['identity_bin'] = pd.cut(pair.baseline_identity_fixed, np.arange(xmin, 105, 5), include_lowest=True)
    bins = pair.groupby(['method', 'depth', 'identity_bin'], observed=True).agg(
        pairs=('reference', 'size'), completed=('completed','sum'), attempted=('attempted','sum'),
        median_delta_f1=('delta_f1','median'), median_delta_identity_pct=('delta_identity_pct','median')).reset_index()
    bins.to_csv(a.output/'continuous_identity_bins.csv', index=False)
    receipt = {'inputs_sha256': {str(p):sha(p) for p in raw_paths+[baseline_path]}, 'rows':len(data),
        'pair_rows':len(pair), 'pairs':870, 'predictor':'fixed-orientation unchanged-reference identity',
        'gain':'completed-job mean difference from matching-policy unchanged reference',
        'uncertainty':'descriptive only; no independence, confidence intervals, fitted threshold or significance claim',
        'outputs_sha256':{p.name:sha(p) for p in a.output.iterdir() if p.is_file() and p.name!='continuous_identity_receipt.json'}}
    (a.output/'continuous_identity_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({'rows':len(data), 'pair_rows':len(pair), 'status':'complete'}))

if __name__ == '__main__':
    main()

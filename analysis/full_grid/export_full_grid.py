"""Derive integrated manuscript evidence from the accepted ten-method grid."""
import argparse
import hashlib
import importlib.util
import json
import os
import shutil
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from figure_style import apply_style, COLORS as METHOD_COLORS, method_style

os.environ.setdefault('MPLCONFIGDIR', '/tmp/genome-full-grid-matplotlib')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

PAPER = Path(__file__).resolve().parents[2]
METHODS = ['CIRR', 'CIRR-Hybrid', 'SRSC', 'Pilon', 'MIA', 'MITObim',
           'Nucleoveq', 'ARC', 'NOVOPlasty', 'GetOrganelle']
TIERS = ['same-genus', 'same-family', 'same-order', 'different-order']
TITLES = ['Same genus', 'Same family', 'Same order', 'Different order']
KEYS = ['reference', 'target', 'depth', 'replicate']
COLORS = [METHOD_COLORS[method] for method in METHODS]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--evidence', type=Path, required=True)
    parser.add_argument('--skip-workbook', action='store_true')
    args = parser.parse_args()
    source = args.evidence / 'main-grid-10-methods.jsonl.gz'
    summary_path = args.evidence / 'full-grid-summary.json'
    accepted = json.loads(summary_path.read_text())
    assert accepted['status'] == 'complete' and accepted['rows'] == 208800
    assert sha(source) == accepted['source_sha256']['combined_results']
    data = pd.read_json(source, lines=True)
    assert len(data) == 208800 and not data.duplicated(['method', *KEYS]).any()
    assert set(data.method) == set(METHODS) and data.method.value_counts().eq(20880).all()
    data['output'] = data.status.eq('completed')
    ok = data[data.output].copy()
    assert np.allclose(ok.f1, 2*ok.c_theta/(2*ok.c_theta + ok.w_theta + ok.u_t), atol=1e-10, rtol=0)
    assert np.allclose(ok.identity_pct, 100*ok.c_theta/(ok.theta_len + ok.u_t), atol=1e-7, rtol=0)
    assert data.loc[~data.output, ['f1', 'identity_pct', 'precision', 'recall']].isna().all().all()
    compact = Path(__file__).parent / 'accepted-20261104'
    compact.mkdir(exist_ok=True)
    out = PAPER / 'full-grid-accepted'
    out.mkdir(exist_ok=True)
    spec = importlib.util.spec_from_file_location('manuscript_helpers', PAPER / 'analysis/panel30_refresh/prepare_manuscript.py')
    helpers = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helpers)
    baseline = pd.read_csv(PAPER / 'analysis/panel30_refresh/accepted-20261102/reference_baseline.csv')
    tiers = data[['reference', 'target', 'divergence']].drop_duplicates()
    baseline = baseline.merge(tiers, on=['reference', 'target'], validate='many_to_one')
    data['policy'] = np.where(data.method.isin(['CIRR', 'CIRR-Hybrid', 'SRSC']), 'fixed', 'normalized')
    baseline_fields = ['reference', 'target', 'policy', 'f1', 'identity_pct', 'c_theta', 'w_theta', 'u_t']
    joined = data.merge(baseline[baseline_fields], on=['reference', 'target', 'policy'],
                        suffixes=('', '_reference'), validate='many_to_one')
    assert len(joined) == len(data)
    for metric in ['f1', 'identity_pct', 'c_theta', 'w_theta', 'u_t']:
        joined['delta_' + metric] = (joined[metric] - joined[metric + '_reference']).where(joined.output)
    grouped = data.groupby(['method', 'divergence', 'depth'])
    cells = grouped.agg(attempted=('output', 'size'), outputs=('output', 'sum'),
                        f1=('f1', 'mean'), identity_pct=('identity_pct', 'mean')).reset_index()
    cells.to_csv(compact / 'tier_depth.csv', index=False)
    overall = data.groupby('method').agg(attempted=('output', 'size'), outputs=('output', 'sum'),
                                        f1=('f1', 'mean'), identity_pct=('identity_pct', 'mean')).reset_index()
    overall.to_csv(compact / 'overall.csv', index=False)
    data[data.method.eq('ARC')].to_csv(compact / 'ARC_full_grid.csv.gz', index=False, compression='gzip')
    main_body, carry_body, paired_body, pair_rows, deletion_rows = [], [], [], [], []
    for tier, title in zip(TIERS, TITLES):
        n_pairs = len(tiers[tiers.divergence.eq(tier)])
        main_body.append(r'\multicolumn{8}{l}{\textbf{' + title + f': {n_pairs} ordered pairs' + r'}} \\')
        for method in METHODS:
            g = cells[cells.method.eq(method) & cells.divergence.eq(tier)]
            values = []
            for depth in [1, 8]:
                row = g[g.depth.eq(depth)].iloc[0]
                values += [helpers.fmt(row.f1), helpers.fmt(row.identity_pct, 1), str(int(row.outputs))]
            values.append(f'{g.outputs.sum()}/{g.attempted.sum()}')
            main_body.append(method + ' & ' + ' & '.join(values) + r' \\')
        main_body.append(r'\addlinespace[3pt]')
        carry_body.append(r'\multicolumn{6}{l}{\textbf{' + title + r'}} \\')
        refs = []
        for policy in ['fixed', 'normalized']:
            b = baseline[baseline.divergence.eq(tier) & baseline.policy.eq(policy)]
            refs.append(f'{policy}: {b.f1.mean():.4f}/{b.identity_pct.mean():.1f}' + r'\%')
        carry_body.append(r'\multicolumn{6}{l}{Reference F1/identity: ' + '; '.join(refs) + r'} \\')
        for method in METHODS[:8]:
            g = joined[joined.method.eq(method) & joined.divergence.eq(tier) & joined.depth.eq(8)]
            means = g[['delta_' + m for m in ['f1', 'identity_pct', 'c_theta', 'w_theta', 'u_t']]].mean()
            values = [f'{v:+.{p}f}' if pd.notna(v) else '--' for v, p in zip(means, [4, 2, 0, 0, 0])]
            carry_body.append(method + ' & ' + ' & '.join(values) + r' \\')
        carry_body.append(r'\addlinespace[3pt]')
        paired_body.append(r'\multicolumn{5}{l}{\textbf{' + title + r'}} \\')
        hybrid = data[data.method.eq('CIRR-Hybrid') & data.divergence.eq(tier)]
        for comparator in ['CIRR', 'Pilon', 'MIA', 'Nucleoveq', 'ARC', 'MITObim']:
            comparison = data[data.method.eq(comparator) & data.divergence.eq(tier)]
            pairs = hybrid.merge(comparison, on=KEYS, suffixes=('_h', '_c'), validate='one_to_one')
            pairs = pairs[pairs.output_h & pairs.output_c].copy()
            for metric in ['f1', 'identity_pct']:
                pairs['delta_' + metric] = pairs[metric + '_h'] - pairs[metric + '_c']
            means = pairs.groupby(['reference', 'target'])[['delta_f1', 'delta_identity_pct']].mean()
            species = sorted(set(pairs.reference) | set(pairs.target))
            values = []
            for metric, places in [('f1', 4), ('identity_pct', 2)]:
                mean = means['delta_' + metric].mean()
                deletions = []
                for species_name in species:
                    mask = (means.index.get_level_values(0) != species_name) & (means.index.get_level_values(1) != species_name)
                    v = means.loc[mask, 'delta_' + metric].mean()
                    if pd.notna(v):
                        deletions.append(v)
                        deletion_rows.append(dict(divergence=tier, comparator=comparator, metric=metric,
                                                  omitted_species=species_name, mean_difference=v))
                lo, hi = (min(deletions), max(deletions)) if deletions else (np.nan, np.nan)
                pair_rows.append(dict(divergence=tier, comparator=comparator, metric=metric,
                                      mean_difference=mean, loso_min=lo, loso_max=hi,
                                      paired_jobs=len(pairs), ordered_pairs=len(means), species=len(species)))
                values.append(f'{mean:+.{places}f} [{lo:+.{places}f}, {hi:+.{places}f}]' if pd.notna(mean) else '--')
            paired_body.append(comparator + ' & ' + ' & '.join(values) + f' & {len(pairs):,} & {len(species)}' + r' \\')
        paired_body.append(r'\addlinespace[3pt]')
    helpers.table(out / 'panel30_main.tex', 'lrrrrrrr', [
        r' & \multicolumn{3}{c}{1X} & \multicolumn{3}{c}{8X} & 1--8X \\',
        r'\cmidrule(lr){2-4}\cmidrule(lr){5-7}',
        r'Method & F1 & Id. (\%) & $n$ & F1 & Id. (\%) & $n$ & Outputs/attempts \\'], main_body)
    helpers.table(out / 'panel30_carryover.tex', 'lrrrrr', [
        r'Method & $\Delta F1$ & $\Delta$Id. (pp) & $\Delta c_\Theta$ & $\Delta m_\Theta$ & $\Delta u_\Theta$ \\'], carry_body)
    helpers.table(out / 'panel30_paired.tex', 'lllrr', [
        r'Comparator & $\Delta F1$ [LOSO min, max] & $\Delta$Id. (pp) [LOSO min, max] & Paired jobs & Species \\'], paired_body)
    paired = pd.DataFrame(pair_rows)
    deletions = pd.DataFrame(deletion_rows)
    paired.to_csv(compact / 'paired_species.csv', index=False)
    deletions.to_csv(compact / 'species_deletions.csv', index=False)
    ok['target_len'] = ok.c_theta + ok.w_theta + ok.u_t
    assert ok.groupby('target').target_len.nunique().eq(1).all()
    ok['target_correct_pct'] = 100*ok.c_theta/ok.target_len
    ok['missing_pct'] = 100*ok.u_t/ok.target_len
    ok['excess_pct'] = 100*(ok.theta_len-ok.c_theta-ok.w_theta)/ok.target_len
    ok['length_ratio'] = ok.theta_len/ok.target_len
    assert ok.excess_pct.ge(0).all()
    composition = ok[ok.depth.eq(8)].groupby('method').agg(
        outputs=('output', 'sum'), identity_pct=('identity_pct', 'mean'),
        target_correct_pct=('target_correct_pct', 'mean'), missing_pct=('missing_pct', 'mean'),
        excess_pct=('excess_pct', 'mean'), length_ratio=('length_ratio', 'mean')).reindex(METHODS)
    composition.to_csv(compact / 'composition_8x.csv')
    composition_metrics = ['target_correct_pct', 'missing_pct', 'excess_pct', 'length_ratio']
    composition_tiers = cells.merge(
        ok.groupby(['method', 'divergence', 'depth'])[composition_metrics].mean().reset_index(),
        on=['method', 'divergence', 'depth'], how='left', validate='one_to_one')
    composition_tiers.to_csv(compact / 'composition_tier_depth.csv', index=False)
    lines = [r'\begin{tabular}{@{}lrrrrrr@{}}', r'\toprule',
             r'Method & $n$ & Id. & Correct & Missing & Excess & Length \\',
             r'& & (\%) & (\%) & (\%) & (\%) & ratio \\', r'\midrule']
    for method, row in composition.iterrows():
        lines.append(' & '.join([method, str(int(row.outputs)),
                     *[f'{row[m]:.2f}' for m in ['identity_pct', 'target_correct_pct', 'missing_pct', 'excess_pct']],
                     f'{row.length_ratio:.3f}']) + r' \\')
    (out / 'output_composition_8x.tex').write_text('\n'.join(lines + [r'\bottomrule', r'\end{tabular}']) + '\n')
    plot_figures(data, cells, joined, baseline, compact)
    for stem in ['S1_Fig', 'S2_Fig']:
        destination = PAPER / f'supporting/{stem}.pdf'
        historical = PAPER / f'provenance/{stem}-before-ten-method-grid.pdf'
        if not historical.exists():
            shutil.copy2(destination, historical)
        shutil.copy2(PAPER / f'supporting/{stem}_Full_Grid.pdf', destination)
    nuc = overall.set_index('method').loc['Nucleoveq']
    arc = overall.set_index('method').loc['ARC']
    hybrid = overall.set_index('method').loc['CIRR-Hybrid']
    nuc_paired = paired[paired.comparator.eq('Nucleoveq') & paired.metric.eq('f1')]
    assert nuc_paired.loso_min.gt(0).all()
    macros = {
        'FullGridPrimaryFinding': f'Hybrid returned all 20,880 outputs and had the highest panel-weighted mean F1 ({hybrid.f1:.4f}) and identity ({hybrid.identity_pct:.2f}\\%).',
        'FullGridDivergenceFinding': 'Nucleoveq led pooled F1 at the 1X stress boundary, the 2X means were nearly tied, and Hybrid led from 3X through 8X.',
        'FullGridAvailabilityFinding': f'Nucleoveq returned all 20,880 outputs; ARC returned {int(arc.outputs):,}/20,880, with conditional F1 {arc.f1:.4f}.',
        'FullGridPairedFinding': 'Hybrid minus Nucleoveq mean paired F1 remained positive after each species deletion within all four divergence tiers.',
        'FullGridRetainedOutputs': f'{132920+int(nuc.outputs)+int(arc.outputs):,}',
    }
    (out / 'results.tex').write_text('\n'.join('\\newcommand{\\' + k + '}{' + v + '}' for k, v in macros.items()) + '\n')
    # Failure-zero values are utility summaries, never substituted for conditional accuracy.
    utility = data.assign(f1_failure_zero=data.f1.fillna(0)).groupby(['method', 'divergence', 'depth']).agg(
        f1_failure_zero=('f1_failure_zero', 'mean'), outputs=('output', 'sum'), attempted=('output', 'size')).reset_index()
    utility.to_csv(compact / 'failure_zero.csv', index=False)
    helper_sheets = {
        'README': pd.DataFrame([
            ['Scope', '208800 accepted outcomes; ten methods, 870 ordered pairs, depths 1--8X, three replicates.'],
            ['Missing outputs', 'Conditional accuracy remains blank. Failure-zero F1 is a separate availability-aware utility.'],
            ['Pairing', 'Hybrid minus comparator on exact shared-output keys; average within ordered pairs, then across pairs.'],
            ['Species deletion', 'Remove each species in either role; descriptive sensitivity ranges, not confidence intervals.'],
            ['Composition', 'T=c_theta+w_theta+u_t; correct=100*c_theta/T; missing=100*u_t/T; excess=100*(theta_len-c_theta-w_theta)/T; length ratio=theta_len/T.'],
            ['ARC recovery', '62 unrecorded i9 keys and 15 keys with corrupted artifacts completed on P8; original attempts retained.'],
            ['Archive', 'These new executions postdate benchmark v1.5.0; archived release is unchanged.'],
        ], columns=['Item', 'Description']),
        'jobs': data, 'tier_depth': cells, 'overall': overall,
        'paired_species': paired, 'species_deletions': deletions,
        'failure_zero': utility, 'composition_8X': composition.reset_index(),
        'composition_tier_depth': composition_tiers,
    }
    if not args.skip_workbook:
        helpers.workbook(PAPER / 'supporting/S12_Table.xlsx', helper_sheets)
    paths = [source, summary_path, Path(__file__), PAPER / 'supporting/S12_Table.xlsx',
             PAPER / 'analysis/panel30_refresh/accepted-20261102/reference_baseline.csv',
             *out.glob('*.tex'), *PAPER.glob('assets/full_grid_*.pdf'),
             PAPER / 'supporting/S1_Fig.pdf', PAPER / 'supporting/S2_Fig.pdf']
    write_json(compact / 'export-acceptance.json', dict(
        status='passed', rows=len(data), methods=10, completed_outputs=int(data.output.sum()),
        metric_arithmetic='all completed rows checked', unique_method_keys=True,
        input_hashes={str(p): sha(p) for p in paths}, macros=macros,
    ))
    print(overall.to_string(index=False), flush=True)


def plot_figures(data, cells, joined, baseline, compact):
    apply_style()
    styles = {method: {k: v for k, v in method_style(method).items() if k not in ['linewidth', 'markersize']} for method in METHODS}
    def save(fig, name):
        fig.savefig(PAPER / f'assets/full_grid_{name}.pdf')
        fig.savefig(PAPER / f'assets/full_grid_{name}.png', dpi=170)
        plt.close(fig)
    fig, axes = plt.subplots(2, 4, figsize=(7.15, 3.7), sharex=True, sharey='row')
    fig.subplots_adjust(left=.07, right=.99, top=.91, bottom=.25, wspace=.15, hspace=.25)
    for i, (tier, title) in enumerate(zip(TIERS, TITLES)):
        for j, metric in enumerate(['f1', 'identity_pct']):
            ax = axes[j, i]
            for method in METHODS:
                g = cells[cells.method.eq(method) & cells.divergence.eq(tier)].sort_values('depth')
                ax.plot(g.depth, g[metric], label=method, **styles[method], lw=.9, ms=2.5)
            b = baseline[baseline.divergence.eq(tier) & baseline.policy.eq('fixed')]
            ax.axhline(b[metric].mean(), color='#666666', ls='--', lw=.7, label='Reference (fixed)')
            ax.set_ylim((0, 1.02) if metric == 'f1' else (0, 102))
            ax.set_xticks([1, 2, 4, 6, 8]); ax.set_xlim(.8, 8.2)
            ax.grid(axis='y', alpha=.2); ax.spines[['top', 'right']].set_visible(False)
            if j == 0: ax.set_title(title)
            if i == 0: ax.set_ylabel('F1' if j == 0 else 'Identity (%)')
    fig.supxlabel('Mitochondrial depth (X)', y=.15, fontsize=8)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='lower center', ncol=6,
               fontsize=7, frameon=False, columnspacing=.8, handlelength=1.5)
    save(fig, 'depth')
    fig, axes = plt.subplots(1, 2, figsize=(7.15, 2.85))
    fig.subplots_adjust(left=.08, right=.99, top=.91, bottom=.32, wspace=.23)
    for method in METHODS:
        group = data[data.method.eq(method)]
        vals = [100*group.groupby('depth').output.mean(), group[group.output].groupby('depth').identity_pct.mean()]
        for ax, values in zip(axes, vals):
            ax.plot(values.index, values, label=method, **styles[method], lw=1, ms=3)
    for ax in axes:
        ax.set_xticks([1, 2, 4, 6, 8]); ax.set_xlim(.8, 8.2)
        ax.set_xlabel('Mitochondrial depth (X)'); ax.grid(axis='y', alpha=.2)
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set_ylim(-2, 102); axes[0].set_ylabel('Outputs / attempted jobs (%)')
    axes[1].set_ylim(-2, 102); axes[1].set_ylabel('Identity conditional on output (%)')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=5, frameon=False, fontsize=7)
    save(fig, 'output')
    fixed = baseline[baseline.policy.eq('fixed')][['reference', 'target', 'identity_pct']].rename(columns={'identity_pct': 'baseline_identity_fixed'})
    joined = joined.merge(fixed, on=['reference', 'target'], validate='many_to_one')
    pairs = joined.groupby(['method', 'reference', 'target', 'divergence', 'depth']).agg(
        baseline_identity_fixed=('baseline_identity_fixed', 'first'),
        delta_f1=('delta_f1', 'mean'), delta_identity_pct=('delta_identity_pct', 'mean'),
        outputs=('output', 'sum')).reset_index()
    pairs.to_csv(compact / 'continuous_identity_pairs.csv', index=False)
    fig, axes = plt.subplots(2, 5, figsize=(7.15, 3.7), sharex=True, sharey=True)
    for ax, method, color in zip(axes.flat, METHODS, COLORS):
        g = pairs[pairs.method.eq(method) & pairs.depth.eq(8)]
        valid = g[g.outputs.gt(0)]
        ax.scatter(valid.baseline_identity_fixed, valid.delta_identity_pct, s=3, alpha=.3, color=color, rasterized=True)
        ax.axhline(0, color='#444444', ls='--', lw=.6)
        ax.set_title(f'{method}\npairs: {len(valid)}/870\noutputs: {g.outputs.sum()}/2610', fontsize=7)
        ax.set_ylim(-100, 40); ax.set_xlim(60, 100)
        ax.set_yticks([-100, -50, 0, 25], ['−100', '−50', '0', '+25'])
        ax.spines[['top', 'right']].set_visible(False); ax.grid(axis='y', alpha=.15)
    fig.supxlabel('Reference identity (%)', fontsize=8)
    for ax in axes[:, 0]: ax.set_ylabel('Identity gain (pp)')
    fig.tight_layout(pad=.6)
    save(fig, 'identity')
    species = sorted(data.target.unique())
    with PdfPages(PAPER / 'supporting/S1_Fig_Full_Grid.pdf') as pdf:
        for method in METHODS:
            group = data[data.method.eq(method) & data.depth.eq(8)]
            matrix = group.groupby(['reference', 'target']).f1.mean().unstack().reindex(index=species, columns=species)
            fig, ax = plt.subplots(figsize=(10, 10))
            im = ax.imshow(matrix, vmin=0, vmax=1, cmap='viridis')
            ax.set_xticks(range(30), species, rotation=90, fontsize=7)
            ax.set_yticks(range(30), species, fontsize=7)
            ax.set_xlabel('Target'); ax.set_ylabel('Reference')
            ax.set_title(f'{method}: conditional mean F1 at 8X; {int(group.output.sum())}/2610 outputs\nWhite cells: no scoreable output or diagonal')
            fig.colorbar(im, ax=ax, shrink=.7); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    with PdfPages(PAPER / 'supporting/S2_Fig_Full_Grid.pdf') as pdf:
        for depth in range(1, 9):
            for metric, label, limits in [('delta_f1', 'F1 gain', (-1, .3)),
                                           ('delta_identity_pct', 'Identity gain (pp)', (-100, 40))]:
                fig, axes = plt.subplots(2, 5, figsize=(10, 5), sharex=True, sharey=True)
                for ax, method, color in zip(axes.flat, METHODS, COLORS):
                    group = pairs[pairs.method.eq(method) & pairs.depth.eq(depth)]
                    valid = group[group.outputs.gt(0)]
                    ax.scatter(valid.baseline_identity_fixed, valid[metric], s=4, color=color, alpha=.3)
                    ax.axhline(0, ls='--', color='#444444', lw=.6)
                    ax.set_title(f'{method}: {len(valid)}/870 pairs\n{group.outputs.sum()}/2610 outputs')
                    ax.set_xlim(60, 100); ax.set_ylim(*limits)
                fig.supxlabel('Reference identity (%)'); fig.supylabel(label)
                fig.suptitle(f'Accepted ten-method grid: {depth}X'); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)


if __name__ == '__main__':
    main()

# CMC final models: retain stored insulin-user values; adjust age/sex/BMI and six drug indicators.
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# Used by manuscript/response entries: Fig06CEFG
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
"""Fig. 6 C/E/F/G plot and model entry point.
Uses current qobs unless --csv is explicitly supplied.
Reconstructed from manuscript methods and supplied figure; baseline audit included.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from patsy import dmatrix, build_design_matrices

METRICS = ['HOMA_IR', 'Matsuda', 'HOMA_B', 'IGI', 'DI', 'CPI']
TITLES = ['HOMA-IR', 'Matsuda index', 'HOMA-B', 'IGI', 'DI', 'CPI']
PATHS = {'C': 'mapped_Pseudotime', 'E': 'branch_eug_pt_norm',
         'F': 'branch_highCV_pt_norm', 'G': 'branch_lowCV_pt_norm'}
# Tick intervals reconstructed from the supplied panels.
Y_STEPS = {'C': [5, 5, 100, 1, 5, .1], 'F': [5, 2.5, 100, 1, 5, .1]}


def fit_one(data, metric, pt):
    return fit_trend(data, metric, pt)


def analyze(data):
    from common.cmc_policy import apply_homa_policy
    data,_ = apply_homa_policy(data)
    fits, rows = {}, []
    for panel, pt in PATHS.items():
        for metric in METRICS:
            fit = fit_one(data, metric, pt)
            fits[panel, metric] = fit
            rows.append({'panel': panel, 'metric': metric, 'pseudotime_column': pt,
                         'n': fit['n'], 'P': fit['P'], 'BH_q': np.nan, 'status':fit['status'], 'covariates':';'.join(fit['covariates']),
                         'family_size': 6 if panel == 'C' else 18})
    stats = pd.DataFrame(rows)
    for mask in [stats.panel.eq('C'), stats.panel.isin(['E', 'F', 'G'])]:
        stats.loc[mask, 'BH_q'] = adjusted_bh(stats.loc[mask, 'P'])
    return fits, stats


def fmt(p):
    return '=NE' if not np.isfinite(p) else '<0.001' if p < .001 else f'={p:.3f}'


def plot_panel(panel, fits, stats, out):
    with plt.rc_context({'font.family': 'DejaVu Sans', 'font.size': 8,
                         'axes.titlesize': 9, 'axes.linewidth': 1.8,
                         'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none'}):
        fig, axes = plt.subplots(1, 6, figsize=(13.5, 3.0))
        fig.subplots_adjust(left=.055, right=.985, bottom=.20, top=.69, wspace=.51)
        fig.text(.006, .945, panel, fontsize=12, fontweight='bold')
        fig.text(.5, .035, 'Mapped pseudotime' if panel == 'C' else
                 'Normalized pathway pseudotime', ha='center', fontsize=9)
        for j, (ax, metric, title) in enumerate(zip(axes, METRICS, TITLES)):
            f = fits[panel, metric]
            d, c = f['data'], f['curve']
            row = stats.loc[stats.panel.eq(panel) & stats.metric.eq(metric)].iloc[0]
            ax.scatter(d.pt, d.y, s=2, color='#777777', alpha=.55,
                       linewidths=0, rasterized=True, zorder=1)
            ax.fill_between(c.pseudotime, c.ci_low, c.ci_high,
                            color='#EF5350', alpha=.20, linewidth=0, zorder=2)
            ax.plot(c.pseudotime, c['mean'], color='#E52420', lw=3.5, zorder=3)
            ax.set_title(title, pad=22)
            ax.text(.5, 1.045, f"P{fmt(row.P)}; q{fmt(row.BH_q)}",
                    transform=ax.transAxes, ha='center', va='bottom', fontsize=8)
            ax.text(.01, 1.005, f'n={int(row.n)}', transform=ax.transAxes,
                    ha='left', va='top', fontsize=8)
            ax.spines[['top', 'right']].set_visible(False)
            ax.tick_params(direction='out', length=3, width=1.2, pad=3)
            ax.grid(False)
            if panel == 'C':
                ax.set_xlim(-.10, max(3.6, d.pt.max() + .08))
                ax.set_xticks([0, 1, 2, 3])
            else:
                ax.set_xlim(-.035, 1.035)
                ax.set_xticks(np.linspace(0, 1, 6))
                ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
            # Include every observed point and the complete CI, including negative HOMA-B.
            lo = np.nanmin([d.y.min(), c['mean'].min(), c.ci_low.min()]) # FIG6_INCLUDE_MEAN_LIMITS_V1
            hi = np.nanmax([d.y.max(), c['mean'].max(), c.ci_high.max()])
            span = max(hi-lo, .01)
            ax.set_ylim(lo - .04*span, hi + .08*span)
            if panel in Y_STEPS:
                ax.yaxis.set_major_locator(MultipleLocator(Y_STEPS[panel][j]))
            # E/G use automatic ticks until the final source style is available.
            if metric == 'HOMA_B' and lo < 0:
                ax.set_ylim(min(-110, lo - .04*span), hi + .08*span)
        for ext in ['pdf', 'svg', 'png', 'tiff']:
            kw = dict(dpi=600 if ext == 'tiff' else 300, facecolor='white')
            if ext == 'tiff':
                kw['pil_kwargs'] = {'compression': 'tiff_lzw'}
            cgm_savefig(fig,out / f'Fig6{panel}_current.{ext}', **kw)
        plt.show()
        plt.close(fig)


def run(source, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    data = source.copy(deep=True)
    required = ['ID', 'FBS', 'insulin 0', 'Age', 'Sex', 'BMI', *METRICS, *PATHS.values()]
    missing = sorted(set(required) - set(data.columns))
    if missing:
        raise KeyError(f'Missing columns: {missing}')
    keys = data.ID.astype('string').str.strip().str.replace(r'\.0$', '', regex=True)
    if keys.isna().any() or keys.eq('').any() or keys.duplicated().any():
        raise ValueError('ID must be nonmissing and unique')
    if len(data) != 832:
        raise ValueError(f'Expected current CMC n=832, received {len(data)}')
    for col in set(required) - {'ID', 'Sex'}:
        data[col] = pd.to_numeric(data[col], errors='raise').replace([np.inf, -np.inf], np.nan)
    data['Sex'] = data.Sex.astype('string').str.strip().replace('', pd.NA)
    # Use the supplied values/missingness; do not reconstruct excluded HOMA-B.
    fits, stats = analyze(data)
    stats.to_csv(out / 'Fig6_statistics_current.csv', index=False)
    data.to_csv(out / 'qobs_Fig6_analysis_input.csv', index=False)
    for (panel, metric), fit in fits.items():
        fit['curve'].to_csv(out / f'Fig6{panel}_{metric}_curve.csv', index=False)
    for panel in ['C', 'F']:
        plot_panel(panel, fits, stats, out)
    print('Saved:', out)
    print('E/G were recalculated for the 18-test BH family; review their updated q values.')
    return data, stats


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--csv', default=None)
    parser.add_argument('--out', default='results/Fig6_metabolic')
    args = parser.parse_args()
    if args.csv:
        source = pd.read_csv(args.csv)
    elif 'qobs' in globals():
        source = qobs
    else:
        raise NameError('Load current qobs, then use %run -i, or supply --csv PATH.')
    qobs_fig6, fig6_statistics = run(source, args.out)

# Used by manuscript/response entries: Fig01B
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig01B | REF eight raw metrics / Tukey boxplots
# Response: No verified counterpart
# Shared execution group: Fig01B (same run may contain DIFFERENT panels)
# Input keys: ref
# Edit / trace: session.trace("Fig01B")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig01B: REF eight raw metrics / Tukey boxplots
원본 셀: [229]
필요 입력: ['ref']
상태: source_available


실행: Workbench의 session.run("Fig01B")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

# ============================================================
# [07-ALT-RAW-BOX-WHIS-IQR] REF Fig1B boxplot
#
# Final boxplot:
#   2) whis = 1.5 × IQR, standard Tukey boxplot
#
# No manual y-axis clipping.
# Outlier points are hidden.
# Statistics are calculated using full raw data.
#
# Input:
#   robs_plot
#   cgm_plot_cols_raw
#   cluster2_order_raw
#   cluster2_color_map_raw
#   FIGDIR
#
# Output:
#   REF_cluster_cgm_box_whis1p5IQR_FIG1B_RAW_ALT.pdf/tiff
# ============================================================

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from pathlib import Path
from scipy import stats
from statsmodels.stats.multitest import multipletests

# ------------------------------------------------------------
# Illustrator-friendly PDF export
# ------------------------------------------------------------
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["text.usetex"] = False

FIGDIR = Path(FIGDIR)
FIGDIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# Input objects
# ------------------------------------------------------------
df_plot = robs_plot.copy()
cluster_col = "clinical_cluster"
features = list(cgm_plot_cols_raw)
order = list(cluster2_order_raw)
palette = cluster2_color_map_raw

# ------------------------------------------------------------
# Title map
# ------------------------------------------------------------
raw_title_map = {
    "TITR": "TITR",
    "TIR": "TIR",
    "70_to_180": "TIR",
    "TAR": "TAR",
    "above_180": "TAR",
    "HBGI": "HBGI",
    "hbgi": "HBGI",
    "TBR": "TBR",
    "below_70": "TBR",
    "LBGI": "LBGI",
    "lbgi": "LBGI",
    "CV": "CV",
    "cv_glu": "CV",
    "MAGE": "MAGE",
    "mage": "MAGE",
}

if "cgm_title_map" in globals():
    for k, v in cgm_title_map.items():
        raw_title_map.setdefault(k, v)

def _feature_label(f):
    return raw_title_map.get(f, f)

# ------------------------------------------------------------
# Clean dataframe
# ------------------------------------------------------------
df_plot[cluster_col] = df_plot[cluster_col].astype(str)
df_plot = df_plot[df_plot[cluster_col].isin(order)].copy()

df_plot[cluster_col] = pd.Categorical(
    df_plot[cluster_col],
    categories=order,
    ordered=True
)

for f in features:
    df_plot[f] = pd.to_numeric(df_plot[f], errors="coerce")

print("Plot dataframe:", df_plot.shape)
print(df_plot[cluster_col].value_counts().reindex(order))

# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------
def _format_p(p, prefix="FDR"):
    if pd.isna(p):
        return f"{prefix}=NA"
    if p < 0.001:
        return f"{prefix}<0.001"
    return f"{prefix}={p:.3f}"


def _save_pdf_tiff_show(fig, prefix):
    pdf_path = FIGDIR / f"{prefix}.pdf"
    tiff_path = FIGDIR / f"{prefix}.tiff"

    cgm_savefig(fig,pdf_path, bbox_inches="tight")
    cgm_savefig(fig,tiff_path, dpi=600, bbox_inches="tight")
    plt.show()

    print(f"Saved PDF : {pdf_path}")
    print(f"Saved TIFF: {tiff_path}")


def _kruskal_fdr(df, features):
    raw_p = []

    for f in features:
        tmp = df[[cluster_col, f]].copy()
        tmp[f] = pd.to_numeric(tmp[f], errors="coerce")
        tmp = tmp.dropna(subset=[cluster_col, f])

        groups = [
            tmp.loc[tmp[cluster_col] == g, f].dropna().values
            for g in order
        ]
        groups = [x for x in groups if len(x) > 0]

        if len(groups) >= 2:
            try:
                p = stats.kruskal(*groups).pvalue
            except Exception:
                p = np.nan
        else:
            p = np.nan

        raw_p.append(p)

    raw_p = np.array(raw_p, dtype=float)
    fdr = np.full_like(raw_p, np.nan, dtype=float)

    valid = ~np.isnan(raw_p)
    if valid.sum() > 0:
        fdr[valid] = multipletests(raw_p[valid], method="fdr_bh")[1]

    return dict(zip(features, raw_p)), dict(zip(features, fdr))


# ------------------------------------------------------------
# Statistics using FULL raw data
# ------------------------------------------------------------
_, fdr_dict = _kruskal_fdr(df_plot, features)

# ------------------------------------------------------------
# Main plotting function
# ------------------------------------------------------------
def plot_box_whis_iqr(
    df,
    whis_value=1.5,
    prefix=None,
    title=None,
):
    whis_label = str(whis_value).replace(".", "p")

    if prefix is None:
        prefix = f"REF_cluster_cgm_box_whis{whis_label}IQR_FIG1B_RAW_ALT"

    if title is None:
        title = f"Raw CGM metrics across glycemic phenotypes: whiskers within {whis_value}×IQR"

    ncols = 4
    nrows = int(np.ceil(len(features) / ncols))

    fig, axes = plt.subplots(nrows, ncols, figsize=(16, 7.6))
    axes = np.array(axes).reshape(-1)

    positions = np.arange(1, len(order) + 1)

    for i, f in enumerate(features):
        ax = axes[i]

        data = [
            df.loc[df[cluster_col] == g, f].dropna().values
            for g in order
        ]

        bp = ax.boxplot(
            data,
            positions=positions,
            widths=0.62,
            patch_artist=True,
            showfliers=False,
            whis=whis_value,
            medianprops=dict(color="black", linewidth=2.2),
            boxprops=dict(linewidth=1.2),
            whiskerprops=dict(linewidth=1.1),
            capprops=dict(linewidth=1.1),
        )

        for patch, g in zip(bp["boxes"], order):
            patch.set_facecolor(palette.get(g, "gray"))
            patch.set_alpha(0.78)
            patch.set_edgecolor("black")

        ax.set_title(_feature_label(f), fontsize=20)
        ax.set_xticks(positions)
        ax.set_xticklabels(order, rotation=90, fontsize=13)
        ax.tick_params(axis="y", labelsize=13)

        ax.grid(axis="y", alpha=0.30, linewidth=0.8)
        ax.set_axisbelow(True)

        ax.text(
            0.98,
            0.94,
            _format_p(fdr_dict.get(f, np.nan), prefix="FDR"),
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=13
        )

        # bottom row only x labels
        row = i // ncols
        if row != nrows - 1:
            ax.set_xticklabels([])
            ax.set_xlabel("")
        else:
            ax.set_xlabel(cluster_col, fontsize=17)

    for j in range(len(features), len(axes)):
        axes[j].axis("off")

    fig.suptitle(
        title,
        fontsize=22,
        y=1.02
    )

    fig.text(
        0.01,
        -0.015,
        f"Boxplots show median and interquartile range. Whiskers extend to the most extreme values "
        f"within {whis_value}×IQR from the quartiles. Outlier points are not displayed. "
        f"Statistical testing was performed using the full raw dataset.",
        ha="left",
        va="top",
        fontsize=10
    )

    plt.tight_layout()

    _save_pdf_tiff_show(fig, prefix)


# ------------------------------------------------------------
# Final 1.5 x IQR version
# ------------------------------------------------------------

plot_box_whis_iqr(
    df=df_plot,
    whis_value=1.5,
    prefix="REF_cluster_cgm_box_whis1p5IQR_FIG1B_RAW_ALT",
    title="Raw CGM metrics across glycemic phenotypes: whiskers within 1.5×IQR"
)

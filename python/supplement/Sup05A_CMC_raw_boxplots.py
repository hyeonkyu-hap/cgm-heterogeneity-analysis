from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# Used by manuscript/response entries: Sup05A
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup05A | CMC raw CGM boxplots
# Response: No verified counterpart
# Shared execution group: Sup05A (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("Sup05A")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Sup05A: CMC raw CGM boxplots
원본 셀: [223]
필요 입력: ['cmc']
상태: source_available
원본 FigS3A는 현재 Sup5A.

실행: Workbench의 session.run("Sup05A")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

# ============================================================
# Fig. S3A: CMC raw CGM boxplot
# 1.5×IQR whisker, outlier points hidden
# Light line version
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

# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------
def _format_p(p, prefix="FDR"):
    if pd.isna(p):
        return f"{prefix}=NA"
    if p < 0.001:
        return f"{prefix}<0.001"
    return f"{prefix}={p:.3f}"


def _kruskal_fdr_by_features(df,cluster_col,features,order):
    p=[group_test(df,f,cluster_col,order).pvalue for f in features]
    return dict(zip(features,p)),dict(zip(features,adjusted_bh(p)))


def plot_box_by_cluster_iqr_light(
    df,
    cluster_col,
    features,
    order,
    palette,
    figdir,
    prefix,
    ncols=4,
    rotation=90,
    whis=1.5,
    add_stats=True,
    show_xlabel_only_bottom=True,
    show_xtick_only_bottom=True,
    figsize=None,
    title_fs=20,
    label_fs=17,
    tick_fs=13,
    p_fs=13,
    box_alpha=0.78,
    line_color="#6A6A6A",
    median_color="#4D4D4D",
    grid_alpha=0.18,
    suptitle=None,
):
    figdir = Path(figdir)
    figdir.mkdir(parents=True, exist_ok=True)

    plot_df = df.copy()

    # --------------------------------------------------------
    # Clean
    # --------------------------------------------------------
    plot_df[cluster_col] = plot_df[cluster_col].astype(str)
    plot_df = plot_df.loc[plot_df[cluster_col].isin(order)].copy()

    plot_df[cluster_col] = pd.Categorical(
        plot_df[cluster_col],
        categories=order,
        ordered=True
    )

    for f in features:
        plot_df[f] = pd.to_numeric(plot_df[f], errors="coerce")

    print("Plot dataframe:", plot_df.shape)
    print(plot_df[cluster_col].value_counts().reindex(order))

    # --------------------------------------------------------
    # Feature labels
    # --------------------------------------------------------
    title_map = {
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
            title_map.setdefault(k, v)

    def _feature_label(f):
        return title_map.get(f, f)

    # EHH는 데이터 값은 그대로 두고, 표시만 EHHR로 바꾸고 싶을 때
    display_label_map = {
        "EHH": "EHHR"
    }
    xtick_labels = [display_label_map.get(x, x) for x in order]

    # --------------------------------------------------------
    # Stats using full raw data
    # --------------------------------------------------------
    if add_stats:
        _, fdr_dict = _kruskal_fdr_by_features(
            plot_df,
            cluster_col=cluster_col,
            features=features,
            order=order
        )
    else:
        fdr_dict = {f: np.nan for f in features}

    # --------------------------------------------------------
    # Layout
    # --------------------------------------------------------
    n_features = len(features)
    nrows = int(np.ceil(n_features / ncols))

    if figsize is None:
        figsize = (16, 7.6)

    fig, axes = plt.subplots(nrows, ncols, figsize=figsize)
    axes = np.array(axes).reshape(-1)

    positions = np.arange(1, len(order) + 1)

    # --------------------------------------------------------
    # Plot each feature
    # --------------------------------------------------------
    for i, f in enumerate(features):
        ax = axes[i]

        data = [
            plot_df.loc[plot_df[cluster_col] == g, f].dropna().values
            for g in order
        ]

        bp = ax.boxplot(
            data,
            positions=positions,
            widths=0.62,
            patch_artist=True,
            showfliers=False,
            whis=whis,
            medianprops=dict(color=median_color, linewidth=1.6),
            boxprops=dict(color=line_color, linewidth=0.85),
            whiskerprops=dict(color=line_color, linewidth=0.85),
            capprops=dict(color=line_color, linewidth=0.85),
        )

        for patch, g in zip(bp["boxes"], order):
            patch.set_facecolor(palette.get(g, "gray"))
            patch.set_alpha(box_alpha)
            patch.set_edgecolor(line_color)
            patch.set_linewidth(0.85)

        # 혹시 matplotlib 버전에 따라 boxprops color가 덮이지 않는 경우 대비
        for element in ["whiskers", "caps"]:
            for item in bp[element]:
                item.set_color(line_color)
                item.set_linewidth(0.85)

        for item in bp["medians"]:
            item.set_color(median_color)
            item.set_linewidth(1.6)

        ax.set_title(_feature_label(f), fontsize=title_fs)
        ax.set_xticks(positions)
        ax.set_xticklabels(xtick_labels, rotation=rotation, fontsize=tick_fs)
        ax.tick_params(axis="y", labelsize=tick_fs)

        # 모든 축/테두리 선도 연하게
        for spine in ax.spines.values():
            spine.set_color("#9A9A9A")
            spine.set_linewidth(0.75)

        ax.tick_params(
            axis="both",
            which="both",
            color="#8A8A8A",
            width=0.75,
            labelcolor="black"
        )

        ax.grid(axis="y", alpha=grid_alpha, linewidth=0.65)
        ax.set_axisbelow(True)

        if add_stats:
            ax.text(
                0.98,
                0.94,
                _format_p(fdr_dict.get(f, np.nan), prefix="FDR"),
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=p_fs,
                color="#4D4D4D"
            )

        row = i // ncols

        if show_xtick_only_bottom and row != nrows - 1:
            ax.set_xticklabels([])

        if show_xlabel_only_bottom:
            if row != nrows - 1:
                ax.set_xlabel("")
            else:
                ax.set_xlabel(cluster_col, fontsize=label_fs)
        else:
            ax.set_xlabel(cluster_col, fontsize=label_fs)

    for j in range(n_features, len(axes)):
        axes[j].axis("off")

    if suptitle is not None:
        fig.suptitle(
            suptitle,
            fontsize=22,
            y=1.02
        )

    fig.text(
        0.01,
        -0.015,
        f"Boxplots show median and interquartile range. Whiskers extend to the most extreme values "
        f"within {whis}×IQR from the quartiles. Outlier points are not displayed. "
        f"Statistical testing was performed using the full raw dataset.",
        ha="left",
        va="top",
        fontsize=10,
        color="#4D4D4D"
    )

    plt.tight_layout()

    pdf_path = figdir / f"{prefix}.pdf"
    tiff_path = figdir / f"{prefix}.tiff"

    cgm_savefig(fig,pdf_path, bbox_inches="tight")
    cgm_savefig(fig,tiff_path, dpi=600, bbox_inches="tight")

    plt.show()

    print(f"Saved PDF : {pdf_path}")
    print(f"Saved TIFF: {tiff_path}")

    return fig, axes


# ------------------------------------------------------------
# Fig. S3A: CMC raw CGM boxplot, 1.5×IQR, light lines
# ------------------------------------------------------------
plot_box_by_cluster_iqr_light(
    df=qobs_plot,
    cluster_col="mapped_clinical_cluster",
    features=cgm_plot_cols_raw,
    order=cluster2_order,
    palette=cluster2_color_map,
    figdir=FIGDIR,
    prefix=f"{PATIENT_NAME_TOTAL}_FINAL_cluster2_cgm_box_whis1p5IQR_FIGS3A_RAW",
    ncols=4,
    rotation=90,
    whis=1.5,
    show_xlabel_only_bottom=True,
    show_xtick_only_bottom=True,
    add_stats=True,
    title_fs=20,
    label_fs=17,
    tick_fs=13,
    p_fs=13,
    box_alpha=0.78,
    line_color="#6A6A6A",
    median_color="#4D4D4D",
    grid_alpha=0.18,
    suptitle=None
)

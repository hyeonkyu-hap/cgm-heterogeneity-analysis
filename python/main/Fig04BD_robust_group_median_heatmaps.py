from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# Used by manuscript/response entries: Fig04BD
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig04BD | Metabolic and body-composition robust heatmaps
# Response: No verified counterpart
# Shared execution group: Fig04BD (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("Fig04BD")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig04BD: Metabolic and body-composition robust heatmaps
원본 셀: [208]
필요 입력: ['cmc']
상태: source_available
(각 군 중앙값−5군 중앙값의 중앙값)/5군 중앙값 IQR; 각 군 동일 가중치; IQR=0 fallback 원본 유지.

실행: Workbench의 session.run("Fig04BD")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path
from scipy.stats import kruskal
from statsmodels.stats.multitest import multipletests
from IPython.display import display

# 원본 cell208의 기본 색상 정의. 아래 실제 호출은 coolwarm을 명시합니다.
MUTED_CGM_CMAP = LinearSegmentedColormap.from_list(
    "muted_blue_white_red", ["#5A78A8", "#F2F2F2", "#C96A5B"], N=256)

def _ensure_path(p):
    p = Path(p)
    p.mkdir(parents=True, exist_ok=True)
    return p

def format_heatmap_value(val):
    if pd.isna(val):
        return ""
    val = float(val)

    if abs(val) >= 100:
        return f"{val:.0f}"
    elif abs(val) >= 10:
        return f"{val:.1f}"
    elif abs(val) >= 1:
        return f"{val:.2f}"
    else:
        return f"{val:.3f}"

def _save_pdf_tiff(fig, figdir, prefix):
    figdir = _ensure_path(figdir)
    pdf_path = figdir / f"{prefix}.pdf"
    tiff_path = figdir / f"{prefix}.tiff"

    cgm_savefig(fig,
        pdf_path,
        bbox_inches="tight",
        facecolor="white",
        transparent=False
    )
    cgm_savefig(fig,
        tiff_path,
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        pil_kwargs={"compression": "tiff_lzw"}
    )

    print("Saved:")
    print(pdf_path)
    print(tiff_path)

def _robust_z_by_feature(x):
    """
    Feature-wise robust z-score:
    z = (x - median) / IQR
    """
    x = pd.Series(x).astype(float)
    med = np.nanmedian(x)
    q75 = np.nanpercentile(x, 75)
    q25 = np.nanpercentile(x, 25)
    iqr = q75 - q25

    if iqr == 0 or np.isnan(iqr):
        sd = np.nanstd(x)
        if sd == 0 or np.isnan(sd):
            return x * np.nan
        return (x - np.nanmean(x)) / sd

    return (x - med) / iqr

def plot_cluster_feature_heatmap(
    df,
    cluster_col,
    features,
    order,
    figdir,
    prefix,
    title="Cluster-wise feature heatmap",
    title_map=None,
    cmap=MUTED_CGM_CMAP,
    center=0,
    vlim=2.0,
    figsize=None,
    annotate=True,
    stat=True
):
    plot_df = df.copy()
    plot_df[cluster_col] = plot_df[cluster_col].astype(str)

    features = [f for f in features if f in plot_df.columns]
    if len(features) == 0:
        raise ValueError("No valid features found.")

    order = [
        str(g) for g in order
        if str(g) in plot_df[cluster_col].dropna().astype(str).unique()
    ]
    if len(order) == 0:
        raise ValueError("No valid cluster order found.")

    for f in features:
        plot_df[f] = pd.to_numeric(plot_df[f], errors="coerce")

    med_mat = (
        plot_df
        .groupby(cluster_col)[features]
        .median()
        .reindex(order)
    )

    z_mat = med_mat.copy()
    for f in features:
        z_mat[f] = _robust_z_by_feature(med_mat[f])

    heat = z_mat.T

    if title_map is None:
        title_map = {}

    row_labels = [title_map.get(f, f) for f in heat.index]

    stat_rows = []
    if stat:
        tests=[group_test(plot_df,f,cluster_col,order) for f in features]
        raw_pvals=[t.pvalue for t in tests]
        qvals=adjusted_bh(raw_pvals)
        stat_rows = pd.DataFrame({
            "feature": features,
            "label": [title_map.get(f, f) for f in features],
            "adjusted_P": raw_pvals,
            "model_n":[t.n for t in tests], "status":[t.status for t in tests],
            "BH_FDR_q": qvals,
        })

    if figsize is None:
        figsize = (1 * len(order) + 1.8, 0.38 * len(features) + 1.8)

    fig, ax = plt.subplots(figsize=figsize)
    # Heatmap cells must not inherit grid lines from a previous scatter/violin.
    ax.grid(False)

    im = ax.imshow(
        heat.values,
        aspect="auto",
        cmap=cmap,
        vmin=-vlim,
        vmax=vlim
    )

    ax.set_xticks(np.arange(len(order)))
    ax.set_xticklabels(order, rotation=90)

    ax.set_yticks(np.arange(len(row_labels)))
    ax.set_yticklabels(row_labels)

    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.set_xlabel("Clinical cluster")
    ax.set_ylabel("Feature")

    if annotate:
        for i, f in enumerate(features):
            for j, g in enumerate(order):
                val = med_mat.loc[g, f]
                txt = format_heatmap_value(val)

                ax.text(
                    j, i, txt,
                    ha="center",
                    va="center",
                    fontsize=6.5,
                    color="black"
                )

    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("Feature-wise robust z-score\n(group median)", fontsize=8)

    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    fig.tight_layout()

    _save_pdf_tiff(fig, figdir, prefix)

    plt.show()
    plt.close(fig)

    if stat:
        stat_path = Path(figdir) / f"{prefix}_adjusted_BH_FDR.csv"
        stat_rows.to_csv(stat_path, index=False)
        print("Stats saved:", stat_path)
        display(stat_rows)

    return med_mat, z_mat, stat_rows

plot_df=qobs.copy()
df_for_violin=qobs.copy()
group_col="mapped_clinical_cluster"
inbody_features=["bodywater","musclemass","fatmass","fatpercent","vfa"]
title_map_integrated = (
    title_map_emr.copy()
    if "title_map_emr" in globals()
    else {}
)

title_map_integrated.update({
    "FBS": "Fasting glucose",
    "HbA1c": "HbA1c (%)",
    "TG": "Triglycerides",
    "TC": "Total cholesterol",
    "HDL": "HDL cholesterol",
    "LDL": "LDL cholesterol",
    "SysBP": "Systolic BP",
    "DiaBP": "Diastolic BP",
    "AST": "AST",
    "ALT": "ALT",
    "Medication_Count": "DM medication number",
    "DM_Duration": "DM duration",

    "HOMA_IR": "HOMA-IR",
    "Matsuda": "Matsuda index",
    "HOMA_B": "HOMA-B",
    "IGI": "IGI",
    "DI": "DI",
    "CPI": "CPI",

    "BMI": "BMI",
    "musclemass": "Muscle mass",
    "bodywater": "Body water",
    "fatmass": "Fat mass",
    "fatpercent": "Body fat (%)",
    "vfa": "VFA",
})

# ============================================================
# 1) Heatmap replacement
# ============================================================

# [12-InBody-5] InBody heatmap by cluster
inbody_features_heatmap = [
    c for c in inbody_features
    if c in qobs.columns
]

if len(inbody_features_heatmap) == 0:
    inbody_features_heatmap = [
        c for c in ["vfa", "fatpercent", "fatmass", "bodywater", "musclemass", "BMI"]
        if c in plot_df.columns
    ]

inbody_med_mat, inbody_z_mat, inbody_heatmap_stats = plot_cluster_feature_heatmap(
    df=plot_df,
    cluster_col=group_col,
    features=inbody_features_heatmap,
    order=cluster2_order,
    figdir=FIGDIR,
    prefix=f"{PATIENT_NAME_TOTAL}_FINAL_cluster2_inbody_heatmap_FIG4D",
    title="Body composition profiles across CGM-derived glycemic clusters",
    title_map=title_map_integrated,
    cmap="coolwarm",
    vlim=2.0,
    annotate=True
)

# [12-9B] beta-cell function heatmap by cluster
patient_beta_features = [
    c for c in [
        "HOMA_IR",
        "Matsuda",
        "HOMA_B",
        "IGI",
        "DI",
        "CPI",
    ]
    if c in df_for_violin.columns
]

beta_med_mat, beta_z_mat, beta_heatmap_stats = plot_cluster_feature_heatmap(
    df=df_for_violin,
    cluster_col=group_col,
    features=patient_beta_features,
    order=cluster2_order,
    figdir=FIGDIR,
    prefix=f"{PATIENT_NAME_TOTAL}_FINAL_clinical_cluster_beta_heatmap_FIG4B",
    title="β-cell function and insulin sensitivity across CGM-derived glycemic clusters",
    title_map=title_map_integrated,
    cmap="coolwarm",
    vlim=2.0,
    annotate=True
)


# ============================================================


# 원단위 중앙값과 색상 수치를 함께 남깁니다.
for name, med, z in [("Fig04B", beta_med_mat, beta_z_mat), ("Fig04D", inbody_med_mat, inbody_z_mat)]:
    med.to_csv(FIGDIR / f"{name}_group_medians.csv")
    z.to_csv(FIGDIR / f"{name}_color_scores.csv")
# 위 helper의 진단용 BH family는 6/5개입니다. S7/S5 통계에는 사용하지 않습니다.

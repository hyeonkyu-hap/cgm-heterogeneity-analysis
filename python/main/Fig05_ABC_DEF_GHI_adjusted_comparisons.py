from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# Used by manuscript/response entries: Fig05
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig05 | Adjusted pairwise phenotype comparisons A–I
# Response: 3-2
# Shared execution group: Fig05 (same run may contain DIFFERENT panels)
# Input keys: cmc
# Edit / trace: session.trace("Fig05")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: Response03_02
"""Fig05: Adjusted pairwise phenotype comparisons A–I
원본 셀: [267, 268, 269, 270, 271, 272]
필요 입력: ['cmc']
상태: source_available
원본 주석 Figure4/E–M은 현재 Fig5/A–I. 3 family×18 tests, bootstrap5000. 기존 검정/그림함수 유지.

실행: Workbench의 session.run("Fig05")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

# ============================================================
# Reviewer 3-2
# Age, sex, BMI-adjusted analyses for Figure 4
# ============================================================

from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

import statsmodels.api as sm

from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore", category=FutureWarning)

# ------------------------------------------------------------
# Input check
# ------------------------------------------------------------
if "qobs" not in globals():
    raise NameError("qobs가 없습니다. qobs 생성 셀을 먼저 실행하세요.")

# 결과 저장 폴더
FIG4_REVIEWER_DIR = Path(FIGDIR) / "Reviewer_3_2_Figure4_adjusted"
FIG4_REVIEWER_DIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# Group column
# ------------------------------------------------------------
if "mapped_clinical_cluster" in qobs.columns:
    GROUP_COL = "mapped_clinical_cluster"
elif "clinical_cluster" in qobs.columns:
    GROUP_COL = "clinical_cluster"
else:
    raise KeyError(
        "qobs에 mapped_clinical_cluster 또는 clinical_cluster가 없습니다."
    )

fig4_df = qobs.copy()

# EHH와 EHHR 표기 통일
fig4_df[GROUP_COL] = (
    fig4_df[GROUP_COL]
    .astype(str)
    .replace({
        "EHH": "EHHR",
        "nan": np.nan,
        "None": np.nan,
    })
)

# ------------------------------------------------------------
# Contrasts
# ------------------------------------------------------------
CONTRASTS = {
    "SE_vs_EHHR": ("SE", "EHHR"),
    "SE_vs_MH": ("SE", "MH"),
    "HHV_vs_HLV": ("HHV", "HLV"),
}

# ------------------------------------------------------------
# Outcome families
# ------------------------------------------------------------
CLINICAL_FEATURES = [
    "Medication_Count",
    "LDL",
    "FBS",
    "HbA1c",
    "TG",
    "ALT",
]

BETA_FEATURES = [
    "HOMA_IR",
    "Matsuda",
    "HOMA_B",
    "IGI",
    "DI",
    "CPI",
]

BODY_FEATURES = [
    "BMI",
    "musclemass",
    "bodywater",
    "fatmass",
    "fatpercent",
    "vfa",
]

FEATURE_FAMILIES = {
    "Clinical/metabolic": CLINICAL_FEATURES,
    "Beta-cell function": BETA_FEATURES,
    "Body composition": BODY_FEATURES,
}

FEATURE_LABELS = {
    "Medication_Count": "DM medication number",
    "LDL": "LDL cholesterol",
    "FBS": "Fasting glucose",
    "HbA1c": "HbA1c",
    "TG": "Triglycerides",
    "ALT": "ALT",

    "HOMA_IR": "HOMA-IR",
    "Matsuda": "Matsuda index",
    "HOMA_B": "HOMA-B",
    "IGI": "IGI",
    "DI": "Disposition index",
    "CPI": "C-peptide index",

    "BMI": "BMI",
    "musclemass": "Muscle mass",
    "bodywater": "Body water",
    "fatmass": "Fat mass",
    "fatpercent": "Body fat (%)",
    "vfa": "Visceral fat area",
}

CLUSTER_COLORS = dict(CGM_PHENOTYPE_COLORS)

# ------------------------------------------------------------
# Required columns
# ------------------------------------------------------------
required_columns = (
    [GROUP_COL, "Age", "Sex", "BMI"]
    + CLINICAL_FEATURES
    + BETA_FEATURES
    + BODY_FEATURES
)

missing_columns = [
    col for col in required_columns
    if col not in fig4_df.columns
]

if missing_columns:
    raise KeyError(
        f"qobs에 다음 열이 없습니다: {missing_columns}"
    )

# 숫자형 변환
numeric_columns = list(dict.fromkeys(
    ["Age", "BMI"]
    + CLINICAL_FEATURES
    + BETA_FEATURES
    + BODY_FEATURES
))

for col in numeric_columns:
    fig4_df[col] = pd.to_numeric(
        fig4_df[col],
        errors="coerce",
    )

fig4_df = fig4_df.replace(
    [np.inf, -np.inf],
    np.nan,
)

print("Group column:", GROUP_COL)
print("\nCluster counts:")
print(fig4_df[GROUP_COL].value_counts(dropna=False))

print("\nOutput directory:")
print(FIG4_REVIEWER_DIR)

# ============================================================
# Statistical functions
# ============================================================

def format_p(value):
    """P 또는 q 값을 논문용 문자열로 변환."""
    if pd.isna(value):
        return "=NA"
    if value < 0.001:
        return "<0.001"
    return f"={value:.3f}"


def bootstrap_median_difference(
    x1,
    x2,
    n_boot=5000,
    seed=1234,
):
    """
    Raw median difference:
    median(group2) - median(group1)
    """

    x1 = np.asarray(x1, dtype=float)
    x2 = np.asarray(x2, dtype=float)

    x1 = x1[np.isfinite(x1)]
    x2 = x2[np.isfinite(x2)]

    if len(x1) < 2 or len(x2) < 2:
        return np.nan, np.nan, np.nan

    observed = (
        np.median(x2)
        - np.median(x1)
    )

    rng = np.random.default_rng(seed)
    boot_effects = np.empty(n_boot)

    for i in range(n_boot):
        boot_x1 = rng.choice(
            x1,
            size=len(x1),
            replace=True,
        )
        boot_x2 = rng.choice(
            x2,
            size=len(x2),
            replace=True,
        )

        boot_effects[i] = (
            np.median(boot_x2)
            - np.median(boot_x1)
        )

    ci_low, ci_high = np.percentile(
        boot_effects,
        [2.5, 97.5],
    )

    return observed, ci_low, ci_high


def make_adjusted_design_matrix(data, group_col, group1, group2, outcome):
    return pair_design(data,group_col,group1,group2,outcome)


def fit_rank_adjusted_model(data, group_col, group1, group2, outcome):
    return adjusted_pair(data,group_col,group1,group2,outcome)


def fit_poisson_adjusted_model(data, group_col, group1, group2, outcome):
    return adjusted_pair(data,group_col,group1,group2,outcome)

# ============================================================
# Run all Figure 4 adjusted analyses
# ============================================================

results = []

bootstrap_seed = 1000

for family_name, outcomes in FEATURE_FAMILIES.items():

    for contrast_name, (group1, group2) in CONTRASTS.items():

        for outcome in outcomes:

            print(
                f"Running: {family_name} | "
                f"{contrast_name} | {outcome}"
            )

            raw_sub = fig4_df.loc[
                fig4_df[GROUP_COL].astype(str).isin(
                    [group1, group2]
                ),
                [GROUP_COL, outcome],
            ].copy()

            raw_sub[outcome] = pd.to_numeric(
                raw_sub[outcome],
                errors="coerce",
            )
            raw_sub = raw_sub.dropna()

            x1 = raw_sub.loc[
                raw_sub[GROUP_COL].astype(str)
                == group1,
                outcome,
            ].to_numpy(dtype=float)

            x2 = raw_sub.loc[
                raw_sub[GROUP_COL].astype(str)
                == group2,
                outcome,
            ].to_numpy(dtype=float)

            raw_effect, raw_ci_low, raw_ci_high = (
                bootstrap_median_difference(
                    x1=x1,
                    x2=x2,
                    n_boot=5000,
                    seed=bootstrap_seed,
                )
            )

            bootstrap_seed += 1

            try:
                if outcome == "Medication_Count":
                    adjusted_result = (
                        fit_poisson_adjusted_model(
                            data=fig4_df,
                            group_col=GROUP_COL,
                            group1=group1,
                            group2=group2,
                            outcome=outcome,
                        )
                    )
                else:
                    adjusted_result = (
                        fit_rank_adjusted_model(
                            data=fig4_df,
                            group_col=GROUP_COL,
                            group1=group1,
                            group2=group2,
                            outcome=outcome,
                        )
                    )

                result_row = {
                    "family": family_name,
                    "contrast": contrast_name,
                    "group1": group1,
                    "group2": group2,
                    "outcome": outcome,
                    "n_group1_raw": len(x1),
                    "n_group2_raw": len(x2),
                    "median_group1": (
                        np.median(x1)
                        if len(x1) > 0
                        else np.nan
                    ),
                    "median_group2": (
                        np.median(x2)
                        if len(x2) > 0
                        else np.nan
                    ),
                    "raw_median_difference": raw_effect,
                    "raw_median_ci_low": raw_ci_low,
                    "raw_median_ci_high": raw_ci_high,
                    **adjusted_result,
                }

            except Exception as error:
                print(
                    f"  WARNING: {outcome} 분석 실패: {error}"
                )

                result_row = {
                    "family": family_name,
                    "contrast": contrast_name,
                    "group1": group1,
                    "group2": group2,
                    "outcome": outcome,
                    "n_group1_raw": len(x1),
                    "n_group2_raw": len(x2),
                    "median_group1": (
                        np.median(x1)
                        if len(x1) > 0
                        else np.nan
                    ),
                    "median_group2": (
                        np.median(x2)
                        if len(x2) > 0
                        else np.nan
                    ),
                    "raw_median_difference": raw_effect,
                    "raw_median_ci_low": raw_ci_low,
                    "raw_median_ci_high": raw_ci_high,
                    "model": np.nan,
                    "effect_measure": np.nan,
                    "adjusted_effect": np.nan,
                    "adjusted_se": np.nan,
                    "adjusted_ci_low": np.nan,
                    "adjusted_ci_high": np.nan,
                    "adjusted_p": np.nan,
                    "n": np.nan,
                    "covariates": np.nan,
                }

            results.append(result_row)

fig4_stats = pd.DataFrame(results)

# ------------------------------------------------------------
# BH-FDR correction
# 각 family 안의 18개 검정(3 contrasts × 6 outcomes)을 함께 보정
# ------------------------------------------------------------
fig4_stats["BH_FDR_q"] = np.nan

for family_name in FEATURE_FAMILIES:

    family_mask = (
        (fig4_stats["family"] == family_name)
        
    )

    family_pvalues = fig4_stats.loc[
        family_mask,
        "adjusted_p",
    ].to_numpy(dtype=float)

    if len(family_pvalues) > 0:
        q_values = adjusted_bh(family_pvalues)

        fig4_stats.loc[
            family_mask,
            "BH_FDR_q",
        ] = q_values

# 유의성 표시
fig4_stats["significant_FDR"] = (
    fig4_stats["BH_FDR_q"] < 0.05
)

# 저장
stats_csv_path = (
    FIG4_REVIEWER_DIR
    / "Reviewer_3_2_Figure4_adjusted_statistics.csv"
)

fig4_stats.to_csv(
    stats_csv_path,
    index=False,
    encoding="utf-8-sig",
)

display_columns = [
    "family",
    "contrast",
    "outcome",
    "n",
    "covariates",
    "adjusted_effect",
    "adjusted_ci_low",
    "adjusted_ci_high",
    "adjusted_p",
    "BH_FDR_q",
]

display(
    fig4_stats[display_columns]
    .sort_values([
        "family",
        "contrast",
        "outcome",
    ])
)

print(f"Saved statistics: {stats_csv_path}")

# ============================================================
# Gardner-Altman-style clinical estimation plots
#
# E: SE vs EHHR
# H: SE vs MH
# K: HHV vs HLV
#
# Left: raw observations and medians
# Right: raw median difference and bootstrap 95% CI
# Text: adjusted P and BH-FDR q
# ============================================================

def plot_clinical_gardner_grid(
    data,
    stats_df,
    contrast_name,
    figdir,
    prefix,
):
    group1, group2 = CONTRASTS[contrast_name]

    fig = plt.figure(
        figsize=(15, 8.5)
    )

    # COMPACT_ESTIMATION_PAIR_V1
    fig._cgm_estimation_pairs = []

    outer = fig.add_gridspec(
        nrows=2,
        ncols=3,
        wspace=0.48,
        hspace=0.50,
    )

    rng = np.random.default_rng(1234)

    for i, outcome in enumerate(CLINICAL_FEATURES):

        row = i // 3
        col = i % 3

        inner = outer[row, col].subgridspec(
            nrows=1,
            ncols=2,
            width_ratios=[3.3, 1.25],
            wspace=0.12,
        )

        ax_raw = fig.add_subplot(
            inner[0, 0]
        )
        ax_effect = fig.add_subplot(
            inner[0, 1]
        )

        fig._cgm_estimation_pairs.append((ax_raw, ax_effect))
        cgm_mark_axes(ax_raw, "distribution")
        cgm_mark_axes(ax_effect, "forest")

        sub = data.loc[
            data[GROUP_COL].astype(str).isin(
                [group1, group2]
            ),
            [GROUP_COL, outcome],
        ].copy()

        sub[outcome] = pd.to_numeric(
            sub[outcome],
            errors="coerce",
        )
        sub = sub.dropna()

        x1 = sub.loc[
            sub[GROUP_COL].astype(str) == group1,
            outcome,
        ].to_numpy(dtype=float)

        x2 = sub.loc[
            sub[GROUP_COL].astype(str) == group2,
            outcome,
        ].to_numpy(dtype=float)

        for xpos, (group, values) in enumerate([
            (group1, x1),
            (group2, x2),
        ]):
            jitter = rng.normal(
                loc=0,
                scale=0.055,
                size=len(values),
            )

            ax_raw.scatter(
                np.repeat(xpos, len(values)) + jitter,
                values,
                s=13,
                alpha=0.35,
                color=CLUSTER_COLORS[group],
                edgecolors="none",
                rasterized=False,
            )

            if len(values) > 0:
                median_value = np.median(values)

                ax_raw.plot(
                    [xpos - 0.18, xpos + 0.18],
                    [median_value, median_value],
                    color="black",
                    linewidth=2.7,
                    zorder=10,
                )

        stat_match = stats_df.loc[
            (stats_df["family"] == "Clinical/metabolic")
            & (stats_df["contrast"] == contrast_name)
            & (stats_df["outcome"] == outcome)
        ]

        if stat_match.empty:
            raise ValueError(
                f"통계 결과 없음: {contrast_name}, {outcome}"
            )

        stat_row = stat_match.iloc[0]

        p_text = format_p(
            float(stat_row["adjusted_p"])
        )
        q_text = format_p(
            float(stat_row["BH_FDR_q"])
        )

        ax_raw.text(
            0.03,
            0.97,
            f"Adjusted P{p_text}\nBH-FDR q{q_text}",
            transform=ax_raw.transAxes,
            ha="left",
            va="top",
            fontsize=8.5,
        )

        ax_raw.set_xticks([0, 1])
        ax_raw.set_xticklabels(
            [group1, group2],
            fontsize=10,
        )
        ax_raw.set_xlabel("")
        ax_raw.set_ylabel(
            FEATURE_LABELS[outcome],
            fontsize=10,
        )
        ax_raw.set_title(
            FEATURE_LABELS[outcome],
            fontsize=12,
            pad=10,
        )
        ax_raw.grid(
            axis="y",
            color="#E5E5E5",
            linewidth=0.7,
        )

        # ----------------------------------------------
        # Raw median difference and bootstrap CI
        # ----------------------------------------------
        raw_effect = float(
            stat_row["raw_median_difference"]
        )
        ci_low = float(
            stat_row["raw_median_ci_low"]
        )
        ci_high = float(
            stat_row["raw_median_ci_high"]
        )

        ax_effect.axhline(
            0,
            color="gray",
            linestyle="-",
            linewidth=1,
        )

        if all(np.isfinite([
            raw_effect,
            ci_low,
            ci_high,
        ])):
            ax_effect.errorbar(
                x=0,
                y=raw_effect,
                yerr=np.array([
                    [raw_effect - ci_low],
                    [ci_high - raw_effect],
                ]),
                fmt="o",
                color="black",
                markersize=5,
                capsize=4,
                linewidth=1.5,
            )

        ax_effect.set_xlim(-0.5, 0.5)
        ax_effect.set_xticks([])
        ax_effect.set_xlabel("")
        ax_effect.set_ylabel(
            f"Median difference\n({group2} − {group1})",
            fontsize=8.5,
        )
        ax_effect.grid(
            axis="y",
            color="#E5E5E5",
            linewidth=0.7,
        )

        for ax in [ax_raw, ax_effect]:
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

    fig.suptitle(
        f"Clinical and metabolic characteristics: "
        f"{group1} vs {group2}",
        fontsize=15,
        y=0.995,
    )

    pdf_path = Path(figdir) / f"{prefix}.pdf"
    tiff_path = Path(figdir) / f"{prefix}.tiff"

    cgm_savefig(fig,
        pdf_path,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(fig,
        tiff_path,
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        pil_kwargs={
            "compression": "tiff_lzw"
        },
    )

    plt.show()
    plt.close(fig)

    print(f"Saved PDF : {pdf_path}")
    print(f"Saved TIFF: {tiff_path}")


for contrast_name in CONTRASTS:

    plot_clinical_gardner_grid(
        data=fig4_df,
        stats_df=fig4_stats,
        contrast_name=contrast_name,
        figdir=FIG4_REVIEWER_DIR,
        prefix=(
            f"Reviewer_3_2_{contrast_name}_"
            "clinical_Gardner_all6"
        ),
    )

# ============================================================
# Violin + box plots
#
# F: SE vs EHHR
# I: SE vs MH
# L: HHV vs HLV
# ============================================================

def plot_beta_violin_grid(
    data,
    stats_df,
    contrast_name,
    figdir,
    prefix,
):
    group1, group2 = CONTRASTS[contrast_name]

    fig, axes = plt.subplots(
        nrows=2,
        ncols=3,
        figsize=(3*CGM_STYLE["violin"]["panel_width"], 2*CGM_STYLE["violin"]["panel_height"]),
        constrained_layout=True,
    )

    axes = axes.flatten()

    for ax, outcome in zip(
        axes,
        BETA_FEATURES,
    ):
        sub = data.loc[
            data[GROUP_COL].astype(str).isin(
                [group1, group2]
            ),
            [GROUP_COL, outcome],
        ].copy()

        sub[outcome] = pd.to_numeric(
            sub[outcome],
            errors="coerce",
        )
        sub = sub.dropna()

        cgm_draw_violin(ax, sub, GROUP_COL, outcome, [group1, group2], CLUSTER_COLORS)

        stat_match = stats_df.loc[
            (stats_df["family"] == "Beta-cell function")
            & (stats_df["contrast"] == contrast_name)
            & (stats_df["outcome"] == outcome)
        ]

        if stat_match.empty:
            raise ValueError(
                f"통계 결과 없음: {contrast_name}, {outcome}"
            )

        stat_row = stat_match.iloc[0]

        p_text = format_p(
            float(stat_row["adjusted_p"])
        )
        q_text = format_p(
            float(stat_row["BH_FDR_q"])
        )

        ax.text(
            0.50,
            0.98,
            f"Adjusted P{p_text}\nBH-FDR q{q_text}",
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=9,
        )

        ax.set_title(
            FEATURE_LABELS[outcome],
            fontsize=12,
            pad=32,
        )
        ax.set_xlabel("")
        ax.set_ylabel(
            FEATURE_LABELS[outcome],
            fontsize=10,
        )
        ax.tick_params(
            axis="x",
            labelsize=10,
        )
        ax.tick_params(
            axis="y",
            labelsize=9,
        )
        ax.grid(
            axis="y",
            color="#E5E5E5",
            linewidth=0.7,
        )

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle(
        f"β-cell function and insulin sensitivity: "
        f"{group1} vs {group2}",
        fontsize=15,
        y=1.035,
    )

    pdf_path = Path(figdir) / f"{prefix}.pdf"
    tiff_path = Path(figdir) / f"{prefix}.tiff"

    cgm_savefig(fig,
        pdf_path,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(fig,
        tiff_path,
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        pil_kwargs={
            "compression": "tiff_lzw"
        },
    )

    plt.show()
    plt.close(fig)

    print(f"Saved PDF : {pdf_path}")
    print(f"Saved TIFF: {tiff_path}")


for contrast_name in CONTRASTS:

    plot_beta_violin_grid(
        data=fig4_df,
        stats_df=fig4_stats,
        contrast_name=contrast_name,
        figdir=FIG4_REVIEWER_DIR,
        prefix=(
            f"Reviewer_3_2_{contrast_name}_"
            "beta_violin_adjusted"
        ),
    )

# ============================================================
# Adjusted body-composition forest plots
#
# G: SE vs EHHR
# J: SE vs MH
# M: HHV vs HLV
# ============================================================

# FIG05_TARGETED_FINITE_V2
def plot_body_forest(stats_df, contrast_name, figdir, prefix):
    (group1, group2) = CONTRASTS[contrast_name]
    sub = stats_df.loc[(stats_df['family'] == 'Body composition') & (stats_df['contrast'] == contrast_name) & stats_df['outcome'].isin(BODY_FEATURES)].copy()
    sub['outcome'] = pd.Categorical(sub['outcome'], categories=BODY_FEATURES, ordered=True)
    sub = sub.sort_values('outcome').reset_index(drop=True)
    if len(sub) != len(BODY_FEATURES):
        raise ValueError(f'{contrast_name}: 일부 body-composition 통계가 없습니다.')
    y_positions = np.arange(len(sub))
    effects = sub['adjusted_effect'].to_numpy(dtype=float)
    ci_low = sub['adjusted_ci_low'].to_numpy(dtype=float)
    ci_high = sub['adjusted_ci_high'].to_numpy(dtype=float)
    _cgm_valid = np.isfinite(effects) & np.isfinite(ci_low) & np.isfinite(ci_high) & (ci_low <= effects) & (effects <= ci_high)
    _cgm_lo = float(min(0, ci_low[_cgm_valid].min())) if _cgm_valid.any() else -0.5
    _cgm_hi = float(max(0, ci_high[_cgm_valid].max())) if _cgm_valid.any() else 0.5
    xerr = np.vstack([effects - ci_low, ci_high - effects])
    (fig, ax) = plt.subplots(figsize=(9.5, 5.8))
    cgm_mark_axes(ax, 'forest')
    ax.axvline(0, color='black', linestyle='--', linewidth=1)
    ax.errorbar(effects[_cgm_valid], y_positions[_cgm_valid], xerr=xerr[:, _cgm_valid], fmt='o', color='black', ecolor='black', markersize=6, capsize=4, linewidth=1.5)
    ax.set_yticks(y_positions)
    ax.set_yticklabels([FEATURE_LABELS[str(x)] for x in sub['outcome'].astype(str)])
    ax.invert_yaxis()
    ax.set_xlabel(f'Adjusted rank-standardized difference\n({group2} − {group1})', fontsize=11)
    ax.set_title(f'Body composition: {group1} vs {group2}', fontsize=14, pad=14)
    x_range = _cgm_hi - _cgm_lo
    if not np.isfinite(x_range) or x_range == 0:
        x_range = 1
    left_limit = _cgm_lo - 0.15 * x_range
    right_limit = _cgm_hi + 0.75 * x_range
    ax.set_xlim(left_limit, right_limit)
    for _cgm_y in y_positions[~_cgm_valid]:
        ax.text(0.02, _cgm_y, 'NE', transform=ax.get_yaxis_transform(), va='center')
    if not _cgm_valid.any():
        ax.set_xticks([])
        ax.set_xlabel('Adjusted difference: no estimable confidence intervals')
    text_x = _cgm_hi + 0.15 * x_range
    for (y, (_, row)) in zip(y_positions, sub.iterrows()):
        p_text = format_p(float(row['adjusted_p']))
        q_text = format_p(float(row['BH_FDR_q']))
        ax.text(text_x, y, f'P{p_text}; q{q_text}', ha='left', va='center', fontsize=9)
    ax.grid(axis='x', color='#E5E5E5', linewidth=0.7)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    fig.tight_layout()
    pdf_path = Path(figdir) / f'{prefix}.pdf'
    tiff_path = Path(figdir) / f'{prefix}.tiff'
    cgm_savefig(fig, pdf_path, bbox_inches='tight', facecolor='white', transparent=False)
    cgm_savefig(fig, tiff_path, dpi=600, bbox_inches='tight', facecolor='white', transparent=False, pil_kwargs={'compression': 'tiff_lzw'})
    plt.show()
    plt.close(fig)
    print(f'Saved PDF : {pdf_path}')
    print(f'Saved TIFF: {tiff_path}')


for contrast_name in CONTRASTS:

    plot_body_forest(
        stats_df=fig4_stats,
        contrast_name=contrast_name,
        figdir=FIG4_REVIEWER_DIR,
        prefix=(
            f"Reviewer_3_2_{contrast_name}_"
            "bodycomposition_forest_adjusted"
        ),
    )

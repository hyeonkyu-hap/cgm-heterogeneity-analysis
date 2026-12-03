# Used by manuscript/response entries: Fig05, Response03_02
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 268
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

# %% SOURCE_BLOCK 269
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


def make_adjusted_design_matrix(
    data,
    group_col,
    group1,
    group2,
    outcome,
):
    """
    Pairwise adjusted design matrix.

    일반 outcome:
        outcome ~ group + Age + Sex + BMI

    BMI outcome:
        BMI ~ group + Age + Sex
    """

    covariates = ["Age", "Sex"]

    # BMI 자체가 outcome이면 BMI로 보정하지 않음
    if outcome != "BMI":
        covariates.append("BMI")

    needed_columns = (
        [group_col, outcome]
        + covariates
    )

    model_df = data.loc[
        data[group_col].astype(str).isin(
            [group1, group2]
        ),
        needed_columns,
    ].copy()

    model_df[outcome] = pd.to_numeric(
        model_df[outcome],
        errors="coerce",
    )
    model_df["Age"] = pd.to_numeric(
        model_df["Age"],
        errors="coerce",
    )

    if "BMI" in covariates:
        model_df["BMI"] = pd.to_numeric(
            model_df["BMI"],
            errors="coerce",
        )

    model_df = model_df.replace(
        [np.inf, -np.inf],
        np.nan,
    )
    model_df = model_df.dropna()

    # group2 - group1
    model_df["group2"] = (
        model_df[group_col].astype(str)
        == group2
    ).astype(float)

    # Sex dummy variables
    sex_dummies = pd.get_dummies(
        model_df["Sex"].astype(str),
        prefix="Sex",
        drop_first=True,
        dtype=float,
    )

    design_parts = [
        model_df[["group2", "Age"]].astype(float)
    ]

    if "BMI" in covariates:
        design_parts.append(
            model_df[["BMI"]].astype(float)
        )

    if sex_dummies.shape[1] > 0:
        design_parts.append(sex_dummies)

    X = pd.concat(
        design_parts,
        axis=1,
    )

    X = sm.add_constant(
        X,
        has_constant="add",
    ).astype(float)

    return model_df, X, covariates


def fit_rank_adjusted_model(
    data,
    group_col,
    group1,
    group2,
    outcome,
):
    """
    Rank-standardized OLS with HC3 robust SE.

    Effect:
    adjusted difference in rank-standardized outcome,
    group2 relative to group1.
    """

    model_df, X, covariates = (
        make_adjusted_design_matrix(
            data=data,
            group_col=group_col,
            group1=group1,
            group2=group2,
            outcome=outcome,
        )
    )

    if len(model_df) < 10:
        raise ValueError(
            f"{outcome}: 분석 가능한 표본이 10명 미만입니다."
        )

    raw_y = model_df[outcome].to_numpy(
        dtype=float
    )

    ranked_y = rankdata(
        raw_y,
        method="average",
    )

    rank_sd = np.std(
        ranked_y,
        ddof=0,
    )

    if rank_sd == 0:
        raise ValueError(
            f"{outcome}: outcome 값이 모두 동일합니다."
        )

    standardized_rank_y = (
        ranked_y - np.mean(ranked_y)
    ) / rank_sd

    model = sm.OLS(
        standardized_rank_y,
        X,
    ).fit(
        cov_type="HC3"
    )

    effect = float(
        model.params["group2"]
    )
    se = float(
        model.bse["group2"]
    )
    p_value = float(
        model.pvalues["group2"]
    )

    ci_low, ci_high = model.conf_int().loc[
        "group2"
    ].astype(float)

    return {
        "model": "Rank-standardized OLS with HC3 SE",
        "effect_measure": "Adjusted rank-standardized difference",
        "adjusted_effect": effect,
        "adjusted_se": se,
        "adjusted_ci_low": float(ci_low),
        "adjusted_ci_high": float(ci_high),
        "adjusted_p": p_value,
        "n": int(model.nobs),
        "covariates": ", ".join(covariates),
    }


def fit_poisson_adjusted_model(
    data,
    group_col,
    group1,
    group2,
    outcome,
):
    """
    Poisson GLM for medication count.

    Effect:
    incidence rate ratio (IRR), group2 relative to group1.
    """

    model_df, X, covariates = (
        make_adjusted_design_matrix(
            data=data,
            group_col=group_col,
            group1=group1,
            group2=group2,
            outcome=outcome,
        )
    )

    y = model_df[outcome].astype(float)

    if (y < 0).any():
        raise ValueError(
            f"{outcome}: 음수 count가 포함되어 있습니다."
        )

    model = sm.GLM(
        y,
        X,
        family=sm.families.Poisson(),
    ).fit(
        cov_type="HC3"
    )

    log_effect = float(
        model.params["group2"]
    )
    log_se = float(
        model.bse["group2"]
    )
    p_value = float(
        model.pvalues["group2"]
    )

    log_ci_low, log_ci_high = (
        model.conf_int().loc["group2"]
        .astype(float)
    )

    return {
        "model": "Poisson GLM with HC3 SE",
        "effect_measure": "Incidence rate ratio",
        "adjusted_effect": float(
            np.exp(log_effect)
        ),
        "adjusted_se": log_se,
        "adjusted_ci_low": float(
            np.exp(log_ci_low)
        ),
        "adjusted_ci_high": float(
            np.exp(log_ci_high)
        ),
        "adjusted_p": p_value,
        "n": int(model.nobs),
        "covariates": ", ".join(covariates),
    }

# %% SOURCE_BLOCK 270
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
        & fig4_stats["adjusted_p"].notna()
    )

    family_pvalues = fig4_stats.loc[
        family_mask,
        "adjusted_p",
    ].to_numpy(dtype=float)

    if len(family_pvalues) > 0:
        _, q_values, _, _ = multipletests(
            family_pvalues,
            method="fdr_bh",
        )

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

# %% SOURCE_BLOCK 271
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

# %% SOURCE_BLOCK 272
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

# %% SOURCE_BLOCK 273
# ============================================================
# Adjusted body-composition forest plots
#
# G: SE vs EHHR
# J: SE vs MH
# M: HHV vs HLV
# ============================================================

def plot_body_forest(
    stats_df,
    contrast_name,
    figdir,
    prefix,
):
    group1, group2 = CONTRASTS[contrast_name]

    sub = stats_df.loc[
        (stats_df["family"] == "Body composition")
        & (stats_df["contrast"] == contrast_name)
        & (stats_df["outcome"].isin(BODY_FEATURES))
    ].copy()

    sub["outcome"] = pd.Categorical(
        sub["outcome"],
        categories=BODY_FEATURES,
        ordered=True,
    )

    sub = (
        sub.sort_values("outcome")
        .reset_index(drop=True)
    )

    if len(sub) != len(BODY_FEATURES):
        raise ValueError(
            f"{contrast_name}: 일부 body-composition 통계가 없습니다."
        )

    y_positions = np.arange(len(sub))

    effects = sub[
        "adjusted_effect"
    ].to_numpy(dtype=float)

    ci_low = sub[
        "adjusted_ci_low"
    ].to_numpy(dtype=float)

    ci_high = sub[
        "adjusted_ci_high"
    ].to_numpy(dtype=float)

    xerr = np.vstack([
        effects - ci_low,
        ci_high - effects,
    ])

    fig, ax = plt.subplots(
        figsize=(9.5, 5.8)
    )

    cgm_mark_axes(ax, "forest")
    ax.axvline(
        0,
        color="black",
        linestyle="--",
        linewidth=1,
    )

    ax.errorbar(
        effects,
        y_positions,
        xerr=xerr,
        fmt="o",
        color="black",
        ecolor="black",
        markersize=6,
        capsize=4,
        linewidth=1.5,
    )

    ax.set_yticks(y_positions)
    ax.set_yticklabels([
        FEATURE_LABELS[str(x)]
        for x in sub["outcome"].astype(str)
    ])

    ax.invert_yaxis()

    ax.set_xlabel(
        f"Adjusted rank-standardized difference\n"
        f"({group2} − {group1})",
        fontsize=11,
    )

    ax.set_title(
        f"Body composition: {group1} vs {group2}",
        fontsize=14,
        pad=14,
    )

    # 오른쪽에 P와 q 표시할 공간 확보
    x_range = np.nanmax(ci_high) - np.nanmin(ci_low)

    if not np.isfinite(x_range) or x_range == 0:
        x_range = 1

    left_limit = np.nanmin(ci_low) - 0.15 * x_range
    right_limit = np.nanmax(ci_high) + 0.75 * x_range

    ax.set_xlim(
        left_limit,
        right_limit,
    )

    text_x = np.nanmax(ci_high) + 0.15 * x_range

    for y, (_, row) in zip(
        y_positions,
        sub.iterrows(),
    ):
        p_text = format_p(
            float(row["adjusted_p"])
        )
        q_text = format_p(
            float(row["BH_FDR_q"])
        )

        ax.text(
            text_x,
            y,
            f"P{p_text}; q{q_text}",
            ha="left",
            va="center",
            fontsize=9,
        )

    ax.grid(
        axis="x",
        color="#E5E5E5",
        linewidth=0.7,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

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

    plot_body_forest(
        stats_df=fig4_stats,
        contrast_name=contrast_name,
        figdir=FIG4_REVIEWER_DIR,
        prefix=(
            f"Reviewer_3_2_{contrast_name}_"
            "bodycomposition_forest_adjusted"
        ),
    )

# %% SOURCE_BLOCK 274
# AGE SEX 만 보정
# ============================================================
# Body-composition sensitivity analysis
# All outcomes adjusted for Age + Sex only
# BMI is NOT included as a covariate
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm

from pathlib import Path
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests


def fit_body_age_sex_model(
    data,
    group_col,
    group1,
    group2,
    outcome,
):
    """
    Rank-standardized OLS:
        outcome ~ group + Age + Sex

    HC3 robust standard errors.
    Effect represents group2 - group1.
    """

    required_columns = [
        group_col,
        outcome,
        "Age",
        "Sex",
    ]

    model_df = data.loc[
        data[group_col].astype(str).isin(
            [group1, group2]
        ),
        required_columns,
    ].copy()

    # 숫자형 변환
    model_df[outcome] = pd.to_numeric(
        model_df[outcome],
        errors="coerce",
    )
    model_df["Age"] = pd.to_numeric(
        model_df["Age"],
        errors="coerce",
    )

    model_df = model_df.replace(
        [np.inf, -np.inf],
        np.nan,
    )
    model_df = model_df.dropna()

    if len(model_df) < 10:
        raise ValueError(
            f"{outcome}: 분석 가능한 표본이 10명 미만입니다."
        )

    # group2 - group1
    model_df["group2"] = (
        model_df[group_col].astype(str)
        == group2
    ).astype(float)

    # Sex dummy encoding
    sex_dummies = pd.get_dummies(
        model_df["Sex"].astype(str),
        prefix="Sex",
        drop_first=True,
        dtype=float,
    )

    X_parts = [
        model_df[["group2", "Age"]].astype(float)
    ]

    if sex_dummies.shape[1] > 0:
        X_parts.append(sex_dummies)

    X = pd.concat(
        X_parts,
        axis=1,
    )

    X = sm.add_constant(
        X,
        has_constant="add",
    ).astype(float)

    # Outcome rank-standardization
    raw_y = model_df[outcome].to_numpy(
        dtype=float
    )

    ranked_y = rankdata(
        raw_y,
        method="average",
    )

    rank_sd = np.std(
        ranked_y,
        ddof=0,
    )

    if rank_sd == 0:
        raise ValueError(
            f"{outcome}: 모든 outcome 값이 동일합니다."
        )

    standardized_rank_y = (
        ranked_y - np.mean(ranked_y)
    ) / rank_sd

    model = sm.OLS(
        standardized_rank_y,
        X,
    ).fit(
        cov_type="HC3"
    )

    effect = float(
        model.params["group2"]
    )
    se = float(
        model.bse["group2"]
    )
    p_value = float(
        model.pvalues["group2"]
    )

    ci_low, ci_high = (
        model.conf_int()
        .loc["group2"]
        .astype(float)
    )

    return {
        "effect": effect,
        "se": se,
        "ci_low": float(ci_low),
        "ci_high": float(ci_high),
        "p_value": p_value,
        "n": int(model.nobs),
    }


# ------------------------------------------------------------
# Run all 3 contrasts × 6 body-composition outcomes
# ------------------------------------------------------------
body_age_sex_results = []

for contrast_name, (group1, group2) in CONTRASTS.items():

    for outcome in BODY_FEATURES:

        try:
            result = fit_body_age_sex_model(
                data=fig4_df,
                group_col=GROUP_COL,
                group1=group1,
                group2=group2,
                outcome=outcome,
            )

            body_age_sex_results.append({
                "family": "Body composition",
                "contrast": contrast_name,
                "group1": group1,
                "group2": group2,
                "outcome": outcome,
                "covariates": "Age, Sex",
                "adjusted_effect": result["effect"],
                "adjusted_se": result["se"],
                "adjusted_ci_low": result["ci_low"],
                "adjusted_ci_high": result["ci_high"],
                "adjusted_p": result["p_value"],
                "n": result["n"],
            })

        except Exception as error:
            print(
                f"WARNING: {contrast_name}, "
                f"{outcome}: {error}"
            )

            body_age_sex_results.append({
                "family": "Body composition",
                "contrast": contrast_name,
                "group1": group1,
                "group2": group2,
                "outcome": outcome,
                "covariates": "Age, Sex",
                "adjusted_effect": np.nan,
                "adjusted_se": np.nan,
                "adjusted_ci_low": np.nan,
                "adjusted_ci_high": np.nan,
                "adjusted_p": np.nan,
                "n": np.nan,
            })


body_age_sex_stats = pd.DataFrame(
    body_age_sex_results
)

# ------------------------------------------------------------
# BH-FDR:
# 3 contrasts × 6 outcomes = 18 comparisons
# ------------------------------------------------------------
body_age_sex_stats["BH_FDR_q"] = np.nan

valid_mask = (
    body_age_sex_stats["adjusted_p"].notna()
)

valid_pvalues = body_age_sex_stats.loc[
    valid_mask,
    "adjusted_p",
].to_numpy(dtype=float)

if len(valid_pvalues) > 0:

    _, q_values, _, _ = multipletests(
        valid_pvalues,
        method="fdr_bh",
    )

    body_age_sex_stats.loc[
        valid_mask,
        "BH_FDR_q",
    ] = q_values

body_age_sex_stats["significant_FDR"] = (
    body_age_sex_stats["BH_FDR_q"] < 0.05
)

# 저장
body_stats_path = (
    FIG4_REVIEWER_DIR
    / "Figure4_bodycomposition_Age_Sex_adjusted_statistics.csv"
)

body_age_sex_stats.to_csv(
    body_stats_path,
    index=False,
    encoding="utf-8-sig",
)

display(
    body_age_sex_stats[[
        "contrast",
        "outcome",
        "n",
        "covariates",
        "adjusted_effect",
        "adjusted_ci_low",
        "adjusted_ci_high",
        "adjusted_p",
        "BH_FDR_q",
    ]]
)

print(f"Saved: {body_stats_path}")

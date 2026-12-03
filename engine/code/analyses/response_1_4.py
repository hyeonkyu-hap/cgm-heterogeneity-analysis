# Used by manuscript/response entries: Response01_04
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 262
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 1-4 Preliminary check: medication coding and sample sizes
# Run after qobs has been created in Cell 29
# ============================================================

import numpy as np
import pandas as pd

MED_COLS = [
    "Metformin",
    "Dppiv",
    "SU",
    "SGLT2i",
    "TZD",
    "Insulin_Code_yes",
]

required_cols = [
    "mapped_Pseudotime",
    "Age",
    "Sex",
    "BMI",
    "HOMA_IR",
    "Matsuda",
    "HOMA_B",
    "IGI",
    "DI",
    "CPI",
] + MED_COLS

missing = [c for c in required_cols if c not in qobs.columns]

if missing:
    raise KeyError(f"Missing columns in qobs: {missing}")

analysis_df = qobs.copy()

# 약물 컬럼을 0/1로 정리
for col in MED_COLS:
    coded = pd.to_numeric(analysis_df[col], errors="coerce")
    if coded.isna().any():
        raise ValueError(f"{col}: {coded.isna().sum()} unknown medication codes; cannot classify as drug-naive")
    analysis_df[col] = coded.gt(0).astype(int)

# 숫자형 변수 정리
numeric_cols = [
    "mapped_Pseudotime",
    "Age",
    "BMI",
    "HOMA_IR",
    "Matsuda",
    "HOMA_B",
    "IGI",
    "DI",
    "CPI",
]

for col in numeric_cols:
    analysis_df[col] = pd.to_numeric(
        analysis_df[col],
        errors="coerce"
    )

# 전체 복용 현황
med_summary = pd.DataFrame({
    "Medication": MED_COLS,
    "Users_n": [analysis_df[c].sum() for c in MED_COLS],
    "Users_percent": [
        analysis_df[c].mean() * 100 for c in MED_COLS
    ],
})

display(med_summary.round(1))

# 약물 조합
med_combination = (
    analysis_df[MED_COLS]
    .astype(str)
    .agg("/".join, axis=1)
    .value_counts()
    .rename_axis("Medication_pattern")
    .reset_index(name="n")
)

display(med_combination.head(20))

# 분석별 이용 가능한 표본 수
sample_rows = []

for outcome in [
    "HOMA_IR", "Matsuda",
    "HOMA_B", "IGI", "DI", "CPI"
]:
    base_cols = [
        "mapped_Pseudotime",
        outcome,
        "Age",
        "Sex",
        "BMI",
    ]

    complete_cols = base_cols + MED_COLS
    n_complete = analysis_df[complete_cols].dropna().shape[0]
    sample_rows.append({
        "Outcome": outcome,
        "Model1_n": n_complete,
        "Model2_n": n_complete,
        "Model3_n": n_complete,
    })

sample_size_table = pd.DataFrame(sample_rows)

display(sample_size_table)

# 저장
output_path = (
    Path(OUTDIR)
    / "Reviewer_1_4_medication_sample_size_check.csv"
)

sample_size_table.to_csv(output_path, index=False)

print(f"Saved: {output_path}")

# %% SOURCE_BLOCK 263
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# Reviewer 1-4
# Pseudotime–metabolic function associations:
# 3-model medication adjustment analysis
#
# Model 1: Unadjusted
# Model 2: Age + Sex + BMI
# Model 3: Age + Sex + BMI + all medication classes
#
# Statistics:
# - Rank-based standardized regression
# - HC3 robust standard errors
# - BH-FDR correction across 6 outcomes within each model
#
# Outputs:
# - Complete statistics CSV
# - Sample-size CSV
# - 3-model forest plot: PDF + 600 dpi TIFF
# - Revised scatter plot: PDF + 600 dpi TIFF
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.api as sm

from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests


# ------------------------------------------------------------
# 0. Illustrator-compatible figure settings
# ------------------------------------------------------------

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["text.usetex"] = False

FIGDIR = Path(FIGDIR)
OUTDIR = Path(OUTDIR)

FIGDIR.mkdir(parents=True, exist_ok=True)
OUTDIR.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------
# 1. Column definitions
# ------------------------------------------------------------

PT_COL = "mapped_Pseudotime"

OUTCOMES = [
    "HOMA_IR",
    "Matsuda",
    "HOMA_B",
    "IGI",
    "DI",
    "CPI",
]

OUTCOME_LABELS = {
    "HOMA_IR": "HOMA-IR",
    "Matsuda": "Matsuda index",
    "HOMA_B": "HOMA-B",
    "IGI": "IGI",
    "DI": "DI",
    "CPI": "CPI",
}

CLINICAL_COVARIATES = [
    "Age",
    "Sex",
    "BMI",
]

MED_COLS = [
    "Metformin",
    "Dppiv",
    "SU",
    "SGLT2i",
    "TZD",
    "Insulin_Code_yes",
]

required_cols = (
    [PT_COL]
    + OUTCOMES
    + CLINICAL_COVARIATES
    + MED_COLS
)

missing = [
    col for col in required_cols
    if col not in qobs.columns
]

if missing:
    raise KeyError(
        f"Missing columns in qobs: {missing}"
    )


# ------------------------------------------------------------
# 2. Data preparation
# ------------------------------------------------------------

analysis_df = qobs.copy()

numeric_cols = [
    PT_COL,
    "Age",
    "BMI",
] + OUTCOMES

for col in numeric_cols:
    analysis_df[col] = pd.to_numeric(
        analysis_df[col],
        errors="coerce"
    )

# Medication columns: 0/1
for col in MED_COLS:
    analysis_df[col] = (
        pd.to_numeric(
            analysis_df[col],
            errors="coerce"
        )

    )

# Sex: preserve original category labels
analysis_df["Sex"] = analysis_df["Sex"].where(
    analysis_df["Sex"].notna(),
    np.nan
)


# ------------------------------------------------------------
# 3. Helper functions
# ------------------------------------------------------------

def rank_zscore(series):
    """
    Average-rank transformation followed by z-standardization.

    When applied to both outcome and pseudotime,
    the unadjusted coefficient corresponds to a
    Spearman-type standardized association.
    """
    x = pd.to_numeric(series, errors="coerce")
    ranked = x.rank(method="average")

    sd = ranked.std(ddof=0)

    if not np.isfinite(sd) or sd == 0:
        return pd.Series(
            np.nan,
            index=series.index
        )

    return (ranked - ranked.mean()) / sd


def format_p(p):
    if pd.isna(p):
        return "NA"
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"


def fit_rank_regression(
    data,
    outcome,
    adjust_clinical=False,
    medication_covariates=None,
):
    """
    Rank-based standardized OLS regression with HC3 robust SE.

    Outcome and continuous predictors are rank-z transformed.
    Sex is entered as a categorical covariate.
    Medication variables are entered as binary covariates.
    """

    if medication_covariates is None:
        medication_covariates = []

    needed = [
        outcome,
        PT_COL,
    ]

    if adjust_clinical:
        needed += [
            "Age",
            "Sex",
            "BMI",
        ]

    needed += medication_covariates
    needed = list(dict.fromkeys(needed))

    model_df = data[needed].copy()

    numeric_needed = [
        outcome,
        PT_COL,
    ]

    if adjust_clinical:
        numeric_needed += [
            "Age",
            "BMI",
        ]

    numeric_needed += medication_covariates
    numeric_needed = list(dict.fromkeys(numeric_needed))

    for col in numeric_needed:
        model_df[col] = pd.to_numeric(
            model_df[col],
            errors="coerce"
        )

    model_df = model_df.dropna(
        subset=needed
    ).copy()

    if model_df.shape[0] < 20:
        return {
            "n": model_df.shape[0],
            "beta": np.nan,
            "se": np.nan,
            "ci_low": np.nan,
            "ci_high": np.nan,
            "p_value": np.nan,
        }

    # Rank-standardized outcome
    y = rank_zscore(model_df[outcome])

    # Rank-standardized pseudotime
    X = pd.DataFrame(
        {
            "Pseudotime": rank_zscore(
                model_df[PT_COL]
            )
        },
        index=model_df.index
    )

    # Clinical covariates
    if adjust_clinical:
        X["Age"] = rank_zscore(
            model_df["Age"]
        )
        X["BMI"] = rank_zscore(
            model_df["BMI"]
        )

        sex_dummies = pd.get_dummies(
            model_df["Sex"].astype(str),
            prefix="Sex",
            drop_first=True,
            dtype=float
        )

        X = pd.concat(
            [X, sex_dummies],
            axis=1
        )

    # Medication covariates
    for med in medication_covariates:
        med_values = pd.to_numeric(
            model_df[med],
            errors="coerce"
        )

        # Do not include a covariate if constant
        if med_values.nunique(dropna=True) > 1:
            X[med] = med_values.astype(float)

    # Remove any accidental constant predictor
    nonconstant_cols = [
        col for col in X.columns
        if X[col].nunique(dropna=True) > 1
    ]

    X = X[nonconstant_cols]

    X = sm.add_constant(
        X,
        has_constant="add"
    )

    valid = (
        y.notna()
        & X.notna().all(axis=1)
    )

    y = y.loc[valid]
    X = X.loc[valid]

    model = ols_hc3(y.astype(float),X.astype(float),"Reviewer1-4")

    beta = model.params.get(
        "Pseudotime",
        np.nan
    )
    se = model.bse.get(
        "Pseudotime",
        np.nan
    )
    p_value = model.pvalues.get(
        "Pseudotime",
        np.nan
    )

    if "Pseudotime" in model.params.index:
        ci = model.conf_int().loc[
            "Pseudotime"
        ]

        ci_low = ci.iloc[0]
        ci_high = ci.iloc[1]

    else:
        ci_low = np.nan
        ci_high = np.nan

    return {
        "n": int(model.nobs),
        "status": model.adjustment_status,
        "beta": beta,
        "se": se,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "p_value": p_value,
    }


# ------------------------------------------------------------
# 4. Run the three models
#
# Models 1–3 use the same complete-case population for each
# outcome so coefficient changes are not caused by different N.
# ------------------------------------------------------------

result_rows = []

for outcome in OUTCOMES:

    # Same complete-case population for Models 1–3
    complete_case_cols = [
        outcome,
        PT_COL,
        "Age",
        "Sex",
        "BMI",
    ] + MED_COLS

    base_df = (
        analysis_df[complete_case_cols]
        .dropna()
        .copy()
    )

    # Model 1
    result_1 = fit_rank_regression(
        data=base_df,
        outcome=outcome,
        adjust_clinical=False,
        medication_covariates=[],
    )

    result_rows.append({
        "outcome": outcome,
        "model": "Model 1",
        "model_label": "Unadjusted",
        "exclusion_rule": "None",
        **result_1,
    })

    # Model 2
    result_2 = fit_rank_regression(
        data=base_df,
        outcome=outcome,
        adjust_clinical=True,
        medication_covariates=[],
    )

    result_rows.append({
        "outcome": outcome,
        "model": "Model 2",
        "model_label": "Age, sex, BMI",
        "exclusion_rule": "None",
        **result_2,
    })

    # Model 3
    result_3 = fit_rank_regression(
        data=base_df,
        outcome=outcome,
        adjust_clinical=True,
        medication_covariates=MED_COLS,
    )

    result_rows.append({
        "outcome": outcome,
        "model": "Model 3",
        "model_label": (
            "Age, sex, BMI + medications"
        ),
        "exclusion_rule": "None",
        **result_3,
    })



results = pd.DataFrame(result_rows)


# ------------------------------------------------------------
# 5. BH-FDR within each model across six outcomes
# ------------------------------------------------------------

results["BH_FDR_q"] = np.nan

for model_name, idx in results.groupby(
    "model"
).groups.items():

    idx = list(idx)

    results.loc[idx,'BH_FDR_q']=adjusted_bh(results.loc[idx,'p_value'])

# Sort
model_order = [
    "Model 1",
    "Model 2",
    "Model 3",
]

results["model"] = pd.Categorical(
    results["model"],
    categories=model_order,
    ordered=True
)

results["outcome"] = pd.Categorical(
    results["outcome"],
    categories=OUTCOMES,
    ordered=True
)

results = (
    results
    .sort_values(
        ["outcome", "model"]
    )
    .reset_index(drop=True)
)


# ------------------------------------------------------------
# 6. Save and display statistics
# ------------------------------------------------------------

stats_path = (
    OUTDIR
    / "Reviewer_1_4_pseudotime_medication_adjustment_3models.csv"
)

results.to_csv(
    stats_path,
    index=False
)

display_cols = [
    "outcome",
    "model",
    "model_label",
    "n",
    "beta",
    "ci_low",
    "ci_high",
    "p_value",
    "BH_FDR_q",
    "exclusion_rule",
]

display(
    results[display_cols].round(4)
)

print(f"Saved statistics: {stats_path}")

# %% SOURCE_BLOCK 264
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 7. Forest plot: Model 1–3 comparison
# ============================================================

MODEL_COLORS = {
    "Model 1": "#7F7F7F",
    "Model 2": "#4C78A8",
    "Model 3": "#E45756",
}

MODEL_DISPLAY = {
    "Model 1": "M1: Unadjusted",
    "Model 2": "M2: Age/sex/BMI",
    "Model 3": "M3: + medications",
}

fig, axes = plt.subplots(
    2,
    3,
    figsize=(15.5, 8.2),
    sharex=True
)

axes = axes.flatten()

for ax, outcome in zip(
    axes,
    OUTCOMES
):
    sub = (
        results[
            results["outcome"].astype(str)
            == outcome
        ]
        .copy()
    )

    sub["model"] = sub["model"].astype(str)

    sub = (
        sub
        .set_index("model")
        .reindex(model_order)
        .reset_index()
    )

    y_positions = np.arange(
        len(model_order)
    )

    ax.axvline(
        0,
        color="black",
        linewidth=0.9,
        linestyle="--",
        alpha=0.7
    )

    for y_pos, row in zip(
        y_positions,
        sub.itertuples()
    ):
        color = MODEL_COLORS[
            row.model
        ]

        ax.errorbar(
            row.beta,
            y_pos,
            xerr=np.array([
                [
                    row.beta
                    - row.ci_low
                ],
                [
                    row.ci_high
                    - row.beta
                ],
            ]),
            fmt="o",
            color=color,
            ecolor=color,
            markersize=7,
            elinewidth=1.8,
            capsize=4,
            markeredgecolor="black",
            markeredgewidth=0.5,
            zorder=3
        )

        stat_text = (
            f"n={int(row.n)}, "
            f"P{format_p(row.p_value)}, "
            f"q{format_p(row.BH_FDR_q)}"
        )

        ax.text(
            1.02,
            y_pos,
            stat_text,
            transform=ax.get_yaxis_transform(),
            ha="left",
            va="center",
            fontsize=7.5,
            clip_on=False
        )

    ax.set_yticks(y_positions)

    ax.set_yticklabels([
        MODEL_DISPLAY[m]
        for m in model_order
    ])

    ax.invert_yaxis()

    ax.set_title(
        OUTCOME_LABELS[outcome],
        fontsize=13
    )

    ax.set_xlabel(
        "Standardized partial rank β"
    )

    ax.grid(
        axis="x",
        alpha=0.25
    )

    for spine in [
        "top",
        "right",
    ]:
        ax.spines[spine].set_visible(
            False
        )

fig.suptitle(
    "Pseudotime associations before and after medication adjustment",
    fontsize=15,
    y=1.01
)

fig.tight_layout(
    w_pad=5.0,
    h_pad=2.5
)

forest_pdf = (
    FIGDIR
    / "Reviewer_1_4_pseudotime_medication_3model_forest.pdf"
)

forest_tiff = (
    FIGDIR
    / "Reviewer_1_4_pseudotime_medication_3model_forest.tiff"
)

cgm_savefig(fig,
    forest_pdf,
    bbox_inches="tight",
    facecolor="white",
    transparent=False
)

cgm_savefig(fig,
    forest_tiff,
    dpi=600,
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
    pil_kwargs={
        "compression": "tiff_lzw"
    }
)

plt.show()
plt.close(fig)

print(f"Saved PDF : {forest_pdf}")
print(f"Saved TIFF: {forest_tiff}")

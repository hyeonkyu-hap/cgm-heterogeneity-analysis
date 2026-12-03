# CMC final models: retain stored insulin-user values; adjust age/sex/BMI and six drug indicators.
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# Used by manuscript/response entries: S7_S8_Sup05DG, Response06_04
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 284
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# Reviewer 6-4
# Overall comparison across all five glycemic phenotypes
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import (
    kruskal,
    chi2_contingency,
)

from statsmodels.stats.multitest import multipletests


# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

if "qobs" not in globals():
    raise NameError(
        "qobs is missing. Run the CMC phenotype pipeline first."
    )

R64_TABLE_DIR = (
    Path("/CGM_PROJECT")
    / "results_ref_CMC_patient_FIX"
    / "reviewer_6_4"
)

R64_TABLE_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


CLUSTER_COL = "plot_cluster2"

CLUSTER_ORDER = [
    "SE",
    "EHH",
    "MH",
    "HHV",
    "HLV",
]


# ------------------------------------------------------------
# Prepare analysis data
# ------------------------------------------------------------

r64_df = qobs.copy()

if CLUSTER_COL not in r64_df.columns:
    raise KeyError(
        f"{CLUSTER_COL} is missing from qobs."
    )

# 혹시 EHHR로 남아 있으면 EHH로 통일
r64_df[CLUSTER_COL] = (
    r64_df[CLUSTER_COL]
    .astype(str)
    .str.strip()
    .replace({
        "EHHR": "EHH",
    })
)

r64_df = r64_df.loc[
    r64_df[CLUSTER_COL].isin(CLUSTER_ORDER)
].copy()

r64_df[CLUSTER_COL] = pd.Categorical(
    r64_df[CLUSTER_COL],
    categories=CLUSTER_ORDER,
    ordered=True,
)

print("Analysis sample:", len(r64_df))

print(
    r64_df[
        CLUSTER_COL
    ].value_counts(sort=False)
)

# %% SOURCE_BLOCK 285
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# Continuous-variable definitions
# ============================================================

CONTINUOUS_VARIABLES = {

    # Clinical characteristics
    "Age": {
        "section": "Clinical characteristics",
        "label": "Age, years",
    },
    "BMI": {
        "section": "Clinical characteristics",
        "label": "BMI, kg/m²",
    },
    "SysBP": {
        "section": "Clinical characteristics",
        "label": "Systolic BP, mmHg",
    },
    "DiaBP": {
        "section": "Clinical characteristics",
        "label": "Diastolic BP, mmHg",
    },
    "DM_Duration": {
        "section": "Clinical characteristics",
        "label": "Diabetes duration, years",
    },
    "FBS": {
        "section": "Clinical characteristics",
        "label": "Fasting blood glucose, mg/dL",
    },
    "HbA1c": {
        "section": "Clinical characteristics",
        "label": "HbA1c, %",
    },
    "GMI": {
        "section": "Clinical characteristics",
        "label": "Glucose management indicator, %",
    },

    # Lipid profile
    "TC": {
        "section": "Clinical characteristics",
        "label": "Total cholesterol, mg/dL",
    },
    "TG": {
        "section": "Clinical characteristics",
        "label": "Triglycerides, mg/dL",
    },
    "HDL": {
        "section": "Clinical characteristics",
        "label": "HDL cholesterol, mg/dL",
    },
    "LDL": {
        "section": "Clinical characteristics",
        "label": "LDL cholesterol, mg/dL",
    },

    # Renal/liver function
    "BUN": {
        "section": "Clinical characteristics",
        "label": "Blood urea nitrogen, mg/dL",
    },
    "Cr": {
        "section": "Clinical characteristics",
        "label": "Creatinine, mg/dL",
    },
    "GFR": {
        "section": "Clinical characteristics",
        "label": "Estimated GFR, mL/min/1.73 m²",
    },
    "AST": {
        "section": "Clinical characteristics",
        "label": "AST, IU/L",
    },
    "ALT": {
        "section": "Clinical characteristics",
        "label": "ALT, IU/L",
    },

    # OGTT and metabolic indices
    "insulin 0": {
        "section": "OGTT and metabolic indices",
        "label": "Fasting insulin",
    },
    "c-peptide 0": {
        "section": "OGTT and metabolic indices",
        "label": "Fasting C-peptide",
    },
    "HOMA_IR": {
        "section": "OGTT and metabolic indices",
        "label": "HOMA-IR",
    },
    "Matsuda": {
        "section": "OGTT and metabolic indices",
        "label": "Matsuda index",
    },
    "HOMA_B": {
        "section": "OGTT and metabolic indices",
        "label": "HOMA-B",
    },
    "IGI": {
        "section": "OGTT and metabolic indices",
        "label": "Insulinogenic index",
    },
    "DI": {
        "section": "OGTT and metabolic indices",
        "label": "Disposition index",
    },
    "CPI": {
        "section": "OGTT and metabolic indices",
        "label": "C-peptide index",
    },

    # Body composition
    "bodywater": {
        "section": "Body composition",
        "label": "Body water, kg",
    },
    "musclemass": {
        "section": "Body composition",
        "label": "Skeletal muscle mass, kg",
    },
    "fatmass": {
        "section": "Body composition",
        "label": "Fat mass, kg",
    },
    "fatpercent": {
        "section": "Body composition",
        "label": "Body fat, %",
    },
    "vfa": {
        "section": "Body composition",
        "label": "Visceral fat area",
    },
}


# 실제 qobs에 존재하는 변수만 사용
available_continuous_variables = {
    variable: information
    for variable, information
    in CONTINUOUS_VARIABLES.items()
    if variable in r64_df.columns
}

missing_continuous_variables = [
    variable
    for variable in CONTINUOUS_VARIABLES
    if variable not in r64_df.columns
]

print(
    "Continuous variables included:",
    len(available_continuous_variables),
)

if missing_continuous_variables:
    print(
        "Variables not found and skipped:",
        missing_continuous_variables,
    )

# %% SOURCE_BLOCK 286
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# Continuous table:
# median [Q1–Q3] (n=N), Covariate-adjusted rank OLS HC3, BH-FDR
# ============================================================

def format_median_iqr_n(values):
    """Return median [Q1–Q3] (n=N)."""

    values = pd.to_numeric(
        values,
        errors="coerce",
    ).dropna()

    n = len(values)

    if n == 0:
        return "NA"

    median = values.median()
    q1 = values.quantile(0.25)
    q3 = values.quantile(0.75)

    return (
        f"{median:.2f} "
        f"[{q1:.2f}–{q3:.2f}] "
        f"(n={n})"
    )


continuous_rows = []

for variable, information in (
    available_continuous_variables.items()
):

    row = {
        "Section": information["section"],
        "Variable": information["label"],
        "Source_column": variable,
    }

    kw_groups = []

    for cluster in CLUSTER_ORDER:

        values = pd.to_numeric(
            r64_df.loc[
                r64_df[CLUSTER_COL] == cluster,
                variable,
            ],
            errors="coerce",
        ).dropna()

        row[cluster] = format_median_iqr_n(
            values
        )

        if len(values) > 0:
            kw_groups.append(
                values.to_numpy(dtype=float)
            )

    # Covariate-adjusted rank OLS HC3 requires at least two nonempty groups
    if len(kw_groups) >= 2:

        try:
            kw_result = group_test(r64_df,variable,CLUSTER_COL,CLUSTER_ORDER)

            row["Adjusted_Wald_statistic"] = (
                float(kw_result.statistic)
            )

            row["P_value"] = (
                float(kw_result.pvalue)
            )

        except ValueError:
            row["Adjusted_Wald_statistic"] = np.nan
            row["P_value"] = np.nan

    else:
        row["Adjusted_Wald_statistic"] = np.nan
        row["P_value"] = np.nan

    continuous_rows.append(row)


continuous_table = pd.DataFrame(
    continuous_rows
)


# BH-FDR correction across all continuous variables
continuous_table["FDR_q_value"] = np.nan

valid_p = continuous_table[
    "P_value"
].notna()

continuous_table['FDR_q_value']=adjusted_bh(continuous_table.P_value)

continuous_table["FDR_significant"] = (
    continuous_table[
        "FDR_q_value"
    ] < 0.05
)


continuous_table = continuous_table[[
    "Section",
    "Variable",
    "Source_column",
    "SE",
    "EHH",
    "MH",
    "HHV",
    "HLV",
    "Adjusted_Wald_statistic",
    "P_value",
    "FDR_q_value",
    "FDR_significant",
]]


display(continuous_table)

# %% SOURCE_BLOCK 287
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# Save Reviewer 6-4 tables
# ============================================================

CONTINUOUS_CSV_PATH = (
    R64_TABLE_DIR
    / "Reviewer6_4_five_phenotype_continuous.csv"
)

CATEGORICAL_CSV_PATH = (
    R64_TABLE_DIR
    / "Reviewer6_4_five_phenotype_categorical.csv"
)

EXCEL_PATH = (
    R64_TABLE_DIR
    / "Reviewer6_4_all_five_phenotype_comparisons.xlsx"
)


continuous_table.to_csv(
    CONTINUOUS_CSV_PATH,
    index=False,
)


CATEGORICAL_VARIABLES = [
    c for c in ["Sex", "DM_Type", "Metformin", "Dppiv", "SU",
                "SGLT2i", "TZD", "Insulin_Code_yes"]
    if c in r64_df.columns
]
cat_rows, cat_tests = [], []

for variable in CATEGORICAL_VARIABLES:
    group = r64_df[[CLUSTER_COL, variable]].copy()
    group[variable] = group[variable].astype("string").str.strip()
    group = group.loc[group[variable].notna() & group[variable].ne("")]

    counts = pd.crosstab(
        group[CLUSTER_COL], group[variable]
    ).reindex(CLUSTER_ORDER, fill_value=0)

    if counts.empty:
        continue

    for level in counts.columns:
        row = {
            "Section": "Categorical",
            "Variable": variable,
            "Level": str(level),
        }
        for cluster in CLUSTER_ORDER:
            numerator = int(counts.loc[cluster, level])
            denominator = int(counts.loc[cluster].sum())
            row[cluster] = (
                f"{numerator} ({100*numerator/denominator:.1f}%)"
                if denominator else "NA"
            )
        cat_rows.append(row)

    test_counts = counts.loc[
        counts.sum(axis=1).gt(0),
        counts.sum(axis=0).gt(0),
    ]
    if len(counts.columns)==2:
        cat_data=r64_df.copy()
        cat_data[variable]=cat_data[variable].astype('string').str.strip().map({str(counts.columns[0]):0.,str(counts.columns[1]):1.})
        cat_result=group_test(cat_data,variable,CLUSTER_COL,CLUSTER_ORDER,rank_transform=False)
        p_value=cat_result.pvalue
    else:
        p_value=np.nan  # Multilevel categories: descriptive only; no ordinal surrogate test.
    cat_tests.append({
        "Variable": variable,
        "n": int(counts.to_numpy().sum()),
        "P_value": p_value,
    })

categorical_table = pd.DataFrame(
    cat_rows, columns=["Section", "Variable", "Level"] + CLUSTER_ORDER
)
categorical_tests = pd.DataFrame(
    cat_tests, columns=["Variable", "n", "P_value"]
)
categorical_tests["FDR_q_value"] = np.nan
valid = categorical_tests.P_value.notna()
categorical_tests['FDR_q_value']=adjusted_bh(categorical_tests.P_value)

categorical_table.to_csv(
    CATEGORICAL_CSV_PATH,
    index=False,
)


with pd.ExcelWriter(
    EXCEL_PATH,
    engine="openpyxl",
) as writer:

    continuous_table.to_excel(
        writer,
        sheet_name="Continuous",
        index=False,
    )

    categorical_table.to_excel(
        writer,
        sheet_name="Categorical",
        index=False,
    )

    categorical_tests.to_excel(
        writer,
        sheet_name="Categorical_tests",
        index=False,
    )

    # 기본 가독성 formatting
    for sheet_name in writer.sheets:

        worksheet = writer.sheets[
            sheet_name
        ]

        worksheet.freeze_panes = "A2"
        worksheet.auto_filter.ref = (
            worksheet.dimensions
        )

        for column_cells in worksheet.columns:

            maximum_length = max(
                len(str(cell.value))
                if cell.value is not None
                else 0
                for cell in column_cells
            )

            adjusted_width = min(
                maximum_length + 2,
                32,
            )

            worksheet.column_dimensions[
                column_cells[0].column_letter
            ].width = adjusted_width


print("Saved:")
print(CONTINUOUS_CSV_PATH)
print(CATEGORICAL_CSV_PATH)
print(EXCEL_PATH)

# CMC final models: retain stored insulin-user values; adjust age/sex/BMI and six drug indicators.
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# Used by manuscript/response entries: TableS09, Response06_05
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 289
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# Reviewer 6-5
# Intra-phenotype metabolic differences across A1c categories
#
# REF:
#   CGM-derived eA1C
#
# CMC:
#   CGM-derived eA1c + OGTT/EMR/body composition
# ============================================================

from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import (
    kruskal,
    mannwhitneyu,
)

from statsmodels.stats.multitest import (
    multipletests,
)

# %% SOURCE_BLOCK 290
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 01) Common settings
# ============================================================

required_objects = []  # CMC CSV is read directly in block 292.

missing_objects = [
    name
    for name in required_objects
    if name not in globals()
]

if missing_objects:
    raise NameError(
        f"Missing required objects: {missing_objects}"
    )


PROJECT_DIR = Path(
    "/CGM_PROJECT"
)

R65_RESULT_DIR = (
    PROJECT_DIR
    / "results_ref_CMC_patient_FIX"
    / "reviewer_6_5"
)

R65_FIGDIR = (
    PROJECT_DIR
    / "figures_ref_CMC_patient_FIX"
    / "reviewer_6_5"
)

R65_RESULT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

R65_FIGDIR.mkdir(
    parents=True,
    exist_ok=True,
)


PHENOTYPE_ORDER = [
    "SE",
    "EHH",
    "MH",
    "HHV",
    "HLV",
]

A1C_GROUP_ORDER = [
    "eA1c < 5.7%",
    "5.7% ≤ eA1c < 6.5%",
    "eA1c ≥ 6.5%",
]

A1C_GROUP_COLORS = {
    "eA1c < 5.7%": "#4DBBD5",
    "5.7% ≤ eA1c < 6.5%": "#EFC000",
    "eA1c ≥ 6.5%": "#E64B35",
}


def r65_save_figure(fig, filename):

    # R65_DISPLAY_LABELS_V1: display only; preserve all analysis variables.
    import re as _r65_label_re
    from matplotlib.text import Text as _R65LabelText
    for _r65_ax in fig.axes:
        _r65_labels = [t.get_text() for t in _r65_ax.get_xticklabels()]
        if "EHH" in _r65_labels:
            _r65_ax.set_xticks(_r65_ax.get_xticks())
            _r65_ax.set_xticklabels(["EHHR" if t == "EHH" else t for t in _r65_labels])
    for _r65_text in fig.findobj(match=_R65LabelText):
        _r65_old = _r65_text.get_text()
        _r65_new = _r65_label_re.sub(r"\bEHH\b", "EHHR", _r65_old)
        _r65_new = _r65_label_re.sub(r"\b(?:KW|MWU)\s+q\s*=", "BH-FDR q=", _r65_new)
        if _r65_new != _r65_old:
            _r65_text.set_text(_r65_new)
    save_base = (
        R65_FIGDIR
        / filename
    )

    cgm_savefig(fig,
        save_base.with_suffix(".pdf"),
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(fig,
        save_base.with_suffix(".tiff"),
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        pil_kwargs={
            "compression": "tiff_lzw",
        },
    )


# %% SOURCE_BLOCK 291
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
print('Response 6-5: CMC-only metabolic comparison; REF is not used for stratification.')

# %% SOURCE_BLOCK 292
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# R65_CMC_EA1C_FINAL_V3: CMC CGM-derived eA1C strata, no REF formula dependency.
import hashlib, json

def r65_numeric(s):
    s = s.astype('string').str.strip().str.replace('−', '-', regex=False)
    missing = s.str.lower().isin(['', 'na', 'nan', 'n/a', 'none', 'null', '<na>'])
    return pd.to_numeric(s.mask(missing), errors='raise').astype(float).replace([np.inf, -np.inf], np.nan)

CMC_SOURCE = Path('inputs/CMC_CGM.csv')
r65_cmc = pd.read_csv(CMC_SOURCE, dtype={'ID': 'string'}, low_memory=False)
required = ['ID', 'mapped_clinical_cluster', 'eA1C', 'Insulin_Code_yes', 'HOMA_IR', 'HOMA_B']
missing = [c for c in required if c not in r65_cmc]
if missing:
    raise KeyError('CMC_CGM.csv missing columns: ' + str(missing))
r65_cmc['id'] = r65_cmc['ID'].astype('string').str.strip().str.replace(r'\.0+$','',regex=True)
ids = r65_cmc['id']
if ids.isna().any() or ids.eq('').any() or ids.duplicated().any():
    raise ValueError('CMC IDs must be nonmissing and unique.')
r65_cmc['phenotype'] = r65_cmc['mapped_clinical_cluster'].astype('string').str.strip().replace({'EHHR':'EHH'})
counts = r65_cmc['phenotype'].value_counts().reindex(PHENOTYPE_ORDER, fill_value=0)
if counts.tolist() != [27, 77, 109, 141, 478] or len(r65_cmc) != 832:
    raise ValueError('CMC phenotype version mismatch: ' + str(counts.to_dict()))
r65_cmc['phenotype'] = pd.Categorical(r65_cmc['phenotype'], categories=PHENOTYPE_ORDER, ordered=True)
r65_cmc['eA1C_analysis'] = r65_numeric(r65_cmc['eA1C'])
if r65_cmc['eA1C_analysis'].isna().any() or r65_cmc['eA1C_analysis'].le(0).any():
    raise ValueError('CMC stored eA1C must be finite, positive and complete. No HbA1c fallback.')
formula_name = 'CMC stored eA1C (%) used directly as the CGM-derived stratification variable; no REF formula or laboratory HbA1c substitution'
insulin = r65_numeric(r65_cmc['Insulin_Code_yes'])
if insulin.isna().any() or not insulin.isin([0,1]).all():
    raise ValueError('Insulin_Code_yes must contain complete 0/1 codes.')
for c in ['HOMA_IR','HOMA_B']:
    r65_cmc[c] = r65_numeric(r65_cmc[c])
    # Insulin users retain supplied values; no eligibility masking.
r65_cmc['A1c_group'] = pd.cut(r65_cmc['eA1C_analysis'],[-np.inf,5.7,6.5,np.inf],labels=A1C_GROUP_ORDER,right=False,ordered=True)
r65_audit = r65_cmc[['id','phenotype','eA1C','eA1C_analysis','A1c_group','Insulin_Code_yes','HOMA_IR','HOMA_B']].copy()
r65_audit.to_csv(R65_RESULT_DIR/'CMC_eA1c_input_audit.csv',index=False)
(R65_RESULT_DIR/'eA1c_definition.txt').write_text(formula_name+'\nInsulin-user measurements retained. Source CSV unchanged.\n',encoding='utf-8')
(R65_RESULT_DIR/'CMC_source_provenance.json').write_text(json.dumps({'source':str(CMC_SOURCE),'sha256':hashlib.sha256(CMC_SOURCE.read_bytes()).hexdigest(),'n':len(r65_cmc),'stratification_column':'eA1C','thresholds':[5.7,6.5],'right_closed':False,'REF_used_for_stratification':False,'HbA1c_used_for_stratification':False,'insulin_users':int(insulin.eq(1).sum())},indent=2))
print('CMC source:',CMC_SOURCE)
print('CMC observations:',len(r65_cmc))
print('Stratification:',formula_name)
print(pd.crosstab(r65_cmc['phenotype'],r65_cmc['A1c_group'],dropna=False))

# %% SOURCE_BLOCK 293
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
cmc_count_table = pd.crosstab(
    r65_cmc["phenotype"],
    r65_cmc["A1c_group"],
).reindex(
    index=PHENOTYPE_ORDER,
    columns=A1C_GROUP_ORDER,
    fill_value=0,
)

cmc_percentage_table = (
    cmc_count_table
    .div(
        cmc_count_table.sum(axis=1),
        axis=0,
    )
    * 100
)


print("CMC: CGM-derived eA1c categories within phenotype")
display(cmc_count_table)
display(cmc_percentage_table.round(1))

# %% SOURCE_BLOCK 294
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 05) REF and CMC stacked bar plots
# ============================================================

fig, ax = plt.subplots(
    nrows=1,
    ncols=1,
    figsize=(6.0, 5.0),
    sharey=True,
)


plot_settings = [(ax, cmc_percentage_table, "CMC: CGM-derived eA1c strata")]


for ax, percentage_table, title in plot_settings:

    x = np.arange(
        len(PHENOTYPE_ORDER)
    )

    bottom = np.zeros(
        len(PHENOTYPE_ORDER)
    )

    for a1c_group in A1C_GROUP_ORDER:

        values = (
            percentage_table[
                a1c_group
            ]
            .reindex(PHENOTYPE_ORDER)
            .fillna(0)
            .to_numpy(dtype=float)
        )

        ax.bar(
            x,
            values,
            bottom=bottom,
            width=0.72,
            color=A1C_GROUP_COLORS[
                a1c_group
            ],
            edgecolor="white",
            linewidth=0.8,
            label=a1c_group,
        )

        for index, value in enumerate(values):

            if value >= 8:

                ax.text(
                    x[index],
                    bottom[index] + value / 2,
                    f"{value:.0f}%",
                    ha="center",
                    va="center",
                    fontsize=8,
                )

        bottom += values

    ax.set_xticks(x)

    ax.set_xticklabels(
        PHENOTYPE_ORDER,
        fontsize=9,
    )

    ax.set_ylim(0, 100)

    ax.set_xlabel(
        "Glycemic phenotype",
        fontsize=10,
    )

    ax.set_title(
        title,
        fontsize=11,
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


ax.set_ylabel(
    "Proportion within phenotype (%)",
    fontsize=10,
)

ax.legend(
    title="eA1c category",
    frameon=False,
    fontsize=8,
    title_fontsize=9,
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
)

fig.tight_layout()

r65_save_figure(
    fig,
    "Reviewer6_5_CMC_eA1c_distribution",
)

plt.show()
plt.close(fig)

# %% SOURCE_BLOCK 295
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 06) Variables for intra-phenotype comparisons
# ============================================================

KEY_METABOLIC_VARIABLES = [
    "HOMA_IR",
    "Matsuda",
    "HOMA_B",
    "IGI",
    "DI",
    "CPI",
]


VARIABLE_INFORMATION = {

    # Clinical/metabolic
    "Age": {
        "section": "Clinical/metabolic",
        "label": "Age, years",
    },
    "BMI": {
        "section": "Clinical/metabolic",
        "label": "BMI, kg/m²",
    },
    "DM_Duration": {
        "section": "Clinical/metabolic",
        "label": "Diabetes duration, years",
    },
    "FBS": {
        "section": "Clinical/metabolic",
        "label": "Fasting glucose, mg/dL",
    },
    "HbA1c": {
        "section": "Clinical/metabolic",
        "label": "HbA1c, %",
    },
    "TG": {
        "section": "Clinical/metabolic",
        "label": "Triglycerides, mg/dL",
    },
    "LDL": {
        "section": "Clinical/metabolic",
        "label": "LDL cholesterol, mg/dL",
    },
    "ALT": {
        "section": "Clinical/metabolic",
        "label": "ALT, IU/L",
    },

    # OGTT/beta-cell function
    "insulin 0": {
        "section": "OGTT/beta-cell function",
        "label": "Fasting insulin",
    },
    "c-peptide 0": {
        "section": "OGTT/beta-cell function",
        "label": "Fasting C-peptide",
    },
    "HOMA_IR": {
        "section": "OGTT/beta-cell function",
        "label": "HOMA-IR",
    },
    "Matsuda": {
        "section": "OGTT/beta-cell function",
        "label": "Matsuda index",
    },
    "HOMA_B": {
        "section": "OGTT/beta-cell function",
        "label": "HOMA-B",
    },
    "IGI": {
        "section": "OGTT/beta-cell function",
        "label": "IGI",
    },
    "DI": {
        "section": "OGTT/beta-cell function",
        "label": "DI",
    },
    "CPI": {
        "section": "OGTT/beta-cell function",
        "label": "CPI",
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


available_variables = {
    variable: information
    for variable, information
    in VARIABLE_INFORMATION.items()
    if variable in r65_cmc.columns
}

missing_variables = [
    variable
    for variable in VARIABLE_INFORMATION
    if variable not in r65_cmc.columns
]

print(
    "Available comparison variables:",
    len(available_variables),
)

if missing_variables:
    print(
        "Missing variables:",
        missing_variables,
    )

# %% SOURCE_BLOCK 296
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 07) Intra-phenotype overall tests
# ============================================================

MIN_GROUP_N = 5


def format_median_iqr_n(values):

    values = pd.to_numeric(
        values,
        errors="coerce",
    ).dropna()

    if len(values) == 0:
        return "NA"

    median = values.median()
    q1 = values.quantile(0.25)
    q3 = values.quantile(0.75)

    return (
        f"{median:.2f} "
        f"[{q1:.2f}–{q3:.2f}] "
        f"(n={len(values)})"
    )


statistics_rows = []

for phenotype in PHENOTYPE_ORDER:

    phenotype_df = r65_cmc.loc[
        r65_cmc[
            "phenotype"
        ] == phenotype
    ].copy()

    for variable, information in (
        available_variables.items()
    ):

        row = {
            "Phenotype": phenotype,
            "Section": information["section"],
            "Variable": information["label"],
            "Source_column": variable,
        }

        eligible_groups = []
        eligible_group_names = []

        for a1c_group in A1C_GROUP_ORDER:

            values = pd.to_numeric(
                phenotype_df.loc[
                    phenotype_df[
                        "A1c_group"
                    ] == a1c_group,
                    variable,
                ],
                errors="coerce",
            ).dropna()

            row[a1c_group] = (
                format_median_iqr_n(values)
            )

            row[f"n_{a1c_group}"] = len(values)

            if len(values) >= MIN_GROUP_N:

                eligible_groups.append(
                    values.to_numpy(dtype=float)
                )

                eligible_group_names.append(
                    a1c_group
                )

        row["Groups_tested"] = " | ".join(
            eligible_group_names
        )

        row["Test"] = "Not tested"
        row["Statistic"] = np.nan
        row["P_value"] = np.nan

        if len(eligible_groups) >= 2:
            adjusted=group_test(phenotype_df,variable,'A1c_group',eligible_group_names,min_n=MIN_GROUP_N)
            row['Test']='Covariate-adjusted rank OLS HC3'
            row['Statistic']=adjusted.statistic;row['P_value']=adjusted.pvalue
            row['Model_n']=adjusted.n;row['Model_status']=adjusted.status

        statistics_rows.append(row)


r65_statistics = pd.DataFrame(
    statistics_rows
)

# %% SOURCE_BLOCK 297
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 08) BH-FDR correction
# ============================================================

r65_statistics["FDR_q_value"] = np.nan

valid_p = r65_statistics[
    "P_value"
].notna()

r65_statistics['FDR_q_value']=adjusted_bh(r65_statistics.P_value)

r65_statistics["FDR_significant"] = (
    r65_statistics[
        "FDR_q_value"
    ] < 0.05
)


display(
    r65_statistics[[
        "Phenotype",
        "Variable",
        "Groups_tested",
        "Test",
        "P_value",
        "FDR_q_value",
        "FDR_significant",
    ]]
)

# %% SOURCE_BLOCK 298
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 09) Pairwise MWU with Holm correction
# ============================================================

pairwise_rows = []

significant_tests = r65_statistics.loc[
    r65_statistics[
        "FDR_significant"
    ] == True
].copy()


for _, overall_row in significant_tests.iterrows():

    phenotype = overall_row["Phenotype"]
    variable = overall_row["Source_column"]

    phenotype_df = r65_cmc.loc[
        r65_cmc[
            "phenotype"
        ] == phenotype
    ].copy()

    group_values = {}

    for a1c_group in A1C_GROUP_ORDER:

        values = pd.to_numeric(
            phenotype_df.loc[
                phenotype_df[
                    "A1c_group"
                ] == a1c_group,
                variable,
            ],
            errors="coerce",
        ).dropna()

        if len(values) >= MIN_GROUP_N:
            group_values[a1c_group] = values

    local_rows = []

    for group1, group2 in combinations(
        group_values.keys(),
        2,
    ):

        result = group_test(phenotype_df,variable,'A1c_group',[group1,group2],min_n=MIN_GROUP_N)

        local_rows.append({
            "Phenotype": phenotype,
            "Variable": variable,
            "Group_1": group1,
            "Group_2": group2,
            "n_1": len(group_values[group1]),
            "n_2": len(group_values[group2]),
            "Adjusted_Wald_statistic": float(result.statistic),
            "P_value": float(result.pvalue),
        })

    if local_rows:

        local_df = pd.DataFrame(local_rows)

        local_df["Holm_adjusted_P"] = (
            adjusted_bh(local_df['P_value'],method='holm')
        )

        local_df["Significant"] = (
            local_df[
                "Holm_adjusted_P"
            ] < 0.05
        )

        pairwise_rows.append(local_df)


if pairwise_rows:

    r65_pairwise = pd.concat(
        pairwise_rows,
        ignore_index=True,
    )

else:

    r65_pairwise = pd.DataFrame(
        columns=[
            "Phenotype",
            "Variable",
            "Group_1",
            "Group_2",
            "n_1",
            "n_2",
            "Adjusted_Wald_statistic",
            "P_value",
            "Holm_adjusted_P",
            "Significant",
        ]
    )


display(r65_pairwise)

# %% SOURCE_BLOCK 299
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 10) Phenotype-specific 2 × 3 metabolic figures
# ============================================================

METRIC_LABELS = {
    "HOMA_IR": "HOMA-IR",
    "Matsuda": "Matsuda index",
    "HOMA_B": "HOMA-B",
    "IGI": "IGI",
    "DI": "DI",
    "CPI": "CPI",
}


def format_stat_value(value):

    if pd.isna(value):
        return "NA"

    if value < 0.001:
        return "<0.001"

    return f"{value:.3f}"


for phenotype in PHENOTYPE_ORDER:

    phenotype_df = r65_cmc.loc[
        r65_cmc[
            "phenotype"
        ] == phenotype
    ].copy()

    fig, axes = plt.subplots(
        nrows=2,
        ncols=3,
        figsize=(10.8, 7.4),
    )

    axes = axes.flatten()

    for ax, metric in zip(
        axes,
        KEY_METABOLIC_VARIABLES,
    ):

        plot_df = phenotype_df[[
            "A1c_group",
            metric,
        ]].copy()

        plot_df[metric] = pd.to_numeric(
            plot_df[metric],
            errors="coerce",
        )

        plot_df = plot_df.dropna(
            subset=[
                "A1c_group",
                metric,
            ]
        )

        sns.boxplot(
            data=plot_df,
            x="A1c_group",
            y=metric,
            order=A1C_GROUP_ORDER,
            hue="A1c_group",
            hue_order=A1C_GROUP_ORDER,
            palette=A1C_GROUP_COLORS,
            width=0.58,
            linewidth=0.9,
            showfliers=False,
            legend=False,
            ax=ax,
        )

        sns.stripplot(
            data=plot_df,
            x="A1c_group",
            y=metric,
            order=A1C_GROUP_ORDER,
            color="black",
            size=3.2,
            jitter=0.20,
            alpha=0.55,
            ax=ax,
            zorder=5,
        )

        metric_stat = r65_statistics.loc[
            (
                r65_statistics[
                    "Phenotype"
                ] == phenotype
            )
            & (
                r65_statistics[
                    "Source_column"
                ] == metric
            )
        ]

        if metric_stat.empty:
            stat_text = "Not tested"

        else:

            stat_row = metric_stat.iloc[0]

            if stat_row["Test"] == "Not tested":
                stat_text = "Not tested"

            else:

                test_name = (
                    "KW"
                    if stat_row["Test"]
                    == "Covariate-adjusted rank OLS HC3"
                    else "MWU"
                )

                stat_text = (
                    f"{test_name} "
                    f"q={format_stat_value(stat_row['FDR_q_value'])}"
                )

        ax.set_title(
            f"{METRIC_LABELS[metric]}\n{stat_text}",
            fontsize=10,
        )

        ax.set_xlabel("")

        ax.set_ylabel(
            METRIC_LABELS[metric],
            fontsize=9,
        )

        ax.set_xticklabels(
            [
                "<5.7%",
                "5.7–<6.5%",
                "≥6.5%",
            ],
            rotation=25,
            ha="right",
        )

        ax.tick_params(
            axis="both",
            labelsize=8,
        )

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)


    fig.suptitle(
        (
            f"{phenotype}: metabolic characteristics "
            "across CGM-derived eA1c categories"
        ),
        fontsize=13,
        y=1.01,
    )

    fig.tight_layout()

    r65_save_figure(
        fig,
        (
            f"Reviewer6_5_{phenotype}_"
            "metabolic_indices_by_eA1c"
        ),
    )

    plt.show()
    plt.close(fig)

# %% SOURCE_BLOCK 300
from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# ============================================================
# 11) Save Reviewer 6-5 tables
# ============================================================

EXCEL_PATH = (
    R65_RESULT_DIR
    / "Reviewer6_5_intra_phenotype_A1c_analysis.xlsx"
)

STATISTICS_CSV_PATH = (
    R65_RESULT_DIR
    / "Reviewer6_5_intra_phenotype_statistics.csv"
)

PAIRWISE_CSV_PATH = (
    R65_RESULT_DIR
    / "Reviewer6_5_pairwise_posthoc.csv"
)


r65_statistics.to_csv(
    STATISTICS_CSV_PATH,
    index=False,
)

r65_pairwise.to_csv(
    PAIRWISE_CSV_PATH,
    index=False,
)


with pd.ExcelWriter(
    EXCEL_PATH,
    engine="openpyxl",
) as writer:

    cmc_count_table.to_excel(
        writer,
        sheet_name="CMC_eA1c_counts",
    )

    cmc_percentage_table.to_excel(
        writer,
        sheet_name="CMC_eA1c_percent",
    )

    r65_statistics.to_excel(
        writer,
        sheet_name="CMC_all_statistics",
        index=False,
    )

    r65_pairwise.to_excel(
        writer,
        sheet_name="CMC_pairwise_posthoc",
        index=False,
    )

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

            worksheet.column_dimensions[
                column_cells[0].column_letter
            ].width = min(
                maximum_length + 2,
                35,
            )


print("Saved:")
print(EXCEL_PATH)
print(STATISTICS_CSV_PATH)
print(PAIRWISE_CSV_PATH)

# Manuscript-ready tables use the exact same statistics as the figures.
s9 = r65_statistics.loc[r65_statistics["Source_column"].isin(KEY_METABOLIC_VARIABLES)].copy()
s9["Phenotype"] = s9["Phenotype"].astype(str).replace({"EHH": "EHHR"})
s9.to_csv(R65_RESULT_DIR / "TableS09_eA1c_exact.csv", index=False)
pretty = s9[["Phenotype", "Variable", *A1C_GROUP_ORDER, "Groups_tested", "P_value", "FDR_q_value"]].copy()
for c in ["P_value", "FDR_q_value"]:
    pretty[c] = pretty[c].map(lambda v: "Not tested" if pd.isna(v) else ("<0.001" if v < .001 else f"{v:.4f}"))
pretty.to_csv(R65_RESULT_DIR / "TableS09_eA1c_copy_paste.tsv", sep="\t", index=False)
pretty.to_html(R65_RESULT_DIR / "TableS09_eA1c_copy_paste.html", index=False)
display(pretty)

response = ("We thank the reviewer for highlighting within-phenotype heterogeneity. We evaluated metabolic differences across CGM-derived eA1c strata within each reference-projected phenotype in the CMC cohort, where clinical and metabolic measurements were available. Strata were defined directly from stored CMC eA1C values using thresholds of <5.7%, 5.7–<6.5%, and ≥6.5%; the REF eA1c calculation was not used. Laboratory-measured HbA1c was retained as a separate outcome rather than used to define the strata. Comparisons used the original outcome-specific minimum of five observations per stratum, omnibus tests, joint BH correction, and within-comparison Holm-adjusted post hoc tests. Insulin-treated participants were excluded from HOMA-IR and HOMA-B analyses. This CMC analysis addresses the requested eA1c-based comparison in an independent metabolic-phenotyping cohort; it does not directly establish metabolic differences in the KP-CGM cohort. See Response Table 6-5 / Table S9.")
response += "\n\nCMC stratification definition: " + formula_name
response += "\nNumber of valid tests in the BH family: " + str(int(valid_p.sum()))
response += "\n\nMetabolic omnibus results with q < 0.05:\n" + s9.loc[s9["FDR_significant"], ["Phenotype", "Variable", "P_value", "FDR_q_value"]].to_string(index=False)
response += "\n\nMetabolic pairwise results with Holm P < 0.05:\n" + r65_pairwise.loc[r65_pairwise["Variable"].isin(KEY_METABOLIC_VARIABLES) & r65_pairwise["Significant"].eq(True)].to_string(index=False)
(R65_RESULT_DIR / "Response65_updated_draft.txt").write_text(response, encoding="utf-8")
print("Tables, copy-paste HTML/TSV, legend and response draft:", R65_RESULT_DIR)

legend=MODEL_LEGEND + " Within each phenotype, stored CMC eA1C strata are compared with covariate-adjusted rank OLS HC3; post-hoc adjusted Wald tests use Holm correction."
(R65_RESULT_DIR / "TableS09_legend.txt").write_text(legend, encoding="utf-8")

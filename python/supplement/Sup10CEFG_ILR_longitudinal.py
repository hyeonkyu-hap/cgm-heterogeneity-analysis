# Used by manuscript/response entries: Sup10CEFG
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup10CEFG | ILR CREDO-K longitudinal sensitivity
# Response: No verified counterpart
# Shared execution group: Sup10CEFG (same run may contain DIFFERENT panels)
# Input keys: ref, followup
# Edit / trace: session.trace("Sup10CEFG")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: Response04_03
"""Sup10CEFG: ILR CREDO-K longitudinal sensitivity
원본 셀: [327]
필요 입력: ['ref', 'followup']
상태: needs_version_check
교정 projection 후보 셀은 있으나 최신 C/E/F/G 합본/통계 연결은 미확인. canonical/ILR 입력을 서로 대체하지 않음.

실행: Workbench의 session.run("Sup10CEFG")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

_required_source_context = ['ck_ref_raw', 'ck_fu', 'ck_7_coordinates', 'ck_7_ordering', 'ck_fit_gams', 'ck_project_to_reference', 'ref_annotation', 'ck_ilr_coordinates', 'ck_ilr_ordering', 'ck_canonical_ref']
_missing_context = [name for name in _required_source_context if name not in globals()]
if _missing_context:
    raise RuntimeError("원본 전처리/모델 객체 연결이 필요합니다: " + ", ".join(_missing_context) + "; docs/OWNER_AND_MISSING_CHECKLIST.md 참조")


# ============================================================
# CREDO-K corrected projection
#
# Critical correction:
#   REF file:
#     TAR/HBGI/TBR/LBGI/MAGE are already log1p-transformed
#   CREDO-K:
#     TAR/HBGI/TBR/LBGI/MAGE are raw and require log1p
#
# This cell overwrites the incorrect projection results.
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.spatial import cKDTree
from scipy.stats import (
    spearmanr,
    wilcoxon,
    friedmanchisquare,
)
from sklearn.metrics import (
    adjusted_rand_score,
    normalized_mutual_info_score,
)


# ============================================================
# 01. Verify required existing objects
# ============================================================

required_objects = [
    "ck_ref_raw",
    "ck_fu",
    "ck_7_coordinates",
    "ck_7_ordering",
    "ck_ilr_coordinates",
    "ck_ilr_ordering",
    "ck_canonical_ref",
    "ref_annotation",
    "ck_fit_gams",
    "ck_project_to_reference",
    "ck_normalize_to_reference",
    "ck_safe_wilcoxon",
    "ck_format_p",
    "CK_OUTPUT_DIR",
]

missing_objects = [
    name
    for name in required_objects
    if name not in globals()
]

if missing_objects:
    raise NameError(
        "Run the previous complete CREDO-K cell first.\n"
        f"Missing objects: {missing_objects}"
    )


# ============================================================
# 02. Feature definitions
# ============================================================

FEATURES_7 = [
    "TITR",
    "TAR",
    "HBGI",
    "TBR",
    "LBGI",
    "CV",
    "MAGE",
]

FEATURES_ILR = [
    "TITR",
    "HBGI",
    "LBGI",
    "CV",
    "MAGE",
    "range_ILR1_TAR_vs_TBR",
    "range_ILR2_TIR_vs_out_of_range",
]

SKEWED_FEATURES = [
    "TAR",
    "HBGI",
    "TBR",
    "LBGI",
    "MAGE",
]

ZERO_REPLACEMENT = 0.0001


# ============================================================
# 03. Correct 7-feature preprocessing
# ============================================================

# REF is already log1p-transformed for the skewed variables
ref_7_unscaled = (
    ck_ref_raw[
        FEATURES_7
    ]
    .apply(
        pd.to_numeric,
        errors="coerce",
    )
    .copy()
)

# CREDO-K contains raw values
fu_7_unscaled = (
    ck_fu[
        FEATURES_7
    ]
    .apply(
        pd.to_numeric,
        errors="coerce",
    )
    .copy()
)

for column in SKEWED_FEATURES:
    fu_7_unscaled.loc[
        fu_7_unscaled[column] < 0,
        column,
    ] = np.nan

    fu_7_unscaled[column] = np.log1p(
        fu_7_unscaled[column]
    )


# Scale CREDO-K using REF preprocessing parameters
means_7 = ref_7_unscaled.mean()
sds_7 = ref_7_unscaled.std(ddof=1)

ref_7_scaled = (
    ref_7_unscaled - means_7
) / sds_7

fu_7_scaled = (
    fu_7_unscaled - means_7
) / sds_7


# ============================================================
# 04. Correct ILR preprocessing
# ============================================================

def calculate_ilr_from_raw_composition(
    tir,
    tar,
    tbr,
    zero_replacement=0.0001,
):
    composition = pd.DataFrame({
        "TIR": pd.to_numeric(
            tir,
            errors="coerce",
        ),
        "TAR": pd.to_numeric(
            tar,
            errors="coerce",
        ),
        "TBR": pd.to_numeric(
            tbr,
            errors="coerce",
        ),
    })

    # Convert percentages to proportions
    composition = composition / 100.0

    invalid_negative = (
        composition < 0
    ).any(axis=1)

    composition.loc[
        invalid_negative,
        :
    ] = np.nan

    composition = composition.mask(
        composition <= 0,
        zero_replacement,
    )

    # Closure
    composition = composition.div(
        composition.sum(axis=1),
        axis=0,
    )

    tir_closed = composition["TIR"]
    tar_closed = composition["TAR"]
    tbr_closed = composition["TBR"]

    ilr1 = (
        np.sqrt(1 / 2)
        * np.log(
            tar_closed / tbr_closed
        )
    )

    ilr2 = (
        np.sqrt(2 / 3)
        * np.log(
            tir_closed
            / np.sqrt(
                tar_closed * tbr_closed
            )
        )
    )

    return ilr1, ilr2


# ------------------------------------------------------------
# REF composition:
# TIR is untransformed;
# TAR and TBR must be back-transformed from log1p
# ------------------------------------------------------------

ref_tar_raw = np.expm1(
    pd.to_numeric(
        ck_ref_raw["TAR"],
        errors="coerce",
    )
)

ref_tbr_raw = np.expm1(
    pd.to_numeric(
        ck_ref_raw["TBR"],
        errors="coerce",
    )
)

ref_tir_raw = pd.to_numeric(
    ck_ref_raw["TIR"],
    errors="coerce",
)

ref_ilr1, ref_ilr2 = (
    calculate_ilr_from_raw_composition(
        tir=ref_tir_raw,
        tar=ref_tar_raw,
        tbr=ref_tbr_raw,
        zero_replacement=ZERO_REPLACEMENT,
    )
)


# ------------------------------------------------------------
# CREDO-K composition is already raw percentage
# ------------------------------------------------------------

fu_ilr1, fu_ilr2 = (
    calculate_ilr_from_raw_composition(
        tir=ck_fu["TIR"],
        tar=ck_fu["TAR"],
        tbr=ck_fu["TBR"],
        zero_replacement=ZERO_REPLACEMENT,
    )
)


# ------------------------------------------------------------
# Construct REF ILR features
# REF HBGI/LBGI/MAGE are already log1p-transformed
# ------------------------------------------------------------

ref_ilr_unscaled = pd.DataFrame(
    index=ck_ref_raw.index
)

ref_ilr_unscaled["TITR"] = (
    pd.to_numeric(
        ck_ref_raw["TITR"],
        errors="coerce",
    )
)

ref_ilr_unscaled["HBGI"] = (
    pd.to_numeric(
        ck_ref_raw["HBGI"],
        errors="coerce",
    )
)

ref_ilr_unscaled["LBGI"] = (
    pd.to_numeric(
        ck_ref_raw["LBGI"],
        errors="coerce",
    )
)

ref_ilr_unscaled["CV"] = (
    pd.to_numeric(
        ck_ref_raw["CV"],
        errors="coerce",
    )
)

ref_ilr_unscaled["MAGE"] = (
    pd.to_numeric(
        ck_ref_raw["MAGE"],
        errors="coerce",
    )
)

ref_ilr_unscaled[
    "range_ILR1_TAR_vs_TBR"
] = ref_ilr1

ref_ilr_unscaled[
    "range_ILR2_TIR_vs_out_of_range"
] = ref_ilr2


# ------------------------------------------------------------
# Construct CREDO-K ILR features
# CREDO-K HBGI/LBGI/MAGE require log1p
# ------------------------------------------------------------

fu_ilr_unscaled = pd.DataFrame(
    index=ck_fu.index
)

fu_ilr_unscaled["TITR"] = (
    pd.to_numeric(
        ck_fu["TITR"],
        errors="coerce",
    )
)

fu_ilr_unscaled["HBGI"] = np.log1p(
    pd.to_numeric(
        ck_fu["HBGI"],
        errors="coerce",
    )
)

fu_ilr_unscaled["LBGI"] = np.log1p(
    pd.to_numeric(
        ck_fu["LBGI"],
        errors="coerce",
    )
)

fu_ilr_unscaled["CV"] = (
    pd.to_numeric(
        ck_fu["CV"],
        errors="coerce",
    )
)

fu_ilr_unscaled["MAGE"] = np.log1p(
    pd.to_numeric(
        ck_fu["MAGE"],
        errors="coerce",
    )
)

fu_ilr_unscaled[
    "range_ILR1_TAR_vs_TBR"
] = fu_ilr1

fu_ilr_unscaled[
    "range_ILR2_TIR_vs_out_of_range"
] = fu_ilr2


means_ilr = ref_ilr_unscaled.mean()
sds_ilr = ref_ilr_unscaled.std(ddof=1)

ref_ilr_scaled = (
    ref_ilr_unscaled - means_ilr
) / sds_ilr

fu_ilr_scaled = (
    fu_ilr_unscaled - means_ilr
) / sds_ilr


# ============================================================
# 05. Confirm corrected scaled feature ranges
# ============================================================

print("=" * 70)
print("Corrected feature preprocessing")
print("=" * 70)

print("\n7-feature scaled ranges")

scaled_7_diagnostic = pd.DataFrame({
    "REF_min":
        ref_7_scaled.min(),
    "REF_max":
        ref_7_scaled.max(),
    "CREDOK_min":
        fu_7_scaled.min(),
    "CREDOK_max":
        fu_7_scaled.max(),
})

display(
    scaled_7_diagnostic.round(3)
)

print("\nILR-feature scaled ranges")

scaled_ilr_diagnostic = pd.DataFrame({
    "REF_min":
        ref_ilr_scaled.min(),
    "REF_max":
        ref_ilr_scaled.max(),
    "CREDOK_min":
        fu_ilr_scaled.min(),
    "CREDOK_max":
        fu_ilr_scaled.max(),
})

display(
    scaled_ilr_diagnostic.round(3)
)


# ============================================================
# 06. Reassemble corrected 7-feature REF model
# ============================================================

ref_model_7 = ck_ref_raw[
    [
        "_merge_id",
    ]
].copy()

for column in FEATURES_7:
    ref_model_7[column] = (
        ref_7_scaled[column]
        .to_numpy()
    )

ref_model_7 = (
    ref_model_7
    .merge(
        ck_7_coordinates[
            [
                "_merge_id",
                "DDR_dim1",
                "DDR_dim2",
            ]
        ],
        on="_merge_id",
        how="inner",
    )
    .merge(
        ck_7_ordering[
            [
                "_merge_id",
                "Pseudotime_7feature",
                "State_7feature",
            ]
        ],
        on="_merge_id",
        how="inner",
    )
    .merge(
        ref_annotation,
        on="_merge_id",
        how="left",
    )
    .dropna(
        subset=(
            FEATURES_7
            + [
                "DDR_dim1",
                "DDR_dim2",
                "Pseudotime_7feature",
                "State_7feature",
                "clinical_cluster",
            ]
        )
    )
    .reset_index(drop=True)
)


# ============================================================
# 07. Reassemble corrected ILR REF model
# ============================================================

ref_model_ilr = ck_ref_raw[
    [
        "_merge_id",
    ]
].copy()

for column in FEATURES_ILR:
    ref_model_ilr[column] = (
        ref_ilr_scaled[column]
        .to_numpy()
    )

ref_model_ilr = (
    ref_model_ilr
    .merge(
        ck_ilr_coordinates[
            [
                "_merge_id",
                "DDR_dim1",
                "DDR_dim2",
            ]
        ],
        on="_merge_id",
        how="inner",
    )
    .merge(
        ck_ilr_ordering[
            [
                "_merge_id",
                "Pseudotime_7feature",
                "State_7feature",
            ]
        ],
        on="_merge_id",
        how="inner",
    )
    .rename(
        columns={
            "Pseudotime_7feature":
                "Pseudotime_ILR",
            "State_7feature":
                "State_ILR",
        }
    )
    .merge(
        ref_annotation,
        on="_merge_id",
        how="left",
    )
    .dropna(
        subset=(
            FEATURES_ILR
            + [
                "DDR_dim1",
                "DDR_dim2",
                "Pseudotime_ILR",
                "State_ILR",
                "clinical_cluster",
            ]
        )
    )
    .reset_index(drop=True)
)

print("\nREF observations:")
print("7-feature:", len(ref_model_7))
print("ILR:", len(ref_model_ilr))


# ============================================================
# 08. Refit coordinate GAMs
# ============================================================

gam_7_dim1, gam_7_dim2 = ck_fit_gams(
    ref_model_7[
        FEATURES_7
    ].to_numpy(dtype=float),
    ref_model_7[
        "DDR_dim1"
    ].to_numpy(dtype=float),
    ref_model_7[
        "DDR_dim2"
    ].to_numpy(dtype=float),
)

gam_ilr_dim1, gam_ilr_dim2 = (
    ck_fit_gams(
        ref_model_ilr[
            FEATURES_ILR
        ].to_numpy(dtype=float),
        ref_model_ilr[
            "DDR_dim1"
        ].to_numpy(dtype=float),
        ref_model_ilr[
            "DDR_dim2"
        ].to_numpy(dtype=float),
    )
)

print("\nCorrected GAMs fitted.")


# ============================================================
# 09. Reproject CREDO-K
# ============================================================

ck_output = ck_fu.copy()

ck_output[
    "mapped_Pseudotime_canonical"
] = pd.to_numeric(
    ck_output[
        "mapped_Pseudotime"
    ],
    errors="coerce",
)

ck_output[
    "mapped_State_canonical"
] = ck_output[
    "mapped_State"
]

ck_output[
    "mapped_clinical_cluster_canonical"
] = (
    ck_output[
        "mapped_clinical_cluster"
    ]
    .astype(str)
    .replace({
        "EHH": "EHHR",
        "nan": np.nan,
    })
)

ck_output = ck_project_to_reference(
    output=ck_output,
    scaled_features=fu_7_scaled,
    feature_names=FEATURES_7,
    gam_dim1=gam_7_dim1,
    gam_dim2=gam_7_dim2,
    reference_model=ref_model_7,
    pseudotime_column=
        "Pseudotime_7feature",
    state_column=
        "State_7feature",
    suffix="7feature",
)

ck_output = ck_project_to_reference(
    output=ck_output,
    scaled_features=fu_ilr_scaled,
    feature_names=FEATURES_ILR,
    gam_dim1=gam_ilr_dim1,
    gam_dim2=gam_ilr_dim2,
    reference_model=ref_model_ilr,
    pseudotime_column=
        "Pseudotime_ILR",
    state_column=
        "State_ILR",
    suffix="ILR",
)


# ============================================================
# 10. Normalize pseudotime
# ============================================================

canonical_pt_column = ck_find_column(
    ck_canonical_ref,
    [
        "Pseudotime",
        "canonical_Pseudotime",
    ],
)

ck_output[
    "mapped_Pseudotime_canonical_norm"
] = ck_normalize_to_reference(
    ck_output[
        "mapped_Pseudotime_canonical"
    ],
    ck_canonical_ref[
        canonical_pt_column
    ],
)

ck_output[
    "mapped_Pseudotime_7feature_norm"
] = ck_normalize_to_reference(
    ck_output[
        "mapped_Pseudotime_7feature"
    ],
    ref_model_7[
        "Pseudotime_7feature"
    ],
)

ck_output[
    "mapped_Pseudotime_ILR_norm"
] = ck_normalize_to_reference(
    ck_output[
        "mapped_Pseudotime_ILR"
    ],
    ref_model_ilr[
        "Pseudotime_ILR"
    ],
)


# ============================================================
# 11. Projection validation
# ============================================================

print("\n" + "=" * 70)
print("Corrected CREDO-K projection")
print("=" * 70)

projection_columns = [
    "pred_dim1_7feature",
    "pred_dim2_7feature",
    "dist_to_ref_7feature",
    "mapped_Pseudotime_7feature",
    "pred_dim1_ILR",
    "pred_dim2_ILR",
    "dist_to_ref_ILR",
    "mapped_Pseudotime_ILR",
]

display(
    ck_output[
        projection_columns
    ].describe().T.round(4)
)

print("\nUnique mapping values")

for column in [
    "mapped_Pseudotime_7feature",
    "mapped_Pseudotime_ILR",
    "mapped_clinical_cluster_7feature",
    "mapped_clinical_cluster_ILR",
]:
    print(
        column,
        ":",
        ck_output[column].nunique(
            dropna=True
        ),
    )


# ============================================================
# 12. Clean phenotype labels
# ============================================================

PT_COLUMNS = {
    "Canonical 8-feature":
        "mapped_Pseudotime_canonical_norm",
    "7-feature without TIR":
        "mapped_Pseudotime_7feature_norm",
    "ILR-transformed composition":
        "mapped_Pseudotime_ILR_norm",
}

CLUSTER_COLUMNS = {
    "Canonical 8-feature":
        "mapped_clinical_cluster_canonical",
    "7-feature without TIR":
        "mapped_clinical_cluster_7feature",
    "ILR-transformed composition":
        "mapped_clinical_cluster_ILR",
}

CLUSTER_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

for column in CLUSTER_COLUMNS.values():
    ck_output[column] = (
        ck_output[column]
        .astype(str)
        .replace({
            "EHH": "EHHR",
            "nan": np.nan,
            "None": np.nan,
        })
    )

model_names = list(
    PT_COLUMNS.keys()
)


# ============================================================
# 13. Overall pseudotime concordance
# ============================================================

concordance_rows = []

for first_index in range(
    len(model_names)
):
    for second_index in range(
        first_index + 1,
        len(model_names),
    ):
        model_1 = model_names[
            first_index
        ]

        model_2 = model_names[
            second_index
        ]

        comparison = (
            ck_output[
                [
                    PT_COLUMNS[model_1],
                    PT_COLUMNS[model_2],
                ]
            ]
            .apply(
                pd.to_numeric,
                errors="coerce",
            )
            .dropna()
        )

        rho, p_value = spearmanr(
            comparison.iloc[:, 0],
            comparison.iloc[:, 1],
        )

        difference = (
            comparison.iloc[:, 0]
            - comparison.iloc[:, 1]
        )

        concordance_rows.append({
            "model_1": model_1,
            "model_2": model_2,
            "n": len(comparison),
            "spearman_rho": rho,
            "spearman_p": p_value,
            "normalized_MAE":
                np.mean(
                    np.abs(difference)
                ),
            "normalized_RMSE":
                np.sqrt(
                    np.mean(
                        difference ** 2
                    )
                ),
        })

pseudotime_concordance = pd.DataFrame(
    concordance_rows
)


# ============================================================
# 14. Phenotype agreement
# ============================================================

phenotype_rows = []

canonical_cluster = (
    CLUSTER_COLUMNS[
        "Canonical 8-feature"
    ]
)

for model_name in [
    "7-feature without TIR",
    "ILR-transformed composition",
]:
    alternative_cluster = (
        CLUSTER_COLUMNS[
            model_name
        ]
    )

    comparison = (
        ck_output[
            [
                canonical_cluster,
                alternative_cluster,
            ]
        ]
        .dropna()
    )

    phenotype_rows.append({
        "comparison":
            "Canonical 8-feature vs "
            + model_name,
        "n": len(comparison),
        "exact_agreement":
            np.mean(
                comparison.iloc[:, 0]
                == comparison.iloc[:, 1]
            ),
        "ARI":
            adjusted_rand_score(
                comparison.iloc[:, 0],
                comparison.iloc[:, 1],
            ),
        "NMI":
            normalized_mutual_info_score(
                comparison.iloc[:, 0],
                comparison.iloc[:, 1],
            ),
    })

phenotype_agreement = pd.DataFrame(
    phenotype_rows
)


# ============================================================
# 15. Longitudinal analysis
# ============================================================

VISIT_ORDER = [
    "V1",
    "V2",
    "V3",
]

longitudinal_rows = []
delta_tables = {}

for model_name, pt_column in (
    PT_COLUMNS.items()
):
    wide = (
        ck_output
        .pivot_table(
            index="original_id",
            columns="visit_serial",
            values=pt_column,
            aggfunc="median",
            observed=False,
        )
        .reindex(
            columns=VISIT_ORDER
        )
    )

    complete_three = wide.dropna(
        subset=VISIT_ORDER
    )

    complete_v1_v3 = (
        wide.dropna(
            subset=[
                "V1",
                "V3",
            ]
        )
        .copy()
    )

    complete_v1_v3[
        "delta_V3_minus_V1"
    ] = (
        complete_v1_v3["V3"]
        - complete_v1_v3["V1"]
    )

    delta_tables[model_name] = (
        complete_v1_v3[
            [
                "delta_V3_minus_V1"
            ]
        ]
        .rename(
            columns={
                "delta_V3_minus_V1":
                    model_name
            }
        )
    )

    if len(complete_three) >= 3:
        friedman_stat, friedman_p = (
            friedmanchisquare(
                complete_three["V1"],
                complete_three["V2"],
                complete_three["V3"],
            )
        )
    else:
        friedman_stat = np.nan
        friedman_p = np.nan

    v1_v3_p = ck_safe_wilcoxon(
        complete_v1_v3["V1"],
        complete_v1_v3["V3"],
    )

    longitudinal_rows.append({
        "model": model_name,
        "n_complete":
            len(complete_three),
        "V1_median":
            complete_three["V1"].median(),
        "V2_median":
            complete_three["V2"].median(),
        "V3_median":
            complete_three["V3"].median(),
        "median_delta_V3_minus_V1":
            complete_v1_v3[
                "delta_V3_minus_V1"
            ].median(),
        "mean_delta_V3_minus_V1":
            complete_v1_v3[
                "delta_V3_minus_V1"
            ].mean(),
        "friedman_statistic":
            friedman_stat,
        "friedman_p":
            friedman_p,
        "wilcoxon_V1_vs_V3_p":
            v1_v3_p,
    })

longitudinal_summary = pd.DataFrame(
    longitudinal_rows
)


# ============================================================
# 16. Concordance of V1→V3 changes
# ============================================================

delta_comparison = pd.concat(
    delta_tables.values(),
    axis=1,
    join="inner",
)

delta_concordance_rows = []

for model_name in [
    "7-feature without TIR",
    "ILR-transformed composition",
]:
    comparison = (
        delta_comparison[
            [
                "Canonical 8-feature",
                model_name,
            ]
        ]
        .dropna()
    )

    rho, p_value = spearmanr(
        comparison[
            "Canonical 8-feature"
        ],
        comparison[
            model_name
        ],
    )

    same_direction = (
        np.sign(
            comparison[
                "Canonical 8-feature"
            ]
        )
        == np.sign(
            comparison[
                model_name
            ]
        )
    )

    delta_concordance_rows.append({
        "comparison":
            "Canonical 8-feature vs "
            + model_name,
        "n": len(comparison),
        "spearman_rho":
            rho,
        "spearman_p":
            p_value,
        "same_direction_n":
            int(same_direction.sum()),
        "same_direction_percent":
            same_direction.mean() * 100,
        "mean_absolute_delta_difference":
            np.mean(
                np.abs(
                    comparison[
                        "Canonical 8-feature"
                    ]
                    - comparison[
                        model_name
                    ]
                )
            ),
    })

delta_concordance = pd.DataFrame(
    delta_concordance_rows
)


# ============================================================
# 17. Corrected final figure
# ============================================================

MODEL_COLORS = {
    "Canonical 8-feature":
        "#D55E00",
    "7-feature without TIR":
        "#0072B2",
    "ILR-transformed composition":
        "#009E73",
}

CLUSTER_COLORS = dict(CGM_PHENOTYPE_COLORS)

VISIT_X = {
    "V1": 0,
    "V2": 1,
    "V3": 2,
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [
        "DejaVu Sans",
    ],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, axes = plt.subplots(
    2,
    3,
    figsize=(12.8, 8.0),
)

for column_index, model_name in enumerate(
    model_names
):
    pt_column = PT_COLUMNS[
        model_name
    ]

    cluster_column = (
        CLUSTER_COLUMNS[
            model_name
        ]
    )

    ax = axes[
        0,
        column_index,
    ]

    for _, participant_data in (
        ck_output
        .groupby(
            "original_id",
            observed=True,
        )
    ):
        participant_data = (
            participant_data
            .dropna(
                subset=[
                    "visit_serial",
                    pt_column,
                ]
            )
            .sort_values(
                "visit_serial"
            )
        )

        if len(participant_data) < 2:
            continue

        x_values = [
            VISIT_X[str(visit)]
            for visit in participant_data[
                "visit_serial"
            ].astype(str)
        ]

        y_values = pd.to_numeric(
            participant_data[
                pt_column
            ],
            errors="coerce",
        )

        ax.plot(
            x_values,
            y_values,
            color="gray",
            linewidth=0.7,
            alpha=0.35,
        )

        ax.scatter(
            x_values,
            y_values,
            s=15,
            color="gray",
            alpha=0.50,
            edgecolors="none",
        )

    medians = (
        ck_output
        .groupby(
            "visit_serial",
            observed=False,
        )[pt_column]
        .median()
        .reindex(
            VISIT_ORDER
        )
    )

    ax.plot(
        [
            VISIT_X[visit]
            for visit in VISIT_ORDER
        ],
        medians.values,
        color=MODEL_COLORS[
            model_name
        ],
        linewidth=2.8,
        marker="o",
        markersize=6,
        markeredgecolor="black",
        markeredgewidth=0.4,
        zorder=4,
    )

    current_stat = (
        longitudinal_summary.loc[
            longitudinal_summary[
                "model"
            ]
            == model_name
        ]
        .iloc[0]
    )

    ax.text(
        0.03,
        0.97,
        (
            f"Median ΔV3−V1="
            f"{current_stat['median_delta_V3_minus_V1']:.3f}\n"
            f"Wilcoxon P"
            f"{ck_format_p(current_stat['wilcoxon_V1_vs_V3_p'])}"
        ),
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8,
    )

    ax.set_title(
        model_name,
        fontsize=10,
        fontweight="bold",
    )

    ax.set_xticks([
        0,
        1,
        2,
    ])

    ax.set_xticklabels(
        VISIT_ORDER
    )

    ax.set_xlim(
        -0.15,
        2.15,
    )

    ax.set_ylim(
        -0.05,
        1.05,
    )

    ax.set_xlabel(
        "Visit"
    )

    if column_index == 0:
        ax.set_ylabel(
            "Normalized mapped pseudotime"
        )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Phenotype proportions
    ax = axes[
        1,
        column_index,
    ]

    count_table = (
        pd.crosstab(
            ck_output[
                "visit_serial"
            ],
            ck_output[
                cluster_column
            ],
        )
        .reindex(
            index=VISIT_ORDER,
            columns=CLUSTER_ORDER,
            fill_value=0,
        )
    )

    proportion_table = (
        count_table
        .div(
            count_table.sum(axis=1),
            axis=0,
        )
        .fillna(0)
        * 100
    )

    bottom = np.zeros(
        len(VISIT_ORDER)
    )

    for cluster in CLUSTER_ORDER:
        values = (
            proportion_table[
                cluster
            ]
            .to_numpy()
        )

        ax.bar(
            np.arange(
                len(VISIT_ORDER)
            ),
            values,
            bottom=bottom,
            width=0.72,
            color=CLUSTER_COLORS[
                cluster
            ],
            edgecolor="white",
            linewidth=0.6,
            label=cluster,
        )

        bottom += values

    ax.set_xticks(
        np.arange(
            len(VISIT_ORDER)
        )
    )

    ax.set_xticklabels(
        VISIT_ORDER
    )

    ax.set_ylim(
        0,
        100,
    )

    ax.set_xlabel(
        "Visit"
    )

    if column_index == 0:
        ax.set_ylabel(
            "Phenotype proportion (%)"
        )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


handles, labels = (
    axes[1, 2]
    .get_legend_handles_labels()
)

fig.legend(
    handles,
    labels,
    title="Mapped phenotype",
    frameon=False,
    ncol=5,
    loc="lower center",
    bbox_to_anchor=(
        0.5,
        -0.01,
    ),
)

fig.suptitle(
    (
        "CREDO-K longitudinal stability after addressing "
        "CGM compositional dependence"
    ),
    fontsize=13,
    fontweight="bold",
    y=1.01,
)

fig.tight_layout(
    rect=[
        0,
        0.07,
        1,
        0.98,
    ],
    h_pad=2.2,
    w_pad=1.4,
)

CORRECTED_FIGURE_BASE = (
    CK_OUTPUT_DIR
    / "Reviewer4_3_CREDO_K_three_model_stability_CORRECTED"
)

cgm_savefig(fig,
    CORRECTED_FIGURE_BASE.with_suffix(
        ".pdf"
    ),
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
)

cgm_savefig(fig,
    CORRECTED_FIGURE_BASE.with_suffix(
        ".tiff"
    ),
    dpi=600,
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
    pil_kwargs={
        "compression": "tiff_lzw"
    },
)

cgm_savefig(fig,
    CORRECTED_FIGURE_BASE.with_suffix(
        ".png"
    ),
    dpi=300,
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
)

plt.show()
plt.close(fig)


# ============================================================
# 18. Save corrected results
# ============================================================

ck_output.to_csv(
    CK_OUTPUT_DIR
    / "CREDO_K_72visits_three_model_projection_CORRECTED.csv",
    index=False,
)

pseudotime_concordance.to_csv(
    CK_OUTPUT_DIR
    / "CREDO_K_pseudotime_concordance_CORRECTED.csv",
    index=False,
)

phenotype_agreement.to_csv(
    CK_OUTPUT_DIR
    / "CREDO_K_phenotype_agreement_CORRECTED.csv",
    index=False,
)

longitudinal_summary.to_csv(
    CK_OUTPUT_DIR
    / "CREDO_K_longitudinal_summary_CORRECTED.csv",
    index=False,
)

delta_comparison.to_csv(
    CK_OUTPUT_DIR
    / "CREDO_K_V1_to_V3_changes_CORRECTED.csv",
)

delta_concordance.to_csv(
    CK_OUTPUT_DIR
    / "CREDO_K_V1_to_V3_change_concordance_CORRECTED.csv",
    index=False,
)


# ============================================================
# 19. Display corrected results
# ============================================================

print("\n" + "=" * 70)
print("CORRECTED CREDO-K ANALYSIS COMPLETED")
print("=" * 70)

print("\nPseudotime concordance")
display(
    pseudotime_concordance.round(4)
)

print("\nPhenotype agreement")
display(
    phenotype_agreement.round(4)
)

print("\nLongitudinal pseudotime summary")
display(
    longitudinal_summary.round(4)
)

print("\nV1-to-V3 change concordance")
display(
    delta_concordance.round(4)
)

print("\nMapped phenotype counts by visit")

for model_name, cluster_column in (
    CLUSTER_COLUMNS.items()
):
    print("\n", model_name)

    display(
        pd.crosstab(
            ck_output[
                "visit_serial"
            ],
            ck_output[
                cluster_column
            ],
        )
        .reindex(
            index=VISIT_ORDER,
            columns=CLUSTER_ORDER,
            fill_value=0,
        )
    )

print("\nCorrected figure:")
print(
    CORRECTED_FIGURE_BASE.with_suffix(
        ".pdf"
    )
)

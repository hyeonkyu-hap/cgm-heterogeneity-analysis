# R49_DISPLAY_COORDINATES_V2
# Used by manuscript/response entries: Sup04BC, TableS10, Response04_09
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 340
# ============================================================
# Fixed canonical CMC projection path
# ============================================================

from pathlib import Path
import pandas as pd

CMC_PROJECTED_PATH = Path(
    "/CGM_PROJECT/"
    "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

if not CMC_PROJECTED_PATH.exists():
    raise FileNotFoundError(
        f"CMC projection file not found:\n{CMC_PROJECTED_PATH}"
    )

cmc_projected = pd.read_csv(
    CMC_PROJECTED_PATH,
    low_memory=False,
)

required_columns = [
    "id",
    "TIR",
    "TITR",
    "TAR",
    "HBGI",
    "TBR",
    "LBGI",
    "CV",
    "MAGE",
    "snap_dim1",
    "snap_dim2",
    "mapped_Pseudotime",
    "mapped_clinical_cluster",
]

missing_columns = [
    column
    for column in required_columns
    if column not in cmc_projected.columns
]

if missing_columns:
    raise KeyError(
        "Required columns are missing:\n"
        f"{missing_columns}"
    )

if len(cmc_projected) != 832:
    raise ValueError(
        f"Expected 832 CMC participants, "
        f"but found {len(cmc_projected)}."
    )

print("=" * 70)
print("CANONICAL CMC MAPPING LOADED")
print("=" * 70)

print("Path:")
print(CMC_PROJECTED_PATH)

print("\nShape:", cmc_projected.shape)
print("Unique participants:", cmc_projected["id"].nunique())

print("\nMapped phenotype counts:")
print(
    cmc_projected[
        "mapped_clinical_cluster"
    ].value_counts()
)

display(
    cmc_projected[
        [
            "id",
            "snap_dim1",
            "snap_dim2",
            "dist_to_ref",
            "mapped_Pseudotime",
            "mapped_clinical_cluster",
        ]
    ].head()
)

# %% SOURCE_BLOCK 341
# ============================================================
# STEP 2. Check REF–CMC feature ranges and units
# ============================================================

from pathlib import Path
import numpy as np
import pandas as pd

PROJECT_DIR = Path("/CGM_PROJECT")

REF_INPUT_PATH = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
    / "ddrtree_inputs"
    / "ref_ddrtree_input_8vars.csv"
)

if not REF_INPUT_PATH.exists():
    raise FileNotFoundError(
        f"REF DDRTree input file not found:\n{REF_INPUT_PATH}"
    )

ref_input = pd.read_csv(
    REF_INPUT_PATH,
    low_memory=False,
)

# REF와 CMC에서 동일한 변수를 가리키는 열
FEATURE_MAP = {
    "TIR": "70_to_180",
    "TITR": "TITR",
    "TAR": "above_180",
    "HBGI": "hbgi",
    "TBR": "below_70",
    "LBGI": "lbgi",
    "CV": "cv_glu",
    "MAGE": "mage",
}

missing_ref = [
    ref_column
    for ref_column in FEATURE_MAP.values()
    if ref_column not in ref_input.columns
]

missing_cmc = [
    cmc_column
    for cmc_column in FEATURE_MAP
    if cmc_column not in cmc_projected.columns
]

if missing_ref:
    raise KeyError(
        f"Missing REF columns: {missing_ref}\n"
        f"Available REF columns:\n{ref_input.columns.tolist()}"
    )

if missing_cmc:
    raise KeyError(
        f"Missing CMC columns: {missing_cmc}"
    )

range_rows = []

for cmc_column, ref_column in FEATURE_MAP.items():

    ref_values = pd.to_numeric(
        ref_input[ref_column],
        errors="coerce",
    )

    cmc_values = pd.to_numeric(
        cmc_projected[cmc_column],
        errors="coerce",
    )
    if cmc_column in {"TAR", "HBGI", "TBR", "LBGI", "MAGE"}:
        cmc_values = np.expm1(cmc_values)

    ref_iqr = (
        ref_values.quantile(0.75)
        - ref_values.quantile(0.25)
    )

    cmc_iqr = (
        cmc_values.quantile(0.75)
        - cmc_values.quantile(0.25)
    )

    range_rows.append({
        "feature": cmc_column,

        "REF_n": ref_values.notna().sum(),
        "REF_min": ref_values.min(),
        "REF_Q1": ref_values.quantile(0.25),
        "REF_median": ref_values.median(),
        "REF_Q3": ref_values.quantile(0.75),
        "REF_max": ref_values.max(),

        "CMC_n": cmc_values.notna().sum(),
        "CMC_min": cmc_values.min(),
        "CMC_Q1": cmc_values.quantile(0.25),
        "CMC_median": cmc_values.median(),
        "CMC_Q3": cmc_values.quantile(0.75),
        "CMC_max": cmc_values.max(),

        "CMC_to_REF_median_ratio": (
            cmc_values.median()
            / ref_values.median()
            if ref_values.median() != 0
            else np.nan
        ),

        "CMC_to_REF_IQR_ratio": (
            cmc_iqr / ref_iqr
            if ref_iqr != 0
            else np.nan
        ),
    })

feature_range_table = pd.DataFrame(
    range_rows
)

print("=" * 70)
print("REF–CMC FEATURE RANGE CHECK")
print("=" * 70)

print("REF shape:", ref_input.shape)
print("CMC shape:", cmc_projected.shape)

display(
    feature_range_table.round(4)
)

# Percentage composition checks
ref_composition_sum = (
    pd.to_numeric(
        ref_input["70_to_180"],
        errors="coerce",
    )
    + pd.to_numeric(
        ref_input["above_180"],
        errors="coerce",
    )
    + pd.to_numeric(
        ref_input["below_70"],
        errors="coerce",
    )
)

cmc_composition_sum = (
    pd.to_numeric(
        cmc_projected["TIR"],
        errors="coerce",
    )
    + pd.to_numeric(
        np.expm1(cmc_projected["TAR"]),
        errors="coerce",
    )
    + pd.to_numeric(
        np.expm1(cmc_projected["TBR"]),
        errors="coerce",
    )
)

print("\nREF TIR + TAR + TBR:")
display(
    ref_composition_sum.describe().round(4)
)

print("\nCMC TIR + TAR + TBR:")
display(
    cmc_composition_sum.describe().round(4)
)

# Save
RANGE_OUTPUT_PATH = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
    / "reviewer_external_projection_validation"
    / "REF_CMC_feature_range_check.csv"
)

RANGE_OUTPUT_PATH.parent.mkdir(
    parents=True,
    exist_ok=True,
)

feature_range_table.to_csv(
    RANGE_OUTPUT_PATH,
    index=False,
)

print("\nSaved:")
print(RANGE_OUTPUT_PATH)

# %% SOURCE_BLOCK 342
# ============================================================
# STEP 3. Feature-space support / OOD analysis
#
# IMPORTANT:
# TAR, HBGI, TBR, LBGI and MAGE are already log1p-transformed
# in both ref_input and cmc_projected.
# Do not apply log1p again.
# ============================================================

from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.preprocessing import RobustScaler
from sklearn.neighbors import NearestNeighbors

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------

K_NEIGHBORS = 15

FEATURE_MAP = {
    "TIR": "70_to_180",
    "TITR": "TITR",
    "TAR": "above_180",
    "HBGI": "hbgi",
    "TBR": "below_70",
    "LBGI": "lbgi",
    "CV": "cv_glu",
    "MAGE": "mage",
}

REF_FEATURES = list(FEATURE_MAP.values())
CMC_FEATURES = list(FEATURE_MAP.keys())


# ------------------------------------------------------------
# 2. Prepare feature matrices
# ------------------------------------------------------------

ref_feature_df = ref_input[
    ["id"] + REF_FEATURES
].copy()

cmc_feature_df = cmc_projected[
    ["id"] + CMC_FEATURES
].copy()

# Rename CMC columns to the same names as REF
cmc_feature_df = cmc_feature_df.rename(
    columns={
        cmc_name: ref_name
        for cmc_name, ref_name in FEATURE_MAP.items()
    }
)

for feature in REF_FEATURES:
    ref_feature_df[feature] = pd.to_numeric(
        ref_feature_df[feature],
        errors="coerce",
    )

    cmc_feature_df[feature] = pd.to_numeric(
        cmc_feature_df[feature],
        errors="coerce",
    )

ref_feature_df = (
    ref_feature_df
    .dropna(subset=REF_FEATURES)
    .reset_index(drop=True)
)

cmc_feature_df = (
    cmc_feature_df
    .dropna(subset=REF_FEATURES)
    .reset_index(drop=True)
)

print("Complete REF observations:", len(ref_feature_df))
print("Complete CMC observations:", len(cmc_feature_df))

if len(cmc_feature_df) != 832:
    raise ValueError(
        f"Expected 832 complete CMC observations, "
        f"found {len(cmc_feature_df)}."
    )


# ------------------------------------------------------------
# 3. Fit scaler using REF only
#
# This matches the original GAM projection preprocessing.
# ------------------------------------------------------------

support_scaler = RobustScaler()

X_ref_support = support_scaler.fit_transform(
    ref_feature_df[REF_FEATURES]
)

X_cmc_support = support_scaler.transform(
    cmc_feature_df[REF_FEATURES]
)

if not np.isfinite(X_ref_support).all():
    raise ValueError(
        "REF standardized matrix contains non-finite values."
    )

if not np.isfinite(X_cmc_support).all():
    raise ValueError(
        "CMC standardized matrix contains non-finite values."
    )


# ------------------------------------------------------------
# 4. REF support-distance distribution
#
# For each REF observation:
# mean distance to its 15 nearest OTHER REF observations.
# ------------------------------------------------------------

ref_neighbor_model = NearestNeighbors(
    n_neighbors=K_NEIGHBORS + 1,
    metric="euclidean",
    algorithm="auto",
)

ref_neighbor_model.fit(
    X_ref_support
)

ref_distances, ref_neighbor_indices = (
    ref_neighbor_model.kneighbors(
        X_ref_support
    )
)

# Column 0 is the same observation itself
ref_support_distance = (
    ref_distances[:, 1:].mean(axis=1)
)


# ------------------------------------------------------------
# 5. CMC distance to REF support
#
# For each CMC participant:
# mean distance to 15 nearest REF observations.
# ------------------------------------------------------------

cmc_neighbor_model = NearestNeighbors(
    n_neighbors=K_NEIGHBORS,
    metric="euclidean",
    algorithm="auto",
)

cmc_neighbor_model.fit(
    X_ref_support
)

cmc_distances, cmc_neighbor_indices = (
    cmc_neighbor_model.kneighbors(
        X_cmc_support
    )
)

cmc_support_distance = (
    cmc_distances.mean(axis=1)
)


# ------------------------------------------------------------
# 6. REF-calibrated support thresholds
# ------------------------------------------------------------

threshold_p95 = np.quantile(
    ref_support_distance,
    0.95,
)

threshold_p99 = np.quantile(
    ref_support_distance,
    0.99,
)

sorted_ref_distances = np.sort(
    ref_support_distance
)

cmc_support_percentile = (
    np.searchsorted(
        sorted_ref_distances,
        cmc_support_distance,
        side="right",
    )
    / len(sorted_ref_distances)
)

feature_support_result = pd.DataFrame({
    "id": cmc_feature_df["id"].to_numpy(),

    "feature_support_distance":
        cmc_support_distance,

    "feature_support_percentile":
        cmc_support_percentile,

    "supported_at_REF_p95":
        cmc_support_distance <= threshold_p95,

    "supported_at_REF_p99":
        cmc_support_distance <= threshold_p99,

    "nearest_REF_id":
        ref_feature_df.iloc[
            cmc_neighbor_indices[:, 0]
        ]["id"].to_numpy(),

    "nearest_REF_distance":
        cmc_distances[:, 0],
})


# ------------------------------------------------------------
# 7. Summary
# ------------------------------------------------------------

feature_support_summary = pd.DataFrame([{
    "n_REF": len(ref_feature_df),
    "n_CMC": len(feature_support_result),
    "k_neighbors": K_NEIGHBORS,

    "REF_support_distance_median":
        np.median(ref_support_distance),

    "REF_support_distance_p95":
        threshold_p95,

    "REF_support_distance_p99":
        threshold_p99,

    "CMC_support_distance_median":
        np.median(cmc_support_distance),

    "CMC_support_distance_p95":
        np.quantile(cmc_support_distance, 0.95),

    "CMC_supported_at_REF_p95_n":
        int(
            feature_support_result[
                "supported_at_REF_p95"
            ].sum()
        ),

    "CMC_supported_at_REF_p95_percent":
        100 * feature_support_result[
            "supported_at_REF_p95"
        ].mean(),

    "CMC_supported_at_REF_p99_n":
        int(
            feature_support_result[
                "supported_at_REF_p99"
            ].sum()
        ),

    "CMC_supported_at_REF_p99_percent":
        100 * feature_support_result[
            "supported_at_REF_p99"
        ].mean(),
}])

print("\n" + "=" * 70)
print("FEATURE-SPACE SUPPORT ANALYSIS")
print("=" * 70)

display(
    feature_support_summary.T.round(4)
)

print("\nCMC support-distance distribution:")
display(
    feature_support_result[
        [
            "feature_support_distance",
            "feature_support_percentile",
            "supported_at_REF_p95",
            "supported_at_REF_p99",
        ]
    ].describe().round(4)
)


# ------------------------------------------------------------
# 8. Support by mapped phenotype
# ------------------------------------------------------------

phenotype_data = cmc_projected[
    ["id", "mapped_clinical_cluster"]
].copy()

feature_support_result = (
    feature_support_result
    .merge(
        phenotype_data,
        on="id",
        how="left",
        validate="one_to_one",
    )
)

support_by_phenotype = (
    feature_support_result
    .groupby(
        "mapped_clinical_cluster",
        observed=True,
    )
    .agg(
        n=("id", "size"),

        median_support_distance=(
            "feature_support_distance",
            "median",
        ),

        median_support_percentile=(
            "feature_support_percentile",
            "median",
        ),

        supported_p95_n=(
            "supported_at_REF_p95",
            "sum",
        ),

        supported_p95_percent=(
            "supported_at_REF_p95",
            lambda x: 100 * x.mean(),
        ),

        supported_p99_percent=(
            "supported_at_REF_p99",
            lambda x: 100 * x.mean(),
        ),
    )
    .reset_index()
)

print("\nSupport by mapped phenotype:")
display(
    support_by_phenotype.round(3)
)


# ------------------------------------------------------------
# 9. Save
# ------------------------------------------------------------

SUPPORT_DIR = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
    / "reviewer_external_projection_validation"
)

SUPPORT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

feature_support_result.to_csv(
    SUPPORT_DIR
    / "CMC_feature_space_support_by_participant.csv",
    index=False,
)

feature_support_summary.to_csv(
    SUPPORT_DIR
    / "CMC_feature_space_support_summary.csv",
    index=False,
)

support_by_phenotype.to_csv(
    SUPPORT_DIR
    / "CMC_feature_space_support_by_phenotype.csv",
    index=False,
)

print("\nSaved to:")
print(SUPPORT_DIR)

# %% SOURCE_BLOCK 343
# ============================================================
# STEP 4. DDRTree-space support and phenotype confidence
# ============================================================

from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

# ------------------------------------------------------------
# 1. Paths and settings
# ------------------------------------------------------------

K_PHENOTYPE = 25

PIPELINE_DIR = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
)

REF_DDRTREE_PATH = (
    PIPELINE_DIR
    / "ddrtree_inputs"
    / "ddrtree_output.csv"
)

REF_PHENOTYPE_PATH = (
    PIPELINE_DIR
    / "reviewer_4_3_compositional_sensitivity"
    / "REF_mapped_obs_with_clinical_cluster_ILR.csv"
)

SUPPORT_DIR = (
    PIPELINE_DIR
    / "reviewer_external_projection_validation"
)

if not REF_DDRTREE_PATH.exists():
    raise FileNotFoundError(
        f"REF DDRTree file not found:\n{REF_DDRTREE_PATH}"
    )

if not REF_PHENOTYPE_PATH.exists():
    raise FileNotFoundError(
        f"REF phenotype file not found:\n{REF_PHENOTYPE_PATH}"
    )


# ------------------------------------------------------------
# 2. Helper
# ------------------------------------------------------------

def normalize_id(series):
    return (
        series.astype(str)
        .str.strip()
        .str.replace(r"\.0+$", "", regex=True)
    )


def identify_id_column(df):
    for column in [
        "id",
        "original_id",
        "_merge_id",
    ]:
        if column in df.columns:
            return column

    raise KeyError(
        f"ID column not found:\n{df.columns.tolist()}"
    )


# ------------------------------------------------------------
# 3. Load REF coordinates and phenotype annotation
# ------------------------------------------------------------

ref_ddr = pd.read_csv(
    REF_DDRTREE_PATH,
    low_memory=False,
)

ref_phenotype = pd.read_csv(
    REF_PHENOTYPE_PATH,
    low_memory=False,
)

ref_ddr_id_col = identify_id_column(ref_ddr)
ref_pheno_id_col = identify_id_column(ref_phenotype)

ref_ddr["_id_key"] = normalize_id(
    ref_ddr[ref_ddr_id_col]
)

ref_phenotype["_id_key"] = normalize_id(
    ref_phenotype[ref_pheno_id_col]
)

if "clinical_cluster" not in ref_phenotype.columns:
    raise KeyError(
        "clinical_cluster was not found in REF phenotype file.\n"
        f"Available columns:\n{ref_phenotype.columns.tolist()}"
    )

required_ddr_columns = [
    "DDR_dim1",
    "DDR_dim2",
    "Pseudotime",
    "State",
]

missing_ddr_columns = [
    column
    for column in required_ddr_columns
    if column not in ref_ddr.columns
]

if missing_ddr_columns:
    raise KeyError(
        f"Missing REF DDRTree columns: {missing_ddr_columns}"
    )

ref_annotation = (
    ref_ddr[
        [
            "_id_key",
            "DDR_dim1",
            "DDR_dim2",
            "Pseudotime",
            "State",
        ]
    ]
    .merge(
        ref_phenotype[
            [
                "_id_key",
                "clinical_cluster",
            ]
        ].drop_duplicates("_id_key"),
        on="_id_key",
        how="left",
        validate="one_to_one",
    )
)

for column in [
    "DDR_dim1",
    "DDR_dim2",
    "Pseudotime",
]:
    ref_annotation[column] = pd.to_numeric(
        ref_annotation[column],
        errors="coerce",
    )

ref_annotation = ref_annotation.dropna(
    subset=[
        "DDR_dim1",
        "DDR_dim2",
        "Pseudotime",
        "clinical_cluster",
    ]
).reset_index(drop=True)

print("=" * 70)
print("REF DDRTREE ANNOTATION")
print("=" * 70)

print("REF observations:", len(ref_annotation))

print("\nPhenotype counts:")
print(
    ref_annotation[
        "clinical_cluster"
    ].value_counts()
)


# ------------------------------------------------------------
# 4. Prepare the saved CMC graph-snapped coordinates.
# Original unsnapped pred_dim1 is not available in CMC_CGM.csv.
# ------------------------------------------------------------

cmc_embedding = cmc_projected[
    [
        "id",
        "snap_dim1",
        "snap_dim2",
        "dist_to_ref",
        "mapped_Pseudotime",
        "mapped_State",
        "mapped_clinical_cluster",
    ]
].copy()

for column in [
    "snap_dim1",
    "snap_dim2",
    "dist_to_ref",
    "mapped_Pseudotime",
]:
    cmc_embedding[column] = pd.to_numeric(
        cmc_embedding[column],
        errors="coerce",
    )

cmc_embedding = cmc_embedding.dropna(
    subset=[
        "snap_dim1", "snap_dim2", "dist_to_ref",
        "mapped_clinical_cluster",
    ]
).reset_index(drop=True)

if len(cmc_embedding) != 832:
    raise ValueError(
        f"Expected 832 complete CMC observations, "
        f"found {len(cmc_embedding)}."
    )

ref_coordinates = ref_annotation[
    ["DDR_dim1", "DDR_dim2"]
].to_numpy(dtype=float)

cmc_snapped_coordinates = cmc_embedding[
    ["snap_dim1", "snap_dim2"]
].to_numpy(dtype=float)


# ------------------------------------------------------------
# 5. REF DDRTree-space nearest-neighbor distribution
#
# Each REF observation to its nearest OTHER REF observation.
# ------------------------------------------------------------

ref_coordinate_nn = NearestNeighbors(
    n_neighbors=2,
    metric="euclidean",
)

ref_coordinate_nn.fit(
    ref_coordinates
)

ref_coordinate_distances, _ = (
    ref_coordinate_nn.kneighbors(
        ref_coordinates
    )
)

ref_embedding_support_distance = (
    ref_coordinate_distances[:, 1]
)

embedding_threshold_p95 = np.quantile(
    ref_embedding_support_distance,
    0.95,
)

embedding_threshold_p99 = np.quantile(
    ref_embedding_support_distance,
    0.99,
)


# ------------------------------------------------------------
# 6. CMC distance to nearest REF trajectory position
# ------------------------------------------------------------

cmc_coordinate_nn = NearestNeighbors(
    n_neighbors=1,
    metric="euclidean",
)

cmc_coordinate_nn.fit(
    ref_coordinates
)

cmc_coordinate_distances, nearest_positions = (
    cmc_coordinate_nn.kneighbors(
        cmc_snapped_coordinates
    )
)

cmc_embedding["snap_nearest_REF_distance"] = (
    cmc_coordinate_distances[:, 0]
)

cmc_embedding["nearest_REF_position"] = (
    nearest_positions[:, 0]
)

# Snap-to-nearest-REF distance and stored pre-snap dist_to_ref are distinct.
# Do not compare or equate them.
print("Graph-snapped coordinate distance to nearest REF (median):",
      cmc_embedding["snap_nearest_REF_distance"].median())

sorted_ref_embedding_distance = np.sort(
    ref_embedding_support_distance
)

cmc_embedding["embedding_support_percentile"] = (
    np.searchsorted(
        sorted_ref_embedding_distance,
        cmc_embedding["snap_nearest_REF_distance"],
        side="right",
    )
    / len(sorted_ref_embedding_distance)
)

cmc_embedding["embedding_supported_at_REF_p95"] = (
    cmc_embedding["snap_nearest_REF_distance"]
    <= embedding_threshold_p95
)

cmc_embedding["embedding_supported_at_REF_p99"] = (
    cmc_embedding["snap_nearest_REF_distance"]
    <= embedding_threshold_p99
)


# ------------------------------------------------------------
# 7. Local phenotype mapping confidence
#
# Fraction of the 25 nearest REF observations having the
# same phenotype as the assigned phenotype.
# ------------------------------------------------------------

phenotype_nn = NearestNeighbors(
    n_neighbors=K_PHENOTYPE,
    metric="euclidean",
)

phenotype_nn.fit(
    ref_coordinates
)

neighbor_distances, neighbor_positions = (
    phenotype_nn.kneighbors(
        cmc_snapped_coordinates
    )
)

ref_labels = (
    ref_annotation["clinical_cluster"]
    .astype(str)
    .to_numpy()
)

assigned_confidences = []
majority_labels = []
majority_proportions = []
normalized_entropies = []

phenotype_probabilities = {
    phenotype: []
    for phenotype in [
        "SE",
        "EHHR",
        "MH",
        "HHV",
        "HLV",
    ]
}

for row_index, positions in enumerate(
    neighbor_positions
):
    labels = ref_labels[positions]

    frequencies = (
        pd.Series(labels)
        .value_counts(normalize=True)
    )

    assigned_label = str(
        cmc_embedding.loc[
            row_index,
            "mapped_clinical_cluster",
        ]
    )

    assigned_confidences.append(
        frequencies.get(
            assigned_label,
            0.0,
        )
    )

    majority_labels.append(
        frequencies.index[0]
    )

    majority_proportions.append(
        frequencies.iloc[0]
    )

    probabilities = frequencies.to_numpy(
        dtype=float
    )

    entropy = -np.sum(
        probabilities
        * np.log(
            probabilities + 1e-12
        )
    )

    normalized_entropy = (
        entropy / np.log(5)
    )

    normalized_entropies.append(
        normalized_entropy
    )

    for phenotype in phenotype_probabilities:
        phenotype_probabilities[
            phenotype
        ].append(
            frequencies.get(
                phenotype,
                0.0,
            )
        )

cmc_embedding["assigned_label_confidence"] = (
    assigned_confidences
)

cmc_embedding["local_majority_phenotype"] = (
    majority_labels
)

cmc_embedding["local_majority_proportion"] = (
    majority_proportions
)

cmc_embedding["local_phenotype_entropy"] = (
    normalized_entropies
)

for phenotype, values in phenotype_probabilities.items():
    cmc_embedding[
        f"local_probability_{phenotype}"
    ] = values

cmc_embedding["majority_matches_assigned"] = (
    cmc_embedding["local_majority_phenotype"]
    == cmc_embedding["mapped_clinical_cluster"]
)

cmc_embedding["high_confidence_80"] = (
    cmc_embedding["assigned_label_confidence"]
    >= 0.80
)

cmc_embedding["high_confidence_60"] = (
    cmc_embedding["assigned_label_confidence"]
    >= 0.60
)


# ------------------------------------------------------------
# 8. Summary
# ------------------------------------------------------------

embedding_support_summary = pd.DataFrame([{
    "n_REF": len(ref_annotation),
    "n_CMC": len(cmc_embedding),
    "phenotype_neighbor_k": K_PHENOTYPE,

    "REF_nearest_distance_median":
        np.median(ref_embedding_support_distance),

    "REF_nearest_distance_p95":
        embedding_threshold_p95,

    "REF_nearest_distance_p99":
        embedding_threshold_p99,

    "CMC_snap_distance_to_REF_median":
        cmc_embedding[
            "snap_nearest_REF_distance"
        ].median(),

    "CMC_snap_distance_to_REF_p95":
        cmc_embedding[
            "snap_nearest_REF_distance"
        ].quantile(0.95),

    "embedding_supported_p95_n":
        int(
            cmc_embedding[
                "embedding_supported_at_REF_p95"
            ].sum()
        ),

    "embedding_supported_p95_percent":
        100 * cmc_embedding[
            "embedding_supported_at_REF_p95"
        ].mean(),

    "embedding_supported_p99_n":
        int(
            cmc_embedding[
                "embedding_supported_at_REF_p99"
            ].sum()
        ),

    "embedding_supported_p99_percent":
        100 * cmc_embedding[
            "embedding_supported_at_REF_p99"
        ].mean(),

    "median_assigned_label_confidence":
        cmc_embedding[
            "assigned_label_confidence"
        ].median(),

    "majority_matches_assigned_n":
        int(
            cmc_embedding[
                "majority_matches_assigned"
            ].sum()
        ),

    "majority_matches_assigned_percent":
        100 * cmc_embedding[
            "majority_matches_assigned"
        ].mean(),

    "high_confidence_80_n":
        int(
            cmc_embedding[
                "high_confidence_80"
            ].sum()
        ),

    "high_confidence_80_percent":
        100 * cmc_embedding[
            "high_confidence_80"
        ].mean(),

    "high_confidence_60_percent":
        100 * cmc_embedding[
            "high_confidence_60"
        ].mean(),
}])

confidence_by_phenotype = (
    cmc_embedding
    .groupby(
        "mapped_clinical_cluster",
        observed=True,
    )
    .agg(
        n=("id", "size"),

        median_snap_distance_to_REF=(
            "snap_nearest_REF_distance",
            "median",
        ),

        embedding_supported_p95_percent=(
            "embedding_supported_at_REF_p95",
            lambda x: 100 * x.mean(),
        ),

        median_assigned_confidence=(
            "assigned_label_confidence",
            "median",
        ),

        majority_match_percent=(
            "majority_matches_assigned",
            lambda x: 100 * x.mean(),
        ),

        high_confidence_80_percent=(
            "high_confidence_80",
            lambda x: 100 * x.mean(),
        ),
    )
    .reset_index()
)

print("\n" + "=" * 70)
print("SNAPPED DDRTREE-SPACE SUPPORT AND MAPPING CONFIDENCE")
print("=" * 70)

display(
    embedding_support_summary.T.round(4)
)

print("\nConfidence by mapped phenotype:")
display(
    confidence_by_phenotype.round(3)
)


# ------------------------------------------------------------
# 9. Merge with feature-space support
# ------------------------------------------------------------

combined_support = (
    feature_support_result
    .merge(
        cmc_embedding,
        on=[
            "id",
            "mapped_clinical_cluster",
        ],
        how="inner",
        validate="one_to_one",
    )
)

combined_support["joint_supported_p95"] = (
    combined_support["supported_at_REF_p95"]
    & combined_support[
        "embedding_supported_at_REF_p95"
    ]
)

combined_support["joint_supported_p99"] = (
    combined_support["supported_at_REF_p99"]
    & combined_support[
        "embedding_supported_at_REF_p99"
    ]
)

combined_support["supported_and_high_confidence"] = (
    combined_support["joint_supported_p95"]
    & combined_support["high_confidence_80"]
)

joint_summary = pd.DataFrame([{
    "n_CMC": len(combined_support),

    "joint_supported_p95_n":
        int(
            combined_support[
                "joint_supported_p95"
            ].sum()
        ),

    "joint_supported_p95_percent":
        100 * combined_support[
            "joint_supported_p95"
        ].mean(),

    "joint_supported_p99_n":
        int(
            combined_support[
                "joint_supported_p99"
            ].sum()
        ),

    "joint_supported_p99_percent":
        100 * combined_support[
            "joint_supported_p99"
        ].mean(),

    "joint_p95_and_high_confidence_n":
        int(
            combined_support[
                "supported_and_high_confidence"
            ].sum()
        ),

    "joint_p95_and_high_confidence_percent":
        100 * combined_support[
            "supported_and_high_confidence"
        ].mean(),
}])

print("\nJoint feature- and DDRTree-space support:")
display(joint_summary.T.round(4))


# ------------------------------------------------------------
# 10. Save
# ------------------------------------------------------------

cmc_embedding.to_csv(
    SUPPORT_DIR
    / "CMC_DDRTree_space_support_and_confidence.csv",
    index=False,
)

embedding_support_summary.to_csv(
    SUPPORT_DIR
    / "CMC_DDRTree_space_support_summary.csv",
    index=False,
)

confidence_by_phenotype.to_csv(
    SUPPORT_DIR
    / "CMC_mapping_confidence_by_phenotype.csv",
    index=False,
)

combined_support.to_csv(
    SUPPORT_DIR
    / "CMC_combined_projection_support.csv",
    index=False,
)

joint_summary.to_csv(
    SUPPORT_DIR
    / "CMC_joint_projection_support_summary.csv",
    index=False,
)

print("\nSaved to:")
print(SUPPORT_DIR)

# %% SOURCE_BLOCK 344
# ============================================================
# STEP 5. Cross-validated calibration of projection distance
#
# REF observations are projected out-of-fold exactly as an
# external participant would be projected.
# This accounts for GAM prediction error.
# ============================================================

from pathlib import Path
import numpy as np
import pandas as pd

from pygam import LinearGAM, s
from sklearn.model_selection import KFold
from sklearn.preprocessing import RobustScaler
from sklearn.neighbors import NearestNeighbors

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------

N_FOLDS = 5
RANDOM_STATE = 20260921

REF_FEATURES = [
    "70_to_180",
    "TITR",
    "above_180",
    "hbgi",
    "below_70",
    "lbgi",
    "cv_glu",
    "mage",
]


# ------------------------------------------------------------
# 2. Match REF input to the 7,671 DDRTree observations
# ------------------------------------------------------------

ref_input_cv = ref_input.copy()

ref_input_cv["_id_key"] = normalize_id(
    ref_input_cv["id"]
)

ref_cv = (
    ref_annotation[
        [
            "_id_key",
            "DDR_dim1",
            "DDR_dim2",
        ]
    ]
    .merge(
        ref_input_cv[
            ["_id_key"] + REF_FEATURES
        ],
        on="_id_key",
        how="inner",
        validate="one_to_one",
    )
)

for column in (
    REF_FEATURES
    + ["DDR_dim1", "DDR_dim2"]
):
    ref_cv[column] = pd.to_numeric(
        ref_cv[column],
        errors="coerce",
    )

ref_cv = (
    ref_cv
    .dropna(
        subset=(
            REF_FEATURES
            + ["DDR_dim1", "DDR_dim2"]
        )
    )
    .reset_index(drop=True)
)

if len(ref_cv) != 7671:
    raise ValueError(
        f"Expected 7671 matched REF observations, "
        f"found {len(ref_cv)}."
    )

X_ref_raw = ref_cv[
    REF_FEATURES
].to_numpy(dtype=float)

Y_ref = ref_cv[
    ["DDR_dim1", "DDR_dim2"]
].to_numpy(dtype=float)

print("=" * 70)
print("CROSS-VALIDATED PROJECTION CALIBRATION")
print("=" * 70)
print("REF observations:", len(ref_cv))
print("Folds:", N_FOLDS)


# ------------------------------------------------------------
# 3. GAM terms
# ------------------------------------------------------------

gam_terms = s(0)

for feature_index in range(
    1,
    len(REF_FEATURES),
):
    gam_terms = (
        gam_terms
        + s(feature_index)
    )


# ------------------------------------------------------------
# 4. Out-of-fold REF projection
# ------------------------------------------------------------

kf = KFold(
    n_splits=N_FOLDS,
    shuffle=True,
    random_state=RANDOM_STATE,
)

oof_predicted_coordinates = np.full(
    shape=(len(ref_cv), 2),
    fill_value=np.nan,
    dtype=float,
)

oof_projection_distance = np.full(
    shape=len(ref_cv),
    fill_value=np.nan,
    dtype=float,
)

oof_nearest_training_position = np.full(
    shape=len(ref_cv),
    fill_value=-1,
    dtype=int,
)

fold_number = np.full(
    shape=len(ref_cv),
    fill_value=-1,
    dtype=int,
)

for fold, (
    train_index,
    test_index,
) in enumerate(
    kf.split(X_ref_raw),
    start=1,
):
    print(
        f"Fold {fold}/{N_FOLDS}: "
        f"train={len(train_index)}, "
        f"test={len(test_index)}"
    )

    # Fit preprocessing using training REF only
    fold_scaler = RobustScaler()

    X_train = fold_scaler.fit_transform(
        X_ref_raw[train_index]
    )

    X_test = fold_scaler.transform(
        X_ref_raw[test_index]
    )

    # Separate GAMs for the two DDRTree coordinates
    gam_dim1 = LinearGAM(
        gam_terms
    ).fit(
        X_train,
        Y_ref[train_index, 0],
    )

    gam_dim2 = LinearGAM(
        gam_terms
    ).fit(
        X_train,
        Y_ref[train_index, 1],
    )

    predicted_test_coordinates = np.column_stack([
        gam_dim1.predict(X_test),
        gam_dim2.predict(X_test),
    ])

    oof_predicted_coordinates[
        test_index
    ] = predicted_test_coordinates

    # Snap each held-out REF observation only to training REF
    training_coordinate_nn = NearestNeighbors(
        n_neighbors=1,
        metric="euclidean",
    )

    training_coordinate_nn.fit(
        Y_ref[train_index]
    )

    distance, local_position = (
        training_coordinate_nn.kneighbors(
            predicted_test_coordinates
        )
    )

    oof_projection_distance[
        test_index
    ] = distance[:, 0]

    oof_nearest_training_position[
        test_index
    ] = train_index[
        local_position[:, 0]
    ]

    fold_number[test_index] = fold


# ------------------------------------------------------------
# 5. Validate cross-validation output
# ------------------------------------------------------------

if not np.isfinite(
    oof_predicted_coordinates
).all():
    raise ValueError(
        "Out-of-fold predicted coordinates contain missing values."
    )

if not np.isfinite(
    oof_projection_distance
).all():
    raise ValueError(
        "Out-of-fold projection distances contain missing values."
    )


# ------------------------------------------------------------
# 6. REF-calibrated thresholds including GAM error
# ------------------------------------------------------------

cv_threshold_p95 = np.quantile(
    oof_projection_distance,
    0.95,
)

cv_threshold_p99 = np.quantile(
    oof_projection_distance,
    0.99,
)

cmc_projection_distance = (
    cmc_embedding["dist_to_ref"]
    .to_numpy(dtype=float)
)

sorted_cv_distance = np.sort(
    oof_projection_distance
)

cmc_cv_percentile = (
    np.searchsorted(
        sorted_cv_distance,
        cmc_projection_distance,
        side="right",
    )
    / len(sorted_cv_distance)
)

cmc_embedding[
    "CV_calibrated_projection_percentile"
] = cmc_cv_percentile

cmc_embedding[
    "CV_calibrated_supported_p95"
] = (
    cmc_projection_distance
    <= cv_threshold_p95
)

cmc_embedding[
    "CV_calibrated_supported_p99"
] = (
    cmc_projection_distance
    <= cv_threshold_p99
)


# ------------------------------------------------------------
# 7. REF cross-validation results
# ------------------------------------------------------------

ref_cv_output = ref_cv[
    [
        "_id_key",
        "DDR_dim1",
        "DDR_dim2",
    ]
].copy()

ref_cv_output["fold"] = fold_number

ref_cv_output[
    "OOF_pred_dim1"
] = oof_predicted_coordinates[:, 0]

ref_cv_output[
    "OOF_pred_dim2"
] = oof_predicted_coordinates[:, 1]

ref_cv_output[
    "OOF_projection_distance"
] = oof_projection_distance

ref_cv_output[
    "OOF_nearest_training_position"
] = oof_nearest_training_position


# ------------------------------------------------------------
# 8. Summary
# ------------------------------------------------------------

cv_calibration_summary = pd.DataFrame([{
    "n_REF": len(ref_cv),
    "n_CMC": len(cmc_embedding),
    "cross_validation_folds": N_FOLDS,

    "REF_OOF_projection_distance_median":
        np.median(
            oof_projection_distance
        ),

    "REF_OOF_projection_distance_p95":
        cv_threshold_p95,

    "REF_OOF_projection_distance_p99":
        cv_threshold_p99,

    "CMC_projection_distance_median":
        np.median(
            cmc_projection_distance
        ),

    "CMC_projection_distance_p95":
        np.quantile(
            cmc_projection_distance,
            0.95,
        ),

    "CMC_CV_calibrated_supported_p95_n":
        int(
            cmc_embedding[
                "CV_calibrated_supported_p95"
            ].sum()
        ),

    "CMC_CV_calibrated_supported_p95_percent":
        100 * cmc_embedding[
            "CV_calibrated_supported_p95"
        ].mean(),

    "CMC_CV_calibrated_supported_p99_n":
        int(
            cmc_embedding[
                "CV_calibrated_supported_p99"
            ].sum()
        ),

    "CMC_CV_calibrated_supported_p99_percent":
        100 * cmc_embedding[
            "CV_calibrated_supported_p99"
        ].mean(),
}])

cv_support_by_phenotype = (
    cmc_embedding
    .groupby(
        "mapped_clinical_cluster",
        observed=True,
    )
    .agg(
        n=("id", "size"),

        median_projection_distance=(
            "dist_to_ref",
            "median",
        ),

        median_CV_calibrated_percentile=(
            "CV_calibrated_projection_percentile",
            "median",
        ),

        supported_p95_n=(
            "CV_calibrated_supported_p95",
            "sum",
        ),

        supported_p95_percent=(
            "CV_calibrated_supported_p95",
            lambda x: 100 * x.mean(),
        ),

        supported_p99_percent=(
            "CV_calibrated_supported_p99",
            lambda x: 100 * x.mean(),
        ),

        median_label_confidence=(
            "assigned_label_confidence",
            "median",
        ),
    )
    .reset_index()
)

print("\nCV-calibrated projection support:")
display(
    cv_calibration_summary.T.round(4)
)

print("\nCV-calibrated support by phenotype:")
display(
    cv_support_by_phenotype.round(3)
)


# ------------------------------------------------------------
# 9. Combine with feature-space support
# ------------------------------------------------------------

final_support = (
    feature_support_result
    .drop(
        columns=[
            "mapped_clinical_cluster"
        ],
        errors="ignore",
    )
    .merge(
        cmc_embedding,
        on="id",
        how="inner",
        validate="one_to_one",
    )
)

final_support[
    "final_joint_support_p95"
] = (
    final_support[
        "supported_at_REF_p95"
    ]
    & final_support[
        "CV_calibrated_supported_p95"
    ]
)

final_support[
    "final_joint_support_p99"
] = (
    final_support[
        "supported_at_REF_p99"
    ]
    & final_support[
        "CV_calibrated_supported_p99"
    ]
)

final_support[
    "final_joint_p95_high_confidence"
] = (
    final_support[
        "final_joint_support_p95"
    ]
    & final_support[
        "high_confidence_80"
    ]
)

final_joint_summary = pd.DataFrame([{
    "n_CMC": len(final_support),

    "feature_supported_p95_percent":
        100 * final_support[
            "supported_at_REF_p95"
        ].mean(),

    "projection_supported_p95_percent":
        100 * final_support[
            "CV_calibrated_supported_p95"
        ].mean(),

    "final_joint_supported_p95_n":
        int(
            final_support[
                "final_joint_support_p95"
            ].sum()
        ),

    "final_joint_supported_p95_percent":
        100 * final_support[
            "final_joint_support_p95"
        ].mean(),

    "final_joint_supported_p99_percent":
        100 * final_support[
            "final_joint_support_p99"
        ].mean(),

    "joint_p95_high_confidence_n":
        int(
            final_support[
                "final_joint_p95_high_confidence"
            ].sum()
        ),

    "joint_p95_high_confidence_percent":
        100 * final_support[
            "final_joint_p95_high_confidence"
        ].mean(),

    "majority_label_match_percent":
        100 * final_support[
            "majority_matches_assigned"
        ].mean(),
}])

print("\nFinal joint support:")
display(
    final_joint_summary.T.round(4)
)


# ------------------------------------------------------------
# 10. Save
# ------------------------------------------------------------

ref_cv_output.to_csv(
    SUPPORT_DIR
    / "REF_5fold_OOF_projection_calibration.csv",
    index=False,
)

cmc_embedding.to_csv(
    SUPPORT_DIR
    / "CMC_CV_calibrated_projection_support.csv",
    index=False,
)

cv_calibration_summary.to_csv(
    SUPPORT_DIR
    / "CMC_CV_calibrated_projection_summary.csv",
    index=False,
)

cv_support_by_phenotype.to_csv(
    SUPPORT_DIR
    / "CMC_CV_calibrated_support_by_phenotype.csv",
    index=False,
)

final_support.to_csv(
    SUPPORT_DIR
    / "CMC_final_combined_projection_support.csv",
    index=False,
)

final_joint_summary.to_csv(
    SUPPORT_DIR
    / "CMC_final_joint_support_summary.csv",
    index=False,
)

print("\nSaved to:")
print(SUPPORT_DIR)

# %% SOURCE_BLOCK 345
# ============================================================
# STEP 6. Export CMC input for independent DDRTree
#
# The variables are already in the same transformed form
# used in the canonical REF DDRTree:
# - TIR, TITR, CV: original scale
# - TAR, HBGI, TBR, LBGI, MAGE: log1p-transformed
#
# Scaling will be performed independently within CMC in R.
# ============================================================

from pathlib import Path
import numpy as np
import pandas as pd

# ------------------------------------------------------------
# 1. Output directory
# ------------------------------------------------------------

CMC_DDRTREE_DIR = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
    / "reviewer_external_projection_validation"
    / "CMC_independent_DDRTree"
)

CMC_DDRTREE_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

CMC_DDRTREE_INPUT_PATH = (
    CMC_DDRTREE_DIR
    / "CMC_independent_DDRTree_input.csv"
)


# ------------------------------------------------------------
# 2. Prepare the same eight variables used in canonical model
# ------------------------------------------------------------

CMC_TO_MODEL_NAMES = {
    "TIR": "70_to_180",
    "TITR": "TITR",
    "TAR": "above_180",
    "HBGI": "hbgi",
    "TBR": "below_70",
    "LBGI": "lbgi",
    "CV": "cv_glu",
    "MAGE": "mage",
}

cmc_independent_input = (
    cmc_projected[
        ["id"] + list(CMC_TO_MODEL_NAMES.keys())
    ]
    .rename(columns=CMC_TO_MODEL_NAMES)
    .copy()
)

model_features = list(
    CMC_TO_MODEL_NAMES.values()
)

for feature in model_features:
    cmc_independent_input[feature] = pd.to_numeric(
        cmc_independent_input[feature],
        errors="coerce",
    )

missing_by_feature = (
    cmc_independent_input[
        model_features
    ]
    .isna()
    .sum()
)

print("Missing values by feature:")
print(missing_by_feature)

if missing_by_feature.sum() > 0:
    raise ValueError(
        "CMC DDRTree input contains missing feature values."
    )

if cmc_independent_input["id"].duplicated().any():
    raise ValueError(
        "Duplicated CMC IDs were found."
    )

if len(cmc_independent_input) != 832:
    raise ValueError(
        f"Expected 832 CMC observations, "
        f"found {len(cmc_independent_input)}."
    )


# ------------------------------------------------------------
# 3. Check feature variance
# ------------------------------------------------------------

feature_variance = (
    cmc_independent_input[
        model_features
    ]
    .var(ddof=1)
)

if (feature_variance <= 0).any():
    zero_variance_features = (
        feature_variance[
            feature_variance <= 0
        ]
        .index
        .tolist()
    )

    raise ValueError(
        "Zero-variance features found: "
        f"{zero_variance_features}"
    )


# ------------------------------------------------------------
# 4. Save unscaled transformed input
# ------------------------------------------------------------

cmc_independent_input.to_csv(
    CMC_DDRTREE_INPUT_PATH,
    index=False,
)

print("\n" + "=" * 70)
print("CMC INDEPENDENT DDRTREE INPUT CREATED")
print("=" * 70)

print("Path:")
print(CMC_DDRTREE_INPUT_PATH)

print("\nShape:")
print(cmc_independent_input.shape)

print("\nFeature summary:")
display(
    cmc_independent_input[
        model_features
    ]
    .describe()
    .T
    .round(4)
)

print("\nPreview:")
display(
    cmc_independent_input.head()
)

# %% SOURCE_BLOCK 349
# ============================================================
# STEP 8. Compare REF projection with independent CMC DDRTree
# ============================================================

from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.linalg import orthogonal_procrustes
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr, pearsonr

from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler
from sklearn.manifold import trustworthiness

warnings.filterwarnings("ignore")


# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

COMPARISON_DIR = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
    / "reviewer_external_projection_validation"
)

CMC_DDRTREE_DIR = (
    COMPARISON_DIR
    / "CMC_independent_DDRTree"
)

INDEPENDENT_COORDINATE_PATH = (
    CMC_DDRTREE_DIR
    / "CMC_independent_DDRTree_coordinates_robust_root.csv"
)

INDEPENDENT_TOPOLOGY_PATH = (
    CMC_DDRTREE_DIR
    / "CMC_independent_DDRTree_topology_summary.csv"
)

CMC_INPUT_PATH = (
    CMC_DDRTREE_DIR
    / "CMC_independent_DDRTree_input.csv"
)

FIGDIR = COMPARISON_DIR / "figures"
TABLEDIR = COMPARISON_DIR / "tables"

FIGDIR.mkdir(
    parents=True,
    exist_ok=True,
)

TABLEDIR.mkdir(
    parents=True,
    exist_ok=True,
)

required_paths = [
    INDEPENDENT_COORDINATE_PATH,
    CMC_INPUT_PATH,
]

missing_paths = [
    path for path in required_paths
    if not path.exists()
]

if missing_paths:
    raise FileNotFoundError(
        "Required files were not found:\n"
        + "\n".join(map(str, missing_paths))
    )


# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------

def normalize_id(series):
    return (
        series.astype(str)
        .str.strip()
        .str.replace(r"\.0+$", "", regex=True)
    )


def normalize_01(values):
    values = np.asarray(
        values,
        dtype=float,
    )

    minimum = np.nanmin(values)
    maximum = np.nanmax(values)

    if maximum <= minimum:
        return np.zeros(
            len(values),
            dtype=float,
        )

    return (
        values - minimum
    ) / (
        maximum - minimum
    )


def procrustes_align(reference, target):
    """
    Center and Frobenius-normalize both embeddings,
    then optimally rotate/reflect target onto reference.
    """

    reference = np.asarray(
        reference,
        dtype=float,
    )

    target = np.asarray(
        target,
        dtype=float,
    )

    reference_centered = (
        reference
        - reference.mean(axis=0)
    )

    target_centered = (
        target
        - target.mean(axis=0)
    )

    reference_scaled = (
        reference_centered
        / np.linalg.norm(
            reference_centered
        )
    )

    target_scaled = (
        target_centered
        / np.linalg.norm(
            target_centered
        )
    )

    rotation, procrustes_scale = (
        orthogonal_procrustes(
            target_scaled,
            reference_scaled,
        )
    )

    target_aligned = (
        target_scaled @ rotation
    )

    disparity = np.sum(
        (
            reference_scaled
            - target_aligned
        ) ** 2
    )

    return {
        "reference_aligned":
            reference_scaled,

        "target_aligned":
            target_aligned,

        "procrustes_correlation":
            procrustes_scale,

        "procrustes_disparity":
            disparity,
    }


def calculate_knn_overlap(
    coordinates_1,
    coordinates_2,
    k=15,
):
    n = len(coordinates_1)
    k_use = min(k, n - 1)

    model_1 = NearestNeighbors(
        n_neighbors=k_use + 1,
    ).fit(coordinates_1)

    model_2 = NearestNeighbors(
        n_neighbors=k_use + 1,
    ).fit(coordinates_2)

    neighbors_1 = model_1.kneighbors(
        coordinates_1,
        return_distance=False,
    )[:, 1:]

    neighbors_2 = model_2.kneighbors(
        coordinates_2,
        return_distance=False,
    )[:, 1:]

    overlap = np.empty(
        n,
        dtype=float,
    )

    for index in range(n):
        overlap[index] = (
            len(
                set(
                    neighbors_1[index]
                ).intersection(
                    set(
                        neighbors_2[index]
                    )
                )
            )
            / k_use
        )

    return overlap


# ------------------------------------------------------------
# 3. Load
# ------------------------------------------------------------

independent_coordinates = pd.read_csv(
    INDEPENDENT_COORDINATE_PATH,
    low_memory=False,
)

cmc_independent_input = pd.read_csv(
    CMC_INPUT_PATH,
    low_memory=False,
)

# Historical coordinates validated and schema-normalized by stage_independent_cmc().
required = {"CMC_DDR_dim1", "CMC_DDR_dim2", "CMC_independent_Pseudotime_norm"}
missing = required - set(independent_coordinates.columns)
if missing:
    raise KeyError(f"Independent CMC coordinate columns missing: {sorted(missing)}")


if INDEPENDENT_TOPOLOGY_PATH.exists():
    independent_topology = pd.read_csv(
        INDEPENDENT_TOPOLOGY_PATH
    )

    print("Independent CMC topology:")
    display(independent_topology)
else:
    independent_topology = None
    print(
        "[WARNING] Independent topology summary was not found."
    )

independent_coordinates["_id_key"] = (
    normalize_id(
        independent_coordinates["id"]
    )
)

cmc_projected_compare = (
    cmc_projected.copy()
)

cmc_projected_compare["_id_key"] = (
    normalize_id(
        cmc_projected_compare["id"]
    )
)

cmc_independent_input["_id_key"] = (
    normalize_id(
        cmc_independent_input["id"]
    )
)


# ------------------------------------------------------------
# 4. Merge REF-snapped and independently reconstructed results
# ------------------------------------------------------------

comparison_data = (
    cmc_projected_compare[
        [
            "_id_key",
            "snap_dim1",
            "snap_dim2",
            "mapped_Pseudotime",
            "mapped_clinical_cluster",
        ]
    ]
    .merge(
        independent_coordinates.drop(
            columns=["id"],
            errors="ignore",
        ),
        on="_id_key",
        how="inner",
        validate="one_to_one",
    )
    .merge(
        cmc_independent_input.drop(
            columns=["id"],
            errors="ignore",
        ),
        on="_id_key",
        how="inner",
        validate="one_to_one",
    )
)

numeric_columns = [
    "snap_dim1",
    "snap_dim2",
    "mapped_Pseudotime",
    "CMC_DDR_dim1",
    "CMC_DDR_dim2",
    "CMC_independent_Pseudotime_norm",
]

for column in numeric_columns:
    comparison_data[column] = pd.to_numeric(
        comparison_data[column],
        errors="coerce",
    )

comparison_data = comparison_data.dropna(
    subset=numeric_columns
).reset_index(drop=True)

print("=" * 70)
print("CMC REF-SNAPPED VERSUS INDEPENDENT DDRTREE")
print("=" * 70)

print("Matched observations:", len(comparison_data))

if len(comparison_data) != 832:
    raise ValueError(
        f"Expected 832 matched observations, "
        f"found {len(comparison_data)}."
    )


# ------------------------------------------------------------
# 5. Coordinate arrays
#
# Existing snap_dim1/2 represent positions on the REF graph.
# This compares graph-snapped geometry with an independent CMC fit.
# ------------------------------------------------------------

snapped_coordinates = comparison_data[
    [
        "snap_dim1",
        "snap_dim2",
    ]
].to_numpy(dtype=float)

independent_coordinates_array = comparison_data[
    [
        "CMC_DDR_dim1",
        "CMC_DDR_dim2",
    ]
].to_numpy(dtype=float)


# ------------------------------------------------------------
# 6. Procrustes comparison
# ------------------------------------------------------------

alignment = procrustes_align(
    reference=snapped_coordinates,
    target=independent_coordinates_array,
)

projected_aligned = alignment[
    "reference_aligned"
]

independent_aligned = alignment[
    "target_aligned"
]

comparison_data[
    "projected_aligned_dim1"
] = projected_aligned[:, 0]

comparison_data[
    "projected_aligned_dim2"
] = projected_aligned[:, 1]

comparison_data[
    "independent_aligned_dim1"
] = independent_aligned[:, 0]

comparison_data[
    "independent_aligned_dim2"
] = independent_aligned[:, 1]


# ------------------------------------------------------------
# 7. Global pairwise-distance preservation
# ------------------------------------------------------------

projected_pairwise_distance = pdist(
    snapped_coordinates,
    metric="euclidean",
)

independent_pairwise_distance = pdist(
    independent_coordinates_array,
    metric="euclidean",
)

pairwise_rho, pairwise_rho_p = spearmanr(
    projected_pairwise_distance,
    independent_pairwise_distance,
)

pairwise_pearson, pairwise_pearson_p = pearsonr(
    projected_pairwise_distance,
    independent_pairwise_distance,
)


# ------------------------------------------------------------
# 8. Local-neighborhood preservation
# ------------------------------------------------------------

knn_overlap_15 = calculate_knn_overlap(
    snapped_coordinates,
    independent_coordinates_array,
    k=15,
)

knn_overlap_25 = calculate_knn_overlap(
    snapped_coordinates,
    independent_coordinates_array,
    k=25,
)

comparison_data[
    "kNN_overlap_k15"
] = knn_overlap_15

comparison_data[
    "kNN_overlap_k25"
] = knn_overlap_25


# ------------------------------------------------------------
# 9. Preservation of each model's own 8D CMC input geometry
# ------------------------------------------------------------

INPUT_FEATURES = [
    "70_to_180",
    "TITR",
    "above_180",
    "hbgi",
    "below_70",
    "lbgi",
    "cv_glu",
    "mage",
]

X_cmc = comparison_data[
    INPUT_FEATURES
].to_numpy(dtype=float)

X_cmc_scaled = StandardScaler().fit_transform(
    X_cmc
)

input_pairwise_distance = pdist(
    X_cmc_scaled,
    metric="euclidean",
)

input_to_projected_rho = spearmanr(
    input_pairwise_distance,
    projected_pairwise_distance,
).statistic

input_to_independent_rho = spearmanr(
    input_pairwise_distance,
    independent_pairwise_distance,
).statistic

projected_trustworthiness = trustworthiness(
    X_cmc_scaled,
    snapped_coordinates,
    n_neighbors=15,
)

independent_trustworthiness = trustworthiness(
    X_cmc_scaled,
    independent_coordinates_array,
    n_neighbors=15,
)


# ------------------------------------------------------------
# 10. Pseudotime concordance
# ------------------------------------------------------------

projected_pseudotime = normalize_01(
    comparison_data[
        "mapped_Pseudotime"
    ]
)

independent_pseudotime = normalize_01(
    comparison_data[
        "CMC_independent_Pseudotime_norm"
    ]
)

pseudotime_rho, pseudotime_rho_p = spearmanr(
    projected_pseudotime,
    independent_pseudotime,
)

orientation_reversed = False

# Pseudotime orientation is arbitrary.
# Reverse only if the independently selected direction is opposite.
if pseudotime_rho < 0:
    independent_pseudotime = (
        1.0 - independent_pseudotime
    )

    orientation_reversed = True

    pseudotime_rho, pseudotime_rho_p = spearmanr(
        projected_pseudotime,
        independent_pseudotime,
    )

pseudotime_pearson, pseudotime_pearson_p = pearsonr(
    projected_pseudotime,
    independent_pseudotime,
)

pseudotime_mae = np.mean(
    np.abs(
        projected_pseudotime
        - independent_pseudotime
    )
)

pseudotime_rmse = np.sqrt(
    np.mean(
        (
            projected_pseudotime
            - independent_pseudotime
        ) ** 2
    )
)

comparison_data[
    "projected_pseudotime_norm"
] = projected_pseudotime

comparison_data[
    "independent_pseudotime_norm_oriented"
] = independent_pseudotime


# ------------------------------------------------------------
# 11. Summary
# ------------------------------------------------------------

structure_comparison_summary = pd.DataFrame([{
    "n_CMC": len(comparison_data),

    "Procrustes_correlation":
        alignment[
            "procrustes_correlation"
        ],

    "Procrustes_disparity":
        alignment[
            "procrustes_disparity"
        ],

    "pairwise_distance_Spearman":
        pairwise_rho,

    "pairwise_distance_Spearman_p":
        pairwise_rho_p,

    "pairwise_distance_Pearson":
        pairwise_pearson,

    "pairwise_distance_Pearson_p":
        pairwise_pearson_p,

    "mean_kNN_overlap_k15":
        np.mean(knn_overlap_15),

    "median_kNN_overlap_k15":
        np.median(knn_overlap_15),

    "mean_kNN_overlap_k25":
        np.mean(knn_overlap_25),

    "input_to_projected_distance_Spearman":
        input_to_projected_rho,

    "input_to_independent_distance_Spearman":
        input_to_independent_rho,

    "projected_trustworthiness_k15":
        projected_trustworthiness,

    "independent_trustworthiness_k15":
        independent_trustworthiness,

    "pseudotime_orientation_reversed":
        orientation_reversed,

    "pseudotime_Spearman":
        pseudotime_rho,

    "pseudotime_Spearman_p":
        pseudotime_rho_p,

    "pseudotime_Pearson":
        pseudotime_pearson,

    "pseudotime_Pearson_p":
        pseudotime_pearson_p,

    "normalized_pseudotime_MAE":
        pseudotime_mae,

    "normalized_pseudotime_RMSE":
        pseudotime_rmse,
}])

print("\nStructure and pseudotime comparison:")
display(
    structure_comparison_summary.T.round(4)
)


# ------------------------------------------------------------
# 12. Figure
# ------------------------------------------------------------

PHENOTYPE_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

PHENOTYPE_COLORS = dict(CGM_PHENOTYPE_COLORS)

sns.set_theme(style="white")

fig, axes = plt.subplots(
    1,
    3,
    figsize=(14, 4.5),
)

for panel in axes:
    panel._cgm_point_style = 'landscape'

# A. REF-projected coordinates
scatter_a = axes[0].scatter(
    snapped_coordinates[:, 0],
    snapped_coordinates[:, 1],
    c=projected_pseudotime,
    cmap="viridis",
    s=16,
    alpha=0.75,
)

axes[0].set_title(
    "CMC projected onto REF DDRTree"
)

axes[0].set_xlabel(
    "Reference DDR dimension 1"
)

axes[0].set_ylabel(
    "Reference DDR dimension 2"
)

fig.colorbar(
    scatter_a,
    ax=axes[0],
    label="REF-snapped pseudotime",
)

# B. Independently reconstructed coordinates
scatter_b = axes[1].scatter(
    independent_coordinates_array[:, 0],
    independent_coordinates_array[:, 1],
    c=independent_pseudotime,
    cmap="viridis",
    s=16,
    alpha=0.75,
)

axes[1].set_title(
    "CMC-only independent DDRTree"
)

axes[1].set_xlabel(
    "CMC-independent DDR dimension 1"
)

axes[1].set_ylabel(
    "CMC-independent DDR dimension 2"
)

fig.colorbar(
    scatter_b,
    ax=axes[1],
    label="Independent pseudotime",
)

# C. Pseudotime comparison
axes[2].scatter(
    projected_pseudotime,
    independent_pseudotime,
    s=18,
    alpha=0.45,
    color="#3B7EA1",
)

axes[2].plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    linewidth=1,
    color="black",
)

axes[2].set_xlim(-0.02, 1.02)
axes[2].set_ylim(-0.02, 1.02)

axes[2].set_xlabel(
    "REF-projected pseudotime"
)

axes[2].set_ylabel(
    "CMC-independent pseudotime"
)

axes[2].set_title(
    "Pseudotime concordance\n"
    f"Spearman ρ={pseudotime_rho:.3f}; "
    f"MAE={pseudotime_mae:.3f}"
)

fig.suptitle(
    "REF-snapped CMC mapping versus independently reconstructed CMC DDRTree",
    fontsize=14,
    fontweight="bold",
    y=1.02,
)

fig.tight_layout()

FIGURE_PATH = (
    FIGDIR
    / "CMC_independent_vs_REF_projection"
)

cgm_savefig(fig,
    FIGURE_PATH.with_suffix(".pdf"),
    bbox_inches="tight",
)

cgm_savefig(fig,
    FIGURE_PATH.with_suffix(".png"),
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)  # display once via session.show()


# ------------------------------------------------------------
# 13. Save tables
# ------------------------------------------------------------

structure_comparison_summary.to_csv(
    TABLEDIR
    / "CMC_independent_vs_REF_projection_summary.csv",
    index=False,
)

comparison_data.to_csv(
    TABLEDIR
    / "CMC_independent_vs_REF_projection_participant_data.csv",
    index=False,
)

print("\nSaved summary:")
print(
    TABLEDIR
    / "CMC_independent_vs_REF_projection_summary.csv"
)

print("\nSaved figure:")
print(
    FIGURE_PATH.with_suffix(".pdf")
)

# %% SOURCE_BLOCK 350
# ============================================================
# STEP 9. Compare clinical gradients
# REF-projected versus CMC-independent pseudotime
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
from statsmodels.nonparametric.smoothers_lowess import lowess


# ------------------------------------------------------------
# 1. Clinical variables
# ------------------------------------------------------------

CLINICAL_VARIABLES = {
    "HOMA_IR": "HOMA-IR",
    "Matsuda": "Matsuda index",
    "HOMA_B": "HOMA-B",
    "IGI": "IGI",
    "DI": "DI",
    "CPI": "CPI",
}

missing_clinical = [
    column
    for column in CLINICAL_VARIABLES
    if column not in cmc_projected.columns
]

if missing_clinical:
    raise KeyError(
        f"Missing clinical variables: {missing_clinical}"
    )


# ------------------------------------------------------------
# 2. Add clinical data to comparison table
# ------------------------------------------------------------

clinical_data = cmc_projected[
    ["id"] + list(CLINICAL_VARIABLES.keys())
].copy()

clinical_data["_id_key"] = normalize_id(
    clinical_data["id"]
)

clinical_data = clinical_data.drop(
    columns=["id"]
)

comparison_clinical = comparison_data.merge(
    clinical_data,
    on="_id_key",
    how="left",
    validate="one_to_one",
)

for column in CLINICAL_VARIABLES:
    comparison_clinical[column] = pd.to_numeric(
        comparison_clinical[column],
        errors="coerce",
    )


# ------------------------------------------------------------
# 3. Spearman correlations
# ------------------------------------------------------------

clinical_results = []

pseudotime_models = {
    "REF-projected pseudotime":
        "projected_pseudotime_norm",

    "CMC-independent pseudotime":
        "independent_pseudotime_norm_oriented",
}

for model_name, pseudotime_column in pseudotime_models.items():

    for clinical_column, clinical_label in (
        CLINICAL_VARIABLES.items()
    ):
        valid = comparison_clinical[
            [
                pseudotime_column,
                clinical_column,
            ]
        ].dropna()

        rho, p_value = spearmanr(
            valid[pseudotime_column],
            valid[clinical_column],
        )

        clinical_results.append({
            "model": model_name,
            "clinical_variable": clinical_column,
            "clinical_label": clinical_label,
            "n": len(valid),
            "spearman_rho": rho,
            "spearman_p": p_value,
        })

clinical_gradient_table = pd.DataFrame(
    clinical_results
)

clinical_gradient_table["FDR_q"] = np.nan

# FDR correction separately within each pseudotime model
for model_name in pseudotime_models:

    model_mask = (
        clinical_gradient_table["model"]
        == model_name
    )

    clinical_gradient_table.loc[
        model_mask,
        "FDR_q",
    ] = multipletests(
        clinical_gradient_table.loc[
            model_mask,
            "spearman_p",
        ],
        method="fdr_bh",
    )[1]

print("=" * 70)
print("CLINICAL GRADIENT COMPARISON")
print("=" * 70)

display(
    clinical_gradient_table.round(4)
)


# ------------------------------------------------------------
# 4. Compare correlation profiles
# ------------------------------------------------------------

rho_profile = (
    clinical_gradient_table
    .pivot(
        index="clinical_label",
        columns="model",
        values="spearman_rho",
    )
    .reindex(
        list(
            CLINICAL_VARIABLES.values()
        )
    )
)

projected_rho = rho_profile[
    "REF-projected pseudotime"
]

independent_rho = rho_profile[
    "CMC-independent pseudotime"
]

profile_rho, profile_p = spearmanr(
    projected_rho,
    independent_rho,
)

profile_pearson, profile_pearson_p = (
    pearsonr(
        projected_rho,
        independent_rho,
    )
)

same_direction = (
    np.sign(projected_rho)
    == np.sign(independent_rho)
)

clinical_profile_summary = pd.DataFrame([{
    "n_clinical_indices": len(rho_profile),

    "same_direction_n":
        int(same_direction.sum()),

    "same_direction_percent":
        100 * same_direction.mean(),

    "rho_profile_Spearman":
        profile_rho,

    "rho_profile_Spearman_p":
        profile_p,

    "rho_profile_Pearson":
        profile_pearson,

    "rho_profile_Pearson_p":
        profile_pearson_p,

    "mean_absolute_rho_difference":
        np.mean(
            np.abs(
                projected_rho
                - independent_rho
            )
        ),

    "maximum_absolute_rho_difference":
        np.max(
            np.abs(
                projected_rho
                - independent_rho
            )
        ),
}])

print("\nClinical-gradient profile concordance:")
display(
    clinical_profile_summary.T.round(4)
)


# ------------------------------------------------------------
# 5. Balanced 2 × 3 figure
#
# Orange: REF-projected pseudotime
# Green: CMC-independent pseudotime
# ------------------------------------------------------------

fig, axes = plt.subplots(
    2,
    3,
    figsize=(13, 8),
)

axes = axes.flatten()

MODEL_COLORS = {
    "REF-projected pseudotime": "#D55E00",
    "CMC-independent pseudotime": "#009E73",
}

for panel_index, (
    clinical_column,
    clinical_label,
) in enumerate(
    CLINICAL_VARIABLES.items()
):
    ax = axes[panel_index]

    clinical_values = pd.to_numeric(
        comparison_clinical[
            clinical_column
        ],
        errors="coerce",
    )

    for model_name, pseudotime_column in (
        pseudotime_models.items()
    ):
        x = pd.to_numeric(
            comparison_clinical[
                pseudotime_column
            ],
            errors="coerce",
        )

        valid = (
            x.notna()
            & clinical_values.notna()
        )

        x_valid = x[valid].to_numpy(
            dtype=float
        )

        y_valid = clinical_values[
            valid
        ].to_numpy(dtype=float)

        ax.scatter(
            x_valid,
            y_valid,
            s=8,
            alpha=0.10,
            color=MODEL_COLORS[
                model_name
            ],
            rasterized=True,
        )

        if len(x_valid) >= 20:
            smooth = lowess(
                endog=y_valid,
                exog=x_valid,
                frac=0.30,
                it=1,
                return_sorted=True,
            )

            ax.plot(
                smooth[:, 0],
                smooth[:, 1],
                color=MODEL_COLORS[
                    model_name
                ],
                linewidth=2.2,
                label=model_name,
            )

    projected_row = clinical_gradient_table[
        (
            clinical_gradient_table["model"]
            == "REF-projected pseudotime"
        )
        & (
            clinical_gradient_table[
                "clinical_variable"
            ]
            == clinical_column
        )
    ].iloc[0]

    independent_row = clinical_gradient_table[
        (
            clinical_gradient_table["model"]
            == "CMC-independent pseudotime"
        )
        & (
            clinical_gradient_table[
                "clinical_variable"
            ]
            == clinical_column
        )
    ].iloc[0]

    annotation = (
        f"REF-snapped: ρ={projected_row['spearman_rho']:.2f}\n"
        f"Independent: ρ={independent_row['spearman_rho']:.2f}"
    )

    ax.text(
        0.03,
        0.97,
        annotation,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9,
        bbox={
            "boxstyle": "round,pad=0.25",
            "facecolor": "white",
            "edgecolor": "grey",
            "alpha": 0.85,
        },
    )

    ax.set_title(
        clinical_label,
        fontweight="bold",
    )

    ax.set_xlabel(
        "Normalized pseudotime"
    )

    ax.set_ylabel(
        clinical_label
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

# Shared legend
handles, labels = axes[0].get_legend_handles_labels()

fig.legend(
    handles,
    labels,
    loc="lower center",
    bbox_to_anchor=(0.5, -0.01),
    ncol=2,
    frameon=False,
)

fig.suptitle(
    "Clinical gradients in REF-projected and independently reconstructed CMC trajectories",
    fontsize=14,
    fontweight="bold",
    y=1.01,
)

fig.tight_layout(
    rect=[0, 0.05, 1, 1]
)

CLINICAL_FIGURE_PATH = (
    FIGDIR
    / "CMC_projected_vs_independent_clinical_gradients"
)

cgm_savefig(fig,
    CLINICAL_FIGURE_PATH.with_suffix(".pdf"),
    bbox_inches="tight",
)

cgm_savefig(fig,
    CLINICAL_FIGURE_PATH.with_suffix(".png"),
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)  # display once via session.show()


# ------------------------------------------------------------
# 6. Save
# ------------------------------------------------------------

clinical_gradient_table.to_csv(
    TABLEDIR
    / "CMC_projected_vs_independent_clinical_gradients.csv",
    index=False,
)

clinical_profile_summary.to_csv(
    TABLEDIR
    / "CMC_clinical_gradient_profile_concordance.csv",
    index=False,
)

comparison_clinical.to_csv(
    TABLEDIR
    / "CMC_projected_vs_independent_with_clinical_data.csv",
    index=False,
)

print("\nSaved clinical-gradient table:")
print(
    TABLEDIR
    / "CMC_projected_vs_independent_clinical_gradients.csv"
)

print("\nSaved figure:")
print(
    CLINICAL_FIGURE_PATH.with_suffix(".pdf")
)

# %% SOURCE_BLOCK 351
# ============================================================
# STEP 10. Final sensitivity analyses
#
# A. Clinical gradients in the supported CMC subset
# B. Organization of REF-derived phenotypes in the
#    independently reconstructed CMC embedding
# ============================================================

import numpy as np
import pandas as pd

from scipy.stats import spearmanr
from sklearn.metrics import silhouette_score
from statsmodels.stats.multitest import multipletests


# ------------------------------------------------------------
# 1. Confirm that original independent coordinates are used
# ------------------------------------------------------------

ORIGINAL_COORDINATE_PATH = (
    CMC_DDRTREE_DIR
    / "CMC_independent_DDRTree_coordinates_robust_root.csv"
)

print("Analysis coordinate file:")
print(ORIGINAL_COORDINATE_PATH)

if not ORIGINAL_COORDINATE_PATH.exists():
    raise FileNotFoundError(
        ORIGINAL_COORDINATE_PATH
    )


# ------------------------------------------------------------
# 2. Add final REF-support status
# ------------------------------------------------------------

support_for_merge = final_support[
    [
        "id",
        "supported_at_REF_p95",
        "supported_at_REF_p99",
        "CV_calibrated_supported_p95",
        "CV_calibrated_supported_p99",
        "final_joint_support_p95",
        "final_joint_support_p99",
        "assigned_label_confidence",
        "high_confidence_80",
        "majority_matches_assigned",
    ]
].copy()

support_for_merge["_id_key"] = normalize_id(
    support_for_merge["id"]
)

support_for_merge = support_for_merge.drop(
    columns=["id"]
)

analysis_final = comparison_clinical.merge(
    support_for_merge,
    on="_id_key",
    how="left",
    validate="one_to_one",
)

if analysis_final[
    "final_joint_support_p95"
].isna().any():
    raise ValueError(
        "Some CMC observations could not be matched "
        "to the support table."
    )

print("\nCMC observations:", len(analysis_final))

print(
    "Jointly supported at REF p95:",
    int(
        analysis_final[
            "final_joint_support_p95"
        ].sum()
    ),
)

print(
    "Jointly supported at REF p99:",
    int(
        analysis_final[
            "final_joint_support_p99"
        ].sum()
    ),
)


# ------------------------------------------------------------
# 3. Full versus supported-subset clinical gradients
# ------------------------------------------------------------

subset_definitions = {
    "All CMC participants":
        np.ones(
            len(analysis_final),
            dtype=bool,
        ),

    "Joint REF-supported subset (p95)":
        analysis_final[
            "final_joint_support_p95"
        ].astype(bool).to_numpy(),

    "Joint REF-supported subset (p99)":
        analysis_final[
            "final_joint_support_p99"
        ].astype(bool).to_numpy(),
}

pseudotime_definitions = {
    "REF-projected pseudotime":
        "projected_pseudotime_norm",

    "CMC-independent pseudotime":
        "independent_pseudotime_norm_oriented",
}

supported_gradient_rows = []

for subset_name, subset_mask in (
    subset_definitions.items()
):
    for model_name, pseudotime_column in (
        pseudotime_definitions.items()
    ):
        for clinical_column, clinical_label in (
            CLINICAL_VARIABLES.items()
        ):
            x = pd.to_numeric(
                analysis_final[
                    pseudotime_column
                ],
                errors="coerce",
            )

            y = pd.to_numeric(
                analysis_final[
                    clinical_column
                ],
                errors="coerce",
            )

            valid = (
                subset_mask
                & x.notna().to_numpy()
                & y.notna().to_numpy()
            )

            rho, p_value = spearmanr(
                x.to_numpy()[valid],
                y.to_numpy()[valid],
            )

            supported_gradient_rows.append({
                "analysis_subset":
                    subset_name,

                "model":
                    model_name,

                "clinical_variable":
                    clinical_column,

                "clinical_label":
                    clinical_label,

                "n":
                    int(valid.sum()),

                "spearman_rho":
                    rho,

                "spearman_p":
                    p_value,
            })

supported_gradient_table = pd.DataFrame(
    supported_gradient_rows
)

supported_gradient_table["FDR_q"] = np.nan

# FDR correction within each subset and model
for (
    subset_name,
    model_name,
), row_index in (
    supported_gradient_table
    .groupby(
        [
            "analysis_subset",
            "model",
        ]
    )
    .groups
    .items()
):
    row_index = list(row_index)

    supported_gradient_table.loc[
        row_index,
        "FDR_q",
    ] = multipletests(
        supported_gradient_table.loc[
            row_index,
            "spearman_p",
        ],
        method="fdr_bh",
    )[1]

print("\n" + "=" * 70)
print("FULL VERSUS REF-SUPPORTED SUBSET")
print("=" * 70)

display(
    supported_gradient_table.round(4)
)


# ------------------------------------------------------------
# 4. Summary of stability after OOD restriction
# ------------------------------------------------------------

full_results = (
    supported_gradient_table[
        supported_gradient_table[
            "analysis_subset"
        ]
        == "All CMC participants"
    ][
        [
            "model",
            "clinical_label",
            "spearman_rho",
        ]
    ]
    .rename(
        columns={
            "spearman_rho":
                "full_sample_rho"
        }
    )
)

p95_results = (
    supported_gradient_table[
        supported_gradient_table[
            "analysis_subset"
        ]
        == "Joint REF-supported subset (p95)"
    ][
        [
            "model",
            "clinical_label",
            "n",
            "spearman_rho",
            "FDR_q",
        ]
    ]
    .rename(
        columns={
            "n":
                "supported_n",

            "spearman_rho":
                "supported_rho",

            "FDR_q":
                "supported_FDR_q",
        }
    )
)

support_stability_table = (
    full_results
    .merge(
        p95_results,
        on=[
            "model",
            "clinical_label",
        ],
        how="inner",
        validate="one_to_one",
    )
)

support_stability_table[
    "same_direction"
] = (
    np.sign(
        support_stability_table[
            "full_sample_rho"
        ]
    )
    == np.sign(
        support_stability_table[
            "supported_rho"
        ]
    )
)

support_stability_table[
    "absolute_rho_difference"
] = np.abs(
    support_stability_table[
        "full_sample_rho"
    ]
    - support_stability_table[
        "supported_rho"
    ]
)

print("\nStability after restricting to supported CMC:")
display(
    support_stability_table.round(4)
)


# ------------------------------------------------------------
# 5. Phenotype organization in independent CMC embedding
# ------------------------------------------------------------

phenotype_order = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

phenotype_mask = (
    analysis_final[
        "mapped_clinical_cluster"
    ]
    .astype(str)
    .isin(phenotype_order)
)

phenotype_coordinates = (
    analysis_final.loc[
        phenotype_mask,
        [
            "CMC_DDR_dim1",
            "CMC_DDR_dim2",
        ],
    ]
    .to_numpy(dtype=float)
)

phenotype_labels = (
    analysis_final.loc[
        phenotype_mask,
        "mapped_clinical_cluster",
    ]
    .astype(str)
    .to_numpy()
)

phenotype_silhouette = silhouette_score(
    phenotype_coordinates,
    phenotype_labels,
)


# ------------------------------------------------------------
# 6. Permutation pseudo-F test
# ------------------------------------------------------------

def calculate_pseudo_f(
    coordinates,
    labels,
):
    coordinates = np.asarray(
        coordinates,
        dtype=float,
    )

    labels = np.asarray(labels)

    unique_labels = np.unique(
        labels
    )

    n = len(coordinates)
    number_groups = len(unique_labels)

    grand_centroid = coordinates.mean(
        axis=0
    )

    between_ss = 0.0
    within_ss = 0.0

    for label in unique_labels:
        group_coordinates = coordinates[
            labels == label
        ]

        group_centroid = (
            group_coordinates.mean(axis=0)
        )

        between_ss += (
            len(group_coordinates)
            * np.sum(
                (
                    group_centroid
                    - grand_centroid
                ) ** 2
            )
        )

        within_ss += np.sum(
            (
                group_coordinates
                - group_centroid
            ) ** 2
        )

    pseudo_f = (
        between_ss
        / (number_groups - 1)
    ) / (
        within_ss
        / (n - number_groups)
    )

    return pseudo_f


N_PERMUTATIONS = 2000
rng = np.random.default_rng(20260921)

observed_pseudo_f = calculate_pseudo_f(
    phenotype_coordinates,
    phenotype_labels,
)

permuted_pseudo_f = np.empty(
    N_PERMUTATIONS,
    dtype=float,
)

for permutation_index in range(
    N_PERMUTATIONS
):
    permuted_labels = rng.permutation(
        phenotype_labels
    )

    permuted_pseudo_f[
        permutation_index
    ] = calculate_pseudo_f(
        phenotype_coordinates,
        permuted_labels,
    )

phenotype_permutation_p = (
    1
    + np.sum(
        permuted_pseudo_f
        >= observed_pseudo_f
    )
) / (
    N_PERMUTATIONS + 1
)


# ------------------------------------------------------------
# 7. Phenotype centroid table
# ------------------------------------------------------------

phenotype_centroids = (
    analysis_final.loc[
        phenotype_mask
    ]
    .groupby(
        "mapped_clinical_cluster",
        observed=True,
    )
    .agg(
        n=("_id_key", "size"),

        independent_dim1_mean=(
            "CMC_DDR_dim1",
            "mean",
        ),

        independent_dim2_mean=(
            "CMC_DDR_dim2",
            "mean",
        ),

        independent_pseudotime_median=(
            "independent_pseudotime_norm_oriented",
            "median",
        ),

        projected_pseudotime_median=(
            "projected_pseudotime_norm",
            "median",
        ),

        median_label_confidence=(
            "assigned_label_confidence",
            "median",
        ),
    )
    .reindex(phenotype_order)
    .reset_index()
)

phenotype_organization_summary = pd.DataFrame([{
    "n_CMC": len(
        phenotype_labels
    ),

    "n_phenotypes": len(
        np.unique(
            phenotype_labels
        )
    ),

    "silhouette_score":
        phenotype_silhouette,

    "permutation_pseudo_F":
        observed_pseudo_f,

    "permutation_p":
        phenotype_permutation_p,

    "n_permutations":
        N_PERMUTATIONS,
}])

print("\n" + "=" * 70)
print("PHENOTYPE ORGANIZATION IN INDEPENDENT CMC DDRTREE")
print("=" * 70)

display(
    phenotype_organization_summary.T.round(4)
)

print("\nPhenotype centroids and pseudotime ordering:")
display(
    phenotype_centroids.round(4)
)


# ------------------------------------------------------------
# 8. Independent embedding colored by REF-derived phenotype
# ------------------------------------------------------------

PHENOTYPE_COLORS = dict(CGM_PHENOTYPE_COLORS)

fig, ax = plt.subplots(
    figsize=(7.5, 6)
)

ax._cgm_point_style = 'landscape'

for phenotype in phenotype_order:
    mask = (
        analysis_final[
            "mapped_clinical_cluster"
        ].astype(str)
        == phenotype
    )

    ax.scatter(
        analysis_final.loc[
            mask,
            "CMC_DDR_dim1",
        ],
        analysis_final.loc[
            mask,
            "CMC_DDR_dim2",
        ],
        s=22,
        alpha=0.65,
        color=PHENOTYPE_COLORS[
            phenotype
        ],
        label=phenotype,
    )

# Phenotype centroids
for _, row in phenotype_centroids.iterrows():
    if pd.isna(
        row["independent_dim1_mean"]
    ):
        continue

    phenotype = row[
        "mapped_clinical_cluster"
    ]

    centroid_artist = ax.scatter(
        row["independent_dim1_mean"],
        row["independent_dim2_mean"],
        s=36,
        marker="X",
        color=PHENOTYPE_COLORS[
            phenotype
        ],
        edgecolor="black",
        linewidth=0.6,
        zorder=20,
    )

    centroid_artist._cgm_preserve_size = True

    ax.text(
        row["independent_dim1_mean"],
        row["independent_dim2_mean"],
        f"  {phenotype}",
        fontsize=10,
        fontweight="bold",
        va="center",
    )

ax.set_title(
    "REF-derived phenotypes in the independently reconstructed CMC DDRTree\n"
    f"Silhouette={phenotype_silhouette:.3f}; "
    f"permutation P={phenotype_permutation_p:.4g}",
    fontweight="bold",
)

ax.set_xlabel(
    "CMC-independent DDR dimension 1"
)

ax.set_ylabel(
    "CMC-independent DDR dimension 2"
)

ax.legend(
    title="REF-derived phenotype",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    frameon=False,
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

PHENOTYPE_FIGURE_PATH = (
    FIGDIR
    / "CMC_independent_DDRTree_by_REF_phenotype"
)

cgm_savefig(fig,
    PHENOTYPE_FIGURE_PATH.with_suffix(".pdf"),
    bbox_inches="tight",
)

cgm_savefig(fig,
    PHENOTYPE_FIGURE_PATH.with_suffix(".png"),
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)  # display once via session.show()


# ------------------------------------------------------------
# 9. Save final results
# ------------------------------------------------------------

supported_gradient_table.to_csv(
    TABLEDIR
    / "CMC_clinical_gradients_full_and_supported_subsets.csv",
    index=False,
)

support_stability_table.to_csv(
    TABLEDIR
    / "CMC_clinical_gradient_support_stability.csv",
    index=False,
)

phenotype_organization_summary.to_csv(
    TABLEDIR
    / "CMC_independent_phenotype_organization_summary.csv",
    index=False,
)

phenotype_centroids.to_csv(
    TABLEDIR
    / "CMC_independent_phenotype_centroids.csv",
    index=False,
)

analysis_final.to_csv(
    TABLEDIR
    / "CMC_external_validation_final_participant_data.csv",
    index=False,
)

print("\n" + "=" * 70)
print("ALL REF-SNAPPED EXTERNAL SENSITIVITY ANALYSES COMPLETED")
print("=" * 70)

print("\nFinal tables:")
print(TABLEDIR)

print("\nFinal phenotype figure:")
print(
    PHENOTYPE_FIGURE_PATH.with_suffix(".pdf")
)

# %% SOURCE_BLOCK 352
# ============================================================
# FINAL SUPPORT/OOD SUMMARY FIGURE
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

sns.set_theme(style="whitegrid")

# ------------------------------------------------------------
# 1. Data shown in the figure
# ------------------------------------------------------------

# Compute plot values from this run rather than historical response numbers.
n_CMC = len(final_support)
support_plot_data = pd.DataFrame([
    {"Assessment": label, "Threshold": threshold,
     "n": int(final_support[column].sum()),
     "Percent": 100 * final_support[column].mean()}
    for label, threshold, column in [
        ("Input-feature\nsupport", "REF p95", "supported_at_REF_p95"),
        ("Input-feature\nsupport", "REF p99", "supported_at_REF_p99"),
        ("Stored-distance\nCV support", "REF p95", "CV_calibrated_supported_p95"),
        ("Stored-distance\nCV support", "REF p99", "CV_calibrated_supported_p99"),
        ("Joint input and\ndistance support", "REF p95", "final_joint_support_p95"),
        ("Joint input and\ndistance support", "REF p99", "final_joint_support_p99"),
    ]
])
confidence_plot_data = pd.DataFrame([
    {"Assessment": label, "n": int(final_support[column].sum()),
     "Percent": 100 * final_support[column].mean()}
    for label, column in [
        ("25-neighbor\nmajority agreement", "majority_matches_assigned"),
        ("Assigned-label\nconfidence ≥0.80", "high_confidence_80"),
        ("Assigned-label\nconfidence ≥0.60", "high_confidence_60"),
    ]
])

# ------------------------------------------------------------
# 2. Plot
# ------------------------------------------------------------

fig, axes = plt.subplots(
    1,
    2,
    figsize=(11, 4.8),
    gridspec_kw={
        "width_ratios": [1.45, 1.0]
    },
)

# Panel A: reference support
sns.barplot(
    data=support_plot_data,
    x="Assessment",
    y="Percent",
    hue="Threshold",
    hue_order=[
        "REF p95",
        "REF p99",
    ],
    palette={
        "REF p95": "#4C78A8",
        "REF p99": "#A5C8E1",
    },
    ax=axes[0],
)

axes[0].set_title(
    "A  CMC reference support",
    loc="left",
    fontweight="bold",
)

axes[0].set_xlabel("")
axes[0].set_ylabel(
    "CMC participants within REF support (%)"
)

axes[0].set_ylim(0, 105)

axes[0].legend(
    title="REF-calibrated threshold",
    frameon=False,
    loc="lower left",
)

# Values above bars
for container in axes[0].containers:
    axes[0].bar_label(
        container,
        fmt="%.1f",
        padding=3,
        fontsize=9,
    )

# Panel B: local phenotype confidence
sns.barplot(
    data=confidence_plot_data,
    x="Assessment",
    y="Percent",
    color="#59A14F",
    ax=axes[1],
)

axes[1].set_title(
    "B  Local phenotype-mapping confidence",
    loc="left",
    fontweight="bold",
)

axes[1].set_xlabel("")
axes[1].set_ylabel(
    "CMC participants (%)"
)

axes[1].set_ylim(0, 105)

axes[1].tick_params(
    axis="x",
    rotation=15,
)

for container in axes[1].containers:
    axes[1].bar_label(
        container,
        fmt="%.1f",
        padding=3,
        fontsize=9,
    )

for ax in axes:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

fig.suptitle(
    "Reference support and local confidence of CMC projection",
    fontsize=14,
    fontweight="bold",
    y=1.02,
)

fig.tight_layout()

SUPPORT_FIGURE_PATH = (
    FIGDIR
    / "CMC_reference_support_and_mapping_confidence"
)

cgm_savefig(fig,
    SUPPORT_FIGURE_PATH.with_suffix(".pdf"),
    bbox_inches="tight",
)

cgm_savefig(fig,
    SUPPORT_FIGURE_PATH.with_suffix(".png"),
    dpi=300,
    bbox_inches="tight",
)

cgm_savefig(fig,
    SUPPORT_FIGURE_PATH.with_suffix(".tiff"),
    dpi=600,
    bbox_inches="tight",
    pil_kwargs={
        "compression": "tiff_lzw"
    },
)

plt.close(fig)  # display once via session.show()

print("Saved:")
print(
    SUPPORT_FIGURE_PATH.with_suffix(".pdf")
)

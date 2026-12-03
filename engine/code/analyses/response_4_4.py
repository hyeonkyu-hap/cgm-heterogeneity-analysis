# Used by manuscript/response entries: Response04_04
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 334
# ============================================================
# Reviewer 4-3
# Step 1. QC of the revised mathematically selected 8 metrics
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import skew

# ------------------------------------------------------------
# 1. Paths and variables
# ------------------------------------------------------------
NEW_DATA_FILE = Path(
    "/CGM_PROJECT/"
    "0914_kakao_cgm_summary_filtered_newmetrics.csv"
)

CANONICAL_COORD_FILE = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "ddrtree_TIR_ablation/coordinates/"
    "DDRTree_canonical_coordinates_7671.csv"
)

OUTPUT_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "reviewer_4_3_newmetrics"
)

QC_DIR = OUTPUT_DIR / "qc"

QC_DIR.mkdir(
    parents=True,
    exist_ok=True
)

NEW_METRICS = [
    "a70_to_180",
    "GRADE",
    "SD",
    "LBGI",
    "hypo_index",
    "GRADE_eugly",
    "CV",
    "GVP"
]

# ------------------------------------------------------------
# 2. Load files
# ------------------------------------------------------------
if not NEW_DATA_FILE.exists():
    raise FileNotFoundError(
        f"New metric file was not found:\n{NEW_DATA_FILE}"
    )

if not CANONICAL_COORD_FILE.exists():
    raise FileNotFoundError(
        f"Canonical coordinate file was not found:\n"
        f"{CANONICAL_COORD_FILE}"
    )

new_raw = pd.read_csv(NEW_DATA_FILE)
canonical_coord = pd.read_csv(CANONICAL_COORD_FILE)

# Remove accidental spaces from column names
new_raw.columns = (
    new_raw.columns
    .astype(str)
    .str.strip()
)

canonical_coord.columns = (
    canonical_coord.columns
    .astype(str)
    .str.strip()
)

print("New metric file:", NEW_DATA_FILE)
print("New-data rows:", len(new_raw))
print("New-data columns:")
print(new_raw.columns.tolist())

print("\nCanonical rows:", len(canonical_coord))
print("Canonical columns:")
print(canonical_coord.columns.tolist())

# ------------------------------------------------------------
# 3. Identify ID columns
# ------------------------------------------------------------
def find_id_column(df):
    exact_candidates = [
        "id",
        "ID",
        "id_key",
        "original_id",
        "patient_id",
        "subject_id",
        "SubjectID"
    ]

    for candidate in exact_candidates:
        if candidate in df.columns:
            return candidate

    possible_columns = [
        col for col in df.columns
        if "id" in col.lower()
    ]

    if len(possible_columns) == 1:
        return possible_columns[0]

    raise ValueError(
        "ID column could not be identified.\n"
        f"Possible ID columns: {possible_columns}\n"
        f"All columns: {df.columns.tolist()}"
    )


new_id_col = find_id_column(new_raw)
canonical_id_col = find_id_column(canonical_coord)

print("\nIdentified ID columns")
print("New data:", new_id_col)
print("Canonical:", canonical_id_col)

# ------------------------------------------------------------
# 4. Verify required metrics
# ------------------------------------------------------------
missing_metrics = [
    metric
    for metric in NEW_METRICS
    if metric not in new_raw.columns
]

if missing_metrics:
    raise KeyError(
        "The following required metrics are absent:\n"
        f"{missing_metrics}\n\n"
        f"Available columns:\n{new_raw.columns.tolist()}"
    )

print("\nAll eight required metrics were found:")
print(NEW_METRICS)

# ------------------------------------------------------------
# 5. Standardize patient IDs
# ------------------------------------------------------------
new_raw["id_key"] = (
    new_raw[new_id_col]
    .astype(str)
    .str.strip()
    .str.replace(
        r"\.0+$",
        "",
        regex=True
    )
)

canonical_coord["id_key"] = (
    canonical_coord[canonical_id_col]
    .astype(str)
    .str.strip()
    .str.replace(
        r"\.0+$",
        "",
        regex=True
    )
)

print("\nID validation")
print("New-data rows:", len(new_raw))
print(
    "New-data unique IDs:",
    new_raw["id_key"].nunique()
)
print(
    "New-data duplicated IDs:",
    new_raw["id_key"].duplicated().sum()
)
print(
    "Canonical unique IDs:",
    canonical_coord["id_key"].nunique()
)

duplicated_ids = (
    new_raw.loc[
        new_raw["id_key"].duplicated(
            keep=False
        ),
        "id_key"
    ]
    .value_counts()
)

if len(duplicated_ids) > 0:
    print("\nDuplicated IDs:")
    display(duplicated_ids.head(30))

# ------------------------------------------------------------
# 6. Convert metrics to numeric
# ------------------------------------------------------------
conversion_summary = []

for metric in NEW_METRICS:
    original_nonmissing = new_raw[metric].notna().sum()

    numeric_values = pd.to_numeric(
        new_raw[metric],
        errors="coerce"
    )

    converted_nonmissing = numeric_values.notna().sum()

    conversion_summary.append(
        {
            "metric": metric,
            "original_nonmissing": original_nonmissing,
            "numeric_nonmissing": converted_nonmissing,
            "values_lost_during_conversion": (
                original_nonmissing
                - converted_nonmissing
            )
        }
    )

    new_raw[metric] = numeric_values

conversion_summary = pd.DataFrame(
    conversion_summary
)

print("\nNumeric conversion summary:")
display(conversion_summary)

# Replace positive and negative infinity with missing
new_raw[NEW_METRICS] = (
    new_raw[NEW_METRICS]
    .replace(
        [np.inf, -np.inf],
        np.nan
    )
)

# ------------------------------------------------------------
# 7. Distribution summary
# ------------------------------------------------------------
summary_rows = []

for metric in NEW_METRICS:
    values = new_raw[metric]
    finite_values = values.dropna()

    if len(finite_values) == 0:
        raise ValueError(
            f"{metric} contains no valid numeric values."
        )

    metric_skewness = skew(
        finite_values,
        bias=False,
        nan_policy="omit"
    )

    summary_rows.append(
        {
            "metric": metric,
            "n_total": len(values),
            "n_valid": len(finite_values),
            "n_missing": values.isna().sum(),
            "n_zero": (finite_values == 0).sum(),
            "zero_percent": (
                (finite_values == 0).mean()
                * 100
            ),
            "n_negative": (finite_values < 0).sum(),
            "minimum": finite_values.min(),
            "q01": finite_values.quantile(0.01),
            "q05": finite_values.quantile(0.05),
            "q25": finite_values.quantile(0.25),
            "median": finite_values.median(),
            "mean": finite_values.mean(),
            "q75": finite_values.quantile(0.75),
            "q95": finite_values.quantile(0.95),
            "q99": finite_values.quantile(0.99),
            "maximum": finite_values.max(),
            "sd": finite_values.std(),
            "skewness": metric_skewness
        }
    )

metric_summary = pd.DataFrame(
    summary_rows
)

print("\nMetric distribution summary:")
display(
    metric_summary.round(4)
)

# ------------------------------------------------------------
# 8. Complete-case dataset
# ------------------------------------------------------------
complete_mask = (
    new_raw[NEW_METRICS]
    .notna()
    .all(axis=1)
)

new_complete = (
    new_raw.loc[
        complete_mask
    ]
    .copy()
)

print("\nComplete-case analysis")
print(
    "Complete cases:",
    len(new_complete)
)
print(
    "Excluded for missing/non-finite metrics:",
    (~complete_mask).sum()
)

# ------------------------------------------------------------
# 9. Match with canonical observations
# ------------------------------------------------------------
canonical_ids = set(
    canonical_coord["id_key"]
)

new_complete_ids = set(
    new_complete["id_key"]
)

common_ids = (
    canonical_ids
    .intersection(new_complete_ids)
)

canonical_only_ids = sorted(
    canonical_ids
    - new_complete_ids
)

new_only_ids = sorted(
    new_complete_ids
    - canonical_ids
)

print("\nID matching")
print("Matched IDs:", len(common_ids))
print(
    "Canonical IDs absent from new data:",
    len(canonical_only_ids)
)
print(
    "New-data IDs absent from canonical:",
    len(new_only_ids)
)

print("\nCanonical-only IDs:")
print(canonical_only_ids[:30])

print("\nNew-data-only IDs:")
print(new_only_ids[:30])

# Preserve canonical patient order
new_metric_paired = (
    canonical_coord[
        ["id_key"]
    ]
    .merge(
        new_complete[
            ["id_key"] + NEW_METRICS
        ],
        on="id_key",
        how="inner",
        validate="one_to_one"
    )
)

print(
    "\nFinal paired observations:",
    len(new_metric_paired)
)

if len(new_metric_paired) == 0:
    raise ValueError(
        "No patient IDs were matched."
    )

# ------------------------------------------------------------
# 10. Spearman correlation
# ------------------------------------------------------------
spearman_correlation = (
    new_metric_paired[
        NEW_METRICS
    ]
    .corr(
        method="spearman"
    )
)

print("\nSpearman correlation matrix:")
display(
    spearman_correlation.round(3)
)

# List strongly correlated pairs
strong_pairs = []

for i in range(len(NEW_METRICS)):
    for j in range(i + 1, len(NEW_METRICS)):
        metric_1 = NEW_METRICS[i]
        metric_2 = NEW_METRICS[j]

        rho = spearman_correlation.loc[
            metric_1,
            metric_2
        ]

        if abs(rho) >= 0.80:
            strong_pairs.append(
                {
                    "metric_1": metric_1,
                    "metric_2": metric_2,
                    "spearman_rho": rho,
                    "absolute_rho": abs(rho)
                }
            )

strong_pairs = pd.DataFrame(
    strong_pairs
)

if len(strong_pairs) > 0:
    strong_pairs = strong_pairs.sort_values(
        "absolute_rho",
        ascending=False
    )

print("\nStrongly correlated pairs, |rho| >= 0.80:")
display(strong_pairs)

# ------------------------------------------------------------
# 11. Eigenvalues and effective rank
# ------------------------------------------------------------
X = new_metric_paired[
    NEW_METRICS
].to_numpy(
    dtype=float
)

feature_means = X.mean(axis=0)
feature_sds = X.std(
    axis=0,
    ddof=1
)

if np.any(feature_sds == 0):
    constant_metrics = [
        NEW_METRICS[i]
        for i in np.where(
            feature_sds == 0
        )[0]
    ]

    raise ValueError(
        f"Constant metrics detected: {constant_metrics}"
    )

X_z = (
    X - feature_means
) / feature_sds

covariance_matrix = np.cov(
    X_z,
    rowvar=False
)

eigenvalues = np.linalg.eigvalsh(
    covariance_matrix
)

eigenvalues = np.clip(
    eigenvalues,
    0,
    None
)[::-1]

variance_fraction = (
    eigenvalues
    / eigenvalues.sum()
)

cumulative_variance = np.cumsum(
    variance_fraction
)

effective_rank = np.exp(
    -np.sum(
        variance_fraction
        * np.log(
            np.clip(
                variance_fraction,
                1e-15,
                None
            )
        )
    )
)

eigen_summary = pd.DataFrame(
    {
        "component": np.arange(
            1,
            len(eigenvalues) + 1
        ),
        "eigenvalue": eigenvalues,
        "variance_fraction": variance_fraction,
        "cumulative_variance": cumulative_variance
    }
)

print("\nEigenvalue summary:")
display(
    eigen_summary.round(4)
)

print(
    f"\nEffective rank: {effective_rank:.4f}"
)

# ------------------------------------------------------------
# 12. Preliminary log1p candidates
# ------------------------------------------------------------
log1p_candidates = (
    metric_summary.loc[
        (metric_summary["minimum"] >= 0)
        & (metric_summary["skewness"] > 1),
        [
            "metric",
            "skewness",
            "zero_percent",
            "minimum",
            "median",
            "q95",
            "maximum"
        ]
    ]
    .copy()
)

print(
    "\nPreliminary log1p candidates "
    "(nonnegative and skewness > 1):"
)

display(
    log1p_candidates.round(4)
)

# ------------------------------------------------------------
# 13. Save QC outputs
# ------------------------------------------------------------
metric_summary.to_csv(
    QC_DIR /
    "revised_new_8metrics_distribution_summary.csv",
    index=False
)

conversion_summary.to_csv(
    QC_DIR /
    "revised_new_8metrics_numeric_conversion.csv",
    index=False
)

spearman_correlation.to_csv(
    QC_DIR /
    "revised_new_8metrics_spearman_correlation.csv"
)

strong_pairs.to_csv(
    QC_DIR /
    "revised_new_8metrics_strong_correlations.csv",
    index=False
)

eigen_summary.to_csv(
    QC_DIR /
    "revised_new_8metrics_eigenvalue_summary.csv",
    index=False
)

new_metric_paired.to_csv(
    QC_DIR /
    "revised_new_8metrics_paired_input.csv",
    index=False
)

pd.DataFrame(
    {
        "item": [
            "source_file",
            "new_data_rows",
            "complete_case_rows",
            "canonical_rows",
            "matched_rows",
            "effective_rank"
        ],
        "value": [
            str(NEW_DATA_FILE),
            len(new_raw),
            len(new_complete),
            len(canonical_coord),
            len(new_metric_paired),
            effective_rank
        ]
    }
).to_csv(
    QC_DIR /
    "revised_new_8metrics_qc_summary.csv",
    index=False
)

print("\nQC files saved to:")
print(QC_DIR)

# %% SOURCE_BLOCK 335
# ============================================================
# Reviewer 4-3
# Step 1B. Audit extreme values before DDRTree fitting
# ============================================================

import numpy as np
import pandas as pd

DISPLAY_COLUMNS = [
    "id_key",
    "a70_to_180",
    "GRADE",
    "SD",
    "LBGI",
    "hypo_index",
    "GRADE_eugly",
    "CV",
    "GVP"
]

# ------------------------------------------------------------
# 1. Top 15 observations for each metric
# ------------------------------------------------------------
for metric in NEW_METRICS:
    print(f"\nTop 15 observations: {metric}")

    display(
        new_metric_paired[
            DISPLAY_COLUMNS
        ]
        .sort_values(
            metric,
            ascending=False
        )
        .head(15)
    )

# ------------------------------------------------------------
# 2. Flag potentially extreme observations
# These are QC flags, not automatic exclusion criteria.
# ------------------------------------------------------------
extreme_flags = (
    (new_metric_paired["CV"] > 60)
    | (new_metric_paired["SD"] > 100)
    | (new_metric_paired["LBGI"] > 20)
    | (new_metric_paired["hypo_index"] > 20)
    | (new_metric_paired["GVP"] > 60)
)

extreme_patients = (
    new_metric_paired.loc[
        extreme_flags,
        DISPLAY_COLUMNS
    ]
    .copy()
    .sort_values(
        ["CV", "SD", "LBGI", "hypo_index", "GVP"],
        ascending=False
    )
)

print(
    "\nNumber of observations with at least one extreme-value flag:",
    len(extreme_patients)
)

display(extreme_patients)

extreme_patients.to_csv(
    QC_DIR /
    "revised_new_8metrics_extreme_value_audit.csv",
    index=False
)

# ------------------------------------------------------------
# 3. Check whether the source file also contains old CV columns
# ------------------------------------------------------------
possible_old_cv_columns = [
    col for col in new_raw.columns
    if (
        "cv" in col.lower()
        and col != "CV"
    )
]

print("\nOther CV-like columns in the source file:")
print(possible_old_cv_columns)

for old_cv_col in possible_old_cv_columns:
    old_cv_numeric = pd.to_numeric(
        new_raw[old_cv_col],
        errors="coerce"
    )

    comparison = pd.DataFrame(
        {
            "new_CV": new_raw["CV"],
            "old_CV_candidate": old_cv_numeric
        }
    ).dropna()

    if len(comparison) > 0:
        rho = comparison.corr(
            method="spearman"
        ).iloc[0, 1]

        difference = (
            comparison["new_CV"]
            - comparison["old_CV_candidate"]
        )

        print(f"\nComparison: CV vs {old_cv_col}")
        print("Matched values:", len(comparison))
        print("Spearman rho:", round(rho, 6))
        print(
            "Maximum absolute difference:",
            round(difference.abs().max(), 6)
        )
        print(
            "Median absolute difference:",
            round(difference.abs().median(), 6)
        )

# %% SOURCE_BLOCK 337
# ============================================================
# Reviewer 4-3
# Step 3. Compare canonical vs alternative 8-metric DDRTree
# Embedding geometry and patient-level stability
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.linalg import orthogonal_procrustes
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr

from sklearn.manifold import trustworthiness
from sklearn.neighbors import NearestNeighbors

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------
BASE_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2"
)

CANONICAL_FILE = (
    BASE_DIR /
    "ddrtree_TIR_ablation/coordinates/"
    "DDRTree_canonical_coordinates_7671.csv"
)

NEW_FILE = (
    BASE_DIR /
    "reviewer_4_3_newmetrics/coordinates/"
    "new_8metrics_DDRTree_2D_coordinates_7671.csv"
)

OUTPUT_DIR = (
    BASE_DIR /
    "reviewer_4_3_newmetrics/"
    "embedding_comparison"
)

FIGURE_DIR = OUTPUT_DIR / "figures"

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)

FIGURE_DIR.mkdir(
    parents=True,
    exist_ok=True
)

RANDOM_SEED = 1234
DISTANCE_SAMPLE_N = 2000
K_NEIGHBORS = 15

# ------------------------------------------------------------
# 2. Load coordinates
# ------------------------------------------------------------
canonical = pd.read_csv(CANONICAL_FILE)
new_embedding = pd.read_csv(NEW_FILE)

canonical.columns = (
    canonical.columns
    .astype(str)
    .str.strip()
)

new_embedding.columns = (
    new_embedding.columns
    .astype(str)
    .str.strip()
)

print("Canonical columns:")
print(canonical.columns.tolist())

print("\nNew-model columns:")
print(new_embedding.columns.tolist())

# ------------------------------------------------------------
# 3. Identify columns
# ------------------------------------------------------------
def find_id_column(df):
    candidates = [
        "id",
        "ID",
        "id_key",
        "patient_id",
        "original_id"
    ]

    for candidate in candidates:
        if candidate in df.columns:
            return candidate

    possible = [
        col for col in df.columns
        if "id" in col.lower()
    ]

    if len(possible) == 1:
        return possible[0]

    raise ValueError(
        f"Could not identify ID column: {possible}"
    )


def find_dimension_column(df, dimension_number):
    exact_candidates = [
        f"DDR_dim{dimension_number}",
        f"DDR_dimension_{dimension_number}",
        f"Dimension_{dimension_number}",
        f"dim{dimension_number}"
    ]

    for candidate in exact_candidates:
        if candidate in df.columns:
            return candidate

    possible = [
        col for col in df.columns
        if (
            "dim" in col.lower()
            and str(dimension_number) in col
        )
    ]

    if len(possible) >= 1:
        return possible[0]

    raise ValueError(
        f"Could not identify dimension {dimension_number}."
    )


canonical_id_col = find_id_column(canonical)
new_id_col = find_id_column(new_embedding)

canonical_dim1_col = find_dimension_column(
    canonical,
    1
)

canonical_dim2_col = find_dimension_column(
    canonical,
    2
)

new_dim1_col = find_dimension_column(
    new_embedding,
    1
)

new_dim2_col = find_dimension_column(
    new_embedding,
    2
)

# ------------------------------------------------------------
# 4. Standardize IDs and merge
# ------------------------------------------------------------
canonical_comparison = canonical[
    [
        canonical_id_col,
        canonical_dim1_col,
        canonical_dim2_col
    ]
].copy()

canonical_comparison.columns = [
    "id",
    "canonical_dim1",
    "canonical_dim2"
]

new_comparison = new_embedding[
    [
        new_id_col,
        new_dim1_col,
        new_dim2_col
    ]
].copy()

new_comparison.columns = [
    "id",
    "new_dim1",
    "new_dim2"
]

for dataframe in [
    canonical_comparison,
    new_comparison
]:
    dataframe["id"] = (
        dataframe["id"]
        .astype(str)
        .str.strip()
        .str.replace(
            r"\.0+$",
            "",
            regex=True
        )
    )

comparison = canonical_comparison.merge(
    new_comparison,
    on="id",
    how="inner",
    validate="one_to_one"
)

comparison = comparison.dropna().copy()

print("\nMatched observations:", len(comparison))
print("Unique IDs:", comparison["id"].nunique())

if len(comparison) != 7671:
    print(
        "WARNING: Expected 7,671 matched observations."
    )

A_raw = comparison[
    [
        "canonical_dim1",
        "canonical_dim2"
    ]
].to_numpy(dtype=float)

B_raw = comparison[
    [
        "new_dim1",
        "new_dim2"
    ]
].to_numpy(dtype=float)

# ------------------------------------------------------------
# 5. Procrustes alignment
# ------------------------------------------------------------
A_center = A_raw - A_raw.mean(axis=0)
B_center = B_raw - B_raw.mean(axis=0)

A_rms_radius = np.sqrt(
    np.mean(
        np.sum(
            A_center ** 2,
            axis=1
        )
    )
)

B_rms_radius = np.sqrt(
    np.mean(
        np.sum(
            B_center ** 2,
            axis=1
        )
    )
)

A_normalized = A_center / A_rms_radius
B_normalized = B_center / B_rms_radius

rotation_matrix, _ = orthogonal_procrustes(
    B_normalized,
    A_normalized
)

B_rotated = B_normalized @ rotation_matrix

optimal_scale = np.sum(
    A_normalized * B_rotated
) / np.sum(
    B_rotated ** 2
)

B_aligned = (
    B_rotated * optimal_scale
)

difference = (
    B_aligned - A_normalized
)

patient_displacement = np.sqrt(
    np.sum(
        difference ** 2,
        axis=1
    )
)

procrustes_disparity = np.sum(
    difference ** 2
) / np.sum(
    A_normalized ** 2
)

procrustes_similarity = (
    1 - procrustes_disparity
)

procrustes_rmse = np.sqrt(
    np.mean(
        np.sum(
            difference ** 2,
            axis=1
        )
    )
)

comparison["canonical_aligned_dim1"] = (
    A_normalized[:, 0]
)

comparison["canonical_aligned_dim2"] = (
    A_normalized[:, 1]
)

comparison["new_aligned_dim1"] = (
    B_aligned[:, 0]
)

comparison["new_aligned_dim2"] = (
    B_aligned[:, 1]
)

comparison["procrustes_displacement"] = (
    patient_displacement
)

# ------------------------------------------------------------
# 6. Pairwise-distance preservation
# ------------------------------------------------------------
rng = np.random.default_rng(
    RANDOM_SEED
)

sample_n = min(
    DISTANCE_SAMPLE_N,
    len(comparison)
)

sample_indices = rng.choice(
    len(comparison),
    size=sample_n,
    replace=False
)

A_sample = A_normalized[
    sample_indices
]

B_sample = B_aligned[
    sample_indices
]

canonical_distances = pdist(
    A_sample,
    metric="euclidean"
)

new_distances = pdist(
    B_sample,
    metric="euclidean"
)

distance_spearman, distance_spearman_p = spearmanr(
    canonical_distances,
    new_distances
)

canonical_distance_scale = np.sqrt(
    np.mean(
        canonical_distances ** 2
    )
)

new_distance_scale = np.sqrt(
    np.mean(
        new_distances ** 2
    )
)

canonical_distances_normalized = (
    canonical_distances /
    canonical_distance_scale
)

new_distances_normalized = (
    new_distances /
    new_distance_scale
)

normalized_stress = np.sqrt(
    np.sum(
        (
            canonical_distances_normalized
            - new_distances_normalized
        ) ** 2
    )
    / np.sum(
        canonical_distances_normalized ** 2
    )
)

# ------------------------------------------------------------
# 7. Trustworthiness and continuity
# ------------------------------------------------------------
embedding_trustworthiness = trustworthiness(
    A_normalized,
    B_aligned,
    n_neighbors=K_NEIGHBORS
)

# Reverse-direction trustworthiness is equivalent to
# continuity for this paired embedding comparison.
embedding_continuity = trustworthiness(
    B_aligned,
    A_normalized,
    n_neighbors=K_NEIGHBORS
)

# ------------------------------------------------------------
# 8. Patient-level kNN retention
# ------------------------------------------------------------
def get_neighbor_indices(X, k):
    model = NearestNeighbors(
        n_neighbors=k + 1,
        metric="euclidean"
    )

    model.fit(X)

    indices = model.kneighbors(
        X,
        return_distance=False
    )

    # Remove each observation itself.
    return indices[:, 1:]


canonical_neighbors = get_neighbor_indices(
    A_normalized,
    K_NEIGHBORS
)

new_neighbors = get_neighbor_indices(
    B_aligned,
    K_NEIGHBORS
)

knn_retention = np.empty(
    len(comparison),
    dtype=float
)

for i in range(len(comparison)):
    canonical_set = set(
        canonical_neighbors[i]
    )

    new_set = set(
        new_neighbors[i]
    )

    knn_retention[i] = (
        len(
            canonical_set.intersection(
                new_set
            )
        )
        / K_NEIGHBORS
    )

comparison["knn_retention"] = (
    knn_retention
)

# ------------------------------------------------------------
# 9. Summary
# ------------------------------------------------------------
summary = pd.DataFrame(
    {
        "comparison": [
            "Canonical 8 metrics vs alternative 8 metrics"
        ],
        "n_observations": [
            len(comparison)
        ],
        "distance_sample_n": [
            sample_n
        ],
        "k": [
            K_NEIGHBORS
        ],
        "procrustes_similarity": [
            procrustes_similarity
        ],
        "procrustes_disparity": [
            procrustes_disparity
        ],
        "procrustes_rmse": [
            procrustes_rmse
        ],
        "distance_spearman": [
            distance_spearman
        ],
        "distance_spearman_p": [
            distance_spearman_p
        ],
        "normalized_stress": [
            normalized_stress
        ],
        "trustworthiness": [
            embedding_trustworthiness
        ],
        "continuity": [
            embedding_continuity
        ],
        "mean_knn_retention": [
            np.mean(knn_retention)
        ],
        "median_knn_retention": [
            np.median(knn_retention)
        ],
        "q25_knn_retention": [
            np.quantile(
                knn_retention,
                0.25
            )
        ],
        "q75_knn_retention": [
            np.quantile(
                knn_retention,
                0.75
            )
        ],
        "mean_displacement": [
            np.mean(
                patient_displacement
            )
        ],
        "median_displacement": [
            np.median(
                patient_displacement
            )
        ],
        "q95_displacement": [
            np.quantile(
                patient_displacement,
                0.95
            )
        ]
    }
)

print("\nEmbedding comparison summary:")
display(
    summary.round(6)
)

# ------------------------------------------------------------
# 10. Save numerical results
# ------------------------------------------------------------
summary.to_csv(
    OUTPUT_DIR /
    "canonical_vs_alternative_8metrics_embedding_summary.csv",
    index=False
)

comparison.to_csv(
    OUTPUT_DIR /
    "canonical_vs_alternative_8metrics_patient_stability.csv",
    index=False
)

comparison.nlargest(
    100,
    "procrustes_displacement"
).to_csv(
    OUTPUT_DIR /
    "top100_displaced_patients.csv",
    index=False
)

comparison.nsmallest(
    100,
    "knn_retention"
).to_csv(
    OUTPUT_DIR /
    "top100_lowest_knn_retention.csv",
    index=False
)

# ------------------------------------------------------------
# 11. Figure
# ------------------------------------------------------------
sns.set_theme(
    style="white",
    context="talk"
)

fig, axes = plt.subplots(
    2,
    2,
    figsize=(15, 13)
)

# Panel A: canonical embedding
axes[0, 0].scatter(
    A_normalized[:, 0],
    A_normalized[:, 1],
    s=6,
    alpha=0.45,
    color="#4C72B0",
    edgecolors="none"
)

axes[0, 0].set_xlabel(
    "Aligned dimension 1"
)

axes[0, 0].set_ylabel(
    "Aligned dimension 2"
)

axes[0, 0].set_title(
    "Canonical 8-metric DDRTree"
)

# Panel B: new embedding
axes[0, 1].scatter(
    B_aligned[:, 0],
    B_aligned[:, 1],
    s=6,
    alpha=0.45,
    color="#DD8452",
    edgecolors="none"
)

axes[0, 1].set_xlabel(
    "Aligned dimension 1"
)

axes[0, 1].set_ylabel(
    "Aligned dimension 2"
)

axes[0, 1].set_title(
    "Alternative 8-metric DDRTree"
)

# Use identical limits
combined_x = np.concatenate(
    [
        A_normalized[:, 0],
        B_aligned[:, 0]
    ]
)

combined_y = np.concatenate(
    [
        A_normalized[:, 1],
        B_aligned[:, 1]
    ]
)

x_padding = (
    combined_x.max()
    - combined_x.min()
) * 0.05

y_padding = (
    combined_y.max()
    - combined_y.min()
) * 0.05

for ax in axes[0, :]:
    ax.set_xlim(
        combined_x.min() - x_padding,
        combined_x.max() + x_padding
    )

    ax.set_ylim(
        combined_y.min() - y_padding,
        combined_y.max() + y_padding
    )

# Panel C: sampled pairwise distances
plot_pair_n = min(
    100000,
    len(canonical_distances_normalized)
)

plot_pair_indices = rng.choice(
    len(canonical_distances_normalized),
    size=plot_pair_n,
    replace=False
)

axes[1, 0].scatter(
    canonical_distances_normalized[
        plot_pair_indices
    ],
    new_distances_normalized[
        plot_pair_indices
    ],
    s=4,
    alpha=0.15,
    color="#55A868",
    edgecolors="none"
)

distance_limit = max(
    canonical_distances_normalized[
        plot_pair_indices
    ].max(),
    new_distances_normalized[
        plot_pair_indices
    ].max()
)

axes[1, 0].plot(
    [0, distance_limit],
    [0, distance_limit],
    linestyle="--",
    linewidth=1.3,
    color="black"
)

axes[1, 0].set_xlabel(
    "Canonical pairwise distance"
)

axes[1, 0].set_ylabel(
    "Alternative-metric pairwise distance"
)

axes[1, 0].set_title(
    "Pairwise-distance preservation\n"
    f"Spearman ρ={distance_spearman:.3f}, "
    f"stress={normalized_stress:.3f}"
)

# Panel D: kNN retention
sns.histplot(
    comparison,
    x="knn_retention",
    bins=np.linspace(
        0,
        1,
        16
    ),
    color="#C44E52",
    edgecolor="white",
    ax=axes[1, 1]
)

axes[1, 1].axvline(
    np.mean(knn_retention),
    linestyle="--",
    linewidth=1.7,
    color="black",
    label=(
        f"Mean={np.mean(knn_retention):.3f}"
    )
)

axes[1, 1].set_xlabel(
    f"Retention of canonical {K_NEIGHBORS} nearest neighbors"
)

axes[1, 1].set_ylabel(
    "Number of participants"
)

axes[1, 1].set_title(
    "Patient-level neighborhood preservation\n"
    f"Trustworthiness={embedding_trustworthiness:.3f}, "
    f"continuity={embedding_continuity:.3f}"
)

axes[1, 1].legend(
    frameon=False
)

sns.despine()

fig.suptitle(
    "Comparison of canonical and alternative-metric DDRTree embeddings",
    fontsize=20,
    fontweight="bold",
    y=1.02
)

fig.tight_layout()

# ------------------------------------------------------------
# 12. Save and display
# ------------------------------------------------------------
FIGURE_STEM = (
    FIGURE_DIR /
    "canonical_vs_alternative_8metrics_embedding_comparison"
)

cgm_savefig(fig,
    str(FIGURE_STEM) + ".pdf",
    bbox_inches="tight"
)

cgm_savefig(fig,
    str(FIGURE_STEM) + ".png",
    dpi=300,
    bbox_inches="tight"
)

cgm_savefig(fig,
    str(FIGURE_STEM) + ".tiff",
    dpi=600,
    bbox_inches="tight",
    pil_kwargs={
        "compression": "tiff_lzw"
    }
)

plt.show()
plt.close(fig)

print("\nSaved results to:")
print(OUTPUT_DIR)

print("\nKey results")
print(
    "Procrustes similarity:",
    round(procrustes_similarity, 4)
)
print(
    "Pairwise-distance Spearman:",
    round(distance_spearman, 4)
)
print(
    "Normalized stress:",
    round(normalized_stress, 4)
)
print(
    "Trustworthiness:",
    round(embedding_trustworthiness, 4)
)
print(
    "Continuity:",
    round(embedding_continuity, 4)
)
print(
    "Mean kNN retention:",
    round(np.mean(knn_retention), 4)
)

# %% SOURCE_BLOCK 338
# ============================================================
# Reviewer 4-3
# Step 4. Plot original clinical phenotypes
# in canonical and alternative-metric DDRTree embeddings
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------
BASE_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2"
)

ALIGNED_COORDINATE_FILE = (
    BASE_DIR /
    "reviewer_4_3_newmetrics/"
    "embedding_comparison/"
    "canonical_vs_alternative_8metrics_patient_stability.csv"
)

PHENOTYPE_FILE = (
    BASE_DIR /
    "ddrtree_inputs/revision_4_7_8/"
    "tables/"
    "alternative_embedding_coordinates_common_7671.csv"
)

OUTPUT_DIR = (
    BASE_DIR /
    "reviewer_4_3_newmetrics/"
    "phenotype_distribution"
)

FIGURE_DIR = OUTPUT_DIR / "figures"

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)

FIGURE_DIR.mkdir(
    parents=True,
    exist_ok=True
)

# ------------------------------------------------------------
# 2. Load data
# ------------------------------------------------------------
coordinates = pd.read_csv(
    ALIGNED_COORDINATE_FILE
)

phenotype_data = pd.read_csv(
    PHENOTYPE_FILE
)

coordinates.columns = (
    coordinates.columns
    .astype(str)
    .str.strip()
)

phenotype_data.columns = (
    phenotype_data.columns
    .astype(str)
    .str.strip()
)

print("Coordinate columns:")
print(coordinates.columns.tolist())

print("\nPhenotype columns:")
print(phenotype_data.columns.tolist())

# ------------------------------------------------------------
# 3. Identify ID and phenotype columns
# ------------------------------------------------------------
def find_id_column(df):
    candidates = [
        "id",
        "ID",
        "id_key",
        "original_id",
        "patient_id"
    ]

    for candidate in candidates:
        if candidate in df.columns:
            return candidate

    possible = [
        col for col in df.columns
        if "id" in col.lower()
    ]

    if len(possible) == 1:
        return possible[0]

    raise ValueError(
        f"Could not identify ID column: {possible}"
    )


def find_phenotype_column(df):
    candidates = [
        "clinical_cluster",
        "clinical_phenotype",
        "phenotype",
        "cluster"
    ]

    for candidate in candidates:
        if candidate in df.columns:
            return candidate

    possible = [
        col for col in df.columns
        if (
            "phenotype" in col.lower()
            or "clinical_cluster" in col.lower()
        )
    ]

    if len(possible) >= 1:
        return possible[0]

    raise ValueError(
        "Could not identify clinical phenotype column.\n"
        f"Columns: {df.columns.tolist()}"
    )


coordinate_id_col = find_id_column(
    coordinates
)

phenotype_id_col = find_id_column(
    phenotype_data
)

phenotype_col = find_phenotype_column(
    phenotype_data
)

print("\nSelected columns")
print("Coordinate ID:", coordinate_id_col)
print("Phenotype ID:", phenotype_id_col)
print("Phenotype:", phenotype_col)

# ------------------------------------------------------------
# 4. Standardize IDs
# ------------------------------------------------------------
coordinates["id_key"] = (
    coordinates[coordinate_id_col]
    .astype(str)
    .str.strip()
    .str.replace(
        r"\.0+$",
        "",
        regex=True
    )
)

phenotype_data["id_key"] = (
    phenotype_data[phenotype_id_col]
    .astype(str)
    .str.strip()
    .str.replace(
        r"\.0+$",
        "",
        regex=True
    )
)

phenotype_table = phenotype_data[
    [
        "id_key",
        phenotype_col
    ]
].copy()

phenotype_table.columns = [
    "id_key",
    "clinical_phenotype"
]

phenotype_table["clinical_phenotype"] = (
    phenotype_table["clinical_phenotype"]
    .astype(str)
    .str.strip()
    .str.upper()
    .replace(
        {
            "EHH": "EHHR",
            "EHHR": "EHHR"
        }
    )
)

PHENOTYPE_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV"
]

PHENOTYPE_COLORS = dict(CGM_PHENOTYPE_COLORS)

phenotype_table = (
    phenotype_table.loc[
        phenotype_table[
            "clinical_phenotype"
        ].isin(
            PHENOTYPE_ORDER
        )
    ]
    .drop_duplicates(
        subset="id_key",
        keep="first"
    )
)

# ------------------------------------------------------------
# 5. Merge
# ------------------------------------------------------------
plot_data = coordinates.merge(
    phenotype_table,
    on="id_key",
    how="inner",
    validate="one_to_one"
)

required_coordinate_columns = [
    "canonical_aligned_dim1",
    "canonical_aligned_dim2",
    "new_aligned_dim1",
    "new_aligned_dim2"
]

missing_columns = [
    col
    for col in required_coordinate_columns
    if col not in plot_data.columns
]

if missing_columns:
    raise KeyError(
        f"Missing aligned coordinate columns: {missing_columns}"
    )

plot_data = plot_data.dropna(
    subset=(
        required_coordinate_columns
        + ["clinical_phenotype"]
    )
).copy()

plot_data["clinical_phenotype"] = pd.Categorical(
    plot_data["clinical_phenotype"],
    categories=PHENOTYPE_ORDER,
    ordered=True
)

print("\nMatched observations:", len(plot_data))
print("Unique IDs:", plot_data["id_key"].nunique())

phenotype_counts = (
    plot_data["clinical_phenotype"]
    .value_counts()
    .reindex(PHENOTYPE_ORDER)
)

print("\nPhenotype counts:")
display(
    phenotype_counts.rename("n").to_frame()
)

# ------------------------------------------------------------
# 6. Calculate phenotype centroids
# ------------------------------------------------------------
centroid_rows = []

for phenotype in PHENOTYPE_ORDER:
    subset = plot_data.loc[
        plot_data["clinical_phenotype"] == phenotype
    ]

    centroid_rows.append(
        {
            "clinical_phenotype": phenotype,
            "n": len(subset),
            "canonical_centroid_dim1": subset[
                "canonical_aligned_dim1"
            ].median(),
            "canonical_centroid_dim2": subset[
                "canonical_aligned_dim2"
            ].median(),
            "new_centroid_dim1": subset[
                "new_aligned_dim1"
            ].median(),
            "new_centroid_dim2": subset[
                "new_aligned_dim2"
            ].median()
        }
    )

centroid_table = pd.DataFrame(
    centroid_rows
)

display(centroid_table.round(4))

# ------------------------------------------------------------
# 7. Plotting function
# ------------------------------------------------------------
def draw_embedding(
    ax,
    x_col,
    y_col,
    title
):
    # Plot large phenotypes first to reduce masking
    plotting_order = sorted(
        PHENOTYPE_ORDER,
        key=lambda phenotype: phenotype_counts[
            phenotype
        ],
        reverse=True
    )

    for phenotype in plotting_order:
        subset = plot_data.loc[
            plot_data["clinical_phenotype"]
            == phenotype
        ]

        ax.scatter(
            subset[x_col],
            subset[y_col],
            s=7,
            alpha=0.72,
            color=PHENOTYPE_COLORS[phenotype],
            edgecolors="none",
            rasterized=True
        )

    # Median centroid and label
    for phenotype in PHENOTYPE_ORDER:
        if x_col.startswith("canonical"):
            centroid_x = centroid_table.loc[
                centroid_table["clinical_phenotype"]
                == phenotype,
                "canonical_centroid_dim1"
            ].iloc[0]

            centroid_y = centroid_table.loc[
                centroid_table["clinical_phenotype"]
                == phenotype,
                "canonical_centroid_dim2"
            ].iloc[0]
        else:
            centroid_x = centroid_table.loc[
                centroid_table["clinical_phenotype"]
                == phenotype,
                "new_centroid_dim1"
            ].iloc[0]

            centroid_y = centroid_table.loc[
                centroid_table["clinical_phenotype"]
                == phenotype,
                "new_centroid_dim2"
            ].iloc[0]

        ax.scatter(
            centroid_x,
            centroid_y,
            s=75,
            marker="o",
            facecolor=PHENOTYPE_COLORS[phenotype],
            edgecolor="black",
            linewidth=1.1,
            zorder=10
        )

        ax.annotate(
            phenotype,
            xy=(
                centroid_x,
                centroid_y
            ),
            xytext=(5, 5),
            textcoords="offset points",
            fontsize=11,
            fontweight="bold",
            color="black",
            zorder=11
        )

    ax.set_xlabel("Aligned DDR dimension 1")
    ax.set_ylabel("Aligned DDR dimension 2")
    ax.set_title(
        title,
        fontsize=16,
        fontweight="bold"
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


# ------------------------------------------------------------
# 8. Create figure
# ------------------------------------------------------------
fig, axes = plt.subplots(
    1,
    2,
    figsize=(16, 7),
    sharex=True,
    sharey=True
)

draw_embedding(
    axes[0],
    "canonical_aligned_dim1",
    "canonical_aligned_dim2",
    "Canonical 8-metric DDRTree"
)

draw_embedding(
    axes[1],
    "new_aligned_dim1",
    "new_aligned_dim2",
    "Alternative 8-metric DDRTree"
)

legend_handles = []

for phenotype in PHENOTYPE_ORDER:
    n_value = int(
        phenotype_counts.loc[phenotype]
    )

    legend_handles.append(
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markersize=8,
            markerfacecolor=PHENOTYPE_COLORS[
                phenotype
            ],
            markeredgecolor="none",
            label=f"{phenotype} (n={n_value:,})"
        )
    )

fig.legend(
    handles=legend_handles,
    loc="lower center",
    bbox_to_anchor=(
        0.5,
        -0.02
    ),
    ncol=5,
    frameon=False,
    fontsize=12
)

fig.suptitle(
    "Distribution of the original clinical phenotypes "
    "in the alternative-metric DDRTree",
    fontsize=19,
    fontweight="bold",
    y=1.01
)

fig.tight_layout(
    rect=[
        0,
        0.08,
        1,
        1
    ]
)

# ------------------------------------------------------------
# 9. Save and display
# ------------------------------------------------------------
FIGURE_STEM = (
    FIGURE_DIR /
    "canonical_vs_alternative_8metrics_by_clinical_phenotype"
)

cgm_savefig(fig,
    str(FIGURE_STEM) + ".pdf",
    bbox_inches="tight"
)

cgm_savefig(fig,
    str(FIGURE_STEM) + ".png",
    dpi=300,
    bbox_inches="tight"
)

cgm_savefig(fig,
    str(FIGURE_STEM) + ".tiff",
    dpi=600,
    bbox_inches="tight",
    pil_kwargs={
        "compression": "tiff_lzw"
    }
)

plt.show()
plt.close(fig)

# ------------------------------------------------------------
# 10. Save merged data and centroids
# ------------------------------------------------------------
plot_data.to_csv(
    OUTPUT_DIR /
    "alternative_8metrics_coordinates_with_original_phenotypes.csv",
    index=False
)

centroid_table.to_csv(
    OUTPUT_DIR /
    "canonical_vs_alternative_phenotype_centroids.csv",
    index=False
)

phenotype_counts.rename(
    "n"
).to_csv(
    OUTPUT_DIR /
    "phenotype_counts.csv"
)

print("\nSaved results to:")
print(OUTPUT_DIR)

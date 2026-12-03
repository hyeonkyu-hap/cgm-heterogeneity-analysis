# Used by manuscript/response entries: Response04_06
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 378
# ============================================================
# 01) Common settings and preprocessing
# ============================================================

from pathlib import Path
import json
import warnings

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
import seaborn as sns

from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr

from sklearn.decomposition import PCA
from sklearn.manifold import Isomap, trustworthiness
from sklearn.mixture import GaussianMixture
from sklearn.neighbors import (
    NearestNeighbors,
    KNeighborsRegressor,
)
from sklearn.model_selection import KFold
from sklearn.metrics import (
    adjusted_rand_score,
    normalized_mutual_info_score,
)

import umap

warnings.filterwarnings("ignore")

RANDOM_STATE = 20260909
rng = np.random.default_rng(RANDOM_STATE)


# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

PROJECT_DIR = Path(
    "/CGM_PROJECT"
)

INPUT_PATH = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
    / "ddrtree_inputs"
    / "ref_ddrtree_input_8vars.csv"
)

DDRTREE_PATH = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
    / "ddrtree_inputs"
    / "ddrtree_output.csv"
)

REVISION_DIR = (
    PROJECT_DIR
    / "results_ref_query_pipeline_v2"
    / "ddrtree_inputs"
    / "revision_4_7_8"
)

FIGDIR = REVISION_DIR / "figures"
TABLEDIR = REVISION_DIR / "tables"
NULL_INPUT_DIR = REVISION_DIR / "null_inputs"
NULL_OUTPUT_DIR = REVISION_DIR / "null_ddrtree_outputs"

for directory in [
    REVISION_DIR,
    FIGDIR,
    TABLEDIR,
    NULL_INPUT_DIR,
    NULL_OUTPUT_DIR,
]:
    directory.mkdir(
        parents=True,
        exist_ok=True,
    )


# ------------------------------------------------------------
# Figure saving
# ------------------------------------------------------------

def save_figure(fig, filename):
    save_base = FIGDIR / filename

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
            "compression": "tiff_lzw"
        },
    )

    cgm_savefig(fig,
        save_base.with_suffix(".png"),
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )


# ------------------------------------------------------------
# Read original input
# ------------------------------------------------------------

raw_df = pd.read_csv(INPUT_PATH)

RAW_FEATURES = [
    "TITR",
    "70_to_180",
    "above_180",
    "hbgi",
    "below_70",
    "lbgi",
    "cv_glu",
    "mage",
]

SKEWED_FEATURES = [
    "above_180",
    "hbgi",
    "below_70",
    "lbgi",
    "mage",
]

missing_features = [
    x for x in RAW_FEATURES
    if x not in raw_df.columns
]

if missing_features:
    raise KeyError(
        f"Missing CGM variables: {missing_features}"
    )


# ------------------------------------------------------------
# Exactly reproduce the R preprocessing
# ------------------------------------------------------------

analysis_df = raw_df[
    ["id"] + RAW_FEATURES
].copy()

for feature in SKEWED_FEATURES:
    values = pd.to_numeric(
        analysis_df[feature],
        errors="coerce",
    )

    values.loc[values < 0] = np.nan
    analysis_df[feature] = np.log1p(values)

for feature in RAW_FEATURES:
    analysis_df[feature] = pd.to_numeric(
        analysis_df[feature],
        errors="coerce",
    )

analysis_df = (
    analysis_df
    .dropna(subset=RAW_FEATURES)
    .reset_index(drop=True)
)

X_unscaled = analysis_df[
    RAW_FEATURES
].to_numpy(dtype=float)

# R scale(): sample SD, ddof=1
feature_means = X_unscaled.mean(axis=0)
feature_sds = X_unscaled.std(
    axis=0,
    ddof=1,
)

X = (
    X_unscaled
    - feature_means
) / feature_sds

print("Input observations:", len(analysis_df))
print("Input dimensions:", X.shape[1])

print("\nScaled means:")
print(np.round(X.mean(axis=0), 6))

print("\nScaled SD:")
print(np.round(X.std(axis=0, ddof=1), 6))


preprocessing_parameters = pd.DataFrame({
    "feature": RAW_FEATURES,
    "mean_after_log_transform": feature_means,
    "sd_after_log_transform": feature_sds,
    "log1p": [
        feature in SKEWED_FEATURES
        for feature in RAW_FEATURES
    ],
})

preprocessing_parameters.to_csv(
    TABLEDIR
    / "preprocessing_parameters.csv",
    index=False,
)

display(preprocessing_parameters)

# %% SOURCE_BLOCK 379
# ============================================================
# 02) Load DDRTree coordinates and phenotype annotations
#     - robust ID normalization
# ============================================================

import numpy as np
import pandas as pd


def normalize_id(series):
    """
    Convert integer, float-like and string IDs to the same
    canonical string representation.

    Examples:
    13, 13.0, "13", "13.0" -> "13"
    """

    normalized = (
        series
        .astype(str)
        .str.strip()
    )

    numeric = pd.to_numeric(
        normalized,
        errors="coerce",
    )

    integer_like = (
        numeric.notna()
        & np.isclose(
            numeric,
            np.round(numeric),
        )
    )

    normalized.loc[integer_like] = (
        numeric.loc[integer_like]
        .round()
        .astype("Int64")
        .astype(str)
    )

    normalized = normalized.replace({
        "nan": pd.NA,
        "None": pd.NA,
        "<NA>": pd.NA,
    })

    return normalized


# ------------------------------------------------------------
# Base ID table
# ------------------------------------------------------------

embedding_df = analysis_df[
    ["id"]
].copy()

embedding_df = embedding_df.rename(
    columns={
        "id": "id_original_input"
    }
)

embedding_df["merge_id"] = normalize_id(
    embedding_df["id_original_input"]
)


# ------------------------------------------------------------
# DDRTree coordinates
# ------------------------------------------------------------

ddr_df = pd.read_csv(
    DDRTREE_PATH
)

required_ddr_columns = [
    "id",
    "DDR_dim1",
    "DDR_dim2",
]

missing_ddr_columns = [
    column
    for column in required_ddr_columns
    if column not in ddr_df.columns
]

if missing_ddr_columns:
    raise KeyError(
        f"Missing DDRTree columns: {missing_ddr_columns}"
    )


ddr_annotation = ddr_df[
    [
        column
        for column in [
            "id",
            "DDR_dim1",
            "DDR_dim2",
            "Pseudotime",
            "State",
        ]
        if column in ddr_df.columns
    ]
].copy()

ddr_annotation["merge_id"] = normalize_id(
    ddr_annotation["id"]
)

if ddr_annotation["merge_id"].duplicated().any():

    duplicate_ids = (
        ddr_annotation.loc[
            ddr_annotation[
                "merge_id"
            ].duplicated(
                keep=False
            ),
            "merge_id",
        ]
        .unique()
        .tolist()
    )

    raise ValueError(
        "Duplicated IDs in DDRTree output: "
        f"{duplicate_ids[:10]}"
    )


ddr_annotation = ddr_annotation.drop(
    columns="id"
)

embedding_df = embedding_df.merge(
    ddr_annotation,
    on="merge_id",
    how="left",
    validate="one_to_one",
)


# ------------------------------------------------------------
# Existing phenotype labels from robs
# ------------------------------------------------------------

if "robs" in globals():

    if "id" not in robs.columns:
        raise KeyError(
            "robs does not contain an id column."
        )

    available_annotation_columns = [
        column
        for column in [
            "id",
            "clinical_cluster",
            "estimated_DM_TYPE",
            "DM_Type_from_eA1C",
            "Pseudotime",
            "State",
        ]
        if column in robs.columns
    ]

    phenotype_annotation = robs[
        available_annotation_columns
    ].copy()

    phenotype_annotation[
        "merge_id"
    ] = normalize_id(
        phenotype_annotation["id"]
    )

    # Check duplicate IDs before dropping them
    duplicate_annotation_ids = (
        phenotype_annotation.loc[
            phenotype_annotation[
                "merge_id"
            ].duplicated(
                keep=False
            ),
            "merge_id",
        ]
        .dropna()
        .unique()
        .tolist()
    )

    if duplicate_annotation_ids:

        print(
            "WARNING: duplicate IDs in robs:",
            len(duplicate_annotation_ids),
        )

        print(
            "First duplicate IDs:",
            duplicate_annotation_ids[:10],
        )

        # Keep one row only if repeated rows represent the same ID
        phenotype_annotation = (
            phenotype_annotation
            .drop_duplicates(
                subset="merge_id",
                keep="first",
            )
        )

    phenotype_annotation = (
        phenotype_annotation
        .drop(columns="id")
    )

    # Avoid duplicate Pseudotime/State names
    phenotype_annotation = (
        phenotype_annotation.rename(
            columns={
                "Pseudotime":
                    "robs_Pseudotime",
                "State":
                    "robs_State",
            }
        )
    )

    embedding_df = embedding_df.merge(
        phenotype_annotation,
        on="merge_id",
        how="left",
        validate="one_to_one",
    )


# ------------------------------------------------------------
# Restore analysis ID name
# ------------------------------------------------------------

embedding_df = embedding_df.rename(
    columns={
        "id_original_input": "id"
    }
)


# ------------------------------------------------------------
# Merge validation
# ------------------------------------------------------------

n_total = len(embedding_df)

n_ddr_matched = (
    embedding_df[
        [
            "DDR_dim1",
            "DDR_dim2",
        ]
    ]
    .notna()
    .all(axis=1)
    .sum()
)

print(
    "Total analysis observations:",
    n_total,
)

print(
    "Matched DDRTree coordinates:",
    n_ddr_matched,
)

print(
    "Unmatched DDRTree coordinates:",
    n_total - n_ddr_matched,
)


if "clinical_cluster" in embedding_df.columns:

    n_cluster_matched = (
        embedding_df[
            "clinical_cluster"
        ]
        .notna()
        .sum()
    )

    print(
        "Matched phenotype labels:",
        n_cluster_matched,
    )

    print(
        "Unmatched phenotype labels:",
        n_total - n_cluster_matched,
    )

    print("\nPhenotype counts:")

    print(
        embedding_df[
            "clinical_cluster"
        ]
        .value_counts(
            dropna=False
        )
    )


display(
    embedding_df.head()
)

# %% SOURCE_BLOCK 380
# ============================================================
# 03) Restrict all analyses to the common 7,671 participants
# ============================================================

common_mask = (
    embedding_df[
        ["DDR_dim1", "DDR_dim2"]
    ]
    .notna()
    .all(axis=1)
    & embedding_df[
        "clinical_cluster"
    ]
    .notna()
)

common_indices = np.flatnonzero(
    common_mask.to_numpy()
)

# 동일한 7,671명으로 제한
analysis_common = (
    embedding_df.loc[
        common_mask
    ]
    .reset_index(drop=True)
)

X_common = X[
    common_indices
].copy()

Y_ddrtree = (
    analysis_common[
        ["DDR_dim1", "DDR_dim2"]
    ]
    .to_numpy(dtype=float)
)

print(
    "Common observations:",
    len(analysis_common),
)

print(
    "X_common shape:",
    X_common.shape,
)

print(
    "DDRTree shape:",
    Y_ddrtree.shape,
)

print("\nPhenotype counts:")

print(
    analysis_common[
        "clinical_cluster"
    ]
    .value_counts()
)

# %% SOURCE_BLOCK 371
# ============================================================
# Step 1) Load and validate final DDRTree 1D–4D results
# ============================================================

from pathlib import Path
import pandas as pd
import numpy as np

RESULT_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "ddrtree_dimension_comparison_original_cds/"
    "final_orderings"
)

COMBINED_PATH = (
    RESULT_DIR
    / "DDRTree_1D_to_4D_canonical_7671.csv"
)

VALIDATION_PATH = (
    RESULT_DIR
    / "validation_summary.csv"
)

CORRELATION_PATH = (
    RESULT_DIR
    / "pseudotime_spearman.csv"
)

for path in [
    COMBINED_PATH,
    VALIDATION_PATH,
    CORRELATION_PATH,
]:
    print(
        path.name,
        "FOUND" if path.exists() else "MISSING",
    )

    if not path.exists():
        raise FileNotFoundError(path)


# -----------------------------
# Load
# -----------------------------

ddrtree_1to4 = pd.read_csv(
    COMBINED_PATH
)

validation_summary = pd.read_csv(
    VALIDATION_PATH
)

pseudotime_spearman = pd.read_csv(
    CORRELATION_PATH,
    index_col=0,
)


# -----------------------------
# Normalize ID
# -----------------------------

ddrtree_1to4["id"] = (
    ddrtree_1to4["id"]
    .astype(str)
    .str.strip()
    .str.replace(
        r"\.0+$",
        "",
        regex=True,
    )
)


# -----------------------------
# Display validation
# -----------------------------

print("\nValidation summary")
display(
    validation_summary
)

print("\nPseudotime Spearman correlation")
display(
    pseudotime_spearman.round(4)
)


# -----------------------------
# Independent Python validation
# -----------------------------

python_validation = (
    ddrtree_1to4
    .groupby(
        "dimension",
        observed=True,
    )
    .agg(
        n_rows=("id", "size"),
        n_unique_ids=("id", "nunique"),
        n_states=("State", "nunique"),
        missing_pseudotime=(
            "Pseudotime",
            lambda x: x.isna().sum(),
        ),
        missing_state=(
            "State",
            lambda x: x.isna().sum(),
        ),
        pseudotime_min=(
            "Pseudotime",
            "min",
        ),
        pseudotime_max=(
            "Pseudotime",
            "max",
        ),
    )
    .reset_index()
)

print("\nIndependent Python validation")
display(
    python_validation
)


# -----------------------------
# Confirm identical ID sets
# -----------------------------

id_sets = {
    dimension: set(
        current["id"]
    )
    for dimension, current
    in ddrtree_1to4.groupby(
        "dimension"
    )
}

id_set_check = pd.DataFrame([
    {
        "dimension": dimension,
        "same_ids_as_2D": (
            current_ids
            == id_sets[2]
        ),
        "missing_vs_2D": len(
            id_sets[2]
            - current_ids
        ),
        "extra_vs_2D": len(
            current_ids
            - id_sets[2]
        ),
    }
    for dimension, current_ids
    in id_sets.items()
])

print("\nID-set concordance")
display(
    id_set_check
)

# %% SOURCE_BLOCK 372
# ============================================================
# Step 2) Pseudotime and State stability across dimensions
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import spearmanr
from sklearn.metrics import (
    adjusted_rand_score,
    normalized_mutual_info_score,
)


# ============================================================
# 01) Output settings
# ============================================================

FIGURE_DIR = (
    RESULT_DIR
    / "figures"
)

FIGURE_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


def save_all_formats(
    fig,
    filename,
):

    output_base = (
        FIGURE_DIR
        / filename
    )

    cgm_savefig(fig,
        output_base.with_suffix(".pdf"),
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(fig,
        output_base.with_suffix(".tiff"),
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        pil_kwargs={
            "compression": "tiff_lzw"
        },
    )

    cgm_savefig(fig,
        output_base.with_suffix(".png"),
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )


def normalize_01(values):

    values = pd.to_numeric(
        values,
        errors="coerce",
    )

    minimum = values.min()
    maximum = values.max()

    return (
        values - minimum
    ) / (
        maximum - minimum
    )


# ============================================================
# 02) Construct wide pseudotime and State tables
# ============================================================

pseudotime_wide = (
    ddrtree_1to4
    .pivot(
        index="id",
        columns="dimension",
        values="Pseudotime",
    )
    .rename(
        columns={
            1: "Pseudotime_1D",
            2: "Pseudotime_2D",
            3: "Pseudotime_3D",
            4: "Pseudotime_4D",
        }
    )
)

state_wide = (
    ddrtree_1to4
    .pivot(
        index="id",
        columns="dimension",
        values="State",
    )
    .rename(
        columns={
            1: "State_1D",
            2: "State_2D",
            3: "State_3D",
            4: "State_4D",
        }
    )
)

for dimension in range(1, 5):

    column = (
        f"Pseudotime_{dimension}D"
    )

    pseudotime_wide[
        f"{column}_norm"
    ] = normalize_01(
        pseudotime_wide[column]
    )


# ============================================================
# 03) State ARI and NMI
# ============================================================

state_stability_rows = []

for dimension in [
    1,
    3,
    4,
]:

    state_2d = (
        state_wide["State_2D"]
        .astype(int)
        .astype(str)
    )

    state_other = (
        state_wide[
            f"State_{dimension}D"
        ]
        .astype(int)
        .astype(str)
    )

    state_stability_rows.append({
        "comparison":
            f"2D vs {dimension}D",
        "reference_states":
            state_2d.nunique(),
        "comparison_states":
            state_other.nunique(),
        "ARI":
            adjusted_rand_score(
                state_2d,
                state_other,
            ),
        "NMI":
            normalized_mutual_info_score(
                state_2d,
                state_other,
            ),
    })

state_stability = pd.DataFrame(
    state_stability_rows
)

print("State stability")
display(
    state_stability.round(4)
)

state_stability.to_csv(
    RESULT_DIR
    / "state_stability_2D_reference.csv",
    index=False,
)


# ============================================================
# 04) Pseudotime concordance scatterplots
# ============================================================

comparison_dimensions = [
    1,
    3,
    4,
]

fig, axes = plt.subplots(
    1,
    3,
    figsize=(13.8, 4.2),
)

for ax, dimension in zip(
    axes,
    comparison_dimensions,
):

    x = pseudotime_wide[
        "Pseudotime_2D_norm"
    ]

    y = pseudotime_wide[
        f"Pseudotime_{dimension}D_norm"
    ]

    rho, p_value = spearmanr(
        x,
        y,
        nan_policy="omit",
    )

    ax.hexbin(
        x,
        y,
        gridsize=55,
        mincnt=1,
        cmap="viridis",
        linewidths=0,
    )

    ax.plot(
        [0, 1],
        [0, 1],
        linestyle="--",
        linewidth=0.8,
        color="black",
        alpha=0.7,
    )

    ax.set_xlim(
        -0.02,
        1.02,
    )

    ax.set_ylim(
        -0.02,
        1.02,
    )

    ax.set_xlabel(
        "Canonical 2D pseudotime"
    )

    ax.set_ylabel(
        f"{dimension}D pseudotime"
    )

    ax.set_title(
        f"2D vs {dimension}D\n"
        f"Spearman ρ={rho:.3f}"
    )

    ax.spines[
        "top"
    ].set_visible(False)

    ax.spines[
        "right"
    ].set_visible(False)

fig.tight_layout()

save_all_formats(
    fig,
    "DDRTree_pseudotime_stability_1D_to_4D",
)

plt.show()
plt.close(fig)


# ============================================================
# 05) Pseudotime correlation heatmap
# ============================================================

pseudotime_columns = [
    "Pseudotime_1D",
    "Pseudotime_2D",
    "Pseudotime_3D",
    "Pseudotime_4D",
]

pseudotime_matrix = (
    pseudotime_wide[
        pseudotime_columns
    ]
    .corr(
        method="spearman"
    )
)

pseudotime_matrix.index = [
    "1D",
    "2D",
    "3D",
    "4D",
]

pseudotime_matrix.columns = [
    "1D",
    "2D",
    "3D",
    "4D",
]

fig, ax = plt.subplots(
    figsize=(5.3, 4.5)
)

sns.heatmap(
    pseudotime_matrix,
    ax=ax,
    cmap="viridis",
    vmin=0.75,
    vmax=1.00,
    annot=True,
    fmt=".3f",
    square=True,
    linewidths=0.6,
    linecolor="white",
    cbar_kws={
        "label": "Spearman correlation"
    },
)

ax.set_title(
    "Pseudotime concordance across DDRTree dimensions"
)

ax.set_xlabel(
    "DDRTree dimensionality"
)

ax.set_ylabel(
    "DDRTree dimensionality"
)

fig.tight_layout()

save_all_formats(
    fig,
    "DDRTree_pseudotime_correlation_heatmap",
)

plt.show()
plt.close(fig)


# ============================================================
# 06) State contingency heatmaps
#
# State numbers are arbitrary across models.
# ARI and NMI are therefore the main quantitative measures.
# ============================================================

fig, axes = plt.subplots(
    1,
    2,
    figsize=(11.5, 4.7),
)

for ax, dimension in zip(
    axes,
    [3, 4],
):

    state_table = pd.crosstab(
        state_wide["State_2D"],
        state_wide[
            f"State_{dimension}D"
        ],
        normalize="index",
    ) * 100

    current_statistics = (
        state_stability.loc[
            state_stability[
                "comparison"
            ] == f"2D vs {dimension}D"
        ]
        .iloc[0]
    )

    sns.heatmap(
        state_table,
        ax=ax,
        cmap="viridis",
        vmin=0,
        vmax=100,
        annot=True,
        fmt=".1f",
        linewidths=0.5,
        linecolor="white",
        cbar_kws={
            "label":
                "Within-2D-State (%)"
        },
    )

    ax.set_xlabel(
        f"{dimension}D State"
    )

    ax.set_ylabel(
        "Canonical 2D State"
    )

    ax.set_title(
        f"2D vs {dimension}D State\n"
        f"ARI={current_statistics['ARI']:.3f}, "
        f"NMI={current_statistics['NMI']:.3f}"
    )

fig.tight_layout()

save_all_formats(
    fig,
    "DDRTree_State_stability_2D_vs_3D_4D",
)

plt.show()
plt.close(fig)


# ============================================================
# 07) Save numerical matrices
# ============================================================

pseudotime_matrix.to_csv(
    RESULT_DIR
    / "pseudotime_correlation_matrix.csv"
)

for dimension in [
    3,
    4,
]:

    state_table = pd.crosstab(
        state_wide["State_2D"],
        state_wide[
            f"State_{dimension}D"
        ],
        normalize="index",
    ) * 100

    state_table.to_csv(
        RESULT_DIR
        / (
            f"State_contingency_"
            f"2D_vs_{dimension}D.csv"
        )
    )

print(
    "Saved figures:",
    FIGURE_DIR,
)

# %% SOURCE_BLOCK 373
# ============================================================
# Cross-validated phenotype preservation across DDRTree
# dimensions
# ============================================================

from pathlib import Path
import numpy as np
import pandas as pd

from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsClassifier

from sklearn.metrics import (
    balanced_accuracy_score,
    f1_score,
    adjusted_rand_score,
    normalized_mutual_info_score,
    confusion_matrix,
)


# ------------------------------------------------------------
# 0. User settings
# ------------------------------------------------------------

OUTPUT_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "reviewer_4_6_dimension_sensitivity"
)

DIMENSIONS = [1, 2, 3, 4]

N_NEIGHBORS = 15
N_SPLITS = 5
N_REPEATS = 20

PHENOTYPE_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]


# ------------------------------------------------------------
# 1. Load every embedding
# ------------------------------------------------------------

dimension_data = {}

for dimension in DIMENSIONS:

    input_path = OUTPUT_DIR / (
        f"DDRTREE_{dimension}D_"
        "embedding_for_phenotype_stability.csv"
    )

    if not input_path.exists():
        raise FileNotFoundError(input_path)

    current_df = pd.read_csv(
        input_path
    )

    current_df["id"] = (
        current_df["id"]
        .astype(str)
    )

    coordinate_columns = [
        column
        for column in current_df.columns
        if column.startswith("DDR_dim")
    ]

    if len(coordinate_columns) != dimension:
        raise ValueError(
            f"{dimension}D file contains "
            f"{len(coordinate_columns)} coordinate columns."
        )

    dimension_data[dimension] = {
        "data": current_df,
        "coordinate_columns": coordinate_columns,
    }


# ------------------------------------------------------------
# 2. Restrict to the same observations in all dimensions
# ------------------------------------------------------------

common_ids = set(
    dimension_data[2]["data"]["id"]
)

for dimension in DIMENSIONS:
    common_ids &= set(
        dimension_data[dimension]["data"]["id"]
    )

common_ids = sorted(common_ids)

reference_labels = (
    dimension_data[2]["data"]
    .set_index("id")
    .loc[
        common_ids,
        "canonical_phenotype"
    ]
)

valid_ids = reference_labels[
    reference_labels.notna()
].index.tolist()

reference_labels = (
    reference_labels
    .loc[valid_ids]
    .astype(str)
)

# Optional: exclude unexpected labels
valid_label_mask = reference_labels.isin(
    PHENOTYPE_ORDER
)

valid_ids = reference_labels[
    valid_label_mask
].index.tolist()

y = (
    reference_labels
    .loc[valid_ids]
    .to_numpy()
)

print(
    "Common observations with phenotype labels:",
    len(valid_ids),
)

print(
    pd.Series(y).value_counts()
)


# ------------------------------------------------------------
# 3. Align coordinate matrices
# ------------------------------------------------------------

coordinate_matrices = {}

for dimension in DIMENSIONS:

    current_info = dimension_data[
        dimension
    ]

    current_df = (
        current_info["data"]
        .set_index("id")
        .loc[valid_ids]
    )

    coordinate_matrices[dimension] = (
        current_df[
            current_info[
                "coordinate_columns"
            ]
        ]
        .to_numpy(dtype=float)
    )


# ------------------------------------------------------------
# 4. Repeated stratified cross-validation
#
# The same folds are used across dimensionalities within
# each repeat.
# ------------------------------------------------------------

metric_rows = []

predictions_by_dimension = {
    dimension: []
    for dimension in DIMENSIONS
}

for repeat_number in range(
    N_REPEATS
):

    random_seed = 20260922 + repeat_number

    splitter = StratifiedKFold(
        n_splits=N_SPLITS,
        shuffle=True,
        random_state=random_seed,
    )

    split_indices = list(
        splitter.split(
            np.zeros(len(y)),
            y,
        )
    )

    for dimension in DIMENSIONS:

        X = coordinate_matrices[
            dimension
        ]

        out_of_fold_prediction = np.empty(
            len(y),
            dtype=object,
        )

        for train_index, test_index in split_indices:

            model = Pipeline(
                steps=[
                    (
                        "scaler",
                        StandardScaler(),
                    ),
                    (
                        "knn",
                        KNeighborsClassifier(
                            n_neighbors=N_NEIGHBORS,
                            weights="distance",
                            metric="euclidean",
                        ),
                    ),
                ]
            )

            model.fit(
                X[train_index],
                y[train_index],
            )

            out_of_fold_prediction[
                test_index
            ] = model.predict(
                X[test_index]
            )

        predictions_by_dimension[
            dimension
        ].append(
            out_of_fold_prediction
        )

        metric_rows.append(
            {
                "repeat": repeat_number + 1,
                "dimension": dimension,
                "n": len(y),
                "k": N_NEIGHBORS,

                "balanced_accuracy":
                    balanced_accuracy_score(
                        y,
                        out_of_fold_prediction,
                    ),

                "macro_f1":
                    f1_score(
                        y,
                        out_of_fold_prediction,
                        average="macro",
                    ),

                "ARI_vs_canonical_phenotype":
                    adjusted_rand_score(
                        y,
                        out_of_fold_prediction,
                    ),

                "NMI_vs_canonical_phenotype":
                    normalized_mutual_info_score(
                        y,
                        out_of_fold_prediction,
                    ),
            }
        )


# ------------------------------------------------------------
# 5. Summarize cross-validated performance
# ------------------------------------------------------------

metric_long = pd.DataFrame(
    metric_rows
)

metric_summary = (
    metric_long
    .groupby(
        "dimension",
        as_index=False,
    )
    .agg(
        n=("n", "first"),
        k=("k", "first"),

        balanced_accuracy_mean=(
            "balanced_accuracy",
            "mean",
        ),

        balanced_accuracy_sd=(
            "balanced_accuracy",
            "std",
        ),

        macro_f1_mean=(
            "macro_f1",
            "mean",
        ),

        macro_f1_sd=(
            "macro_f1",
            "std",
        ),

        ARI_mean=(
            "ARI_vs_canonical_phenotype",
            "mean",
        ),

        ARI_sd=(
            "ARI_vs_canonical_phenotype",
            "std",
        ),

        NMI_mean=(
            "NMI_vs_canonical_phenotype",
            "mean",
        ),

        NMI_sd=(
            "NMI_vs_canonical_phenotype",
            "std",
        ),
    )
)

metric_long.to_csv(
    OUTPUT_DIR /
    "phenotype_stability_repeated_CV_long.csv",
    index=False,
)

metric_summary.to_csv(
    OUTPUT_DIR /
    "phenotype_stability_repeated_CV_summary.csv",
    index=False,
)

print("\nPhenotype preservation summary:")
print(
    metric_summary.round(4)
)


# ------------------------------------------------------------
# 6. Create consensus OOF phenotype prediction
#
# Each participant has one OOF prediction per repeat.
# The consensus is the most frequent prediction.
# ------------------------------------------------------------

consensus_predictions = {}

for dimension in DIMENSIONS:

    prediction_matrix = pd.DataFrame(
        np.column_stack(
            predictions_by_dimension[
                dimension
            ]
        ),
        index=valid_ids,
    )

    consensus_prediction = (
        prediction_matrix
        .mode(
            axis=1,
            dropna=True,
        )
        .iloc[:, 0]
        .astype(str)
    )

    consensus_predictions[
        dimension
    ] = consensus_prediction

    current_confusion = pd.DataFrame(
        confusion_matrix(
            y,
            consensus_prediction.loc[
                valid_ids
            ],
            labels=PHENOTYPE_ORDER,
        ),
        index=[
            f"Canonical_{label}"
            for label in PHENOTYPE_ORDER
        ],
        columns=[
            f"Predicted_{label}"
            for label in PHENOTYPE_ORDER
        ],
    )

    current_confusion.to_csv(
        OUTPUT_DIR /
        (
            f"phenotype_confusion_"
            f"{dimension}D.csv"
        )
    )


# ------------------------------------------------------------
# 7. Compare consensus phenotype assignments with 2D
# ------------------------------------------------------------

prediction_2d = consensus_predictions[
    2
].loc[valid_ids]

pairwise_rows = []

for dimension in [1, 3, 4]:

    comparison_prediction = (
        consensus_predictions[
            dimension
        ]
        .loc[valid_ids]
    )

    pairwise_rows.append(
        {
            "comparison":
                f"2D vs {dimension}D",

            "n":
                len(valid_ids),

            "phenotype_agreement":
                np.mean(
                    prediction_2d.to_numpy()
                    ==
                    comparison_prediction.to_numpy()
                ),

            "phenotype_ARI":
                adjusted_rand_score(
                    prediction_2d,
                    comparison_prediction,
                ),

            "phenotype_NMI":
                normalized_mutual_info_score(
                    prediction_2d,
                    comparison_prediction,
                ),
        }
    )

pairwise_stability = pd.DataFrame(
    pairwise_rows
)

pairwise_stability.to_csv(
    OUTPUT_DIR /
    "phenotype_assignment_stability_vs_2D.csv",
    index=False,
)

print("\nPairwise phenotype stability:")
print(
    pairwise_stability.round(4)
)


# ------------------------------------------------------------
# 8. Final output locations
# ------------------------------------------------------------

print("\nSaved outputs:")

for output_name in [
    "phenotype_stability_repeated_CV_long.csv",
    "phenotype_stability_repeated_CV_summary.csv",
    "phenotype_assignment_stability_vs_2D.csv",
]:
    print(
        OUTPUT_DIR / output_name
    )

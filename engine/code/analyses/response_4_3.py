# Used by manuscript/response entries: Response04_03
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 306
# ============================================================
# TIR-ablation sensitivity analysis: Step 2
#
# Quantitative embedding and patient-level comparison
#
# Comparisons:
# 1) Canonical 8-feature vs paired 8-feature refit
# 2) Paired 8-feature vs paired 7-feature without TIR
# 3) Canonical 8-feature vs paired 7-feature without TIR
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


# ============================================================
# 01) Paths
# ============================================================

PROJECT_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2"
)

ANALYSIS_DIR = (
    PROJECT_DIR
    / "ddrtree_TIR_ablation"
)

COORDINATE_DIR = (
    ANALYSIS_DIR
    / "coordinates"
)

RESULT_DIR = (
    ANALYSIS_DIR
    / "step2_embedding_comparison"
)

FIGURE_DIR = (
    RESULT_DIR
    / "figures"
)

RESULT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

FIGURE_DIR.mkdir(
    parents=True,
    exist_ok=True,
)



REFIT_8_PATH = (
    COORDINATE_DIR
    / "DDRTree_8features_coordinates_7671.csv"
)

REFIT_7_PATH = (
    COORDINATE_DIR
    / "DDRTree_7features_without_TIR_coordinates_7671.csv"
)

CANONICAL_PATH = COORDINATE_DIR / "DDRTree_canonical_coordinates_7671.csv"

for path in [
    CANONICAL_PATH,
    REFIT_8_PATH,
    REFIT_7_PATH,
]:
    if not path.exists():
        raise FileNotFoundError(path)


# ============================================================
# 02) Settings
# ============================================================

K_NEIGHBORS = 15
DISTANCE_SAMPLE_N = 2000
RANDOM_STATE = 1234


# ============================================================
# 03) Helpers
# ============================================================

def normalize_id(series):

    return (
        series
        .astype(str)
        .str.strip()
        .str.replace(
            r"\.0+$",
            "",
            regex=True,
        )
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


def center_and_normalize(X):

    X_centered = (
        X - X.mean(axis=0)
    )

    norm = np.linalg.norm(
        X_centered
    )

    if norm == 0:
        raise ValueError(
            "Coordinate matrix has zero norm."
        )

    return (
        X_centered / norm
    )


def procrustes_alignment(
    reference,
    candidate,
):

    reference_norm = center_and_normalize(
        reference
    )

    candidate_norm = center_and_normalize(
        candidate
    )

    rotation, _ = orthogonal_procrustes(
        candidate_norm,
        reference_norm,
    )

    candidate_aligned = (
        candidate_norm
        @ rotation
    )

    difference = (
        reference_norm
        - candidate_aligned
    )

    disparity = np.sum(
        difference ** 2
    )

    rmse = np.sqrt(
        np.mean(
            difference ** 2
        )
    )

    displacement = np.sqrt(
        np.sum(
            difference ** 2,
            axis=1,
        )
    )

    return {
        "reference_normalized":
            reference_norm,
        "candidate_normalized":
            candidate_norm,
        "candidate_aligned":
            candidate_aligned,
        "disparity":
            disparity,
        "similarity":
            1 - disparity,
        "rmse":
            rmse,
        "displacement":
            displacement,
    }


def neighbor_indices(
    X,
    k,
):

    model = NearestNeighbors(
        n_neighbors=k + 1,
        metric="euclidean",
        algorithm="auto",
    )

    model.fit(X)

    indices = model.kneighbors(
        X,
        return_distance=False,
    )

    # First neighbor is normally the observation itself
    return indices[:, 1:]


def patient_knn_retention(
    reference,
    candidate,
    k,
):

    reference_neighbors = neighbor_indices(
        reference,
        k,
    )

    candidate_neighbors = neighbor_indices(
        candidate,
        k,
    )

    retention = np.empty(
        reference.shape[0],
        dtype=float,
    )

    for i in range(
        reference.shape[0]
    ):

        reference_set = set(
            reference_neighbors[i]
        )

        candidate_set = set(
            candidate_neighbors[i]
        )

        retention[i] = (
            len(
                reference_set
                & candidate_set
            )
            / k
        )

    return retention


def compare_embeddings(
    reference,
    candidate,
    ids,
    comparison_name,
    sample_indices,
    k=15,
):

    alignment = procrustes_alignment(
        reference,
        candidate,
    )

    # Pairwise distances on a fixed subsample
    reference_distances = pdist(
        reference[
            sample_indices,
            :
        ]
    )

    candidate_distances = pdist(
        candidate[
            sample_indices,
            :
        ]
    )

    distance_spearman = spearmanr(
        reference_distances,
        candidate_distances,
    ).statistic

    # Scale candidate distances optimally to reference scale
    scale_factor = (
        np.dot(
            candidate_distances,
            reference_distances,
        )
        / np.dot(
            candidate_distances,
            candidate_distances,
        )
    )

    candidate_distances_scaled = (
        candidate_distances
        * scale_factor
    )

    normalized_stress = np.sqrt(
        np.sum(
            (
                reference_distances
                - candidate_distances_scaled
            ) ** 2
        )
        / np.sum(
            reference_distances ** 2
        )
    )

    # Neighborhood measures
    trust = trustworthiness(
        reference,
        candidate,
        n_neighbors=k,
        metric="euclidean",
    )

    continuity = trustworthiness(
        candidate,
        reference,
        n_neighbors=k,
        metric="euclidean",
    )

    knn_retention = patient_knn_retention(
        reference,
        candidate,
        k=k,
    )

    patient_result = pd.DataFrame({
        "id": ids,
        "comparison": comparison_name,
        "procrustes_displacement":
            alignment[
                "displacement"
            ],
        "knn_retention":
            knn_retention,
    })

    summary = {
        "comparison": comparison_name,
        "n_observations": len(ids),
        "distance_sample_n":
            len(sample_indices),
        "k": k,
        "procrustes_similarity":
            alignment["similarity"],
        "procrustes_disparity":
            alignment["disparity"],
        "procrustes_rmse":
            alignment["rmse"],
        "distance_spearman":
            distance_spearman,
        "normalized_stress":
            normalized_stress,
        "trustworthiness":
            trust,
        "continuity":
            continuity,
        "mean_knn_retention":
            np.mean(knn_retention),
        "median_knn_retention":
            np.median(knn_retention),
        "q25_knn_retention":
            np.quantile(
                knn_retention,
                0.25,
            ),
        "q75_knn_retention":
            np.quantile(
                knn_retention,
                0.75,
            ),
        "mean_displacement":
            np.mean(
                alignment[
                    "displacement"
                ]
            ),
        "median_displacement":
            np.median(
                alignment[
                    "displacement"
                ]
            ),
        "q95_displacement":
            np.quantile(
                alignment[
                    "displacement"
                ],
                0.95,
            ),
    }

    return (
        summary,
        patient_result,
        alignment,
        reference_distances,
        candidate_distances_scaled,
    )


# ============================================================
# 04) Load and align IDs
# ============================================================

canonical = pd.read_csv(CANONICAL_PATH)

refit_8 = pd.read_csv(
    REFIT_8_PATH
)

refit_7 = pd.read_csv(
    REFIT_7_PATH
)

for dataframe in [
    canonical,
    refit_8,
    refit_7,
]:

    dataframe["id"] = normalize_id(
        dataframe["id"]
    )

    if dataframe["id"].duplicated().any():
        raise ValueError(
            "Duplicated IDs detected."
        )


common_ids = sorted(
    set(refit_8["id"])
    & set(refit_7["id"])
)

if len(common_ids) != 7671:
    raise ValueError(
        f"Expected 7671 common IDs, "
        f"found {len(common_ids)}."
    )


def order_by_common_ids(
    dataframe,
):

    indexed = dataframe.set_index(
        "id"
    )

    return indexed.loc[
        common_ids
    ].reset_index()



refit_8 = order_by_common_ids(
    refit_8
)

refit_7 = order_by_common_ids(
    refit_7
)



X_refit_8 = refit_8[
    [
        "DDR_dim1",
        "DDR_dim2",
    ]
].to_numpy()

X_refit_7 = refit_7[
    [
        "DDR_dim1",
        "DDR_dim2",
    ]
].to_numpy()

ids = np.asarray(
    common_ids
)

print(
    "Comparison observations:",
    len(ids),
)


# ============================================================
# 05) Fixed distance subsample
# ============================================================

rng = np.random.default_rng(
    RANDOM_STATE
)

sample_indices = np.sort(
    rng.choice(
        len(ids),
        size=min(
            DISTANCE_SAMPLE_N,
            len(ids),
        ),
        replace=False,
    )
)


# ============================================================
# 06) Run three comparisons
# ============================================================

comparison_definitions = [
    
    (
        "Paired 8 vs paired 7",
        X_refit_8,
        X_refit_7,
    )
]

summary_rows = []
patient_results = []
comparison_objects = {}

for (
    comparison_name,
    reference,
    candidate,
) in comparison_definitions:

    (
        summary,
        patient_result,
        alignment,
        reference_distances,
        candidate_distances,
    ) = compare_embeddings(
        reference=reference,
        candidate=candidate,
        ids=ids,
        comparison_name=comparison_name,
        sample_indices=sample_indices,
        k=K_NEIGHBORS,
    )

    summary_rows.append(
        summary
    )

    patient_results.append(
        patient_result
    )

    comparison_objects[
        comparison_name
    ] = {
        "alignment":
            alignment,
        "reference_distances":
            reference_distances,
        "candidate_distances":
            candidate_distances,
    }


comparison_summary = pd.DataFrame(
    summary_rows
)

patient_stability = pd.concat(
    patient_results,
    ignore_index=True,
)

print("\nEmbedding comparison")
display(
    comparison_summary.round(4)
)

comparison_summary.to_csv(
    RESULT_DIR
    / "TIR_ablation_embedding_comparison.csv",
    index=False,
)

patient_stability.to_csv(
    RESULT_DIR
    / "TIR_ablation_patient_level_stability.csv",
    index=False,
)


# ============================================================
# 07) Identify patients most affected by TIR removal
# ============================================================

tir_patient_stability = (
    patient_stability.loc[
        patient_stability[
            "comparison"
        ] == "Paired 8 vs paired 7"
    ]
    .copy()
)

tir_patient_stability[
    "displacement_percentile"
] = (
    tir_patient_stability[
        "procrustes_displacement"
    ]
    .rank(
        pct=True,
        method="average",
    )
)

most_displaced = (
    tir_patient_stability
    .sort_values(
        "procrustes_displacement",
        ascending=False,
    )
    .head(50)
)

lowest_knn_retention = (
    tir_patient_stability
    .sort_values(
        [
            "knn_retention",
            "procrustes_displacement",
        ],
        ascending=[
            True,
            False,
        ],
    )
    .head(50)
)

print("\nMost displaced patients")
display(
    most_displaced.head(20)
)

print("\nLowest kNN-retention patients")
display(
    lowest_knn_retention.head(20)
)

most_displaced.to_csv(
    RESULT_DIR
    / "TIR_ablation_top50_displaced_patients.csv",
    index=False,
)

lowest_knn_retention.to_csv(
    RESULT_DIR
    / "TIR_ablation_top50_lowest_knn_retention.csv",
    index=False,
)


# ============================================================
# 08) Pairwise-distance comparison plots
# ============================================================

fig, ax = plt.subplots(
    1,
    1,
    figsize=(6.2, 5.0),
)
axes = [ax]

for ax, (
    comparison_name,
    _,
    _,
) in zip(
    axes,
    comparison_definitions,
):

    comparison_object = (
        comparison_objects[
            comparison_name
        ]
    )

    reference_distances = (
        comparison_object[
            "reference_distances"
        ]
    )

    candidate_distances = (
        comparison_object[
            "candidate_distances"
        ]
    )

    rho = spearmanr(
        reference_distances,
        candidate_distances,
    ).statistic

    ax.hexbin(
        reference_distances,
        candidate_distances,
        gridsize=70,
        mincnt=1,
        bins="log",
        cmap="viridis",
        linewidths=0,
    )

    minimum = min(
        reference_distances.min(),
        candidate_distances.min(),
    )

    maximum = max(
        reference_distances.max(),
        candidate_distances.max(),
    )

    ax.plot(
        [minimum, maximum],
        [minimum, maximum],
        linestyle="--",
        linewidth=0.8,
        color="black",
    )

    ax.set_xlabel(
        "Reference pairwise distance"
    )

    ax.set_ylabel(
        "Comparison pairwise distance"
    )

    ax.set_title(
        f"{comparison_name}\n"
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
    "TIR_ablation_pairwise_distance_comparison",
)

plt.show()
plt.close(fig)


# ============================================================
# 09) Patient-level stability plots
# ============================================================

comparison_order = [
    "Paired 8 vs paired 7",
]

fig, axes = plt.subplots(
    1,
    2,
    figsize=(11.5, 4.5),
)

sns.violinplot(
    data=patient_stability,
    x="comparison",
    y="knn_retention",
    order=comparison_order,
    color="#56B4E9",
    inner="box",
    cut=0,
    ax=axes[0],
)

axes[0].set_xlabel("")
axes[0].set_ylabel(
    f"Patient-level {K_NEIGHBORS}-NN retention"
)

axes[0].set_ylim(
    0,
    1.02,
)

axes[0].tick_params(
    axis="x",
    rotation=20,
)

axes[0].set_title(
    "Local-neighborhood preservation"
)


sns.violinplot(
    data=patient_stability,
    x="comparison",
    y="procrustes_displacement",
    order=comparison_order,
    color="#009E73",
    inner="box",
    cut=0,
    ax=axes[1],
)

axes[1].set_xlabel("")
axes[1].set_ylabel(
    "Procrustes-aligned displacement"
)

axes[1].tick_params(
    axis="x",
    rotation=20,
)

axes[1].set_title(
    "Patient-level coordinate displacement"
)

for ax in axes:

    ax.spines[
        "top"
    ].set_visible(False)

    ax.spines[
        "right"
    ].set_visible(False)

fig.tight_layout()

save_all_formats(
    fig,
    "TIR_ablation_patient_level_stability",
)

plt.show()
plt.close(fig)


# ============================================================
# 10) Metric summary plot
# ============================================================

metric_definitions = [
    (
        "distance_spearman",
        "Pairwise-distance\nSpearman",
        True,
    ),
    (
        "procrustes_similarity",
        "Procrustes\nsimilarity",
        True,
    ),
    (
        "trustworthiness",
        "Trustworthiness",
        True,
    ),
    (
        "continuity",
        "Continuity",
        True,
    ),
    (
        "mean_knn_retention",
        f"Mean {K_NEIGHBORS}-NN\nretention",
        True,
    ),
    (
        "normalized_stress",
        "Normalized\nstress",
        False,
    ),
]

fig, axes = plt.subplots(
    2,
    3,
    figsize=(13.5, 8.0),
)

axes = axes.ravel()

bar_colors = [
    "#0072B2",
    "#E69F00",
    "#009E73",
]

for ax, (
    metric,
    title,
    higher_is_better,
) in zip(
    axes,
    metric_definitions,
):

    values = comparison_summary[
        metric
    ].to_numpy()

    bars = ax.bar(
        np.arange(
            len(comparison_summary)
        ),
        values,
        color=bar_colors,
        edgecolor="black",
        linewidth=0.4,
    )

    ax.set_xticks(
        np.arange(
            len(comparison_summary)
        )
    )

    ax.set_xticklabels(
        [
            "Paired 8\nvs paired 7",
        ],
        fontsize=8,
    )

    ax.set_title(
        title
        + (
            "\nHigher is better"
            if higher_is_better
            else "\nLower is better"
        )
    )

    ax.spines[
        "top"
    ].set_visible(False)

    ax.spines[
        "right"
    ].set_visible(False)

    for bar, value in zip(
        bars,
        values,
    ):

        ax.text(
            bar.get_x()
            + bar.get_width() / 2,
            bar.get_height(),
            f"{value:.3f}",
            ha="center",
            va="bottom",
            fontsize=8,
        )

fig.tight_layout()

save_all_formats(
    fig,
    "TIR_ablation_embedding_metrics",
)

plt.show()
plt.close(fig)

print(
    "\nSaved results:",
    RESULT_DIR,
)

# %% SOURCE_BLOCK 307
# ============================================================
# Step 4. Canonical 8-feature vs 7-feature without TIR
# Pseudotime and State stability analysis
# ============================================================

from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import spearmanr
from sklearn.metrics import (
    adjusted_rand_score,
    normalized_mutual_info_score
)

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------
BASE_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "ddrtree_TIR_ablation/"
    "step3_ordering"
)

INPUT_FILE = (
    BASE_DIR /
    "DDRTree_8_vs_7_ordering_comparison_7671.csv"
)

OUTPUT_DIR = (
    BASE_DIR /
    "step4_pseudotime_state_comparison"
)

FIG_DIR = OUTPUT_DIR / "figures"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# 2. Load data
# ------------------------------------------------------------
df = pd.read_csv(INPUT_FILE)

print("Input file:", INPUT_FILE)
print("Rows:", len(df))
print("\nColumns:")
print(df.columns.tolist())

# ------------------------------------------------------------
# 3. Automatically identify columns
# ------------------------------------------------------------
def normalize_name(x):
    return re.sub(r"[^a-z0-9]+", "_", str(x).lower()).strip("_")


normalized_columns = {
    col: normalize_name(col)
    for col in df.columns
}


def find_column(required_terms, preferred_terms=None):
    """
    Find a column containing every required term.
    If multiple columns match, prioritize columns containing
    the preferred terms.
    """
    if preferred_terms is None:
        preferred_terms = []

    candidates = []

    for original, normalized in normalized_columns.items():
        if all(term in normalized for term in required_terms):
            score = sum(
                term in normalized
                for term in preferred_terms
            )
            candidates.append((score, original))

    if not candidates:
        return None

    candidates.sort(
        key=lambda x: (x[0], x[1]),
        reverse=True
    )

    return candidates[0][1]


# ID column
id_candidates = [
    "id",
    "id_key",
    "sample_id",
    "patient_id"
]

id_col = next(
    (
        col for col in id_candidates
        if col in df.columns
    ),
    None
)

if id_col is None:
    id_col = find_column(["id"])


# Pseudotime columns
pt8_col = find_column(
    ["pseudotime"],
    ["canonical", "8feature", "8_feature", "8"]
)

pt7_candidates = [
    col for col in df.columns
    if "pseudotime" in normalize_name(col)
    and col != pt8_col
]

pt7_col = (
    pt7_candidates[0]
    if len(pt7_candidates) == 1
    else find_column(
        ["pseudotime"],
        ["7feature", "7_feature", "without_tir", "7"]
    )
)


# State columns
state8_col = find_column(
    ["state"],
    ["canonical", "8feature", "8_feature", "8"]
)

state7_candidates = [
    col for col in df.columns
    if "state" in normalize_name(col)
    and col != state8_col
]

state7_col = (
    state7_candidates[0]
    if len(state7_candidates) == 1
    else find_column(
        ["state"],
        ["7feature", "7_feature", "without_tir", "7"]
    )
)


selected_columns = {
    "ID": id_col,
    "8-feature pseudotime": pt8_col,
    "7-feature pseudotime": pt7_col,
    "8-feature State": state8_col,
    "7-feature State": state7_col
}

print("\nAutomatically selected columns:")
for label, col in selected_columns.items():
    print(f"{label}: {col}")


missing = [
    label
    for label, col in selected_columns.items()
    if col is None
]

if missing:
    raise ValueError(
        "The following columns could not be identified: "
        + ", ".join(missing)
        + "\nAvailable columns: "
        + str(df.columns.tolist())
    )

# ------------------------------------------------------------
# 4. Prepare paired observations
# ------------------------------------------------------------
analysis_df = df[
    [
        id_col,
        pt8_col,
        pt7_col,
        state8_col,
        state7_col
    ]
].copy()

analysis_df.columns = [
    "id",
    "pseudotime_8",
    "pseudotime_7",
    "state_8",
    "state_7"
]

analysis_df["id"] = (
    analysis_df["id"]
    .astype(str)
    .str.strip()
    .str.replace(r"\.0+$", "", regex=True)
)

analysis_df["pseudotime_8"] = pd.to_numeric(
    analysis_df["pseudotime_8"],
    errors="coerce"
)

analysis_df["pseudotime_7"] = pd.to_numeric(
    analysis_df["pseudotime_7"],
    errors="coerce"
)

analysis_df = analysis_df.dropna(
    subset=[
        "pseudotime_8",
        "pseudotime_7",
        "state_8",
        "state_7"
    ]
).copy()

analysis_df["state_8"] = (
    analysis_df["state_8"]
    .astype(str)
    .str.replace(r"\.0+$", "", regex=True)
)

analysis_df["state_7"] = (
    analysis_df["state_7"]
    .astype(str)
    .str.replace(r"\.0+$", "", regex=True)
)

print("\nMatched observations:", len(analysis_df))
print("Unique IDs:", analysis_df["id"].nunique())

# ------------------------------------------------------------
# 5. Normalize pseudotime to 0–1
# ------------------------------------------------------------
def minmax_scale(x):
    x = np.asarray(x, dtype=float)
    x_min = np.nanmin(x)
    x_max = np.nanmax(x)

    if x_max == x_min:
        return np.zeros_like(x)

    return (x - x_min) / (x_max - x_min)


analysis_df["pseudotime_8_normalized"] = minmax_scale(
    analysis_df["pseudotime_8"]
)

analysis_df["pseudotime_7_normalized"] = minmax_scale(
    analysis_df["pseudotime_7"]
)

analysis_df["delta_pseudotime"] = (
    analysis_df["pseudotime_7_normalized"]
    - analysis_df["pseudotime_8_normalized"]
)

analysis_df["absolute_delta_pseudotime"] = (
    analysis_df["delta_pseudotime"].abs()
)

# ------------------------------------------------------------
# 6. Pseudotime agreement statistics
# ------------------------------------------------------------
pt_spearman, pt_spearman_p = spearmanr(
    analysis_df["pseudotime_8_normalized"],
    analysis_df["pseudotime_7_normalized"]
)

pt_mae = np.mean(
    analysis_df["absolute_delta_pseudotime"]
)

pt_rmse = np.sqrt(
    np.mean(
        analysis_df["delta_pseudotime"] ** 2
    )
)

pt_median_absolute_difference = np.median(
    analysis_df["absolute_delta_pseudotime"]
)

pt_q95_absolute_difference = np.quantile(
    analysis_df["absolute_delta_pseudotime"],
    0.95
)

# ------------------------------------------------------------
# 7. State agreement statistics
# ------------------------------------------------------------
state_ari = adjusted_rand_score(
    analysis_df["state_8"],
    analysis_df["state_7"]
)

state_nmi = normalized_mutual_info_score(
    analysis_df["state_8"],
    analysis_df["state_7"]
)

state_counts = pd.crosstab(
    analysis_df["state_8"],
    analysis_df["state_7"]
)

state_percent = pd.crosstab(
    analysis_df["state_8"],
    analysis_df["state_7"],
    normalize="index"
) * 100

state_counts.index.name = "Canonical 8-feature State"
state_counts.columns.name = "7-feature State"

state_percent.index.name = "Canonical 8-feature State"
state_percent.columns.name = "7-feature State"

# ------------------------------------------------------------
# 8. Summary table
# ------------------------------------------------------------
summary = pd.DataFrame(
    {
        "comparison": [
            "Canonical 8 features vs 7 features without TIR"
        ],
        "n_observations": [len(analysis_df)],
        "pseudotime_spearman": [pt_spearman],
        "pseudotime_spearman_p": [pt_spearman_p],
        "pseudotime_mae_normalized": [pt_mae],
        "pseudotime_rmse_normalized": [pt_rmse],
        "median_absolute_pt_difference": [
            pt_median_absolute_difference
        ],
        "q95_absolute_pt_difference": [
            pt_q95_absolute_difference
        ],
        "state_ari": [state_ari],
        "state_nmi": [state_nmi],
        "n_states_8features": [
            analysis_df["state_8"].nunique()
        ],
        "n_states_7features": [
            analysis_df["state_7"].nunique()
        ]
    }
)

print("\nComparison summary:")
display(summary)

print("\nState count table:")
display(state_counts)

print("\nWithin-canonical-State percentages:")
display(state_percent.round(1))

# ------------------------------------------------------------
# 9. Save numerical results
# ------------------------------------------------------------
summary.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_pseudotime_state_summary.csv",
    index=False
)

analysis_df.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_patient_level_pseudotime_comparison.csv",
    index=False
)

state_counts.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_State_counts.csv"
)

state_percent.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_State_row_percent.csv"
)

top_changed = (
    analysis_df
    .sort_values(
        "absolute_delta_pseudotime",
        ascending=False
    )
    .head(100)
)

top_changed.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_top100_pseudotime_changed_patients.csv",
    index=False
)

# ------------------------------------------------------------
# 10. Combined figure
# ------------------------------------------------------------
sns.set_theme(
    style="white",
    context="talk"
)

fig, axes = plt.subplots(
    2,
    2,
    figsize=(15, 12)
)

# Panel A: pseudotime concordance
ax = axes[0, 0]

ax.scatter(
    analysis_df["pseudotime_8_normalized"],
    analysis_df["pseudotime_7_normalized"],
    s=9,
    alpha=0.40,
    color="#2878B5",
    edgecolors="none"
)

ax.plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    linewidth=1.5,
    color="black"
)

ax.set_xlim(-0.02, 1.02)
ax.set_ylim(-0.02, 1.02)

ax.set_xlabel(
    "Canonical 8-feature pseudotime\n(normalized)"
)

ax.set_ylabel(
    "7-feature pseudotime without TIR\n(normalized)"
)

ax.set_title(
    "Pseudotime concordance\n"
    f"Spearman ρ={pt_spearman:.3f}"
)

# Panel B: pseudotime difference
ax = axes[0, 1]

sns.histplot(
    data=analysis_df,
    x="delta_pseudotime",
    bins=50,
    color="#E17C05",
    edgecolor="white",
    ax=ax
)

ax.axvline(
    0,
    linestyle="--",
    linewidth=1.5,
    color="black"
)

ax.set_xlabel(
    "Normalized pseudotime difference\n"
    "(7 features − canonical 8 features)"
)

ax.set_ylabel("Number of participants")

ax.set_title(
    "Patient-level pseudotime change\n"
    f"MAE={pt_mae:.3f}, RMSE={pt_rmse:.3f}"
)

# Panel C: State heatmap
ax = axes[1, 0]

sns.heatmap(
    state_percent,
    annot=True,
    fmt=".1f",
    cmap="viridis",
    vmin=0,
    vmax=100,
    linewidths=0.5,
    linecolor="white",
    cbar_kws={
        "label": "Within-canonical-State proportion (%)"
    },
    ax=ax
)

ax.set_xlabel("7-feature State without TIR")
ax.set_ylabel("Canonical 8-feature State")

ax.set_title(
    "State concordance\n"
    f"ARI={state_ari:.3f}, NMI={state_nmi:.3f}"
)

# Panel D: absolute pseudotime differences
ax = axes[1, 1]

sns.ecdfplot(
    data=analysis_df,
    x="absolute_delta_pseudotime",
    linewidth=2.5,
    color="#3A923A",
    ax=ax
)

ax.axvline(
    pt_median_absolute_difference,
    linestyle="--",
    linewidth=1.5,
    color="#7A5195",
    label=(
        "Median="
        f"{pt_median_absolute_difference:.3f}"
    )
)

ax.axvline(
    pt_q95_absolute_difference,
    linestyle=":",
    linewidth=2,
    color="#D62728",
    label=(
        "95th percentile="
        f"{pt_q95_absolute_difference:.3f}"
    )
)

ax.set_xlabel(
    "Absolute normalized pseudotime difference"
)

ax.set_ylabel(
    "Cumulative proportion"
)

ax.set_title(
    "Distribution of patient-level changes"
)

ax.legend(
    frameon=False,
    fontsize=11
)

sns.despine()

fig.suptitle(
    "Sensitivity of DDRTree ordering to exclusion of TIR",
    fontsize=20,
    fontweight="bold",
    y=1.02
)

fig.tight_layout()

# ------------------------------------------------------------
# 11. Save and display figure
# ------------------------------------------------------------
figure_stem = (
    FIG_DIR /
    "TIR_ablation_pseudotime_State_comparison"
)

cgm_savefig(fig,
    str(figure_stem) + ".pdf",
    bbox_inches="tight"
)

cgm_savefig(fig,
    str(figure_stem) + ".png",
    dpi=300,
    bbox_inches="tight"
)

cgm_savefig(fig,
    str(figure_stem) + ".tiff",
    dpi=600,
    bbox_inches="tight",
    pil_kwargs={"compression": "tiff_lzw"}
)

plt.show()
plt.close(fig)

print("\nSaved results to:")
print(OUTPUT_DIR)

print("\nKey results:")
print(f"Pseudotime Spearman rho: {pt_spearman:.4f}")
print(f"Pseudotime MAE:          {pt_mae:.4f}")
print(f"Pseudotime RMSE:         {pt_rmse:.4f}")
print(f"State ARI:               {state_ari:.4f}")
print(f"State NMI:               {state_nmi:.4f}")

# %% SOURCE_BLOCK 310
# ============================================================
# Step 5. Preservation of the five clinical phenotypes
# after exclusion of TIR
# ============================================================

from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import (
    balanced_accuracy_score,
    accuracy_score,
    adjusted_rand_score,
    normalized_mutual_info_score,
    confusion_matrix
)

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------
BASE_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "ddrtree_TIR_ablation"
)

COORDINATE_FILE = (
    BASE_DIR /
    "coordinates/"
    "DDRTree_7features_without_TIR_coordinates_7671.csv"
)

ORDERING_FILE = (
    BASE_DIR /
    "step3_ordering/"
    "DDRTree_8_vs_7_ordering_comparison_7671.csv"
)

OUTPUT_DIR = (
    BASE_DIR /
    "step5_phenotype_preservation"
)

FIG_DIR = OUTPUT_DIR / "figures"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# 2. Check the original REF phenotype object
# ------------------------------------------------------------
if "robs" not in globals():
    raise NameError(
        "The Jupyter object 'robs' was not found. "
        "Run the notebook cell that generates robs first."
    )

phenotype_df = robs.copy()

print("robs rows:", len(phenotype_df))
print("robs columns:")
print(phenotype_df.columns.tolist())

# ------------------------------------------------------------
# 3. Utility functions for column identification
# ------------------------------------------------------------
def normalize_colname(x):
    return re.sub(
        r"[^a-z0-9]+",
        "_",
        str(x).lower()
    ).strip("_")


def find_column(dataframe, exact_candidates=None, terms=None):
    if exact_candidates is None:
        exact_candidates = []

    if terms is None:
        terms = []

    for candidate in exact_candidates:
        if candidate in dataframe.columns:
            return candidate

    normalized = {
        col: normalize_colname(col)
        for col in dataframe.columns
    }

    for col, normalized_col in normalized.items():
        if all(term in normalized_col for term in terms):
            return col

    return None


# ------------------------------------------------------------
# 4. Identify phenotype ID and cluster columns
# ------------------------------------------------------------
phenotype_id_col = find_column(
    phenotype_df,
    exact_candidates=[
        "id",
        "id_key",
        "original_id",
        "patient_id",
        "ID"
    ],
    terms=["id"]
)

phenotype_col = find_column(
    phenotype_df,
    exact_candidates=[
        "clinical_cluster",
        "phenotype",
        "cluster",
        "clinical_phenotype"
    ],
    terms=["clinical", "cluster"]
)

if phenotype_id_col is None:
    raise ValueError(
        "Patient ID column could not be found in robs.\n"
        f"Available columns: {phenotype_df.columns.tolist()}"
    )

if phenotype_col is None:
    raise ValueError(
        "Phenotype column could not be found in robs.\n"
        f"Available columns: {phenotype_df.columns.tolist()}"
    )

print("\nSelected columns:")
print("ID:", phenotype_id_col)
print("Phenotype:", phenotype_col)

# ------------------------------------------------------------
# 5. Prepare original phenotype labels
# ------------------------------------------------------------
phenotype_df = phenotype_df[
    [phenotype_id_col, phenotype_col]
].copy()

phenotype_df.columns = [
    "id",
    "phenotype"
]

phenotype_df["id"] = (
    phenotype_df["id"]
    .astype(str)
    .str.strip()
    .str.replace(r"\.0+$", "", regex=True)
)

phenotype_df["phenotype"] = (
    phenotype_df["phenotype"]
    .astype(str)
    .str.strip()
    .str.upper()
)

# Unify display naming
phenotype_df["phenotype"] = phenotype_df[
    "phenotype"
].replace(
    {
        "EHH": "EHHR",
        "EHHR": "EHHR"
    }
)

phenotype_df = phenotype_df.loc[
    phenotype_df["phenotype"].isin(
        ["SE", "EHHR", "MH", "HHV", "HLV"]
    )
].drop_duplicates(
    subset="id",
    keep="first"
)

print("\nOriginal phenotype counts:")
print(phenotype_df["phenotype"].value_counts())

# ------------------------------------------------------------
# 6. Load 7-feature DDRTree coordinates
# ------------------------------------------------------------
coord = pd.read_csv(COORDINATE_FILE)

print("\nCoordinate columns:")
print(coord.columns.tolist())

coord_id_col = find_column(
    coord,
    exact_candidates=[
        "id",
        "id_key",
        "sample_id",
        "patient_id"
    ],
    terms=["id"]
)

dim1_col = find_column(
    coord,
    exact_candidates=[
        "DDR_dim1",
        "DDR_dimension_1",
        "Dimension_1",
        "dim1"
    ],
    terms=["dim1"]
)

if dim1_col is None:
    dim1_col = find_column(
        coord,
        terms=["dim", "1"]
    )

dim2_col = find_column(
    coord,
    exact_candidates=[
        "DDR_dim2",
        "DDR_dimension_2",
        "Dimension_2",
        "dim2"
    ],
    terms=["dim2"]
)

if dim2_col is None:
    dim2_col = find_column(
        coord,
        terms=["dim", "2"]
    )

if coord_id_col is None or dim1_col is None or dim2_col is None:
    raise ValueError(
        "Could not identify ID/DDR dimension columns.\n"
        f"Available coordinate columns: {coord.columns.tolist()}"
    )

coord = coord[
    [coord_id_col, dim1_col, dim2_col]
].copy()

coord.columns = [
    "id",
    "DDR_dim1_7",
    "DDR_dim2_7"
]

coord["id"] = (
    coord["id"]
    .astype(str)
    .str.strip()
    .str.replace(r"\.0+$", "", regex=True)
)

# ------------------------------------------------------------
# 7. Load root-aligned 7-feature pseudotime
# ------------------------------------------------------------
ordering = pd.read_csv(ORDERING_FILE)

print("\nOrdering columns:")
print(ordering.columns.tolist())

ordering_id_col = find_column(
    ordering,
    exact_candidates=[
        "id",
        "id_key",
        "sample_id",
        "patient_id"
    ],
    terms=["id"]
)

pseudotime_columns = [
    col for col in ordering.columns
    if "pseudotime" in normalize_colname(col)
]

pt7_candidates = [
    col for col in pseudotime_columns
    if (
        "7" in normalize_colname(col)
        or "without_tir" in normalize_colname(col)
    )
]

if len(pt7_candidates) >= 1:
    pt7_col = pt7_candidates[0]
elif len(pseudotime_columns) == 2:
    pt7_col = pseudotime_columns[1]
else:
    raise ValueError(
        "Could not identify 7-feature pseudotime column.\n"
        f"Available columns: {ordering.columns.tolist()}"
    )

state_columns = [
    col for col in ordering.columns
    if "state" in normalize_colname(col)
]

state7_candidates = [
    col for col in state_columns
    if (
        "7" in normalize_colname(col)
        or "without_tir" in normalize_colname(col)
    )
]

if len(state7_candidates) >= 1:
    state7_col = state7_candidates[0]
elif len(state_columns) == 2:
    state7_col = state_columns[1]
else:
    raise ValueError(
        "Could not identify 7-feature State column.\n"
        f"Available columns: {ordering.columns.tolist()}"
    )

ordering = ordering[
    [ordering_id_col, pt7_col, state7_col]
].copy()

ordering.columns = [
    "id",
    "pseudotime_7",
    "state_7"
]

ordering["id"] = (
    ordering["id"]
    .astype(str)
    .str.strip()
    .str.replace(r"\.0+$", "", regex=True)
)

ordering["pseudotime_7"] = pd.to_numeric(
    ordering["pseudotime_7"],
    errors="coerce"
)

ordering["state_7"] = (
    ordering["state_7"]
    .astype(str)
    .str.replace(r"\.0+$", "", regex=True)
)

# ------------------------------------------------------------
# 8. Merge phenotype, coordinates, and pseudotime
# ------------------------------------------------------------
analysis_df = (
    coord
    .merge(
        ordering,
        on="id",
        how="inner",
        validate="one_to_one"
    )
    .merge(
        phenotype_df,
        on="id",
        how="inner",
        validate="one_to_one"
    )
)

analysis_df = analysis_df.dropna(
    subset=[
        "DDR_dim1_7",
        "DDR_dim2_7",
        "pseudotime_7",
        "phenotype"
    ]
).copy()

print("\nMatched observations:", len(analysis_df))
print("Unique IDs:", analysis_df["id"].nunique())

print("\nMatched phenotype counts:")
print(analysis_df["phenotype"].value_counts())

# ------------------------------------------------------------
# 9. Phenotype definitions
# ------------------------------------------------------------
PHENOTYPE_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV"
]

PHENOTYPE_COLORS = dict(CGM_PHENOTYPE_COLORS)

analysis_df["phenotype"] = pd.Categorical(
    analysis_df["phenotype"],
    categories=PHENOTYPE_ORDER,
    ordered=True
)

analysis_df = analysis_df.dropna(
    subset=["phenotype"]
).copy()

# ------------------------------------------------------------
# 10. Five-fold CV prediction from 7-feature coordinates
# ------------------------------------------------------------
X = analysis_df[
    ["DDR_dim1_7", "DDR_dim2_7"]
].to_numpy()

y = analysis_df[
    "phenotype"
].astype(str).to_numpy()

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=1234
)

classifier = Pipeline(
    steps=[
        (
            "scaler",
            StandardScaler()
        ),
        (
            "knn",
            KNeighborsClassifier(
                n_neighbors=25,
                weights="distance",
                metric="minkowski",
                p=2
            )
        )
    ]
)

predicted = cross_val_predict(
    classifier,
    X,
    y,
    cv=cv,
    method="predict",
    n_jobs=-1
)

analysis_df["predicted_phenotype"] = predicted

# ------------------------------------------------------------
# 11. Agreement metrics
# ------------------------------------------------------------
accuracy = accuracy_score(
    y,
    predicted
)

balanced_accuracy = balanced_accuracy_score(
    y,
    predicted
)

phenotype_ari = adjusted_rand_score(
    y,
    predicted
)

phenotype_nmi = normalized_mutual_info_score(
    y,
    predicted
)

cm_count = confusion_matrix(
    y,
    predicted,
    labels=PHENOTYPE_ORDER
)

cm_row_percent = (
    cm_count
    / cm_count.sum(axis=1, keepdims=True)
    * 100
)

cm_count_df = pd.DataFrame(
    cm_count,
    index=PHENOTYPE_ORDER,
    columns=PHENOTYPE_ORDER
)

cm_percent_df = pd.DataFrame(
    cm_row_percent,
    index=PHENOTYPE_ORDER,
    columns=PHENOTYPE_ORDER
)

cm_count_df.index.name = "Original phenotype"
cm_count_df.columns.name = "CV-predicted phenotype"

cm_percent_df.index.name = "Original phenotype"
cm_percent_df.columns.name = "CV-predicted phenotype"

summary = pd.DataFrame(
    {
        "model": [
            "5-fold CV kNN using 7-feature DDRTree coordinates"
        ],
        "n_observations": [
            len(analysis_df)
        ],
        "n_neighbors": [
            25
        ],
        "accuracy": [
            accuracy
        ],
        "balanced_accuracy": [
            balanced_accuracy
        ],
        "ARI": [
            phenotype_ari
        ],
        "NMI": [
            phenotype_nmi
        ]
    }
)

print("\nPhenotype preservation summary:")
display(summary)

print("\nConfusion matrix, count:")
display(cm_count_df)

print("\nConfusion matrix, row percentage:")
display(cm_percent_df.round(1))

# ------------------------------------------------------------
# 12. Phenotype distribution across 7-feature States
# ------------------------------------------------------------
state_phenotype_percent = pd.crosstab(
    analysis_df["state_7"],
    analysis_df["phenotype"],
    normalize="index"
) * 100

state_phenotype_percent = state_phenotype_percent.reindex(
    columns=PHENOTYPE_ORDER,
    fill_value=0
)

print("\nPhenotype composition within each 7-feature State:")
display(state_phenotype_percent.round(1))

# ------------------------------------------------------------
# 13. Save tables
# ------------------------------------------------------------
summary.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_phenotype_preservation_summary.csv",
    index=False
)

cm_count_df.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_phenotype_confusion_counts.csv"
)

cm_percent_df.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_phenotype_confusion_row_percent.csv"
)

state_phenotype_percent.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_7feature_State_phenotype_percent.csv"
)

analysis_df.to_csv(
    OUTPUT_DIR /
    "TIR_ablation_phenotype_patient_level_results.csv",
    index=False
)

# ------------------------------------------------------------
# 14. Create figure
# ------------------------------------------------------------
sns.set_theme(
    style="white",
    context="talk"
)

fig, axes = plt.subplots(
    2,
    2,
    figsize=(16, 13)
)

# Panel A: 7-feature embedding colored by original phenotype
ax = axes[0, 0]

for phenotype in PHENOTYPE_ORDER:
    subset = analysis_df.loc[
        analysis_df["phenotype"].astype(str) == phenotype
    ]

    ax.scatter(
        subset["DDR_dim1_7"],
        subset["DDR_dim2_7"],
        s=9,
        alpha=0.75,
        color=PHENOTYPE_COLORS[phenotype],
        edgecolors="none",
        label=f"{phenotype} (n={len(subset):,})"
    )

ax.set_xlabel("DDR dimension 1")
ax.set_ylabel("DDR dimension 2")

ax.set_title(
    "Original phenotypes in the 7-feature DDRTree\n"
    "(TIR excluded)"
)

ax.legend(
    frameon=False,
    fontsize=10,
    markerscale=2,
    loc="best"
)

# Panel B: CV-predicted phenotype
ax = axes[0, 1]

for phenotype in PHENOTYPE_ORDER:
    subset = analysis_df.loc[
        analysis_df["predicted_phenotype"] == phenotype
    ]

    ax.scatter(
        subset["DDR_dim1_7"],
        subset["DDR_dim2_7"],
        s=9,
        alpha=0.75,
        color=PHENOTYPE_COLORS[phenotype],
        edgecolors="none",
        label=phenotype
    )

ax.set_xlabel("DDR dimension 1")
ax.set_ylabel("DDR dimension 2")

ax.set_title(
    "Five-fold CV-predicted phenotypes\n"
    f"Balanced accuracy={balanced_accuracy:.3f}"
)

# Panel C: confusion matrix
ax = axes[1, 0]

sns.heatmap(
    cm_percent_df,
    annot=True,
    fmt=".1f",
    cmap="viridis",
    vmin=0,
    vmax=100,
    linewidths=0.5,
    linecolor="white",
    cbar_kws={
        "label": "Within-phenotype proportion (%)"
    },
    ax=ax
)

ax.set_xlabel("CV-predicted phenotype")
ax.set_ylabel("Original phenotype")

ax.set_title(
    "Phenotype preservation\n"
    f"ARI={phenotype_ari:.3f}, NMI={phenotype_nmi:.3f}"
)

# Panel D: pseudotime distribution by original phenotype
ax = axes[1, 1]

sns.violinplot(
    data=analysis_df,
    x="phenotype",
    y="pseudotime_7",
    order=PHENOTYPE_ORDER,
    palette=PHENOTYPE_COLORS,
    inner=None,
    cut=0,
    linewidth=0.8,
    ax=ax
)

sns.boxplot(
    data=analysis_df,
    x="phenotype",
    y="pseudotime_7",
    order=PHENOTYPE_ORDER,
    width=0.20,
    showfliers=False,
    boxprops={
        "facecolor": "white",
        "alpha": 0.85
    },
    medianprops={
        "color": "black",
        "linewidth": 1.5
    },
    whiskerprops={
        "color": "black"
    },
    capprops={
        "color": "black"
    },
    ax=ax
)

ax.set_xlabel("Original clinical phenotype")
ax.set_ylabel("7-feature DDRTree pseudotime")

ax.set_title(
    "Phenotype distribution along pseudotime"
)

sns.despine()

fig.suptitle(
    "Preservation of clinical phenotypes after exclusion of TIR",
    fontsize=21,
    fontweight="bold",
    y=1.02
)

fig.tight_layout()

# ------------------------------------------------------------
# 15. Save and display
# ------------------------------------------------------------
figure_stem = (
    FIG_DIR /
    "TIR_ablation_phenotype_preservation"
)

cgm_savefig(fig,
    str(figure_stem) + ".pdf",
    bbox_inches="tight"
)

cgm_savefig(fig,
    str(figure_stem) + ".png",
    dpi=300,
    bbox_inches="tight"
)

cgm_savefig(fig,
    str(figure_stem) + ".tiff",
    dpi=600,
    bbox_inches="tight",
    pil_kwargs={
        "compression": "tiff_lzw"
    }
)

plt.show()
plt.close(fig)

print("\nSaved results:")
print(OUTPUT_DIR)

print("\nKey metrics:")
print(f"Accuracy:          {accuracy:.4f}")
print(f"Balanced accuracy: {balanced_accuracy:.4f}")
print(f"ARI:               {phenotype_ari:.4f}")
print(f"NMI:               {phenotype_nmi:.4f}")

# %% SOURCE_BLOCK 311
# ============================================================
# Step 6. Direct phenotype-preservation comparison:
# Canonical 8-feature vs 7-feature without TIR
# ============================================================

from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import binomtest
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    adjusted_rand_score,
    normalized_mutual_info_score,
    confusion_matrix
)

# ------------------------------------------------------------
# 1. Check Step 5 object
# ------------------------------------------------------------
if "analysis_df" not in globals():
    raise NameError(
        "analysis_df가 없습니다. 바로 앞의 Step 5 코드를 먼저 실행하세요."
    )

# ------------------------------------------------------------
# 2. Paths
# ------------------------------------------------------------
BASE_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "ddrtree_TIR_ablation"
)

CANONICAL_FILE = (
    BASE_DIR /
    "coordinates/"
    "DDRTree_canonical_coordinates_7671.csv"
)

OUTPUT_DIR = (
    BASE_DIR /
    "step6_8feature_vs_7feature_phenotype"
)

FIG_DIR = OUTPUT_DIR / "figures"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# 3. Utilities
# ------------------------------------------------------------
def normalize_colname(x):
    return re.sub(
        r"[^a-z0-9]+",
        "_",
        str(x).lower()
    ).strip("_")


def find_column(dataframe, exact_candidates=None, terms=None):
    if exact_candidates is None:
        exact_candidates = []

    if terms is None:
        terms = []

    for candidate in exact_candidates:
        if candidate in dataframe.columns:
            return candidate

    normalized = {
        col: normalize_colname(col)
        for col in dataframe.columns
    }

    for col, normalized_col in normalized.items():
        if all(term in normalized_col for term in terms):
            return col

    return None


# ------------------------------------------------------------
# 4. Load canonical 8-feature coordinates
# ------------------------------------------------------------
canonical = pd.read_csv(CANONICAL_FILE)

print("Canonical columns:")
print(canonical.columns.tolist())

canonical_id_col = find_column(
    canonical,
    exact_candidates=[
        "id",
        "id_key",
        "sample_id",
        "patient_id"
    ],
    terms=["id"]
)

canonical_dim1_col = find_column(
    canonical,
    exact_candidates=[
        "DDR_dim1",
        "DDR_dimension_1",
        "Dimension_1",
        "dim1"
    ],
    terms=["dim", "1"]
)

canonical_dim2_col = find_column(
    canonical,
    exact_candidates=[
        "DDR_dim2",
        "DDR_dimension_2",
        "Dimension_2",
        "dim2"
    ],
    terms=["dim", "2"]
)

if (
    canonical_id_col is None
    or canonical_dim1_col is None
    or canonical_dim2_col is None
):
    raise ValueError(
        "Canonical 좌표의 ID 또는 dimension 열을 찾지 못했습니다.\n"
        f"Columns: {canonical.columns.tolist()}"
    )

canonical = canonical[
    [
        canonical_id_col,
        canonical_dim1_col,
        canonical_dim2_col
    ]
].copy()

canonical.columns = [
    "id",
    "DDR_dim1_8",
    "DDR_dim2_8"
]

canonical["id"] = (
    canonical["id"]
    .astype(str)
    .str.strip()
    .str.replace(r"\.0+$", "", regex=True)
)

# ------------------------------------------------------------
# 5. Merge with Step 5 patient-level data
# ------------------------------------------------------------
required_columns = [
    "id",
    "DDR_dim1_7",
    "DDR_dim2_7",
    "phenotype"
]

missing_columns = [
    col for col in required_columns
    if col not in analysis_df.columns
]

if missing_columns:
    raise ValueError(
        f"analysis_df에 필요한 열이 없습니다: {missing_columns}"
    )

comparison_df = (
    analysis_df[
        required_columns
    ]
    .copy()
    .merge(
        canonical,
        on="id",
        how="inner",
        validate="one_to_one"
    )
)

comparison_df = comparison_df.dropna(
    subset=[
        "DDR_dim1_8",
        "DDR_dim2_8",
        "DDR_dim1_7",
        "DDR_dim2_7",
        "phenotype"
    ]
).copy()

PHENOTYPE_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV"
]

comparison_df["phenotype"] = (
    comparison_df["phenotype"]
    .astype(str)
    .str.upper()
    .replace({"EHH": "EHHR"})
)

comparison_df = comparison_df.loc[
    comparison_df["phenotype"].isin(PHENOTYPE_ORDER)
].reset_index(drop=True)

print("\nMatched observations:", len(comparison_df))
print("Unique IDs:", comparison_df["id"].nunique())
print(comparison_df["phenotype"].value_counts())

# ------------------------------------------------------------
# 6. Identical CV folds and classifier for both models
# ------------------------------------------------------------
y = comparison_df["phenotype"].to_numpy()

X8 = comparison_df[
    ["DDR_dim1_8", "DDR_dim2_8"]
].to_numpy()

X7 = comparison_df[
    ["DDR_dim1_7", "DDR_dim2_7"]
].to_numpy()

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=1234
)

# Materialize identical splits for both analyses
cv_splits = list(cv.split(X8, y))

def make_classifier():
    return Pipeline(
        steps=[
            (
                "scaler",
                StandardScaler()
            ),
            (
                "knn",
                KNeighborsClassifier(
                    n_neighbors=25,
                    weights="distance",
                    metric="minkowski",
                    p=2
                )
            )
        ]
    )


pred8 = cross_val_predict(
    make_classifier(),
    X8,
    y,
    cv=cv_splits,
    method="predict",
    n_jobs=-1
)

pred7 = cross_val_predict(
    make_classifier(),
    X7,
    y,
    cv=cv_splits,
    method="predict",
    n_jobs=-1
)

comparison_df["predicted_8feature"] = pred8
comparison_df["predicted_7feature"] = pred7

comparison_df["correct_8feature"] = (
    comparison_df["predicted_8feature"] == y
)

comparison_df["correct_7feature"] = (
    comparison_df["predicted_7feature"] == y
)

comparison_df["predictions_agree"] = (
    comparison_df["predicted_8feature"]
    == comparison_df["predicted_7feature"]
)

# ------------------------------------------------------------
# 7. Performance metrics
# ------------------------------------------------------------
def calculate_metrics(true_labels, predicted_labels, model_name):
    return {
        "model": model_name,
        "accuracy": accuracy_score(
            true_labels,
            predicted_labels
        ),
        "balanced_accuracy": balanced_accuracy_score(
            true_labels,
            predicted_labels
        ),
        "ARI": adjusted_rand_score(
            true_labels,
            predicted_labels
        ),
        "NMI": normalized_mutual_info_score(
            true_labels,
            predicted_labels
        )
    }


performance = pd.DataFrame(
    [
        calculate_metrics(
            y,
            pred8,
            "Canonical 8 features"
        ),
        calculate_metrics(
            y,
            pred7,
            "7 features without TIR"
        )
    ]
)

prediction_agreement = np.mean(
    comparison_df["predictions_agree"]
)

prediction_ari = adjusted_rand_score(
    pred8,
    pred7
)

prediction_nmi = normalized_mutual_info_score(
    pred8,
    pred7
)

# ------------------------------------------------------------
# 8. Paired correctness comparison
# McNemar exact test
# ------------------------------------------------------------
correct8_wrong7 = np.sum(
    comparison_df["correct_8feature"]
    & ~comparison_df["correct_7feature"]
)

wrong8_correct7 = np.sum(
    ~comparison_df["correct_8feature"]
    & comparison_df["correct_7feature"]
)

discordant_total = (
    correct8_wrong7
    + wrong8_correct7
)

if discordant_total > 0:
    mcnemar_p = binomtest(
        k=min(
            correct8_wrong7,
            wrong8_correct7
        ),
        n=discordant_total,
        p=0.5,
        alternative="two-sided"
    ).pvalue
else:
    mcnemar_p = 1.0

paired_summary = pd.DataFrame(
    {
        "n_observations": [
            len(comparison_df)
        ],
        "prediction_agreement": [
            prediction_agreement
        ],
        "prediction_ARI": [
            prediction_ari
        ],
        "prediction_NMI": [
            prediction_nmi
        ],
        "correct_8_wrong_7": [
            correct8_wrong7
        ],
        "wrong_8_correct_7": [
            wrong8_correct7
        ],
        "mcnemar_exact_p": [
            mcnemar_p
        ]
    }
)

print("\nPerformance comparison:")
display(performance)

print("\nPaired prediction comparison:")
display(paired_summary)

# ------------------------------------------------------------
# 9. Confusion matrices
# ------------------------------------------------------------
def row_percent_confusion(true_labels, predicted_labels):
    cm = confusion_matrix(
        true_labels,
        predicted_labels,
        labels=PHENOTYPE_ORDER
    )

    row_sums = cm.sum(
        axis=1,
        keepdims=True
    )

    percent = np.divide(
        cm,
        row_sums,
        out=np.zeros_like(cm, dtype=float),
        where=row_sums != 0
    ) * 100

    return pd.DataFrame(
        percent,
        index=PHENOTYPE_ORDER,
        columns=PHENOTYPE_ORDER
    )


cm8 = row_percent_confusion(
    y,
    pred8
)

cm7 = row_percent_confusion(
    y,
    pred7
)

# Direct agreement between 8-feature and 7-feature predictions
prediction_cross_table = pd.crosstab(
    comparison_df["predicted_8feature"],
    comparison_df["predicted_7feature"],
    normalize="index"
) * 100

prediction_cross_table = prediction_cross_table.reindex(
    index=PHENOTYPE_ORDER,
    columns=PHENOTYPE_ORDER,
    fill_value=0
)

# ------------------------------------------------------------
# 10. Save tables
# ------------------------------------------------------------
performance.to_csv(
    OUTPUT_DIR /
    "8feature_vs_7feature_CV_performance.csv",
    index=False
)

paired_summary.to_csv(
    OUTPUT_DIR /
    "8feature_vs_7feature_paired_summary.csv",
    index=False
)

cm8.to_csv(
    OUTPUT_DIR /
    "canonical_8feature_confusion_row_percent.csv"
)

cm7.to_csv(
    OUTPUT_DIR /
    "7feature_without_TIR_confusion_row_percent.csv"
)

prediction_cross_table.to_csv(
    OUTPUT_DIR /
    "8feature_vs_7feature_prediction_agreement_percent.csv"
)

comparison_df.to_csv(
    OUTPUT_DIR /
    "8feature_vs_7feature_patient_level_predictions.csv",
    index=False
)

# Participants whose predicted phenotype changed
changed_patients = comparison_df.loc[
    ~comparison_df["predictions_agree"]
].copy()

changed_patients.to_csv(
    OUTPUT_DIR /
    "patients_with_changed_phenotype_prediction.csv",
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
    figsize=(16, 13)
)

# Panel A: canonical 8-feature confusion matrix
sns.heatmap(
    cm8,
    annot=True,
    fmt=".1f",
    cmap="viridis",
    vmin=0,
    vmax=100,
    linewidths=0.5,
    linecolor="white",
    cbar=False,
    ax=axes[0, 0]
)

axes[0, 0].set_xlabel(
    "CV-predicted phenotype"
)

axes[0, 0].set_ylabel(
    "Original phenotype"
)

metric8 = performance.iloc[0]

axes[0, 0].set_title(
    "Canonical 8-feature DDRTree\n"
    f"Balanced accuracy={metric8['balanced_accuracy']:.3f}"
)

# Panel B: 7-feature confusion matrix
sns.heatmap(
    cm7,
    annot=True,
    fmt=".1f",
    cmap="viridis",
    vmin=0,
    vmax=100,
    linewidths=0.5,
    linecolor="white",
    cbar_kws={
        "label": "Within-phenotype proportion (%)"
    },
    ax=axes[0, 1]
)

axes[0, 1].set_xlabel(
    "CV-predicted phenotype"
)

axes[0, 1].set_ylabel(
    "Original phenotype"
)

metric7 = performance.iloc[1]

axes[0, 1].set_title(
    "7-feature DDRTree without TIR\n"
    f"Balanced accuracy={metric7['balanced_accuracy']:.3f}"
)

# Panel C: metric comparison
metric_long = performance.melt(
    id_vars="model",
    value_vars=[
        "accuracy",
        "balanced_accuracy",
        "ARI",
        "NMI"
    ],
    var_name="metric",
    value_name="value"
)

sns.barplot(
    data=metric_long,
    x="metric",
    y="value",
    hue="model",
    palette=[
        "#4C72B0",
        "#DD8452"
    ],
    ax=axes[1, 0]
)

axes[1, 0].set_ylim(0, 1.05)
axes[1, 0].set_xlabel("")
axes[1, 0].set_ylabel("Performance")
axes[1, 0].set_title("Phenotype preservation metrics")

axes[1, 0].tick_params(
    axis="x",
    rotation=20
)

axes[1, 0].legend(
    frameon=False,
    fontsize=10
)

# Add values above bars
for container in axes[1, 0].containers:
    axes[1, 0].bar_label(
        container,
        fmt="%.3f",
        fontsize=9,
        padding=2
    )

# Panel D: direct agreement of predicted phenotypes
sns.heatmap(
    prediction_cross_table,
    annot=True,
    fmt=".1f",
    cmap="viridis",
    vmin=0,
    vmax=100,
    linewidths=0.5,
    linecolor="white",
    cbar_kws={
        "label": "Within-8-feature prediction (%)"
    },
    ax=axes[1, 1]
)

axes[1, 1].set_xlabel(
    "7-feature predicted phenotype"
)

axes[1, 1].set_ylabel(
    "8-feature predicted phenotype"
)

axes[1, 1].set_title(
    "Agreement between model predictions\n"
    f"Agreement={prediction_agreement:.3f}, "
    f"McNemar P={mcnemar_p:.3g}"
)

fig.suptitle(
    "Preservation of clinical phenotypes after exclusion of TIR",
    fontsize=21,
    fontweight="bold",
    y=1.02
)

fig.tight_layout()

# ------------------------------------------------------------
# 12. Save and display
# ------------------------------------------------------------
FIGURE_STEM = (
    FIG_DIR /
    "canonical_8feature_vs_7feature_phenotype_comparison"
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

print("\nSaved to:")
print(OUTPUT_DIR)

print("\nKey comparison:")
print(performance.to_string(index=False))

print(
    f"\n8-feature vs 7-feature prediction agreement: "
    f"{prediction_agreement:.4f}"
)

print(
    f"McNemar exact P-value: "
    f"{mcnemar_p:.6g}"
)

print(
    f"Patients with changed prediction: "
    f"{len(changed_patients)} / {len(comparison_df)}"
)

# %% SOURCE_BLOCK 315
# ============================================================
# Reviewer 4-3
# Step 5. Clinical phenotype preservation in the
# seven-feature ILR DDRTree space
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.model_selection import (
    StratifiedKFold,
    cross_val_predict,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    adjusted_rand_score,
    normalized_mutual_info_score,
    confusion_matrix,
)


# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

PROJECT_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2"
)

ILR_BASE_DIR = (
    PROJECT_DIR
    / "reviewer_4_3_compositional_sensitivity"
    / "ILR_7feature_DDRTree"
)

COORDINATE_FILE = (
    ILR_BASE_DIR
    / "coordinates"
    / "DDRTree_7features_ILR_coordinates_7671.csv"
)

PHENOTYPE_FILE = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "reviewer_4_3_compositional_sensitivity/"
    "REF_mapped_obs_with_clinical_cluster_ILR.csv"
)

ORDERING_FILE = (
    ILR_BASE_DIR
    / "step3_ordering"
    / "DDRTree_canonical_vs_ILR_ordering_comparison_7671.csv"
)

OUTPUT_DIR = (
    ILR_BASE_DIR
    / "step5_phenotype_preservation"
)

FIGURE_DIR = (
    OUTPUT_DIR
    / "figures"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

FIGURE_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


for required_file in [
    COORDINATE_FILE,
    PHENOTYPE_FILE,
    ORDERING_FILE,
]:
    if not required_file.exists():
        raise FileNotFoundError(required_file)


# ------------------------------------------------------------
# 2. Settings
# ------------------------------------------------------------

RANDOM_STATE = 1234
N_SPLITS = 5
N_NEIGHBORS = 25

PHENOTYPE_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

PHENOTYPE_COLORS = dict(CGM_PHENOTYPE_COLORS)


# ------------------------------------------------------------
# 3. Utilities
# ------------------------------------------------------------

def normalize_id(series):

    return (
        series
        .astype(str)
        .str.strip()
        .str.replace(
            r"\.0+$",
            "",
            regex=True,
        )
    )


def save_figure_all_formats(
    figure,
    output_base,
):

    cgm_savefig(figure,
        output_base.with_suffix(".pdf"),
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(figure,
        output_base.with_suffix(".png"),
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(figure,
        output_base.with_suffix(".tiff"),
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        pil_kwargs={
            "compression": "tiff_lzw",
        },
    )


# ------------------------------------------------------------
# 4. Load ILR coordinates
# ------------------------------------------------------------

coordinates = pd.read_csv(
    COORDINATE_FILE
)

print("Coordinate rows:", len(coordinates))
print("Coordinate columns:", coordinates.columns.tolist())


required_coordinate_columns = [
    "id",
    "DDR_dim1",
    "DDR_dim2",
]

missing_coordinate_columns = [
    column
    for column in required_coordinate_columns
    if column not in coordinates.columns
]

if missing_coordinate_columns:
    raise KeyError(
        "Missing coordinate columns: "
        + ", ".join(missing_coordinate_columns)
    )


coordinates = coordinates[
    required_coordinate_columns
].copy()

coordinates["id"] = normalize_id(
    coordinates["id"]
)

coordinates["DDR_dim1"] = pd.to_numeric(
    coordinates["DDR_dim1"],
    errors="coerce",
)

coordinates["DDR_dim2"] = pd.to_numeric(
    coordinates["DDR_dim2"],
    errors="coerce",
)


# ------------------------------------------------------------
# 5. Load original clinical phenotype labels
# ------------------------------------------------------------

phenotypes = pd.read_csv(
    PHENOTYPE_FILE
)

print("\nPhenotype-data rows:", len(phenotypes))


required_phenotype_columns = [
    "id",
    "clinical_cluster",
]

missing_phenotype_columns = [
    column
    for column in required_phenotype_columns
    if column not in phenotypes.columns
]

if missing_phenotype_columns:
    raise KeyError(
        "Missing phenotype columns: "
        + ", ".join(missing_phenotype_columns)
    )


phenotypes = phenotypes[
    required_phenotype_columns
].copy()

phenotypes["id"] = normalize_id(
    phenotypes["id"]
)

phenotypes["phenotype"] = (
    phenotypes["clinical_cluster"]
    .astype(str)
    .str.strip()
    .str.upper()
    .replace({
        "EHH": "EHHR",
    })
)

phenotypes = (
    phenotypes[
        ["id", "phenotype"]
    ]
    .drop_duplicates(
        subset="id",
        keep="first",
    )
)


# ------------------------------------------------------------
# 6. Merge coordinates and phenotypes
# ------------------------------------------------------------

analysis_df = coordinates.merge(
    phenotypes,
    on="id",
    how="inner",
    validate="one_to_one",
)

analysis_df = analysis_df.dropna(
    subset=[
        "DDR_dim1",
        "DDR_dim2",
        "phenotype",
    ]
).copy()

analysis_df = analysis_df.loc[
    analysis_df["phenotype"].isin(
        PHENOTYPE_ORDER
    )
].reset_index(drop=True)


print("\nMatched observations:", len(analysis_df))
print("Unique IDs:", analysis_df["id"].nunique())

print("\nOriginal phenotype counts:")
print(
    analysis_df["phenotype"]
    .value_counts()
    .reindex(PHENOTYPE_ORDER)
)


if (
    len(analysis_df) != 7671
    or analysis_df["id"].nunique() != 7671
):
    raise ValueError(
        "Expected exactly 7,671 unique participants."
    )


# ------------------------------------------------------------
# 7. Fivefold cross-validated phenotype prediction
# ------------------------------------------------------------

X = analysis_df[
    [
        "DDR_dim1",
        "DDR_dim2",
    ]
].to_numpy(dtype=float)

y = analysis_df[
    "phenotype"
].to_numpy()


cross_validation = StratifiedKFold(
    n_splits=N_SPLITS,
    shuffle=True,
    random_state=RANDOM_STATE,
)


classifier = Pipeline(
    steps=[
        (
            "scaler",
            StandardScaler(),
        ),
        (
            "knn",
            KNeighborsClassifier(
                n_neighbors=N_NEIGHBORS,
            ),
        ),
    ]
)


predicted_phenotype = cross_val_predict(
    classifier,
    X,
    y,
    cv=cross_validation,
    method="predict",
)


analysis_df[
    "predicted_phenotype"
] = predicted_phenotype


# ------------------------------------------------------------
# 8. Performance metrics
# ------------------------------------------------------------

accuracy = accuracy_score(
    y,
    predicted_phenotype,
)

balanced_accuracy = balanced_accuracy_score(
    y,
    predicted_phenotype,
)

phenotype_ari = adjusted_rand_score(
    y,
    predicted_phenotype,
)

phenotype_nmi = normalized_mutual_info_score(
    y,
    predicted_phenotype,
)


performance = pd.DataFrame({
    "model": [
        "7-feature ILR compositional DDRTree",
    ],
    "n_observations": [
        len(analysis_df),
    ],
    "n_neighbors": [
        N_NEIGHBORS,
    ],
    "n_folds": [
        N_SPLITS,
    ],
    "accuracy": [
        accuracy,
    ],
    "balanced_accuracy": [
        balanced_accuracy,
    ],
    "ARI": [
        phenotype_ari,
    ],
    "NMI": [
        phenotype_nmi,
    ],
})


print("\n" + "=" * 70)
print("ILR phenotype-preservation metrics")
print("=" * 70)

display(performance)


# ------------------------------------------------------------
# 9. Confusion matrix
# ------------------------------------------------------------

confusion_counts = confusion_matrix(
    y,
    predicted_phenotype,
    labels=PHENOTYPE_ORDER,
)

confusion_row_percent = (
    confusion_counts
    / confusion_counts.sum(
        axis=1,
        keepdims=True,
    )
    * 100
)


confusion_counts_df = pd.DataFrame(
    confusion_counts,
    index=PHENOTYPE_ORDER,
    columns=PHENOTYPE_ORDER,
)

confusion_percent_df = pd.DataFrame(
    confusion_row_percent,
    index=PHENOTYPE_ORDER,
    columns=PHENOTYPE_ORDER,
)


print("\nConfusion matrix, counts:")
display(confusion_counts_df)

print("\nConfusion matrix, row percentages:")
display(
    confusion_percent_df.round(1)
)


# ------------------------------------------------------------
# 10. Calculate State ARI and NMI
# ------------------------------------------------------------

ordering_data = pd.read_csv(
    ORDERING_FILE
)

print("\nOrdering columns:")
print(ordering_data.columns.tolist())


state_columns = [
    column
    for column in ordering_data.columns
    if "state" in column.lower()
]

if len(state_columns) < 2:
    raise ValueError(
        "Could not identify two State columns in the ordering file."
    )


canonical_state_candidates = [
    column
    for column in state_columns
    if "canonical" in column.lower()
    or "8" in column.lower()
]

alternative_state_candidates = [
    column
    for column in state_columns
    if column not in canonical_state_candidates
]


canonical_state_column = (
    canonical_state_candidates[0]
    if canonical_state_candidates
    else state_columns[0]
)

alternative_state_column = (
    alternative_state_candidates[0]
    if alternative_state_candidates
    else state_columns[1]
)


state_complete_mask = (
    ordering_data[
        canonical_state_column
    ].notna()
    &
    ordering_data[
        alternative_state_column
    ].notna()
)


state_ari = adjusted_rand_score(
    ordering_data.loc[
        state_complete_mask,
        canonical_state_column,
    ].astype(str),
    ordering_data.loc[
        state_complete_mask,
        alternative_state_column,
    ].astype(str),
)

state_nmi = normalized_mutual_info_score(
    ordering_data.loc[
        state_complete_mask,
        canonical_state_column,
    ].astype(str),
    ordering_data.loc[
        state_complete_mask,
        alternative_state_column,
    ].astype(str),
)


state_metrics = pd.DataFrame({
    "comparison": [
        "Canonical 8-feature vs ILR compositional model",
    ],
    "n_observations": [
        int(state_complete_mask.sum()),
    ],
    "canonical_state_column": [
        canonical_state_column,
    ],
    "ILR_state_column": [
        alternative_state_column,
    ],
    "state_ARI": [
        state_ari,
    ],
    "state_NMI": [
        state_nmi,
    ],
})


print("\nState preservation:")
display(state_metrics)


# ------------------------------------------------------------
# 11. Save numerical results
# ------------------------------------------------------------

performance.to_csv(
    OUTPUT_DIR /
    "ILR_phenotype_preservation_metrics.csv",
    index=False,
)

confusion_counts_df.to_csv(
    OUTPUT_DIR /
    "ILR_phenotype_confusion_counts.csv",
)

confusion_percent_df.to_csv(
    OUTPUT_DIR /
    "ILR_phenotype_confusion_row_percent.csv",
)

state_metrics.to_csv(
    OUTPUT_DIR /
    "ILR_state_preservation_metrics.csv",
    index=False,
)

analysis_df.to_csv(
    OUTPUT_DIR /
    "ILR_phenotype_cross_validated_predictions.csv",
    index=False,
)


# ------------------------------------------------------------
# 12. Create phenotype-preservation figure
#     Panel A: colored by ILR pseudotime
#     Panel B: phenotype-preservation matrix
# ------------------------------------------------------------

from matplotlib.colors import Normalize


# ============================================================
# 12-1. Identify ID and ILR pseudotime columns
# ============================================================

ordering_plot_data = ordering_data.copy()

# Identify ID column
ordering_id_candidates = [
    column
    for column in ordering_plot_data.columns
    if column.lower().strip() in [
        "id",
        "_merge_id",
        "sample_id",
        "participant_id",
    ]
]

if len(ordering_id_candidates) == 0:
    raise KeyError(
        "ID column could not be identified in ORDERING_FILE.\n"
        f"Available columns:\n{ordering_plot_data.columns.tolist()}"
    )

ordering_id_column = ordering_id_candidates[0]


# Prefer an explicitly ILR-labelled pseudotime column
explicit_ilr_pseudotime_candidates = [
    column
    for column in ordering_plot_data.columns
    if "pseudotime" in column.lower()
    and "ilr" in column.lower()
]

if len(explicit_ilr_pseudotime_candidates) > 0:

    ilr_pseudotime_column = (
        explicit_ilr_pseudotime_candidates[0]
    )

else:

    # Fallback: select a noncanonical pseudotime column
    noncanonical_pseudotime_candidates = [
        column
        for column in ordering_plot_data.columns
        if "pseudotime" in column.lower()
        and "canonical" not in column.lower()
        and "8feature" not in column.lower()
        and "8_feature" not in column.lower()
    ]

    if len(noncanonical_pseudotime_candidates) == 0:
        raise KeyError(
            "ILR pseudotime column could not be identified.\n"
            f"Available columns:\n"
            f"{ordering_plot_data.columns.tolist()}"
        )

    ilr_pseudotime_column = (
        noncanonical_pseudotime_candidates[0]
    )


print("\nPlotting columns")
print("Ordering ID:", ordering_id_column)
print("ILR pseudotime:", ilr_pseudotime_column)


# ============================================================
# 12-2. Prepare normalized ILR pseudotime
# ============================================================

ordering_plot_data["id"] = normalize_id(
    ordering_plot_data[ordering_id_column]
)

ordering_plot_data[
    "ILR_pseudotime_raw"
] = pd.to_numeric(
    ordering_plot_data[ilr_pseudotime_column],
    errors="coerce",
)


pseudotime_min = ordering_plot_data[
    "ILR_pseudotime_raw"
].min()

pseudotime_max = ordering_plot_data[
    "ILR_pseudotime_raw"
].max()


if (
    pd.isna(pseudotime_min)
    or pd.isna(pseudotime_max)
    or pseudotime_max <= pseudotime_min
):
    raise ValueError(
        "ILR pseudotime could not be normalized."
    )


ordering_plot_data[
    "ILR_pseudotime_normalized"
] = (
    ordering_plot_data["ILR_pseudotime_raw"]
    - pseudotime_min
) / (
    pseudotime_max
    - pseudotime_min
)


ordering_plot_data = (
    ordering_plot_data[
        [
            "id",
            "ILR_pseudotime_raw",
            "ILR_pseudotime_normalized",
        ]
    ]
    .drop_duplicates(
        subset="id",
        keep="first",
    )
)


plot_df = analysis_df.merge(
    ordering_plot_data,
    on="id",
    how="left",
    validate="one_to_one",
)


plot_df = plot_df.dropna(
    subset=[
        "DDR_dim1",
        "DDR_dim2",
        "ILR_pseudotime_normalized",
    ]
).copy()


# Draw early pseudotime first and late pseudotime last
plot_df = plot_df.sort_values(
    "ILR_pseudotime_normalized"
).reset_index(drop=True)


print(
    "Observations used in pseudotime plot:",
    len(plot_df),
)

if len(plot_df) != len(analysis_df):
    print(
        "Warning:",
        len(analysis_df) - len(plot_df),
        "observations did not have matched ILR pseudotime."
    )


# ============================================================
# 12-3. Create figure
# ============================================================

sns.set_theme(
    style="white",
    context="paper",
)

figure, axes = plt.subplots(
    1,
    2,
    figsize=(12.5, 7.2),
    gridspec_kw={
        "width_ratios": [
            1.08,
            1.00,
        ],
        "wspace": 0.30,
    },
)


# ------------------------------------------------------------
# Panel A: ILR DDRTree colored by normalized pseudotime
# ------------------------------------------------------------

pseudotime_normalization = Normalize(
    vmin=0,
    vmax=1,
)

scatter = axes[0].scatter(
    plot_df["DDR_dim1"],
    plot_df["DDR_dim2"],
    c=plot_df["ILR_pseudotime_normalized"],
    cmap="viridis",
    norm=pseudotime_normalization,
    s=6,
    alpha=0.82,
    linewidths=0,
    rasterized=True,
)


axes[0].set_title(
    "Seven-feature ILR DDRTree",
    fontsize=15,
    fontweight="bold",
    pad=12,
)

axes[0].set_xlabel(
    "DDR dimension 1",
    fontsize=13,
)

axes[0].set_ylabel(
    "DDR dimension 2",
    fontsize=13,
)

axes[0].tick_params(
    axis="both",
    labelsize=11,
)

# Make the plotting panel less horizontally stretched
axes[0].set_box_aspect(0.88)


pseudotime_colorbar = figure.colorbar(
    scatter,
    ax=axes[0],
    fraction=0.047,
    pad=0.035,
)

pseudotime_colorbar.set_label(
    "Normalized ILR pseudotime",
    fontsize=12,
)

pseudotime_colorbar.ax.tick_params(
    labelsize=10,
)


# ------------------------------------------------------------
# Panel B: cross-validated phenotype-preservation matrix
# ------------------------------------------------------------

heatmap = sns.heatmap(
    confusion_row_percent,
    annot=True,
    fmt=".1f",
    cmap="viridis",
    vmin=0,
    vmax=100,
    square=True,
    linewidths=0.5,
    linecolor="white",
    xticklabels=PHENOTYPE_ORDER,
    yticklabels=PHENOTYPE_ORDER,
    cbar_kws={
        "label": "Within-phenotype proportion (%)",
        "fraction": 0.047,
        "pad": 0.035,
    },
    ax=axes[1],
)


axes[1].set_title(
    "Phenotype preservation\n"
    f"Balanced accuracy={balanced_accuracy:.3f}; "
    f"ARI={phenotype_ari:.3f}",
    fontsize=14,
    fontweight="bold",
    pad=12,
)

axes[1].set_xlabel(
    "Cross-validated predicted phenotype",
    fontsize=12,
)

axes[1].set_ylabel(
    "Original phenotype",
    fontsize=12,
)

axes[1].tick_params(
    axis="x",
    labelsize=11,
    rotation=0,
)

axes[1].tick_params(
    axis="y",
    labelsize=11,
    rotation=0,
)


# Increase heatmap annotation size
for heatmap_text in axes[1].texts:
    heatmap_text.set_fontsize(10.5)


# Heatmap colorbar formatting
heatmap_colorbar = axes[1].collections[0].colorbar

heatmap_colorbar.ax.tick_params(
    labelsize=10,
)

heatmap_colorbar.set_label(
    "Within-phenotype proportion (%)",
    fontsize=12,
)


# ------------------------------------------------------------
# Overall title
# ------------------------------------------------------------

figure.suptitle(
    "Clinical phenotype preservation after "
    "compositional transformation",
    fontsize=18,
    fontweight="bold",
    y=0.98,
)


# Leave sufficient space for the overall title
figure.subplots_adjust(
    top=0.84,
    bottom=0.12,
    left=0.08,
    right=0.95,
)


# ============================================================
# 12-4. Save figure
# ============================================================

figure_base = (
    FIGURE_DIR
    / "Reviewer4_3_ILR_pseudotime_and_phenotype_preservation"
)

save_figure_all_formats(
    figure,
    figure_base,
)

plt.show()

print("\nRevised figure saved:")
print(figure_base.with_suffix(".pdf"))

# ------------------------------------------------------------
# 13. Final summary
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("ILR phenotype-preservation analysis completed")
print("=" * 70)

print(f"Accuracy: {accuracy:.6f}")
print(f"Balanced accuracy: {balanced_accuracy:.6f}")
print(f"Phenotype ARI: {phenotype_ari:.6f}")
print(f"Phenotype NMI: {phenotype_nmi:.6f}")
print(f"State ARI: {state_ari:.6f}")
print(f"State NMI: {state_nmi:.6f}")

print("\nOutput directory:")
print(OUTPUT_DIR)

# %% SOURCE_BLOCK 317
# ============================================================
# Reviewer 4-3: CMC projection onto 7-feature DDRTree without TIR
# ============================================================

from pathlib import Path
import numpy as np
import pandas as pd

from sklearn.preprocessing import RobustScaler
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import r2_score, mean_squared_error
from scipy.stats import pearsonr, spearmanr
from pygam import LinearGAM, s


# ============================================================
# Reviewer 4-3: CMC projection onto 7-feature DDRTree without TIR
# Sections 1–5 corrected
# ============================================================

from pathlib import Path
import re
import numpy as np
import pandas as pd

from sklearn.preprocessing import RobustScaler
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import r2_score, mean_squared_error
from scipy.stats import pearsonr, spearmanr
from pygam import LinearGAM, s


# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------
BASE = Path("/CGM_PROJECT")
RESULT_DIR = BASE / "results_ref_query_pipeline_v2"

REF_RAW_FILE = (
    BASE / "REF_mapped_obs_with_clinical_cluster.csv"
)

CMC_FILE = (
    BASE / "CMC_patient_TOTAL_FINAL.csv"
)

CANONICAL_CMC_FILE = (
    BASE / "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

# 7-feature DDRTree coordinates
SEVEN_COORD_FILE = (
    RESULT_DIR
    / "ddrtree_TIR_ablation"
    / "coordinates"
    / "DDRTree_7features_without_TIR_coordinates_7671.csv"
)

# Canonical vs 7-feature root-aligned pseudotime/State
SEVEN_ORDERING_FILE = (
    RESULT_DIR
    / "ddrtree_TIR_ablation"
    / "step3_ordering"
    / "DDRTree_8_vs_7_ordering_comparison_7671.csv"
)

OUTDIR = (
    RESULT_DIR
    / "reviewer_4_3_TIR_ablation"
    / "CMC_projection"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)


# ------------------------------------------------------------
# 2. Validate input files
# ------------------------------------------------------------
required_files = [
    REF_RAW_FILE,
    CMC_FILE,
    CANONICAL_CMC_FILE,
    SEVEN_COORD_FILE,
    SEVEN_ORDERING_FILE,
]

missing_files = [
    path for path in required_files
    if not path.exists()
]

if missing_files:
    raise FileNotFoundError(
        "The following required files were not found:\n"
        + "\n".join(str(path) for path in missing_files)
    )

print("All required files were found.")


# ------------------------------------------------------------
# 3. Utility functions
# ------------------------------------------------------------
def normalize_name(value):
    return re.sub(
        r"[^a-z0-9]+",
        "_",
        str(value).lower()
    ).strip("_")


def normalize_id(series):
    """
    Normalize IDs such as 123, 123.0, and ' 123 ' to the same string.
    """
    return (
        series
        .astype(str)
        .str.strip()
        .str.replace(r"\.0+$", "", regex=True)
    )


def find_col(df, candidates=None, required_terms=None, required=True):
    if candidates is None:
        candidates = []

    if required_terms is None:
        required_terms = []

    # Exact match first
    lookup = {
        normalize_name(column): column
        for column in df.columns
    }

    for candidate in candidates:
        key = normalize_name(candidate)

        if key in lookup:
            return lookup[key]

    # Partial term match
    matched = []

    for column in df.columns:
        normalized = normalize_name(column)

        if all(term in normalized for term in required_terms):
            matched.append(column)

    if matched:
        return matched[0]

    if required:
        raise KeyError(
            f"Could not identify column.\n"
            f"Candidates: {candidates}\n"
            f"Required terms: {required_terms}\n"
            f"Available columns: {df.columns.tolist()}"
        )

    return None


# ------------------------------------------------------------
# 4. Load source datasets
# ------------------------------------------------------------
ref_raw = pd.read_csv(REF_RAW_FILE)
cmc = pd.read_csv(CMC_FILE)
canonical_cmc = pd.read_csv(CANONICAL_CMC_FILE)

coord_7 = pd.read_csv(SEVEN_COORD_FILE)
ordering_7 = pd.read_csv(SEVEN_ORDERING_FILE)

print("\nRows")
print("REF raw:", len(ref_raw))
print("CMC:", len(cmc))
print("Canonical mapped CMC:", len(canonical_cmc))
print("7-feature coordinates:", len(coord_7))
print("7-feature ordering:", len(ordering_7))

print("\n7-feature coordinate columns:")
print(coord_7.columns.tolist())

print("\n7-feature ordering columns:")
print(ordering_7.columns.tolist())


# ------------------------------------------------------------
# 5A. Identify coordinate columns
# ------------------------------------------------------------
coord_id_col = find_col(
    coord_7,
    candidates=[
        "id",
        "id_key",
        "original_id",
        "sample_id",
        "patient_id",
    ],
    required_terms=["id"],
)

coord_dim1_col = find_col(
    coord_7,
    candidates=[
        "DDR_dim1",
        "DDR_dimension_1",
        "Dimension_1",
        "dim1",
    ],
    required_terms=["dim", "1"],
)

coord_dim2_col = find_col(
    coord_7,
    candidates=[
        "DDR_dim2",
        "DDR_dimension_2",
        "Dimension_2",
        "dim2",
    ],
    required_terms=["dim", "2"],
)


# ------------------------------------------------------------
# 5B. Identify ordering columns
# ------------------------------------------------------------
ordering_id_col = find_col(
    ordering_7,
    candidates=[
        "id",
        "id_key",
        "original_id",
        "sample_id",
        "patient_id",
    ],
    required_terms=["id"],
)

pseudotime_columns = [
    column
    for column in ordering_7.columns
    if "pseudotime" in normalize_name(column)
]

pt7_candidates = [
    column
    for column in pseudotime_columns
    if (
        "7" in normalize_name(column)
        or "without_tir" in normalize_name(column)
    )
]

if pt7_candidates:
    ordering_pt7_col = pt7_candidates[0]

elif len(pseudotime_columns) == 2:
    # The ordering comparison file contains canonical and 7-feature PT.
    ordering_pt7_col = pseudotime_columns[1]

else:
    raise KeyError(
        "Could not identify the 7-feature pseudotime column.\n"
        f"Pseudotime columns: {pseudotime_columns}\n"
        f"Available columns: {ordering_7.columns.tolist()}"
    )


state_columns = [
    column
    for column in ordering_7.columns
    if "state" in normalize_name(column)
]

state7_candidates = [
    column
    for column in state_columns
    if (
        "7" in normalize_name(column)
        or "without_tir" in normalize_name(column)
    )
]

if state7_candidates:
    ordering_state7_col = state7_candidates[0]

elif len(state_columns) == 2:
    ordering_state7_col = state_columns[1]

elif len(state_columns) == 1:
    ordering_state7_col = state_columns[0]

else:
    ordering_state7_col = None


print("\nSelected 7-feature columns")
print("Coordinate ID:", coord_id_col)
print("DDR dimension 1:", coord_dim1_col)
print("DDR dimension 2:", coord_dim2_col)
print("Ordering ID:", ordering_id_col)
print("7-feature pseudotime:", ordering_pt7_col)
print("7-feature State:", ordering_state7_col)


# ------------------------------------------------------------
# 5C. Standardize and merge the two 7-feature files
# ------------------------------------------------------------
coord_keep = coord_7[
    [
        coord_id_col,
        coord_dim1_col,
        coord_dim2_col,
    ]
].copy()

coord_keep.columns = [
    "_merge_id",
    "DDR_dim1_7feature",
    "DDR_dim2_7feature",
]

coord_keep["_merge_id"] = normalize_id(
    coord_keep["_merge_id"]
)


ordering_keep_columns = [
    ordering_id_col,
    ordering_pt7_col,
]

if ordering_state7_col is not None:
    ordering_keep_columns.append(
        ordering_state7_col
    )

ordering_keep = ordering_7[
    ordering_keep_columns
].copy()

if ordering_state7_col is not None:
    ordering_keep.columns = [
        "_merge_id",
        "Pseudotime_7feature",
        "State_7feature",
    ]

else:
    ordering_keep.columns = [
        "_merge_id",
        "Pseudotime_7feature",
    ]

ordering_keep["_merge_id"] = normalize_id(
    ordering_keep["_merge_id"]
)


# Duplicate validation
if coord_keep["_merge_id"].duplicated().any():
    duplicated = coord_keep.loc[
        coord_keep["_merge_id"].duplicated(False),
        "_merge_id"
    ].head().tolist()

    raise ValueError(
        f"Duplicated IDs in 7-feature coordinates: {duplicated}"
    )

if ordering_keep["_merge_id"].duplicated().any():
    duplicated = ordering_keep.loc[
        ordering_keep["_merge_id"].duplicated(False),
        "_merge_id"
    ].head().tolist()

    raise ValueError(
        f"Duplicated IDs in 7-feature ordering: {duplicated}"
    )


ref_7 = coord_keep.merge(
    ordering_keep,
    on="_merge_id",
    how="inner",
    validate="one_to_one",
)

print("\nCombined 7-feature REF rows:", len(ref_7))
print("Combined columns:", ref_7.columns.tolist())

if len(ref_7) != 7671:
    raise ValueError(
        f"Expected 7671 combined 7-feature rows, "
        f"found {len(ref_7)}."
    )


# ------------------------------------------------------------
# 5D. Prepare REF raw data and merge
# ------------------------------------------------------------
ref_id_col = find_col(
    ref_raw,
    candidates=[
        "id",
        "original_id",
        "merge_id",
        "id_key",
    ],
    required_terms=["id"],
)

cmc_id_col = find_col(
    cmc,
    candidates=[
        "id",
        "original_id",
        "merge_id",
        "id_key",
    ],
    required_terms=["id"],
)

canonical_id_col = find_col(
    canonical_cmc,
    candidates=[
        "id",
        "original_id",
        "merge_id",
        "id_key",
    ],
    required_terms=["id"],
)


ref_raw = ref_raw.copy()
ref_raw["_merge_id"] = normalize_id(
    ref_raw[ref_id_col]
)

if ref_raw["_merge_id"].duplicated().any():
    raise ValueError(
        "Duplicated normalized IDs in REF raw data."
    )


ref_model = ref_raw.merge(
    ref_7,
    on="_merge_id",
    how="inner",
    validate="one_to_one",
)

print("\nMatched REF observations:", len(ref_model))

if len(ref_model) != 7671:
    raise ValueError(
        f"Expected 7671 matched REF rows, "
        f"found {len(ref_model)}."
    )


# Standardized column variables used by the remaining code
ddr1_col = "DDR_dim1_7feature"
ddr2_col = "DDR_dim2_7feature"
pt7_col = "Pseudotime_7feature"

state7_col = (
    "State_7feature"
    if "State_7feature" in ref_model.columns
    else None
)

print("\n7-feature REF data prepared successfully.")
print("DDR1:", ddr1_col)
print("DDR2:", ddr2_col)
print("Pseudotime:", pt7_col)
print("State:", state7_col)

# ------------------------------------------------------------
# 6. Seven features without TIR
# ------------------------------------------------------------
features = [
    "TITR",
    "TAR",
    "HBGI",
    "TBR",
    "LBGI",
    "CV",
    "MAGE",
]

skewed_features = [
    "TAR",
    "HBGI",
    "TBR",
    "LBGI",
    "MAGE",
]

missing_ref = [
    x for x in features
    if x not in ref_model.columns
]

missing_cmc = [
    x for x in features
    if x not in cmc.columns
]

if missing_ref:
    raise KeyError(
        f"Missing REF features: {missing_ref}"
    )

if missing_cmc:
    raise KeyError(
        f"Missing CMC features: {missing_cmc}"
    )


# ------------------------------------------------------------
# 7. Numeric conversion and log1p transformation
# ------------------------------------------------------------
ref_fit = ref_model.copy()
cmc_fit = cmc.copy()

for col in features + [ddr1_col, ddr2_col, pt7_col]:
    ref_fit[col] = pd.to_numeric(
        ref_fit[col],
        errors="coerce"
    )

for col in features:
    cmc_fit[col] = pd.to_numeric(
        cmc_fit[col],
        errors="coerce"
    )

ref_fit = ref_fit.dropna(
    subset=features + [ddr1_col, ddr2_col, pt7_col]
).copy()

cmc_fit = cmc_fit.dropna(
    subset=features
).copy()

for col in skewed_features:
    ref_fit[col] = np.log1p(
        ref_fit[col].clip(lower=0)
    )

    cmc_fit[col] = np.log1p(
        cmc_fit[col].clip(lower=0)
    )

print("Complete REF rows:", len(ref_fit))
print("Complete CMC rows:", len(cmc_fit))

if len(cmc_fit) != 832:
    raise ValueError(
        f"Expected 832 complete CMC rows, found {len(cmc_fit)}."
    )


# ------------------------------------------------------------
# 8. Fit REF scaler and two GAM mapping functions
# ------------------------------------------------------------
scaler = RobustScaler()

X_ref = scaler.fit_transform(
    ref_fit[features]
)

X_cmc = scaler.transform(
    cmc_fit[features]
)

y1 = ref_fit[ddr1_col].to_numpy()
y2 = ref_fit[ddr2_col].to_numpy()

terms = s(0)

for i in range(1, len(features)):
    terms = terms + s(i)

gam_dim1 = LinearGAM(terms).fit(X_ref, y1)
gam_dim2 = LinearGAM(terms).fit(X_ref, y2)

ref_pred1 = gam_dim1.predict(X_ref)
ref_pred2 = gam_dim2.predict(X_ref)

print("\nReference GAM performance")
print(
    "Dim1:",
    f"r={pearsonr(y1, ref_pred1)[0]:.4f},",
    f"R2={r2_score(y1, ref_pred1):.4f},",
    f"RMSE={mean_squared_error(y1, ref_pred1) ** 0.5:.4f}"
)
print(
    "Dim2:",
    f"r={pearsonr(y2, ref_pred2)[0]:.4f},",
    f"R2={r2_score(y2, ref_pred2):.4f},",
    f"RMSE={mean_squared_error(y2, ref_pred2) ** 0.5:.4f}"
)


# ------------------------------------------------------------
# 9. Predict CMC coordinates
# ------------------------------------------------------------
cmc_fit["pred_dim1_7feature"] = gam_dim1.predict(X_cmc)
cmc_fit["pred_dim2_7feature"] = gam_dim2.predict(X_cmc)


# ------------------------------------------------------------
# 10. Snap each CMC participant to nearest REF observation
# ------------------------------------------------------------
ref_coords = ref_fit[
    [ddr1_col, ddr2_col]
].to_numpy()

query_coords = cmc_fit[
    ["pred_dim1_7feature", "pred_dim2_7feature"]
].to_numpy()

nn = NearestNeighbors(
    n_neighbors=1,
    metric="euclidean"
)

nn.fit(ref_coords)

distance, position = nn.kneighbors(query_coords)

position = position[:, 0]
distance = distance[:, 0]

cmc_fit["dist_to_ref_7feature"] = distance
cmc_fit["nearest_ref_position_7feature"] = position

cmc_fit["nearest_ref_id_7feature"] = (
    ref_fit.iloc[position]["_merge_id"].to_numpy()
)

cmc_fit["snap_dim1_7feature"] = (
    ref_fit.iloc[position][ddr1_col].to_numpy()
)

cmc_fit["snap_dim2_7feature"] = (
    ref_fit.iloc[position][ddr2_col].to_numpy()
)

cmc_fit["mapped_Pseudotime_7feature"] = (
    ref_fit.iloc[position][pt7_col].to_numpy()
)

if state7_col is not None:
    cmc_fit["mapped_State_7feature"] = (
        ref_fit.iloc[position][state7_col].to_numpy()
    )

if "clinical_cluster" in ref_fit.columns:
    cmc_fit["mapped_clinical_cluster_7feature"] = (
        ref_fit.iloc[position]["clinical_cluster"].to_numpy()
    )


# ------------------------------------------------------------
# 11. Restore all original CMC columns
# ------------------------------------------------------------
mapping_columns = [
    cmc_id_col,
    "pred_dim1_7feature",
    "pred_dim2_7feature",
    "dist_to_ref_7feature",
    "nearest_ref_position_7feature",
    "nearest_ref_id_7feature",
    "snap_dim1_7feature",
    "snap_dim2_7feature",
    "mapped_Pseudotime_7feature",
]

for optional_col in [
    "mapped_State_7feature",
    "mapped_clinical_cluster_7feature",
]:
    if optional_col in cmc_fit.columns:
        mapping_columns.append(optional_col)

cmc_output = cmc.merge(
    cmc_fit[mapping_columns],
    on=cmc_id_col,
    how="left",
    validate="one_to_one"
)

if cmc_output["mapped_Pseudotime_7feature"].isna().any():
    raise ValueError(
        "Some CMC participants have missing 7-feature pseudotime."
    )


# ============================================================
# 12. Rebuild CMC output and compare with canonical mapping
# Robust ID normalization patch
# ============================================================

def normalize_merge_id(series):
    """
    Normalize IDs across numeric/string CSV representations.
    Examples:
        123, 123.0, ' 123 ' -> '123'
    """
    normalized = (
        series
        .astype("string")
        .str.strip()
    )

    numeric = pd.to_numeric(
        normalized,
        errors="coerce"
    )

    integer_like = (
        numeric.notna()
        & np.isclose(
            numeric,
            np.round(numeric)
        )
    )

    normalized.loc[integer_like] = (
        numeric.loc[integer_like]
        .round()
        .astype("Int64")
        .astype("string")
    )

    return normalized


# ------------------------------------------------------------
# 12A. Rebuild mapping columns from cmc_fit
# This avoids conflicts from the previous failed merge.
# ------------------------------------------------------------
mapping_columns = [
    cmc_id_col,
    "pred_dim1_7feature",
    "pred_dim2_7feature",
    "dist_to_ref_7feature",
    "nearest_ref_position_7feature",
    "nearest_ref_id_7feature",
    "snap_dim1_7feature",
    "snap_dim2_7feature",
    "mapped_Pseudotime_7feature",
]

for optional_col in [
    "mapped_State_7feature",
    "mapped_clinical_cluster_7feature",
]:
    if optional_col in cmc_fit.columns:
        mapping_columns.append(optional_col)


cmc_mapping = cmc_fit[
    mapping_columns
].copy()

cmc_mapping["_merge_id_cmc"] = normalize_merge_id(
    cmc_mapping[cmc_id_col]
)

cmc_base = cmc.copy()

cmc_base["_merge_id_cmc"] = normalize_merge_id(
    cmc_base[cmc_id_col]
)


# Validate CMC IDs
if cmc_base["_merge_id_cmc"].isna().any():
    raise ValueError(
        "CMC source data contain missing IDs after normalization."
    )

if cmc_mapping["_merge_id_cmc"].isna().any():
    raise ValueError(
        "CMC mapping data contain missing IDs after normalization."
    )

if cmc_base["_merge_id_cmc"].duplicated().any():
    duplicated_ids = (
        cmc_base.loc[
            cmc_base["_merge_id_cmc"].duplicated(False),
            "_merge_id_cmc"
        ]
        .head(10)
        .tolist()
    )

    raise ValueError(
        f"Duplicated IDs in CMC source data: {duplicated_ids}"
    )

if cmc_mapping["_merge_id_cmc"].duplicated().any():
    duplicated_ids = (
        cmc_mapping.loc[
            cmc_mapping["_merge_id_cmc"].duplicated(False),
            "_merge_id_cmc"
        ]
        .head(10)
        .tolist()
    )

    raise ValueError(
        f"Duplicated IDs in CMC mapping data: {duplicated_ids}"
    )


# Remove the original ID from mapping table to avoid duplicate ID columns
mapping_value_columns = [
    column
    for column in cmc_mapping.columns
    if column not in [
        cmc_id_col,
        "_merge_id_cmc",
    ]
]


cmc_output = cmc_base.merge(
    cmc_mapping[
        ["_merge_id_cmc"] + mapping_value_columns
    ],
    on="_merge_id_cmc",
    how="left",
    validate="one_to_one",
)


n_mapped_7feature = int(
    cmc_output[
        "mapped_Pseudotime_7feature"
    ]
    .notna()
    .sum()
)

print(
    "CMC observations with 7-feature mapping:",
    n_mapped_7feature,
    "/",
    len(cmc_output)
)

if n_mapped_7feature != len(cmc_output):
    raise ValueError(
        f"Only {n_mapped_7feature}/{len(cmc_output)} CMC participants "
        "received a 7-feature mapping."
    )


# ------------------------------------------------------------
# 12B. Prepare canonical CMC pseudotime
# ------------------------------------------------------------
canonical_pt_col = find_col(
    canonical_cmc,
    candidates=[
        "mapped_Pseudotime",
        "plot_pseudotime",
    ],
    required_terms=["pseudotime"],
)

canonical_compare = canonical_cmc[
    [
        canonical_id_col,
        canonical_pt_col,
    ]
].copy()

canonical_compare["_merge_id_cmc"] = normalize_merge_id(
    canonical_compare[canonical_id_col]
)

canonical_compare[
    "mapped_Pseudotime_canonical"
] = pd.to_numeric(
    canonical_compare[canonical_pt_col],
    errors="coerce"
)


if canonical_compare["_merge_id_cmc"].isna().any():
    raise ValueError(
        "Canonical CMC data contain missing IDs after normalization."
    )

if canonical_compare["_merge_id_cmc"].duplicated().any():
    duplicated_ids = (
        canonical_compare.loc[
            canonical_compare[
                "_merge_id_cmc"
            ].duplicated(False),
            "_merge_id_cmc"
        ]
        .head(10)
        .tolist()
    )

    raise ValueError(
        f"Duplicated IDs in canonical CMC mapping: {duplicated_ids}"
    )


canonical_compare = canonical_compare[
    [
        "_merge_id_cmc",
        "mapped_Pseudotime_canonical",
    ]
]


# ------------------------------------------------------------
# 12C. Merge canonical and 7-feature CMC results
# ------------------------------------------------------------
cmc_output = cmc_output.merge(
    canonical_compare,
    on="_merge_id_cmc",
    how="left",
    validate="one_to_one",
)


n_canonical_matched = int(
    cmc_output[
        "mapped_Pseudotime_canonical"
    ]
    .notna()
    .sum()
)

print(
    "CMC observations matched to canonical pseudotime:",
    n_canonical_matched,
    "/",
    len(cmc_output)
)


# Show unmatched IDs if any
if n_canonical_matched < len(cmc_output):

    unmatched_ids = (
        cmc_output.loc[
            cmc_output[
                "mapped_Pseudotime_canonical"
            ].isna(),
            "_merge_id_cmc"
        ]
        .head(20)
        .tolist()
    )

    print(
        "Example unmatched normalized IDs:",
        unmatched_ids
    )


# ------------------------------------------------------------
# 12D. Pseudotime comparison
# ------------------------------------------------------------
comparison = (
    cmc_output[
        [
            "mapped_Pseudotime_canonical",
            "mapped_Pseudotime_7feature",
        ]
    ]
    .apply(
        pd.to_numeric,
        errors="coerce"
    )
    .replace(
        [np.inf, -np.inf],
        np.nan
    )
    .dropna()
)

print(
    "Complete observations used for pseudotime comparison:",
    len(comparison)
)


if len(comparison) < 2:
    raise ValueError(
        "Fewer than two matched pseudotime observations remain. "
        "Inspect the normalized CMC IDs printed above."
    )

if (
    comparison[
        "mapped_Pseudotime_canonical"
    ].nunique() < 2
):
    raise ValueError(
        "Canonical pseudotime is constant and Pearson correlation "
        "cannot be calculated."
    )

if (
    comparison[
        "mapped_Pseudotime_7feature"
    ].nunique() < 2
):
    raise ValueError(
        "7-feature pseudotime is constant and Pearson correlation "
        "cannot be calculated."
    )


rho, rho_p = spearmanr(
    comparison[
        "mapped_Pseudotime_canonical"
    ],
    comparison[
        "mapped_Pseudotime_7feature"
    ],
)

pearson_r, pearson_p = pearsonr(
    comparison[
        "mapped_Pseudotime_canonical"
    ],
    comparison[
        "mapped_Pseudotime_7feature"
    ],
)


print("\nCMC pseudotime concordance")
print("N:", len(comparison))
print(f"Spearman rho: {rho:.6f}")
print(f"Spearman P: {rho_p:.3e}")
print(f"Pearson r: {pearson_r:.6f}")
print(f"Pearson P: {pearson_p:.3e}")

# %% SOURCE_BLOCK 319
# ============================================================
# Reviewer 4-3: CMC stability after excluding TIR
# COMPLETE SINGLE CELL — no dependency on previous helper functions
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import spearmanr, pearsonr
from sklearn.metrics import (
    accuracy_score,
    adjusted_rand_score,
    normalized_mutual_info_score,
)


# ============================================================
# 1. Obtain existing objects
# ============================================================
if (
    "cmc_output" in globals()
    and isinstance(cmc_output, pd.DataFrame)
    and len(cmc_output) == 832
):
    r43_projected = cmc_output.copy()

elif (
    "projected_cmc" in globals()
    and isinstance(projected_cmc, pd.DataFrame)
    and len(projected_cmc) == 832
):
    r43_projected = projected_cmc.copy()

elif (
    "cmc_output_to_save" in globals()
    and isinstance(cmc_output_to_save, pd.DataFrame)
    and len(cmc_output_to_save) == 832
):
    r43_projected = cmc_output_to_save.copy()

else:
    raise NameError(
        "The 832-row projected CMC object was not found. "
        "Run the successful 7-feature CMC projection cell first."
    )


if not (
    "canonical_cmc" in globals()
    and isinstance(canonical_cmc, pd.DataFrame)
    and len(canonical_cmc) == 832
):
    raise NameError(
        "The 832-row canonical_cmc object was not found."
    )

r43_canonical = canonical_cmc.copy()


print("Projected CMC:", r43_projected.shape)
print("Canonical CMC:", r43_canonical.shape)


# ============================================================
# 2. Validate columns using the actual column names
# ============================================================
r43_projected_required = [
    "id",
    "mapped_Pseudotime_7feature",
    "mapped_clinical_cluster_7feature",
]

r43_canonical_required = [
    "id",
    "mapped_Pseudotime",
    "mapped_clinical_cluster",
]


r43_missing_projected = [
    column
    for column in r43_projected_required
    if column not in r43_projected.columns
]

r43_missing_canonical = [
    column
    for column in r43_canonical_required
    if column not in r43_canonical.columns
]


if r43_missing_projected:
    raise KeyError(
        f"Missing projected CMC columns: "
        f"{r43_missing_projected}"
    )

if r43_missing_canonical:
    raise KeyError(
        f"Missing canonical CMC columns: "
        f"{r43_missing_canonical}"
    )


# ============================================================
# 3. Independent utility functions
# ============================================================
def _r43_normalize_id(series):
    normalized = (
        series
        .astype("string")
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
        .astype("string")
    )

    return normalized


def _r43_normalize_cluster(series):
    return (
        series
        .astype("string")
        .str.strip()
        .replace({
            "EHH": "EHHR",
            "EHHR": "EHHR",

            "Stable_euglycemic": "SE",
            "Stable euglycemia": "SE",

            "Euglycemic_high-hyporisk": "EHHR",
            "Euglycemia with high hypoglycemia risk": "EHHR",

            "Mild_hyperglycemic": "MH",
            "Mild hyperglycemia": "MH",

            "Hyperglycemic_high-variability": "HHV",
            "Hyperglycemia with high variability": "HHV",

            "Hyperglycemic_low-variability": "HLV",
            "Hyperglycemia with low variability": "HLV",
        })
    )


def _r43_minmax(series):
    values = pd.to_numeric(
        series,
        errors="coerce",
    )

    minimum = values.min()
    maximum = values.max()

    if (
        not np.isfinite(minimum)
        or not np.isfinite(maximum)
        or maximum == minimum
    ):
        raise ValueError(
            "Pseudotime could not be min-max normalized."
        )

    return (
        values - minimum
    ) / (
        maximum - minimum
    )


# ============================================================
# 4. Prepare the two datasets
# ============================================================
r43_projected["_r43_id"] = (
    _r43_normalize_id(
        r43_projected["id"]
    )
)

r43_canonical["_r43_id"] = (
    _r43_normalize_id(
        r43_canonical["id"]
    )
)


if r43_projected["_r43_id"].duplicated().any():
    raise ValueError(
        "Duplicated IDs were detected in projected CMC."
    )

if r43_canonical["_r43_id"].duplicated().any():
    raise ValueError(
        "Duplicated IDs were detected in canonical CMC."
    )


r43_projected_keep = r43_projected[
    [
        "_r43_id",
        "mapped_Pseudotime_7feature",
        "mapped_clinical_cluster_7feature",
    ]
].copy()

r43_canonical_keep = r43_canonical[
    [
        "_r43_id",
        "mapped_Pseudotime",
        "mapped_clinical_cluster",
    ]
].copy()


r43_canonical_keep = (
    r43_canonical_keep
    .rename(
        columns={
            "mapped_Pseudotime":
                "mapped_Pseudotime_canonical",

            "mapped_clinical_cluster":
                "mapped_clinical_cluster_canonical",
        }
    )
)


# ============================================================
# 5. Merge
# ============================================================
r43_analysis = (
    r43_projected_keep
    .merge(
        r43_canonical_keep,
        on="_r43_id",
        how="inner",
        validate="one_to_one",
    )
)


print(
    "Matched observations:",
    len(r43_analysis)
)


if len(r43_analysis) != 832:
    raise ValueError(
        f"Expected 832 matched observations, "
        f"found {len(r43_analysis)}."
    )


# ============================================================
# 6. Pseudotime comparison
# ============================================================
r43_pt = r43_analysis[
    [
        "_r43_id",
        "mapped_Pseudotime_canonical",
        "mapped_Pseudotime_7feature",
    ]
].copy()


for column in [
    "mapped_Pseudotime_canonical",
    "mapped_Pseudotime_7feature",
]:
    r43_pt[column] = pd.to_numeric(
        r43_pt[column],
        errors="coerce",
    )


r43_pt = (
    r43_pt
    .replace(
        [np.inf, -np.inf],
        np.nan,
    )
    .dropna()
    .copy()
)


if len(r43_pt) != 832:
    raise ValueError(
        f"Only {len(r43_pt)}/832 participants had "
        "complete paired pseudotime."
    )


r43_pt["canonical_norm"] = (
    _r43_minmax(
        r43_pt[
            "mapped_Pseudotime_canonical"
        ]
    )
)

r43_pt["seven_feature_norm"] = (
    _r43_minmax(
        r43_pt[
            "mapped_Pseudotime_7feature"
        ]
    )
)

r43_pt["mean_normalized_pt"] = (
    r43_pt["canonical_norm"]
    + r43_pt["seven_feature_norm"]
) / 2

r43_pt["delta_normalized_pt"] = (
    r43_pt["seven_feature_norm"]
    - r43_pt["canonical_norm"]
)


r43_spearman, r43_spearman_p = spearmanr(
    r43_pt["canonical_norm"],
    r43_pt["seven_feature_norm"],
)

r43_pearson, r43_pearson_p = pearsonr(
    r43_pt["canonical_norm"],
    r43_pt["seven_feature_norm"],
)

r43_mae = np.mean(
    np.abs(
        r43_pt["delta_normalized_pt"]
    )
)

r43_rmse = np.sqrt(
    np.mean(
        r43_pt["delta_normalized_pt"] ** 2
    )
)

r43_mean_diff = (
    r43_pt["delta_normalized_pt"]
    .mean()
)

r43_sd_diff = (
    r43_pt["delta_normalized_pt"]
    .std(ddof=1)
)

r43_lower_loa = (
    r43_mean_diff
    - 1.96 * r43_sd_diff
)

r43_upper_loa = (
    r43_mean_diff
    + 1.96 * r43_sd_diff
)


r43_pt_summary = pd.DataFrame([{
    "comparison":
        "Canonical 8-feature vs 7-feature without TIR",

    "n":
        len(r43_pt),

    "spearman_rho":
        r43_spearman,

    "spearman_p":
        r43_spearman_p,

    "pearson_r":
        r43_pearson,

    "pearson_p":
        r43_pearson_p,

    "normalized_MAE":
        r43_mae,

    "normalized_RMSE":
        r43_rmse,

    "mean_difference":
        r43_mean_diff,

    "lower_95_LOA":
        r43_lower_loa,

    "upper_95_LOA":
        r43_upper_loa,
}])


print("\nPseudotime agreement")
display(
    r43_pt_summary.round(4)
)


# ============================================================
# 7. Phenotype comparison
# ============================================================
R43_PHENOTYPE_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]


r43_phenotype = r43_analysis[
    [
        "_r43_id",
        "mapped_clinical_cluster_canonical",
        "mapped_clinical_cluster_7feature",
    ]
].copy()


r43_phenotype[
    "canonical_phenotype"
] = _r43_normalize_cluster(
    r43_phenotype[
        "mapped_clinical_cluster_canonical"
    ]
)

r43_phenotype[
    "seven_feature_phenotype"
] = _r43_normalize_cluster(
    r43_phenotype[
        "mapped_clinical_cluster_7feature"
    ]
)


print("\nCanonical phenotype counts")
print(
    r43_phenotype[
        "canonical_phenotype"
    ].value_counts(
        dropna=False
    )
)

print("\n7-feature phenotype counts")
print(
    r43_phenotype[
        "seven_feature_phenotype"
    ].value_counts(
        dropna=False
    )
)


r43_phenotype = r43_phenotype.loc[
    r43_phenotype[
        "canonical_phenotype"
    ].isin(
        R43_PHENOTYPE_ORDER
    )
    &
    r43_phenotype[
        "seven_feature_phenotype"
    ].isin(
        R43_PHENOTYPE_ORDER
    )
].copy()


if len(r43_phenotype) != 832:
    raise ValueError(
        f"Only {len(r43_phenotype)}/832 participants had "
        "valid phenotype pairs."
    )


r43_accuracy = accuracy_score(
    r43_phenotype[
        "canonical_phenotype"
    ],
    r43_phenotype[
        "seven_feature_phenotype"
    ],
)

r43_ari = adjusted_rand_score(
    r43_phenotype[
        "canonical_phenotype"
    ],
    r43_phenotype[
        "seven_feature_phenotype"
    ],
)

r43_nmi = normalized_mutual_info_score(
    r43_phenotype[
        "canonical_phenotype"
    ],
    r43_phenotype[
        "seven_feature_phenotype"
    ],
)


r43_counts = pd.crosstab(
    r43_phenotype[
        "canonical_phenotype"
    ],
    r43_phenotype[
        "seven_feature_phenotype"
    ],
).reindex(
    index=R43_PHENOTYPE_ORDER,
    columns=R43_PHENOTYPE_ORDER,
    fill_value=0,
)


r43_row_percent = (
    r43_counts
    .div(
        r43_counts
        .sum(axis=1)
        .replace(
            0,
            np.nan,
        ),
        axis=0,
    )
    * 100
)


r43_phenotype_summary = pd.DataFrame([{
    "comparison":
        "Canonical 8-feature vs 7-feature without TIR",

    "n":
        len(r43_phenotype),

    "exact_agreement":
        r43_accuracy,

    "ARI":
        r43_ari,

    "NMI":
        r43_nmi,
}])


print("\nPhenotype agreement")
display(
    r43_phenotype_summary.round(4)
)

print("\nPhenotype confusion counts")
display(
    r43_counts
)

print("\nPhenotype confusion row percentages")
display(
    r43_row_percent.round(1)
)


# ============================================================
# 8. Output directories
# ============================================================
R43_BASE = Path(
    "/CGM_PROJECT"
)

R43_OUTPUT_DIR = (
    R43_BASE
    / "results_ref_query_pipeline_v2"
    / "reviewer_4_3_TIR_ablation"
    / "CMC_projection"
)

R43_FIGURE_DIR = (
    R43_OUTPUT_DIR
    / "figures"
)

R43_TABLE_DIR = (
    R43_OUTPUT_DIR
    / "tables"
)

R43_FIGURE_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

R43_TABLE_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


# ============================================================
# 9. Publication settings
# ============================================================
sns.set_theme(
    style="white",
    context="paper",
)

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "text.usetex": False,
})


# ============================================================
# 10. Integrated figure
# ============================================================
r43_figure, r43_axes = plt.subplots(
    1,
    3,
    figsize=(
        17.0,
        5.3,
    ),
    gridspec_kw={
        "width_ratios": [
            1.0,
            1.0,
            1.15,
        ]
    },
)


# ------------------------------------------------------------
# Panel A: pseudotime concordance
# ------------------------------------------------------------
r43_ax = r43_axes[0]

r43_ax.scatter(
    r43_pt["canonical_norm"],
    r43_pt["seven_feature_norm"],
    s=14,
    alpha=0.45,
    color="#0072B2",
    edgecolors="none",
    rasterized=True,
)

r43_ax.plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    linewidth=1.0,
    color="black",
    label="Identity line",
)


r43_slope, r43_intercept = np.polyfit(
    r43_pt["canonical_norm"],
    r43_pt["seven_feature_norm"],
    1,
)

r43_x_line = np.linspace(
    0,
    1,
    200,
)

r43_ax.plot(
    r43_x_line,
    r43_intercept
    + r43_slope * r43_x_line,
    linewidth=1.8,
    color="#D55E00",
    label="Linear fit",
)


r43_ax.text(
    0.04,
    0.96,
    (
        f"n={len(r43_pt)}\n"
        f"Spearman ρ={r43_spearman:.3f}\n"
        f"Pearson r={r43_pearson:.3f}\n"
        "Both P<0.001"
    ),
    transform=r43_ax.transAxes,
    ha="left",
    va="top",
    fontsize=10,
    bbox={
        "boxstyle": "round,pad=0.3",
        "facecolor": "white",
        "edgecolor": "0.75",
        "alpha": 0.90,
    },
)

r43_ax.set_xlim(
    -0.03,
    1.03,
)

r43_ax.set_ylim(
    -0.03,
    1.03,
)

r43_ax.set_aspect(
    "equal",
    adjustable="box",
)

r43_ax.set_xlabel(
    "Canonical 8-feature pseudotime\n(normalized)"
)

r43_ax.set_ylabel(
    "7-feature pseudotime without TIR\n(normalized)"
)

r43_ax.set_title(
    "A  Pseudotime concordance",
    loc="left",
    fontweight="bold",
)

r43_ax.legend(
    frameon=False,
    fontsize=8,
    loc="lower right",
)


# ------------------------------------------------------------
# Panel B: Bland-Altman plot
# ------------------------------------------------------------
r43_ax = r43_axes[1]

r43_ax.scatter(
    r43_pt["mean_normalized_pt"],
    r43_pt["delta_normalized_pt"],
    s=14,
    alpha=0.45,
    color="#009E73",
    edgecolors="none",
    rasterized=True,
)

r43_ax.axhline(
    r43_mean_diff,
    color="#D55E00",
    linewidth=1.5,
    label="Mean difference",
)

r43_ax.axhline(
    r43_lower_loa,
    color="black",
    linewidth=1.0,
    linestyle="--",
    label="95% limits of agreement",
)

r43_ax.axhline(
    r43_upper_loa,
    color="black",
    linewidth=1.0,
    linestyle="--",
)

r43_ax.text(
    0.98,
    r43_mean_diff,
    f"Mean={r43_mean_diff:.3f}",
    ha="right",
    va="bottom",
    fontsize=8,
    color="#D55E00",
)

r43_ax.text(
    0.98,
    r43_upper_loa,
    f"Upper={r43_upper_loa:.3f}",
    ha="right",
    va="bottom",
    fontsize=8,
)

r43_ax.text(
    0.98,
    r43_lower_loa,
    f"Lower={r43_lower_loa:.3f}",
    ha="right",
    va="top",
    fontsize=8,
)

r43_ax.set_xlabel(
    "Mean normalized pseudotime"
)

r43_ax.set_ylabel(
    "7-feature − canonical\nnormalized pseudotime"
)

r43_ax.set_title(
    "B  Pseudotime difference",
    loc="left",
    fontweight="bold",
)

r43_ax.legend(
    frameon=False,
    fontsize=8,
    loc="lower left",
)


# ------------------------------------------------------------
# Panel C: phenotype heatmap
# ------------------------------------------------------------
r43_ax = r43_axes[2]

sns.heatmap(
    r43_row_percent,
    annot=True,
    fmt=".1f",
    cmap="Blues",
    vmin=0,
    vmax=100,
    linewidths=0.5,
    linecolor="white",
    square=True,
    cbar_kws={
        "label":
            "Within-canonical phenotype (%)"
    },
    ax=r43_ax,
)

r43_ax.set_xlabel(
    "7-feature mapped phenotype"
)

r43_ax.set_ylabel(
    "Canonical mapped phenotype"
)

r43_ax.set_title(
    (
        "C  Phenotype preservation\n"
        f"Accuracy={r43_accuracy:.3f}; "
        f"ARI={r43_ari:.3f}; "
        f"NMI={r43_nmi:.3f}"
    ),
    loc="left",
    fontweight="bold",
)

r43_ax.tick_params(
    axis="x",
    rotation=90,
)

r43_ax.tick_params(
    axis="y",
    rotation=0,
)


for r43_ax in r43_axes[:2]:
    r43_ax.spines["top"].set_visible(False)
    r43_ax.spines["right"].set_visible(False)


r43_figure.suptitle(
    "External-cohort stability after exclusion of TIR",
    fontsize=15,
    fontweight="bold",
    y=1.03,
)

r43_figure.tight_layout()


# ============================================================
# 11. Save figure
# ============================================================
r43_figure_base = (
    R43_FIGURE_DIR
    / "Reviewer4_3_CMC_TIR_exclusion_stability"
)

cgm_savefig(r43_figure,
    r43_figure_base.with_suffix(".pdf"),
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
)

cgm_savefig(r43_figure,
    r43_figure_base.with_suffix(".tiff"),
    dpi=600,
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
    pil_kwargs={
        "compression": "tiff_lzw"
    },
)

plt.show()
plt.close(
    r43_figure
)


# ============================================================
# 12. Save tables
# ============================================================
r43_pt_summary.to_csv(
    R43_TABLE_DIR
    / "Reviewer4_3_CMC_pseudotime_concordance.csv",
    index=False,
)

r43_pt.to_csv(
    R43_TABLE_DIR
    / "Reviewer4_3_CMC_patient_level_pseudotime.csv",
    index=False,
)

r43_phenotype_summary.to_csv(
    R43_TABLE_DIR
    / "Reviewer4_3_CMC_phenotype_agreement_summary.csv",
    index=False,
)

r43_counts.to_csv(
    R43_TABLE_DIR
    / "Reviewer4_3_CMC_phenotype_confusion_counts.csv",
)

r43_row_percent.to_csv(
    R43_TABLE_DIR
    / "Reviewer4_3_CMC_phenotype_confusion_row_percent.csv",
)

r43_phenotype.to_csv(
    R43_TABLE_DIR
    / "Reviewer4_3_CMC_patient_level_phenotype.csv",
    index=False,
)


print("\n" + "=" * 70)
print("Reviewer 4-3 analysis completed")
print("=" * 70)

print("\nFigure saved:")
print(
    r43_figure_base.with_suffix(".pdf")
)

print("\nPseudotime summary:")
display(
    r43_pt_summary.round(4)
)

print("\nPhenotype summary:")
display(
    r43_phenotype_summary.round(4)
)

# %% SOURCE_BLOCK 322
# ============================================================
# Reviewer 4-3
# COMPLETE CMC PROJECTION TO ILR-TRANSFORMED DDRTree
#
# Required existing object:
#   r43_projected or cmc_output
#
# Final output object:
#   ilr_cmc_output
#
# Generated columns:
#   mapped_Pseudotime_ILR
#   mapped_State_ILR
#   mapped_clinical_cluster_ILR
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.preprocessing import RobustScaler
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import (
    r2_score,
    mean_squared_error,
)

from scipy.stats import (
    pearsonr,
    spearmanr,
)

from pygam import (
    LinearGAM,
    s,
)


# ============================================================
# 1. Paths
# ============================================================
ILR_PROJECT_ROOT = Path(
    "/CGM_PROJECT"
)

ILR_RESULT_ROOT = (
    ILR_PROJECT_ROOT
    / "results_ref_query_pipeline_v2"
)

ILR_SENSITIVITY_DIR = (
    ILR_RESULT_ROOT
    / "reviewer_4_3_compositional_sensitivity"
)

ILR_MODEL_DIR = (
    ILR_SENSITIVITY_DIR
    / "ILR_7feature_DDRTree"
)

ILR_REF_FILE = (
    ILR_SENSITIVITY_DIR
    / "REF_mapped_obs_with_clinical_cluster_ILR.csv"
)

ILR_COORDINATE_FILE = (
    ILR_MODEL_DIR
    / "coordinates"
    / "DDRTree_7features_ILR_coordinates_7671.csv"
)

ILR_ORDERING_FILE = (
    ILR_MODEL_DIR
    / "step3_ordering"
    / "DDRTree_canonical_vs_ILR_ordering_comparison_7671.csv"
)

ILR_CMC_OUTPUT_DIR = (
    ILR_MODEL_DIR
    / "CMC_projection"
)

ILR_CMC_OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

ILR_CMC_OUTPUT_FILE = (
    ILR_CMC_OUTPUT_DIR
    / "CMC_patient_TOTAL_projected_to_ILR_DDRTree.csv"
)

ILR_CMC_SUMMARY_FILE = (
    ILR_CMC_OUTPUT_DIR
    / "CMC_ILR_projection_summary.csv"
)


# ============================================================
# 2. Validate files
# ============================================================
for required_file in [
    ILR_REF_FILE,
    ILR_COORDINATE_FILE,
    ILR_ORDERING_FILE,
]:
    if not required_file.exists():
        raise FileNotFoundError(
            f"Required file was not found: "
            f"{required_file}"
        )


print("All required ILR files were found.")


# ============================================================
# 3. Get current CMC dataset
# ============================================================
if (
    "r43_projected" in globals()
    and isinstance(
        r43_projected,
        pd.DataFrame,
    )
    and len(r43_projected) == 832
):
    ilr_cmc_source = (
        r43_projected.copy()
    )

    print(
        "CMC source: existing r43_projected object"
    )


elif (
    "cmc_output" in globals()
    and isinstance(
        cmc_output,
        pd.DataFrame,
    )
    and len(cmc_output) == 832
):
    ilr_cmc_source = (
        cmc_output.copy()
    )

    print(
        "CMC source: existing cmc_output object"
    )


elif (
    "cmc_output_to_save" in globals()
    and isinstance(
        cmc_output_to_save,
        pd.DataFrame,
    )
    and len(cmc_output_to_save) == 832
):
    ilr_cmc_source = (
        cmc_output_to_save.copy()
    )

    print(
        "CMC source: existing cmc_output_to_save object"
    )


else:
    raise NameError(
        "The 832-row projected CMC object was not found. "
        "Run the successful 7-feature CMC projection cell first."
    )


print(
    "CMC observations:",
    len(ilr_cmc_source)
)


# ============================================================
# 4. Utility functions
# ============================================================
def _ilrproj_normalize_id(series):
    """
    Convert 123, 123.0, and ' 123 ' to the same ID string.
    """
    normalized = (
        series
        .astype("string")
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

    normalized.loc[
        integer_like
    ] = (
        numeric.loc[
            integer_like
        ]
        .round()
        .astype("Int64")
        .astype("string")
    )

    return normalized


def _ilrproj_normalize_cluster(series):
    return (
        series
        .astype("string")
        .str.strip()
        .replace({
            "EHH": "EHHR",
            "EHHR": "EHHR",

            "Stable_euglycemic": "SE",
            "Stable euglycemia": "SE",

            "Euglycemic_high-hyporisk": "EHHR",
            "Euglycemia with high hypoglycemia risk": "EHHR",

            "Mild_hyperglycemic": "MH",
            "Mild hyperglycemia": "MH",

            "Hyperglycemic_high-variability": "HHV",
            "Hyperglycemia with high variability": "HHV",

            "Hyperglycemic_low-variability": "HLV",
            "Hyperglycemia with low variability": "HLV",
        })
    )


def _ilrproj_zero_replace(
    composition,
    delta=0.0001,
):
    """
    Multiplicative zero replacement after closure.

    delta=0.0001 corresponds to 0.01 percentage points,
    identical to the REF ILR preprocessing.
    """
    composition = np.asarray(
        composition,
        dtype=float,
    )

    if (
        not np.isfinite(composition).all()
        or np.any(composition < 0)
    ):
        return np.full(
            3,
            np.nan,
        )

    total = composition.sum()

    if total <= 0:
        return np.full(
            3,
            np.nan,
        )

    closed = (
        composition
        / total
    )

    zero_mask = (
        closed <= 0
    )

    n_zero = int(
        zero_mask.sum()
    )

    if n_zero == 0:
        return closed

    replacement_total = (
        n_zero
        * delta
    )

    if replacement_total >= 1:
        raise ValueError(
            "Zero replacement value is too large."
        )

    nonzero_mask = (
        ~zero_mask
    )

    nonzero_sum = (
        closed[
            nonzero_mask
        ].sum()
    )

    if nonzero_sum <= 0:
        return np.full(
            3,
            np.nan,
        )

    replaced = np.empty_like(
        closed
    )

    replaced[
        zero_mask
    ] = delta

    replaced[
        nonzero_mask
    ] = (
        closed[
            nonzero_mask
        ]
        / nonzero_sum
        * (
            1
            - replacement_total
        )
    )

    return replaced


def _ilrproj_add_ilr(dataframe):
    """
    Component order:
      TIR, TAR, TBR

    ILR1:
      sqrt(1/2) * ln(TAR/TBR)

    ILR2:
      sqrt(2/3) * ln[TIR/sqrt(TAR*TBR)]
    """
    output = dataframe.copy()

    required_composition_columns = [
        "TIR",
        "TAR",
        "TBR",
    ]

    for column in (
        required_composition_columns
    ):
        if column not in output.columns:
            raise KeyError(
                f"CMC column was not found: "
                f"{column}"
            )

        output[column] = pd.to_numeric(
            output[column],
            errors="coerce",
        )


    composition = output[
        required_composition_columns
    ].to_numpy(
        dtype=float
    )


    replaced_composition = np.vstack([
        _ilrproj_zero_replace(
            row,
            delta=0.0001,
        )
        for row in composition
    ])


    tir = (
        replaced_composition[:, 0]
    )

    tar = (
        replaced_composition[:, 1]
    )

    tbr = (
        replaced_composition[:, 2]
    )


    output[
        "range_ILR1_TAR_vs_TBR"
    ] = (
        np.sqrt(1 / 2)
        * np.log(
            tar / tbr
        )
    )


    output[
        "range_ILR2_TIR_vs_out_of_range"
    ] = (
        np.sqrt(2 / 3)
        * np.log(
            tir
            / np.sqrt(
                tar * tbr
            )
        )
    )


    output[
        "TIR_zero_replaced"
    ] = tir * 100

    output[
        "TAR_zero_replaced"
    ] = tar * 100

    output[
        "TBR_zero_replaced"
    ] = tbr * 100


    return output


def _ilrproj_minmax(series):
    values = pd.to_numeric(
        series,
        errors="coerce",
    )

    minimum = values.min()
    maximum = values.max()

    if (
        not np.isfinite(minimum)
        or not np.isfinite(maximum)
        or maximum == minimum
    ):
        raise ValueError(
            "Pseudotime cannot be normalized."
        )

    return (
        values - minimum
    ) / (
        maximum - minimum
    )


# ============================================================
# 5. Load REF ILR data and DDRTree outputs
# ============================================================
ilr_ref = pd.read_csv(
    ILR_REF_FILE
)

ilr_coordinates = pd.read_csv(
    ILR_COORDINATE_FILE
)

ilr_ordering = pd.read_csv(
    ILR_ORDERING_FILE
)


print("\nREF ILR rows:", len(ilr_ref))
print(
    "ILR coordinate rows:",
    len(ilr_coordinates)
)
print(
    "ILR ordering rows:",
    len(ilr_ordering)
)

print("\nILR coordinate columns:")
print(
    ilr_coordinates.columns.tolist()
)

print("\nILR ordering columns:")
print(
    ilr_ordering.columns.tolist()
)


if len(ilr_ref) != 7671:
    raise ValueError(
        f"Expected 7,671 REF rows, "
        f"found {len(ilr_ref)}."
    )

if len(ilr_coordinates) != 7671:
    raise ValueError(
        f"Expected 7,671 coordinate rows, "
        f"found {len(ilr_coordinates)}."
    )

if len(ilr_ordering) != 7671:
    raise ValueError(
        f"Expected 7,671 ordering rows, "
        f"found {len(ilr_ordering)}."
    )


# ============================================================
# 6. Validate actual columns
# ============================================================
ILR_REF_REQUIRED = [
    "id",
    "TITR",
    "HBGI",
    "LBGI",
    "CV",
    "MAGE",
    "range_ILR1_TAR_vs_TBR",
    "range_ILR2_TIR_vs_out_of_range",
    "clinical_cluster",
]

ILR_COORDINATE_REQUIRED = [
    "id",
    "DDR_dim1",
    "DDR_dim2",
]

# These columns are the ILR-model ordering results.
# The file belongs to ILR_7feature_DDRTree, although the
# columns are named generically as "7feature".
ILR_ORDERING_REQUIRED = [
    "id",
    "Pseudotime_7feature",
    "State_7feature",
]

ILR_CMC_REQUIRED = [
    "id",
    "TIR",
    "TAR",
    "TBR",
    "TITR",
    "HBGI",
    "LBGI",
    "CV",
    "MAGE",
]


for dataset_name, dataframe, columns in [
    (
        "REF ILR",
        ilr_ref,
        ILR_REF_REQUIRED,
    ),
    (
        "ILR coordinates",
        ilr_coordinates,
        ILR_COORDINATE_REQUIRED,
    ),
    (
        "ILR ordering",
        ilr_ordering,
        ILR_ORDERING_REQUIRED,
    ),
    (
        "CMC",
        ilr_cmc_source,
        ILR_CMC_REQUIRED,
    ),
]:
    missing_columns = [
        column
        for column in columns
        if column not in dataframe.columns
    ]

    if missing_columns:
        raise KeyError(
            f"{dataset_name} is missing columns: "
            f"{missing_columns}"
        )


# ============================================================
# 7. Normalize IDs
# ============================================================
ilr_ref["_ilrproj_id"] = (
    _ilrproj_normalize_id(
        ilr_ref["id"]
    )
)

ilr_coordinates[
    "_ilrproj_id"
] = _ilrproj_normalize_id(
    ilr_coordinates["id"]
)

ilr_ordering[
    "_ilrproj_id"
] = _ilrproj_normalize_id(
    ilr_ordering["id"]
)

ilr_cmc_source[
    "_ilrproj_id"
] = _ilrproj_normalize_id(
    ilr_cmc_source["id"]
)


for dataset_name, dataframe in [
    ("REF ILR", ilr_ref),
    (
        "ILR coordinates",
        ilr_coordinates,
    ),
    (
        "ILR ordering",
        ilr_ordering,
    ),
    ("CMC", ilr_cmc_source),
]:
    if dataframe[
        "_ilrproj_id"
    ].duplicated().any():
        raise ValueError(
            f"Duplicated normalized IDs in "
            f"{dataset_name}."
        )


# ============================================================
# 8. Prepare ILR coordinate and ordering tables
# ============================================================
ilr_coordinate_keep = (
    ilr_coordinates[
        [
            "_ilrproj_id",
            "DDR_dim1",
            "DDR_dim2",
        ]
    ]
    .copy()
    .rename(
        columns={
            "DDR_dim1":
                "DDR_dim1_ILR",

            "DDR_dim2":
                "DDR_dim2_ILR",
        }
    )
)


ilr_ordering_keep = (
    ilr_ordering[
        [
            "_ilrproj_id",
            "Pseudotime_7feature",
            "State_7feature",
        ]
    ]
    .copy()
    .rename(
        columns={
            "Pseudotime_7feature":
                "Pseudotime_ILR",

            "State_7feature":
                "State_ILR",
        }
    )
)


# ============================================================
# 9. Merge REF ILR features, coordinates and ordering
# ============================================================
ilr_ref_model = (
    ilr_ref
    .merge(
        ilr_coordinate_keep,
        on="_ilrproj_id",
        how="inner",
        validate="one_to_one",
    )
    .merge(
        ilr_ordering_keep,
        on="_ilrproj_id",
        how="inner",
        validate="one_to_one",
    )
)


print(
    "\nMatched REF ILR observations:",
    len(ilr_ref_model)
)


if len(ilr_ref_model) != 7671:
    raise ValueError(
        f"Expected 7,671 matched REF rows, "
        f"found {len(ilr_ref_model)}."
    )


ilr_ref_model[
    "clinical_cluster"
] = _ilrproj_normalize_cluster(
    ilr_ref_model[
        "clinical_cluster"
    ]
)


# ============================================================
# 10. Generate CMC ILR features
# ============================================================
ilr_cmc_with_features = (
    _ilrproj_add_ilr(
        ilr_cmc_source
    )
)


ILR_MODEL_FEATURES = [
    "TITR",
    "HBGI",
    "LBGI",
    "CV",
    "MAGE",
    "range_ILR1_TAR_vs_TBR",
    "range_ILR2_TIR_vs_out_of_range",
]

ILR_LOG1P_FEATURES = [
    "HBGI",
    "LBGI",
    "MAGE",
]


# ============================================================
# 11. Prepare REF and CMC model matrices
# ============================================================
ilr_ref_fit = (
    ilr_ref_model.copy()
)

ilr_cmc_fit = (
    ilr_cmc_with_features.copy()
)


for feature in ILR_MODEL_FEATURES:

    ilr_ref_fit[
        feature
    ] = pd.to_numeric(
        ilr_ref_fit[
            feature
        ],
        errors="coerce",
    )

    ilr_cmc_fit[
        feature
    ] = pd.to_numeric(
        ilr_cmc_fit[
            feature
        ],
        errors="coerce",
    )


for column in [
    "DDR_dim1_ILR",
    "DDR_dim2_ILR",
    "Pseudotime_ILR",
]:
    ilr_ref_fit[
        column
    ] = pd.to_numeric(
        ilr_ref_fit[
            column
        ],
        errors="coerce",
    )


# Same transformation in REF and CMC
for feature in ILR_LOG1P_FEATURES:

    ilr_ref_fit[
        feature
    ] = np.log1p(
        ilr_ref_fit[
            feature
        ].clip(lower=0)
    )

    ilr_cmc_fit[
        feature
    ] = np.log1p(
        ilr_cmc_fit[
            feature
        ].clip(lower=0)
    )


ilr_ref_fit = (
    ilr_ref_fit
    .dropna(
        subset=(
            ILR_MODEL_FEATURES
            + [
                "DDR_dim1_ILR",
                "DDR_dim2_ILR",
                "Pseudotime_ILR",
                "State_ILR",
                "clinical_cluster",
            ]
        )
    )
    .copy()
)


ilr_cmc_fit = (
    ilr_cmc_fit
    .dropna(
        subset=ILR_MODEL_FEATURES
    )
    .copy()
)


print(
    "Complete REF ILR observations:",
    len(ilr_ref_fit)
)

print(
    "Complete CMC ILR observations:",
    len(ilr_cmc_fit)
)


if len(ilr_ref_fit) != 7671:
    raise ValueError(
        f"Expected 7,671 complete REF observations, "
        f"found {len(ilr_ref_fit)}."
    )

if len(ilr_cmc_fit) != 832:
    raise ValueError(
        f"Expected 832 complete CMC observations, "
        f"found {len(ilr_cmc_fit)}."
    )


# ============================================================
# 12. Scale model inputs
# ============================================================
ilr_scaler = RobustScaler()


ilr_X_ref = ilr_scaler.fit_transform(
    ilr_ref_fit[
        ILR_MODEL_FEATURES
    ]
)

ilr_X_cmc = ilr_scaler.transform(
    ilr_cmc_fit[
        ILR_MODEL_FEATURES
    ]
)


# ============================================================
# 13. Fit REF feature-to-DDRTree GAMs
# ============================================================
ilr_terms_dim1 = s(0)

for feature_index in range(
    1,
    len(ILR_MODEL_FEATURES),
):
    ilr_terms_dim1 = (
        ilr_terms_dim1
        + s(feature_index)
    )


# Use an independently constructed term set for dimension 2
ilr_terms_dim2 = s(0)

for feature_index in range(
    1,
    len(ILR_MODEL_FEATURES),
):
    ilr_terms_dim2 = (
        ilr_terms_dim2
        + s(feature_index)
    )


ilr_y_dim1 = (
    ilr_ref_fit[
        "DDR_dim1_ILR"
    ].to_numpy()
)

ilr_y_dim2 = (
    ilr_ref_fit[
        "DDR_dim2_ILR"
    ].to_numpy()
)


ilr_gam_dim1 = LinearGAM(
    ilr_terms_dim1
).fit(
    ilr_X_ref,
    ilr_y_dim1,
)

ilr_gam_dim2 = LinearGAM(
    ilr_terms_dim2
).fit(
    ilr_X_ref,
    ilr_y_dim2,
)


# ============================================================
# 14. REF GAM performance
# ============================================================
ilr_ref_pred_dim1 = (
    ilr_gam_dim1.predict(
        ilr_X_ref
    )
)

ilr_ref_pred_dim2 = (
    ilr_gam_dim2.predict(
        ilr_X_ref
    )
)


ilr_dim1_r = pearsonr(
    ilr_y_dim1,
    ilr_ref_pred_dim1,
).statistic

ilr_dim2_r = pearsonr(
    ilr_y_dim2,
    ilr_ref_pred_dim2,
).statistic


ilr_dim1_r2 = r2_score(
    ilr_y_dim1,
    ilr_ref_pred_dim1,
)

ilr_dim2_r2 = r2_score(
    ilr_y_dim2,
    ilr_ref_pred_dim2,
)


ilr_dim1_rmse = np.sqrt(
    mean_squared_error(
        ilr_y_dim1,
        ilr_ref_pred_dim1,
    )
)

ilr_dim2_rmse = np.sqrt(
    mean_squared_error(
        ilr_y_dim2,
        ilr_ref_pred_dim2,
    )
)


print("\nREF ILR GAM performance")

print(
    "Dimension 1:",
    f"r={ilr_dim1_r:.4f},",
    f"R2={ilr_dim1_r2:.4f},",
    f"RMSE={ilr_dim1_rmse:.4f}",
)

print(
    "Dimension 2:",
    f"r={ilr_dim2_r:.4f},",
    f"R2={ilr_dim2_r2:.4f},",
    f"RMSE={ilr_dim2_rmse:.4f}",
)


# ============================================================
# 15. Predict CMC coordinates
# ============================================================
ilr_cmc_fit[
    "pred_dim1_ILR"
] = ilr_gam_dim1.predict(
    ilr_X_cmc
)

ilr_cmc_fit[
    "pred_dim2_ILR"
] = ilr_gam_dim2.predict(
    ilr_X_cmc
)


# ============================================================
# 16. Snap CMC to nearest REF ILR point
# ============================================================
ilr_ref_coordinates = (
    ilr_ref_fit[
        [
            "DDR_dim1_ILR",
            "DDR_dim2_ILR",
        ]
    ]
    .to_numpy()
)

ilr_cmc_predicted_coordinates = (
    ilr_cmc_fit[
        [
            "pred_dim1_ILR",
            "pred_dim2_ILR",
        ]
    ]
    .to_numpy()
)


ilr_nearest_neighbor = NearestNeighbors(
    n_neighbors=1,
    metric="euclidean",
)

ilr_nearest_neighbor.fit(
    ilr_ref_coordinates
)


ilr_distances, ilr_positions = (
    ilr_nearest_neighbor.kneighbors(
        ilr_cmc_predicted_coordinates
    )
)


ilr_distances = (
    ilr_distances[:, 0]
)

ilr_positions = (
    ilr_positions[:, 0]
)


ilr_cmc_fit[
    "dist_to_ref_ILR"
] = ilr_distances

ilr_cmc_fit[
    "nearest_ref_position_ILR"
] = ilr_positions

ilr_cmc_fit[
    "nearest_ref_id_ILR"
] = (
    ilr_ref_fit.iloc[
        ilr_positions
    ][
        "_ilrproj_id"
    ]
    .to_numpy()
)

ilr_cmc_fit[
    "snap_dim1_ILR"
] = (
    ilr_ref_fit.iloc[
        ilr_positions
    ][
        "DDR_dim1_ILR"
    ]
    .to_numpy()
)

ilr_cmc_fit[
    "snap_dim2_ILR"
] = (
    ilr_ref_fit.iloc[
        ilr_positions
    ][
        "DDR_dim2_ILR"
    ]
    .to_numpy()
)

ilr_cmc_fit[
    "mapped_Pseudotime_ILR"
] = (
    ilr_ref_fit.iloc[
        ilr_positions
    ][
        "Pseudotime_ILR"
    ]
    .to_numpy()
)

ilr_cmc_fit[
    "mapped_State_ILR"
] = (
    ilr_ref_fit.iloc[
        ilr_positions
    ][
        "State_ILR"
    ]
    .to_numpy()
)

ilr_cmc_fit[
    "mapped_clinical_cluster_ILR"
] = (
    ilr_ref_fit.iloc[
        ilr_positions
    ][
        "clinical_cluster"
    ]
    .to_numpy()
)


# ============================================================
# 17. Merge mapping into full CMC table
# ============================================================
ILR_MAPPING_COLUMNS = [
    "_ilrproj_id",

    "pred_dim1_ILR",
    "pred_dim2_ILR",

    "dist_to_ref_ILR",
    "nearest_ref_position_ILR",
    "nearest_ref_id_ILR",

    "snap_dim1_ILR",
    "snap_dim2_ILR",

    "mapped_Pseudotime_ILR",
    "mapped_State_ILR",
    "mapped_clinical_cluster_ILR",
]


# Remove previous mapping columns if the cell is rerun
ilr_cmc_base = (
    ilr_cmc_with_features
    .drop(
        columns=[
            column
            for column in (
                ILR_MAPPING_COLUMNS
            )
            if (
                column != "_ilrproj_id"
                and column
                in ilr_cmc_with_features.columns
            )
        ],
        errors="ignore",
    )
    .copy()
)


ilr_cmc_output = (
    ilr_cmc_base
    .merge(
        ilr_cmc_fit[
            ILR_MAPPING_COLUMNS
        ],
        on="_ilrproj_id",
        how="left",
        validate="one_to_one",
    )
)


n_ilr_mapped = int(
    ilr_cmc_output[
        "mapped_Pseudotime_ILR"
    ]
    .notna()
    .sum()
)


print(
    "\nCMC observations with ILR mapping:",
    n_ilr_mapped,
    "/",
    len(ilr_cmc_output),
)


if n_ilr_mapped != 832:
    raise ValueError(
        f"Only {n_ilr_mapped}/832 CMC participants "
        "received an ILR mapping."
    )


# ============================================================
# 18. Compare pseudotimes
# ============================================================
ilr_comparison_columns = [
    "mapped_Pseudotime_ILR",
]


if (
    "mapped_Pseudotime_canonical"
    in ilr_cmc_output.columns
):
    ilr_comparison_columns.append(
        "mapped_Pseudotime_canonical"
    )


if (
    "mapped_Pseudotime_7feature"
    in ilr_cmc_output.columns
):
    ilr_comparison_columns.append(
        "mapped_Pseudotime_7feature"
    )


ilr_pt_comparison = (
    ilr_cmc_output[
        ilr_comparison_columns
    ]
    .apply(
        pd.to_numeric,
        errors="coerce",
    )
    .replace(
        [np.inf, -np.inf],
        np.nan,
    )
    .dropna()
    .copy()
)


ilr_pt_comparison[
    "ILR_norm"
] = _ilrproj_minmax(
    ilr_pt_comparison[
        "mapped_Pseudotime_ILR"
    ]
)


ilr_projection_summary_values = {
    "n_CMC":
        len(ilr_cmc_output),

    "n_complete_ILR_mapping":
        n_ilr_mapped,

    "REF_GAM_dim1_r":
        ilr_dim1_r,

    "REF_GAM_dim1_R2":
        ilr_dim1_r2,

    "REF_GAM_dim1_RMSE":
        ilr_dim1_rmse,

    "REF_GAM_dim2_r":
        ilr_dim2_r,

    "REF_GAM_dim2_R2":
        ilr_dim2_r2,

    "REF_GAM_dim2_RMSE":
        ilr_dim2_rmse,

    "median_distance_to_REF_ILR":
        ilr_cmc_output[
            "dist_to_ref_ILR"
        ].median(),

    "p95_distance_to_REF_ILR":
        ilr_cmc_output[
            "dist_to_ref_ILR"
        ].quantile(0.95),
}


if (
    "mapped_Pseudotime_canonical"
    in ilr_pt_comparison.columns
):
    ilr_pt_comparison[
        "canonical_norm"
    ] = _ilrproj_minmax(
        ilr_pt_comparison[
            "mapped_Pseudotime_canonical"
        ]
    )

    ilr_vs_canonical_rho, \
    ilr_vs_canonical_rho_p = spearmanr(
        ilr_pt_comparison[
            "canonical_norm"
        ],
        ilr_pt_comparison[
            "ILR_norm"
        ],
    )

    ilr_vs_canonical_r, \
    ilr_vs_canonical_r_p = pearsonr(
        ilr_pt_comparison[
            "canonical_norm"
        ],
        ilr_pt_comparison[
            "ILR_norm"
        ],
    )

    ilr_projection_summary_values.update({
        "spearman_ILR_vs_canonical":
            ilr_vs_canonical_rho,

        "spearman_p_ILR_vs_canonical":
            ilr_vs_canonical_rho_p,

        "pearson_ILR_vs_canonical":
            ilr_vs_canonical_r,

        "pearson_p_ILR_vs_canonical":
            ilr_vs_canonical_r_p,
    })


if (
    "mapped_Pseudotime_7feature"
    in ilr_pt_comparison.columns
):
    ilr_pt_comparison[
        "seven_feature_norm"
    ] = _ilrproj_minmax(
        ilr_pt_comparison[
            "mapped_Pseudotime_7feature"
        ]
    )

    ilr_vs_seven_rho, \
    ilr_vs_seven_p = spearmanr(
        ilr_pt_comparison[
            "seven_feature_norm"
        ],
        ilr_pt_comparison[
            "ILR_norm"
        ],
    )

    ilr_projection_summary_values.update({
        "spearman_ILR_vs_7feature":
            ilr_vs_seven_rho,

        "spearman_p_ILR_vs_7feature":
            ilr_vs_seven_p,
    })


ilr_projection_summary = pd.DataFrame([
    ilr_projection_summary_values
])


print("\nILR projection summary")

display(
    ilr_projection_summary.round(4)
)


# ============================================================
# 19. Phenotype counts
# ============================================================
print("\nILR-mapped phenotype counts")

print(
    ilr_cmc_output[
        "mapped_clinical_cluster_ILR"
    ]
    .value_counts(
        dropna=False
    )
)


# ============================================================
# 20. Save
# ============================================================
ilr_cmc_output_to_save = (
    ilr_cmc_output
    .drop(
        columns=[
            "_ilrproj_id"
        ],
        errors="ignore",
    )
)


ilr_cmc_output_to_save.to_csv(
    ILR_CMC_OUTPUT_FILE,
    index=False,
)

ilr_projection_summary.to_csv(
    ILR_CMC_SUMMARY_FILE,
    index=False,
)


print("\n" + "=" * 70)
print("CMC ILR projection completed successfully")
print("=" * 70)

print("\nOutput file:")
print(
    ILR_CMC_OUTPUT_FILE
)

print("\nSummary file:")
print(
    ILR_CMC_SUMMARY_FILE
)

print("\nGenerated mapping columns:")
print([
    column
    for column
    in ilr_cmc_output_to_save.columns
    if "ILR" in column
])

# %% SOURCE_BLOCK 323
# ============================================================
# Reviewer 4-3
# Figure 5 association stability:
# Canonical 8-feature vs 7-feature without TIR vs ILR
#
# Required object:
#   ilr_cmc_output_to_save
#
# Output:
#   1) 3 × 6 Figure 5-style sensitivity figure
#   2) association statistics table
#   3) cross-model coefficient concordance table
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import spearmanr, pearsonr
from statsmodels.nonparametric.smoothers_lowess import lowess
from statsmodels.stats.multitest import multipletests


# ============================================================
# 01. Output directory
# ============================================================

F53_OUTPUT_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "reviewer_4_3_compositional_sensitivity/"
    "Figure5_three_model_sensitivity"
)

F53_OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


# ============================================================
# 02. Select completed CMC dataframe
# ============================================================

if "ilr_cmc_output_to_save" not in globals():
    raise NameError(
        "ilr_cmc_output_to_save was not found. "
        "Run the completed CMC ILR projection cell first."
    )

f53_data = ilr_cmc_output_to_save.copy()

print("CMC source: ilr_cmc_output_to_save")
print("CMC observations:", len(f53_data))


# ============================================================
# 03. Required pseudotime columns
# ============================================================

F53_MODELS = [
    {
        "model": "Canonical 8-feature",
        "column": "mapped_Pseudotime_canonical",
        "color": "#D55E00",
    },
    {
        "model": "7-feature without TIR",
        "column": "mapped_Pseudotime_7feature",
        "color": "#0072B2",
    },
    {
        "model": "ILR-transformed composition",
        "column": "mapped_Pseudotime_ILR",
        "color": "#009E73",
    },
]

f53_required_pt_columns = [
    item["column"]
    for item in F53_MODELS
]

f53_missing_pt_columns = [
    column
    for column in f53_required_pt_columns
    if column not in f53_data.columns
]

if f53_missing_pt_columns:
    raise KeyError(
        "Missing pseudotime columns:\n"
        f"{f53_missing_pt_columns}\n\n"
        f"Available columns:\n{f53_data.columns.tolist()}"
    )


# ============================================================
# 04. Clinical variables corresponding to original Figure 5
# ============================================================

F53_CLINICAL_VARIABLES = [
    {
        "column": "HOMA_IR",
        "label": "HOMA-IR",
    },
    {
        "column": "Matsuda",
        "label": "Matsuda index",
    },
    {
        "column": "HOMA_B",
        "label": "HOMA-B",
    },
    {
        "column": "IGI",
        "label": "IGI",
    },
    {
        "column": "DI",
        "label": "DI",
    },
    {
        "column": "CPI",
        "label": "CPI",
    },
]

f53_missing_clinical_columns = [
    item["column"]
    for item in F53_CLINICAL_VARIABLES
    if item["column"] not in f53_data.columns
]

if f53_missing_clinical_columns:
    raise KeyError(
        "Missing Figure 5 clinical variables:\n"
        f"{f53_missing_clinical_columns}\n\n"
        f"Available columns:\n{f53_data.columns.tolist()}"
    )


# ============================================================
# 05. Helper functions
# ============================================================

def f53_normalize_01(values):
    """
    Min-max normalization within each pseudotime model.
    """

    values = pd.to_numeric(
        values,
        errors="coerce",
    )

    minimum = values.min()
    maximum = values.max()

    if (
        pd.isna(minimum)
        or pd.isna(maximum)
        or np.isclose(maximum, minimum)
    ):
        return pd.Series(
            np.nan,
            index=values.index,
        )

    return (
        values - minimum
    ) / (
        maximum - minimum
    )


def f53_format_pvalue(p_value):
    if pd.isna(p_value):
        return "NA"
    if p_value < 0.001:
        return "<0.001"
    return f"={p_value:.3f}"


def f53_safe_spearman(x, y):
    complete = (
        pd.DataFrame({
            "x": pd.to_numeric(x, errors="coerce"),
            "y": pd.to_numeric(y, errors="coerce"),
        })
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
    )

    if (
        len(complete) < 3
        or complete["x"].nunique() < 2
        or complete["y"].nunique() < 2
    ):
        return (
            np.nan,
            np.nan,
            len(complete),
        )

    rho, p_value = spearmanr(
        complete["x"],
        complete["y"],
    )

    return (
        float(rho),
        float(p_value),
        len(complete),
    )


def f53_safe_lowess(x, y, frac=0.35):
    complete = (
        pd.DataFrame({
            "x": pd.to_numeric(x, errors="coerce"),
            "y": pd.to_numeric(y, errors="coerce"),
        })
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
        .sort_values("x")
    )

    if (
        len(complete) < 10
        or complete["x"].nunique() < 5
    ):
        return None

    smooth = lowess(
        endog=complete["y"].to_numpy(),
        exog=complete["x"].to_numpy(),
        frac=frac,
        it=1,
        return_sorted=True,
    )

    return smooth


# ============================================================
# 06. Normalize the three pseudotime measures
# ============================================================

for item in F53_MODELS:
    original_column = item["column"]
    normalized_column = (
        original_column
        + "_norm_Fig5"
    )

    f53_data[normalized_column] = (
        f53_normalize_01(
            f53_data[original_column]
        )
    )

    item["normalized_column"] = normalized_column


print("\nPseudotime ranges after normalization")

for item in F53_MODELS:
    column = item["normalized_column"]

    print(
        item["model"],
        ":",
        f53_data[column].min(),
        "to",
        f53_data[column].max(),
    )


# ============================================================
# 07. Calculate Spearman associations
# ============================================================

f53_stat_rows = []

for model_item in F53_MODELS:
    model_name = model_item["model"]
    pseudotime_column = (
        model_item["normalized_column"]
    )

    for clinical_item in F53_CLINICAL_VARIABLES:
        clinical_column = clinical_item["column"]
        clinical_label = clinical_item["label"]

        rho, p_value, n_complete = (
            f53_safe_spearman(
                f53_data[pseudotime_column],
                f53_data[clinical_column],
            )
        )

        f53_stat_rows.append({
            "model": model_name,
            "pseudotime_column":
                model_item["column"],
            "clinical_variable":
                clinical_column,
            "clinical_label":
                clinical_label,
            "n": n_complete,
            "spearman_rho": rho,
            "spearman_p": p_value,
        })


f53_statistics = pd.DataFrame(
    f53_stat_rows
)


# ------------------------------------------------------------
# BH-FDR correction within each pseudotime model
# across the six Figure 5 outcomes
# ------------------------------------------------------------

f53_statistics["FDR_q"] = np.nan

for model_name in f53_statistics["model"].unique():
    model_mask = (
        f53_statistics["model"]
        == model_name
    )

    valid_mask = (
        model_mask
        & f53_statistics["spearman_p"].notna()
    )

    if valid_mask.sum() > 0:
        f53_statistics.loc[
            valid_mask,
            "FDR_q",
        ] = multipletests(
            f53_statistics.loc[
                valid_mask,
                "spearman_p",
            ],
            method="fdr_bh",
        )[1]


print("\nFigure 5 association statistics")

display(
    f53_statistics[
        [
            "model",
            "clinical_label",
            "n",
            "spearman_rho",
            "spearman_p",
            "FDR_q",
        ]
    ].round(4)
)


# ============================================================
# 08. Determine common y-axis limits within each variable
# ============================================================

f53_y_limits = {}

for clinical_item in F53_CLINICAL_VARIABLES:
    clinical_column = clinical_item["column"]

    values = (
        pd.to_numeric(
            f53_data[clinical_column],
            errors="coerce",
        )
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
    )

    if len(values) == 0:
        f53_y_limits[clinical_column] = (
            0,
            1,
        )
        continue

    y_min = values.min()
    y_max = values.max()

    y_range = y_max - y_min

    if np.isclose(y_range, 0):
        y_range = max(
            abs(y_max) * 0.10,
            1.0,
        )

    padding = y_range * 0.05

    f53_y_limits[clinical_column] = (
        y_min - padding,
        y_max + padding,
    )


# ============================================================
# 09. Draw 3 × 6 Figure 5-style sensitivity figure
# ============================================================

# 서버에 기본 설치된 Matplotlib 폰트 사용
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


fig, axes = plt.subplots(
    nrows=3,
    ncols=6,
    figsize=(18.0, 9.3),
    sharex=True,
    squeeze=False,
)


for row_index, model_item in enumerate(F53_MODELS):

    model_name = model_item["model"]
    pseudotime_column = (
        model_item["normalized_column"]
    )
    line_color = model_item["color"]

    for column_index, clinical_item in enumerate(
        F53_CLINICAL_VARIABLES
    ):

        ax = axes[
            row_index,
            column_index,
        ]

        clinical_column = (
            clinical_item["column"]
        )
        clinical_label = (
            clinical_item["label"]
        )

        plot_data = (
            f53_data[
                [
                    pseudotime_column,
                    clinical_column,
                ]
            ]
            .rename(
                columns={
                    pseudotime_column: "x",
                    clinical_column: "y",
                }
            )
        )

        plot_data["x"] = pd.to_numeric(
            plot_data["x"],
            errors="coerce",
        )

        plot_data["y"] = pd.to_numeric(
            plot_data["y"],
            errors="coerce",
        )

        plot_data = (
            plot_data
            .replace(
                [np.inf, -np.inf],
                np.nan,
            )
            .dropna()
        )

        # Raw observations
        ax.scatter(
            plot_data["x"],
            plot_data["y"],
            s=8,
            color="black",
            alpha=0.28,
            edgecolors="none",
            rasterized=True,
            zorder=1,
        )

        # LOWESS smooth
        f53_smooth = f53_safe_lowess(
            plot_data["x"],
            plot_data["y"],
            frac=0.35,
        )

        if f53_smooth is not None:
            ax.plot(
                f53_smooth[:, 0],
                f53_smooth[:, 1],
                color=line_color,
                linewidth=2.5,
                zorder=3,
            )

        # Current statistics
        current_stat = (
            f53_statistics.loc[
                (
                    f53_statistics["model"]
                    == model_name
                )
                & (
                    f53_statistics[
                        "clinical_variable"
                    ]
                    == clinical_column
                )
            ]
            .iloc[0]
        )

        rho = current_stat["spearman_rho"]
        q_value = current_stat["FDR_q"]
        n_complete = int(current_stat["n"])

        annotation = (
            f"Spearman ρ={rho:.2f}\n"
            f"FDR q{f53_format_pvalue(q_value)}\n"
            f"n={n_complete}"
        )

        ax.text(
            0.03,
            0.97,
            annotation,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=8.0,
            linespacing=1.25,
        )

        # Same y range across the three models
        ax.set_ylim(
            f53_y_limits[
                clinical_column
            ]
        )

        ax.set_xlim(
            -0.02,
            1.02,
        )

        ax.set_xticks([
            0,
            0.25,
            0.50,
            0.75,
            1.00,
        ])

        if row_index == 0:
            ax.set_title(
                clinical_label,
                fontsize=11,
                fontweight="bold",
                pad=8,
            )

        if row_index == 2:
            ax.set_xlabel(
                "Normalized mapped pseudotime",
                fontsize=9,
            )
        else:
            ax.set_xlabel("")

        if column_index == 0:
            ax.set_ylabel(
                f"{model_name}\n\n{clinical_label}",
                fontsize=9,
            )
        else:
            ax.set_ylabel("")

        ax.tick_params(
            axis="both",
            labelsize=8,
        )

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)


fig.suptitle(
    (
        "Stability of Figure 5 clinical associations "
        "after addressing CGM compositional dependence"
    ),
    fontsize=15,
    fontweight="bold",
    y=1.005,
)

fig.tight_layout(
    h_pad=2.0,
    w_pad=1.5,
)


# ============================================================
# 10. Save figure
# ============================================================

F53_FIGURE_BASE = (
    F53_OUTPUT_DIR
    / "Reviewer4_3_Figure5_three_model_sensitivity"
)

cgm_savefig(fig,
    F53_FIGURE_BASE.with_suffix(".pdf"),
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
)

cgm_savefig(fig,
    F53_FIGURE_BASE.with_suffix(".tiff"),
    dpi=600,
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
    pil_kwargs={
        "compression": "tiff_lzw"
    },
)

cgm_savefig(fig,
    F53_FIGURE_BASE.with_suffix(".png"),
    dpi=300,
    bbox_inches="tight",
    facecolor="white",
    transparent=False,
)

plt.show()
plt.close(fig)


# ============================================================
# 11. Cross-model association concordance
# ============================================================

f53_rho_wide = (
    f53_statistics
    .pivot(
        index="clinical_label",
        columns="model",
        values="spearman_rho",
    )
    .reindex(
        [
            item["label"]
            for item in F53_CLINICAL_VARIABLES
        ]
    )
)


f53_model_concordance_rows = []

f53_model_names = [
    item["model"]
    for item in F53_MODELS
]

for first_index in range(
    len(f53_model_names)
):
    for second_index in range(
        first_index + 1,
        len(f53_model_names),
    ):

        first_model = (
            f53_model_names[first_index]
        )

        second_model = (
            f53_model_names[second_index]
        )

        comparison = (
            f53_rho_wide[
                [
                    first_model,
                    second_model,
                ]
            ]
            .dropna()
        )

        if len(comparison) >= 3:
            rho_concordance, rho_p = spearmanr(
                comparison[first_model],
                comparison[second_model],
            )

            pearson_concordance, pearson_p = pearsonr(
                comparison[first_model],
                comparison[second_model],
            )
        else:
            rho_concordance = np.nan
            rho_p = np.nan
            pearson_concordance = np.nan
            pearson_p = np.nan

        same_direction = (
            np.sign(
                comparison[first_model]
            )
            == np.sign(
                comparison[second_model]
            )
        )

        f53_model_concordance_rows.append({
            "model_1": first_model,
            "model_2": second_model,
            "n_associations": len(comparison),
            "same_direction_n":
                int(same_direction.sum()),
            "same_direction_percent":
                float(
                    same_direction.mean()
                    * 100
                ),
            "rho_profile_spearman":
                rho_concordance,
            "rho_profile_spearman_p":
                rho_p,
            "rho_profile_pearson":
                pearson_concordance,
            "rho_profile_pearson_p":
                pearson_p,
            "mean_absolute_rho_difference":
                float(
                    (
                        comparison[first_model]
                        - comparison[second_model]
                    )
                    .abs()
                    .mean()
                ),
        })


f53_model_concordance = pd.DataFrame(
    f53_model_concordance_rows
)


# ============================================================
# 12. Save tables
# ============================================================

f53_statistics.to_csv(
    F53_OUTPUT_DIR
    / "Figure5_three_model_association_statistics.csv",
    index=False,
)

f53_rho_wide.to_csv(
    F53_OUTPUT_DIR
    / "Figure5_three_model_Spearman_rho_matrix.csv",
)

f53_model_concordance.to_csv(
    F53_OUTPUT_DIR
    / "Figure5_three_model_association_concordance.csv",
    index=False,
)

f53_data[
    [
        "id",
        "mapped_Pseudotime_canonical",
        "mapped_Pseudotime_7feature",
        "mapped_Pseudotime_ILR",
    ]
    + [
        item["normalized_column"]
        for item in F53_MODELS
    ]
].to_csv(
    F53_OUTPUT_DIR
    / "CMC_three_model_normalized_pseudotime.csv",
    index=False,
)


print("\nAssociation coefficient matrix")
display(
    f53_rho_wide.round(3)
)

print("\nCross-model association concordance")
display(
    f53_model_concordance.round(4)
)

print("\n" + "=" * 70)
print("Figure 5 three-model sensitivity analysis completed")
print("=" * 70)

print("\nFigure:")
print(
    F53_FIGURE_BASE.with_suffix(".pdf")
)

print("\nStatistics:")
print(
    F53_OUTPUT_DIR
    / "Figure5_three_model_association_statistics.csv"
)

# %% SOURCE_BLOCK 324
# ============================================================
# Reviewer 4-3
# Branch-specific Figure 5 association stability
#
# Branches:
#   1) SE–EHHR
#   2) SE–MH–HHV
#   3) SE–MH–HLV
#
# IMPORTANT:
# Branch membership is fixed using the CANONICAL mapped
# clinical phenotype so that the same participants are compared
# across the three pseudotime models.
#
# Run this cell AFTER the completed
# Figure5_three_model_sensitivity cell.
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import spearmanr
from statsmodels.nonparametric.smoothers_lowess import lowess
from statsmodels.stats.multitest import multipletests


# ============================================================
# 01. Check required objects
# ============================================================

required_global_objects = [
    "f53_data",
    "F53_MODELS",
    "F53_CLINICAL_VARIABLES",
]

missing_global_objects = [
    object_name
    for object_name in required_global_objects
    if object_name not in globals()
]

if missing_global_objects:
    raise NameError(
        "Run the completed Figure 5 three-model sensitivity "
        "cell first.\n"
        f"Missing objects: {missing_global_objects}"
    )


branch_data = f53_data.copy()


# ============================================================
# 02. Output directory
# ============================================================

F53_BRANCH_OUTPUT_DIR = Path(
    "/CGM_PROJECT/"
    "results_ref_query_pipeline_v2/"
    "reviewer_4_3_compositional_sensitivity/"
    "Figure5_three_model_sensitivity/"
    "branch_specific"
)

F53_BRANCH_OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


# ============================================================
# 03. Utility functions
# ============================================================

def branch_normalize_id(series):

    return (
        series
        .astype(str)
        .str.strip()
        .str.replace(
            r"\.0+$",
            "",
            regex=True,
        )
    )


def branch_normalize_01(values):
    """
    Min-max normalization within a branch.
    """

    numeric_values = pd.to_numeric(
        values,
        errors="coerce",
    )

    minimum = numeric_values.min()
    maximum = numeric_values.max()

    if (
        pd.isna(minimum)
        or pd.isna(maximum)
        or np.isclose(maximum, minimum)
    ):
        return pd.Series(
            np.nan,
            index=numeric_values.index,
        )

    return (
        numeric_values - minimum
    ) / (
        maximum - minimum
    )


def branch_safe_spearman(x, y):

    complete = (
        pd.DataFrame({
            "x": pd.to_numeric(
                x,
                errors="coerce",
            ),
            "y": pd.to_numeric(
                y,
                errors="coerce",
            ),
        })
        .replace(
            [np.inf, -np.inf],
            np.nan,
        )
        .dropna()
    )

    if (
        len(complete) < 3
        or complete["x"].nunique() < 2
        or complete["y"].nunique() < 2
    ):
        return (
            np.nan,
            np.nan,
            len(complete),
        )

    rho, p_value = spearmanr(
        complete["x"],
        complete["y"],
    )

    return (
        float(rho),
        float(p_value),
        len(complete),
    )


def branch_safe_lowess(
    x,
    y,
    frac=0.40,
):

    complete = (
        pd.DataFrame({
            "x": pd.to_numeric(
                x,
                errors="coerce",
            ),
            "y": pd.to_numeric(
                y,
                errors="coerce",
            ),
        })
        .replace(
            [np.inf, -np.inf],
            np.nan,
        )
        .dropna()
        .sort_values("x")
    )

    if (
        len(complete) < 10
        or complete["x"].nunique() < 5
    ):
        return None

    return lowess(
        endog=complete["y"].to_numpy(),
        exog=complete["x"].to_numpy(),
        frac=frac,
        it=1,
        return_sorted=True,
    )


def branch_format_pvalue(p_value):

    if pd.isna(p_value):
        return "NA"

    if p_value < 0.001:
        return "<0.001"

    return f"={p_value:.3f}"


def branch_find_column(
    dataframe,
    candidates,
):

    # Exact match
    for candidate in candidates:
        if candidate in dataframe.columns:
            return candidate

    # Case-insensitive exact match
    lower_column_map = {
        str(column).lower(): column
        for column in dataframe.columns
    }

    for candidate in candidates:
        candidate_lower = candidate.lower()

        if candidate_lower in lower_column_map:
            return lower_column_map[candidate_lower]

    return None


# ============================================================
# 04. Ensure ID column is available
# ============================================================

branch_id_column = branch_find_column(
    branch_data,
    [
        "id",
        "_merge_id",
        "original_id",
        "patient_id",
        "participant_id",
    ],
)

if branch_id_column is None:
    raise KeyError(
        "ID column was not found in f53_data.\n"
        f"Available columns:\n{branch_data.columns.tolist()}"
    )


branch_data["_branch_id"] = branch_normalize_id(
    branch_data[branch_id_column]
)


# ============================================================
# 05. Identify canonical phenotype column
# ============================================================

canonical_phenotype_candidates = [
    "mapped_clinical_cluster_canonical",
    "canonical_mapped_clinical_cluster",
    "mapped_clinical_cluster",
    "clinical_cluster_canonical",
    "plot_cluster2",
]


canonical_phenotype_column = branch_find_column(
    branch_data,
    canonical_phenotype_candidates,
)


# ------------------------------------------------------------
# If canonical phenotype is absent, merge from an existing
# canonical CMC object.
# ------------------------------------------------------------

if canonical_phenotype_column is None:

    canonical_source = None
    canonical_source_name = None
    canonical_source_id_column = None
    canonical_source_cluster_column = None

    possible_canonical_objects = [
        "canonical_cmc",
        "CMC_patient_TOTAL",
        "cmc_canonical",
        "canonical_cmc_output",
    ]

    for object_name in possible_canonical_objects:

        if object_name not in globals():
            continue

        candidate_object = globals()[object_name]

        if not isinstance(
            candidate_object,
            pd.DataFrame,
        ):
            continue

        candidate_id_column = branch_find_column(
            candidate_object,
            [
                "id",
                "_merge_id",
                "original_id",
                "patient_id",
                "participant_id",
            ],
        )

        candidate_cluster_column = branch_find_column(
            candidate_object,
            [
                "mapped_clinical_cluster",
                "mapped_clinical_cluster_canonical",
                "clinical_cluster",
                "plot_cluster2",
                "cluster",
            ],
        )

        if (
            candidate_id_column is not None
            and candidate_cluster_column is not None
        ):
            canonical_source = candidate_object.copy()
            canonical_source_name = object_name
            canonical_source_id_column = candidate_id_column
            canonical_source_cluster_column = (
                candidate_cluster_column
            )
            break


    if canonical_source is None:
        raise KeyError(
            "Canonical mapped phenotype was not found in "
            "f53_data or in an existing canonical CMC object.\n\n"
            "Checked f53_data columns:\n"
            f"{branch_data.columns.tolist()}\n\n"
            "Expected one of these objects:\n"
            f"{possible_canonical_objects}"
        )


    canonical_labels = canonical_source[
        [
            canonical_source_id_column,
            canonical_source_cluster_column,
        ]
    ].copy()

    canonical_labels["_branch_id"] = (
        branch_normalize_id(
            canonical_labels[
                canonical_source_id_column
            ]
        )
    )

    canonical_labels[
        "canonical_phenotype"
    ] = canonical_labels[
        canonical_source_cluster_column
    ]

    canonical_labels = (
        canonical_labels[
            [
                "_branch_id",
                "canonical_phenotype",
            ]
        ]
        .drop_duplicates(
            subset="_branch_id",
            keep="first",
        )
    )

    branch_data = branch_data.merge(
        canonical_labels,
        on="_branch_id",
        how="left",
        validate="many_to_one",
    )

    canonical_phenotype_column = (
        "canonical_phenotype"
    )

    print(
        "Canonical phenotype source:",
        canonical_source_name,
    )

else:

    branch_data[
        "canonical_phenotype"
    ] = branch_data[
        canonical_phenotype_column
    ]

    canonical_phenotype_column = (
        "canonical_phenotype"
    )

    print(
        "Canonical phenotype source: "
        "existing f53_data column"
    )


# ============================================================
# 06. Standardize phenotype labels
# ============================================================

branch_data[
    "canonical_phenotype"
] = (
    branch_data[
        canonical_phenotype_column
    ]
    .astype(str)
    .str.strip()
    .str.upper()
    .replace({
        "EHH": "EHHR",
        "NAN": np.nan,
        "NONE": np.nan,
    })
)


valid_phenotypes = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

invalid_phenotypes = sorted(
    set(
        branch_data[
            "canonical_phenotype"
        ].dropna().unique()
    )
    - set(valid_phenotypes)
)

if invalid_phenotypes:
    print(
        "Warning: unrecognized canonical phenotype labels:",
        invalid_phenotypes,
    )


print("\nCanonical phenotype counts")

print(
    branch_data[
        "canonical_phenotype"
    ]
    .value_counts()
    .reindex(valid_phenotypes)
)


# ============================================================
# 07. Define branches
# ============================================================

F53_BRANCHES = [
    {
        "branch": "SE–EHHR",
        "slug": "SE_EHHR",
        "phenotypes": [
            "SE",
            "EHHR",
        ],
        "description": "Euglycemic branch",
    },
    {
        "branch": "SE–MH–HHV",
        "slug": "SE_MH_HHV",
        "phenotypes": [
            "SE",
            "MH",
            "HHV",
        ],
        "description": "High-variability branch",
    },
    {
        "branch": "SE–MH–HLV",
        "slug": "SE_MH_HLV",
        "phenotypes": [
            "SE",
            "MH",
            "HLV",
        ],
        "description": "Low-variability branch",
    },
]


# ============================================================
# 08. Check pseudotime and clinical columns
# ============================================================

required_pseudotime_columns = [
    model_item["column"]
    for model_item in F53_MODELS
]

missing_pseudotime_columns = [
    column
    for column in required_pseudotime_columns
    if column not in branch_data.columns
]

if missing_pseudotime_columns:
    raise KeyError(
        "Missing pseudotime columns:\n"
        f"{missing_pseudotime_columns}\n\n"
        f"Available columns:\n"
        f"{branch_data.columns.tolist()}"
    )


required_clinical_columns = [
    clinical_item["column"]
    for clinical_item
    in F53_CLINICAL_VARIABLES
]

missing_clinical_columns = [
    column
    for column in required_clinical_columns
    if column not in branch_data.columns
]

if missing_clinical_columns:
    raise KeyError(
        "Missing clinical columns:\n"
        f"{missing_clinical_columns}"
    )


# ============================================================
# 09. Run branch-specific analyses
# ============================================================

all_branch_statistics = []
branch_count_rows = []


plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [
        "DejaVu Sans",
    ],
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


for branch_item in F53_BRANCHES:

    branch_name = branch_item["branch"]
    branch_slug = branch_item["slug"]
    branch_description = (
        branch_item["description"]
    )
    branch_phenotypes = (
        branch_item["phenotypes"]
    )


    # --------------------------------------------------------
    # Select participants according to canonical phenotype
    # --------------------------------------------------------

    current_branch_data = (
        branch_data.loc[
            branch_data[
                "canonical_phenotype"
            ].isin(branch_phenotypes)
        ]
        .copy()
        .reset_index(drop=True)
    )


    if len(current_branch_data) == 0:
        print(
            f"Skipping {branch_name}: no observations"
        )
        continue


    print("\n" + "=" * 70)
    print(
        branch_name,
        f"({branch_description})",
    )
    print("=" * 70)

    print(
        current_branch_data[
            "canonical_phenotype"
        ]
        .value_counts()
        .reindex(branch_phenotypes)
    )


    for phenotype_name in branch_phenotypes:

        phenotype_n = int(
            (
                current_branch_data[
                    "canonical_phenotype"
                ]
                == phenotype_name
            ).sum()
        )

        branch_count_rows.append({
            "branch": branch_name,
            "branch_description":
                branch_description,
            "phenotype": phenotype_name,
            "n": phenotype_n,
        })


    # --------------------------------------------------------
    # Normalize each model's pseudotime within this branch
    # --------------------------------------------------------

    branch_model_columns = {}

    for model_item in F53_MODELS:

        raw_pseudotime_column = (
            model_item["column"]
        )

        branch_normalized_column = (
            raw_pseudotime_column
            + "_norm_"
            + branch_slug
        )

        current_branch_data[
            branch_normalized_column
        ] = branch_normalize_01(
            current_branch_data[
                raw_pseudotime_column
            ]
        )

        branch_model_columns[
            model_item["model"]
        ] = branch_normalized_column


    # --------------------------------------------------------
    # Calculate statistics
    # --------------------------------------------------------

    current_branch_stat_rows = []

    for model_item in F53_MODELS:

        model_name = model_item["model"]

        pseudotime_column = (
            branch_model_columns[
                model_name
            ]
        )

        for clinical_item in (
            F53_CLINICAL_VARIABLES
        ):

            clinical_column = (
                clinical_item["column"]
            )

            clinical_label = (
                clinical_item["label"]
            )

            rho, p_value, n_complete = (
                branch_safe_spearman(
                    current_branch_data[
                        pseudotime_column
                    ],
                    current_branch_data[
                        clinical_column
                    ],
                )
            )

            current_branch_stat_rows.append({
                "branch": branch_name,
                "branch_description":
                    branch_description,
                "branch_phenotypes":
                    ", ".join(
                        branch_phenotypes
                    ),
                "model": model_name,
                "raw_pseudotime_column":
                    model_item["column"],
                "branch_pseudotime_column":
                    pseudotime_column,
                "clinical_variable":
                    clinical_column,
                "clinical_label":
                    clinical_label,
                "n": n_complete,
                "spearman_rho": rho,
                "spearman_p": p_value,
            })


    current_branch_statistics = pd.DataFrame(
        current_branch_stat_rows
    )


    # --------------------------------------------------------
    # BH-FDR correction:
    # six outcomes within each branch × model
    # --------------------------------------------------------

    current_branch_statistics[
        "FDR_q"
    ] = np.nan

    for model_name in (
        current_branch_statistics[
            "model"
        ].unique()
    ):

        model_mask = (
            current_branch_statistics[
                "model"
            ]
            == model_name
        )

        valid_mask = (
            model_mask
            & current_branch_statistics[
                "spearman_p"
            ].notna()
        )

        if valid_mask.sum() > 0:

            current_branch_statistics.loc[
                valid_mask,
                "FDR_q",
            ] = multipletests(
                current_branch_statistics.loc[
                    valid_mask,
                    "spearman_p",
                ],
                method="fdr_bh",
            )[1]


    all_branch_statistics.append(
        current_branch_statistics
    )


    # --------------------------------------------------------
    # Determine common y-axis ranges within this branch
    # --------------------------------------------------------

    branch_y_limits = {}

    for clinical_item in (
        F53_CLINICAL_VARIABLES
    ):

        clinical_column = (
            clinical_item["column"]
        )

        values = (
            pd.to_numeric(
                current_branch_data[
                    clinical_column
                ],
                errors="coerce",
            )
            .replace(
                [np.inf, -np.inf],
                np.nan,
            )
            .dropna()
        )

        if len(values) == 0:

            branch_y_limits[
                clinical_column
            ] = (
                0,
                1,
            )

            continue


        y_min = values.min()
        y_max = values.max()
        y_range = y_max - y_min

        if np.isclose(
            y_range,
            0,
        ):
            y_range = max(
                abs(y_max) * 0.10,
                1.0,
            )

        padding = y_range * 0.05

        branch_y_limits[
            clinical_column
        ] = (
            y_min - padding,
            y_max + padding,
        )


    # --------------------------------------------------------
    # Draw 3 × 6 figure
    # --------------------------------------------------------

    figure, axes = plt.subplots(
        nrows=3,
        ncols=6,
        figsize=(
            18.0,
            9.3,
        ),
        sharex=True,
        squeeze=False,
    )


    for row_index, model_item in enumerate(
        F53_MODELS
    ):

        model_name = model_item["model"]
        line_color = model_item["color"]

        pseudotime_column = (
            branch_model_columns[
                model_name
            ]
        )


        for column_index, clinical_item in enumerate(
            F53_CLINICAL_VARIABLES
        ):

            axis = axes[
                row_index,
                column_index,
            ]

            clinical_column = (
                clinical_item["column"]
            )

            clinical_label = (
                clinical_item["label"]
            )


            plot_data = (
                current_branch_data[
                    [
                        pseudotime_column,
                        clinical_column,
                    ]
                ]
                .rename(
                    columns={
                        pseudotime_column:
                            "x",
                        clinical_column:
                            "y",
                    }
                )
            )

            plot_data["x"] = pd.to_numeric(
                plot_data["x"],
                errors="coerce",
            )

            plot_data["y"] = pd.to_numeric(
                plot_data["y"],
                errors="coerce",
            )

            plot_data = (
                plot_data
                .replace(
                    [np.inf, -np.inf],
                    np.nan,
                )
                .dropna()
            )


            # Raw observations
            axis.scatter(
                plot_data["x"],
                plot_data["y"],
                s=9,
                color="black",
                alpha=0.30,
                edgecolors="none",
                rasterized=True,
                zorder=1,
            )


            # LOWESS curve
            smooth = branch_safe_lowess(
                plot_data["x"],
                plot_data["y"],
                frac=0.40,
            )

            if smooth is not None:

                axis.plot(
                    smooth[:, 0],
                    smooth[:, 1],
                    color=line_color,
                    linewidth=2.5,
                    zorder=3,
                )


            current_stat = (
                current_branch_statistics.loc[
                    (
                        current_branch_statistics[
                            "model"
                        ]
                        == model_name
                    )
                    &
                    (
                        current_branch_statistics[
                            "clinical_variable"
                        ]
                        == clinical_column
                    )
                ]
                .iloc[0]
            )


            rho = current_stat[
                "spearman_rho"
            ]

            q_value = current_stat[
                "FDR_q"
            ]

            n_complete = int(
                current_stat["n"]
            )


            if pd.isna(rho):
                rho_text = "NA"
            else:
                rho_text = f"{rho:.2f}"


            annotation = (
                f"Spearman ρ={rho_text}\n"
                f"FDR q"
                f"{branch_format_pvalue(q_value)}\n"
                f"n={n_complete}"
            )


            axis.text(
                0.03,
                0.97,
                annotation,
                transform=axis.transAxes,
                ha="left",
                va="top",
                fontsize=8.0,
                linespacing=1.25,
            )


            axis.set_ylim(
                branch_y_limits[
                    clinical_column
                ]
            )

            axis.set_xlim(
                -0.02,
                1.02,
            )

            axis.set_xticks([
                0,
                0.25,
                0.50,
                0.75,
                1.00,
            ])


            if row_index == 0:

                axis.set_title(
                    clinical_label,
                    fontsize=11,
                    fontweight="bold",
                    pad=8,
                )


            if row_index == 2:

                axis.set_xlabel(
                    "Normalized branch pseudotime",
                    fontsize=9,
                )

            else:

                axis.set_xlabel("")


            if column_index == 0:

                axis.set_ylabel(
                    f"{model_name}\n\n"
                    f"{clinical_label}",
                    fontsize=9,
                )

            else:

                axis.set_ylabel("")


            axis.tick_params(
                axis="both",
                labelsize=8,
            )

            axis.spines[
                "top"
            ].set_visible(False)

            axis.spines[
                "right"
            ].set_visible(False)


    figure.suptitle(
        (
            f"{branch_description}: "
            f"{branch_name} phenotype-defined branch\n"
            "Stability of Figure 5 clinical associations "
            "across compositional specifications"
        ),
        fontsize=15,
        fontweight="bold",
        y=1.02,
    )


    figure.tight_layout(
        h_pad=2.0,
        w_pad=1.5,
    )


    # --------------------------------------------------------
    # Save branch figure
    # --------------------------------------------------------

    branch_figure_base = (
        F53_BRANCH_OUTPUT_DIR
        / (
            "Reviewer4_3_Figure5_"
            + branch_slug
            + "_three_model_sensitivity"
        )
    )


    cgm_savefig(figure,
        branch_figure_base.with_suffix(
            ".pdf"
        ),
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(figure,
        branch_figure_base.with_suffix(
            ".png"
        ),
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(figure,
        branch_figure_base.with_suffix(
            ".tiff"
        ),
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        pil_kwargs={
            "compression": "tiff_lzw",
        },
    )


    plt.show()
    plt.close(figure)


    # Save branch-specific participant data
    branch_export_columns = [
        branch_id_column,
        "canonical_phenotype",
    ]

    for model_item in F53_MODELS:

        branch_export_columns.extend([
            model_item["column"],
            branch_model_columns[
                model_item["model"]
            ],
        ])

    branch_export_columns.extend(
        required_clinical_columns
    )

    # Remove duplicated names while preserving order
    branch_export_columns = list(
        dict.fromkeys(
            branch_export_columns
        )
    )

    current_branch_data[
        branch_export_columns
    ].to_csv(
        F53_BRANCH_OUTPUT_DIR
        / (
            "Figure5_"
            + branch_slug
            + "_analysis_data.csv"
        ),
        index=False,
    )


# ============================================================
# 10. Combine and save numerical results
# ============================================================

if len(all_branch_statistics) == 0:
    raise ValueError(
        "No branch-specific analyses were completed."
    )


f53_branch_statistics = pd.concat(
    all_branch_statistics,
    ignore_index=True,
)


f53_branch_counts = pd.DataFrame(
    branch_count_rows
)


f53_branch_statistics.to_csv(
    F53_BRANCH_OUTPUT_DIR
    / "Figure5_branch_specific_association_statistics.csv",
    index=False,
)


f53_branch_counts.to_csv(
    F53_BRANCH_OUTPUT_DIR
    / "Figure5_branch_specific_phenotype_counts.csv",
    index=False,
)


# ============================================================
# 11. Create compact summary table
# ============================================================

f53_branch_summary = (
    f53_branch_statistics[
        [
            "branch",
            "branch_description",
            "model",
            "clinical_label",
            "n",
            "spearman_rho",
            "spearman_p",
            "FDR_q",
        ]
    ]
    .copy()
)


f53_branch_summary.to_csv(
    F53_BRANCH_OUTPUT_DIR
    / "Figure5_branch_specific_summary.csv",
    index=False,
)


print("\n" + "=" * 70)
print("BRANCH-SPECIFIC FIGURE 5 ANALYSIS COMPLETED")
print("=" * 70)


print("\nBranch phenotype counts")

display(
    f53_branch_counts
)


print("\nBranch-specific association statistics")

display(
    f53_branch_summary.round(4)
)


print("\nOutput directory:")
print(F53_BRANCH_OUTPUT_DIR)

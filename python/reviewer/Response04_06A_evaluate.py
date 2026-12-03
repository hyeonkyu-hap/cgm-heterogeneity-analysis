# ============================================================
# Reviewer 4-6
# Step 1) Structural preservation across DDRTree dimensions
#
# Compares DDRTree 1D, 2D, 3D, and 4D using:
#   - Pairwise-distance Spearman correlation
#   - Normalized stress
#   - Trustworthiness
#   - Continuity
#   - kNN retention
#   - Local reconstruction RMSE
#   - 5-fold fixed-embedding decoder RMSE
#
# All metrics use the same participants and evaluation subset.
# ============================================================

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


from scipy.spatial.distance import pdist
from scipy.stats import spearmanr

from sklearn.manifold import trustworthiness
from sklearn.neighbors import (
    NearestNeighbors,
    KNeighborsRegressor,
)
from sklearn.model_selection import KFold


# ============================================================
# 1. Settings
# ============================================================

RANDOM_STATE = 20260910

DIMENSIONS = [
    1,
    2,
    3,
    4,
]

PRIMARY_K = 15

K_VALUES = [
    10,
    15,
    30,
    50,
]

# Preserve the historical X_common row order; the seeded subset uses positions.
parser = argparse.ArgumentParser(description="Response 4-6A structural metrics")
parser.add_argument("ordered_input_csv", type=Path)
parser.add_argument("private_fit_output_dir", type=Path)
parser.add_argument("output_csv", type=Path)
args = parser.parse_args()
analysis_common = pd.read_csv(args.ordered_input_csv)
features = ["TITR", "70_to_180", "above_180", "hbgi", "below_70", "lbgi", "cv_glu", "mage"]
if len(analysis_common) != 7671:
    raise ValueError("Provide the original ordered 7,671-row standardized evaluation input.")
X_common = analysis_common[features].to_numpy()
EVALUATION_N = 2000
DIMENSION_RESULT_DIR = args.private_fit_output_dir

# ============================================================
# 3. Robust ID normalization
# ============================================================

def normalize_id_values(
    values,
):
    normalized = (
        pd.Series(values)
        .astype(str)
        .str.strip()
    )

    numeric_values = pd.to_numeric(
        normalized,
        errors="coerce",
    )

    integer_like = (
        numeric_values.notna()
        & np.isclose(
            numeric_values,
            np.round(
                numeric_values
            ),
        )
    )

    normalized.loc[
        integer_like
    ] = (
        numeric_values.loc[
            integer_like
        ]
        .round()
        .astype("Int64")
        .astype(str)
    )

    return normalized.to_numpy()


# ============================================================
# 4. Validate common input
# ============================================================

X_original = np.asarray(
    X_common,
    dtype=float,
)

if X_original.ndim != 2:
    raise ValueError(
        "X_common must be a two-dimensional matrix."
    )

if X_original.shape[1] != 8:
    raise ValueError(
        f"Expected 8 CGM features, found {X_original.shape[1]}."
    )

if len(analysis_common) != len(X_original):
    raise ValueError(
        "analysis_common and X_common have different row counts."
    )

if "id" not in analysis_common.columns:
    raise KeyError(
        "analysis_common does not contain an id column."
    )

if not np.isfinite(
    X_original
).all():
    raise ValueError(
        "X_common contains non-finite values."
    )


base_id_df = pd.DataFrame({
    "merge_id": normalize_id_values(
        analysis_common["id"]
    ),
    "x_row": np.arange(
        len(analysis_common)
    ),
})


if base_id_df[
    "merge_id"
].duplicated().any():
    raise ValueError(
        "Duplicated IDs were found in analysis_common."
    )


print(
    "Original input:",
    X_original.shape,
)


# ============================================================
# 5. Load and align 1D-4D coordinates
# ============================================================

dimension_embeddings = {}


for n_dimensions in DIMENSIONS:

    coordinate_path = (
        DIMENSION_RESULT_DIR
        / (
            f"DDRTree_{n_dimensions}D"
            "_coordinates.csv"
        )
    )

    if not coordinate_path.exists():
        raise FileNotFoundError(
            f"Coordinate file not found: {coordinate_path}"
        )

    coordinate_df = pd.read_csv(
        coordinate_path
    )

    expected_coordinate_columns = [
        f"DDR_dim{x}"
        for x in range(
            1,
            n_dimensions + 1
        )
    ]

    missing_columns = [
        column
        for column
        in (
            ["id"]
            + expected_coordinate_columns
        )
        if column
        not in coordinate_df.columns
    ]

    if missing_columns:
        raise KeyError(
            f"{n_dimensions}D is missing columns: "
            f"{missing_columns}"
        )

    coordinate_df[
        "merge_id"
    ] = normalize_id_values(
        coordinate_df["id"]
    )

    if coordinate_df[
        "merge_id"
    ].duplicated().any():
        raise ValueError(
            f"Duplicated IDs in {n_dimensions}D coordinates."
        )

    aligned_df = base_id_df.merge(
        coordinate_df[
            [
                "merge_id"
            ]
            + expected_coordinate_columns
        ],
        on="merge_id",
        how="left",
        validate="one_to_one",
    )

    if aligned_df[
        expected_coordinate_columns
    ].isna().any().any():

        n_missing = (
            aligned_df[
                expected_coordinate_columns
            ]
            .isna()
            .any(axis=1)
            .sum()
        )

        raise ValueError(
            f"{n_dimensions}D has "
            f"{n_missing} unmatched participants."
        )

    aligned_df = aligned_df.sort_values(
        "x_row"
    )

    coordinates = (
        aligned_df[
            expected_coordinate_columns
        ]
        .to_numpy(
            dtype=float
        )
    )

    if coordinates.shape != (
        len(X_original),
        n_dimensions,
    ):
        raise ValueError(
            f"Unexpected {n_dimensions}D shape: "
            f"{coordinates.shape}"
        )

    dimension_embeddings[
        n_dimensions
    ] = coordinates

    print(
        f"DDRTree {n_dimensions}D:",
        coordinates.shape,
    )


# ============================================================
# 6. Metric functions
# ============================================================

def calculate_distance_metrics(
    high_dimensional_data,
    low_dimensional_data,
):
    """
    Pairwise-distance Spearman:
        Higher is better.

    Normalized stress:
        Lower is better.

    Low-dimensional distances are optimally rescaled before
    calculating stress because embedding scale is arbitrary.
    """

    high_distances = pdist(
        high_dimensional_data,
        metric="euclidean",
    )

    low_distances = pdist(
        low_dimensional_data,
        metric="euclidean",
    )

    distance_spearman = spearmanr(
        high_distances,
        low_distances,
    ).statistic

    scale_factor = (
        np.dot(
            high_distances,
            low_distances,
        )
        / np.maximum(
            np.dot(
                low_distances,
                low_distances,
            ),
            1e-12,
        )
    )

    rescaled_low_distances = (
        low_distances
        * scale_factor
    )

    normalized_stress = np.sqrt(
        np.sum(
            (
                high_distances
                - rescaled_low_distances
            ) ** 2
        )
        / np.maximum(
            np.sum(
                high_distances ** 2
            ),
            1e-12,
        )
    )

    return (
        float(
            distance_spearman
        ),
        float(
            normalized_stress
        ),
    )


def calculate_knn_retention(
    high_dimensional_data,
    low_dimensional_data,
    n_neighbors,
):
    """
    Proportion of original-space nearest neighbors retained
    in the DDRTree embedding.
    """

    high_model = NearestNeighbors(
        n_neighbors=(
            n_neighbors + 1
        ),
        metric="euclidean",
        n_jobs=-1,
    )

    low_model = NearestNeighbors(
        n_neighbors=(
            n_neighbors + 1
        ),
        metric="euclidean",
        n_jobs=-1,
    )

    high_model.fit(
        high_dimensional_data
    )

    low_model.fit(
        low_dimensional_data
    )

    high_neighbors = (
        high_model.kneighbors(
            high_dimensional_data,
            return_distance=False,
        )[:, 1:]
    )

    low_neighbors = (
        low_model.kneighbors(
            low_dimensional_data,
            return_distance=False,
        )[:, 1:]
    )

    overlap_proportions = np.empty(
        len(high_dimensional_data),
        dtype=float,
    )

    for row_index in range(
        len(high_dimensional_data)
    ):

        overlap_count = len(
            set(
                high_neighbors[
                    row_index
                ]
            ).intersection(
                low_neighbors[
                    row_index
                ]
            )
        )

        overlap_proportions[
            row_index
        ] = (
            overlap_count
            / n_neighbors
        )

    return float(
        overlap_proportions.mean()
    )


def calculate_local_reconstruction_rmse(
    original_data,
    embedding_data,
    n_neighbors,
):
    """
    In-sample local reconstruction.

    The participant itself is excluded. Its original 8D values
    are predicted by the mean of neighboring participants in
    the low-dimensional embedding.
    """

    neighbor_model = NearestNeighbors(
        n_neighbors=(
            n_neighbors + 1
        ),
        metric="euclidean",
        n_jobs=-1,
    )

    neighbor_model.fit(
        embedding_data
    )

    neighbor_indices = (
        neighbor_model.kneighbors(
            embedding_data,
            return_distance=False,
        )[:, 1:]
    )

    reconstructed_data = np.mean(
        original_data[
            neighbor_indices
        ],
        axis=1,
    )

    rmse = np.sqrt(
        np.mean(
            (
                original_data
                - reconstructed_data
            ) ** 2
        )
    )

    return float(
        rmse
    )


def calculate_decoder_cv_rmse(
    original_data,
    embedding_data,
    n_neighbors,
    n_splits=5,
):
    """
    Five-fold CV of a KNN decoder from fixed DDRTree coordinates
    to the original standardized 8D features.

    This evaluates decoder generalization on a fixed embedding.
    It is not a complete refit of DDRTree within each fold.
    """

    cross_validator = KFold(
        n_splits=n_splits,
        shuffle=True,
        random_state=RANDOM_STATE,
    )

    fold_results = []


    for train_indices, test_indices in (
        cross_validator.split(
            embedding_data
        )
    ):

        decoder = KNeighborsRegressor(
            n_neighbors=n_neighbors,
            weights="distance",
            metric="euclidean",
            n_jobs=-1,
        )

        decoder.fit(
            embedding_data[
                train_indices
            ],
            original_data[
                train_indices
            ],
        )

        predicted_data = decoder.predict(
            embedding_data[
                test_indices
            ]
        )

        fold_rmse = np.sqrt(
            np.mean(
                (
                    original_data[
                        test_indices
                    ]
                    - predicted_data
                ) ** 2
            )
        )

        fold_results.append(
            fold_rmse
        )


    return (
        float(
            np.mean(
                fold_results
            )
        ),
        float(
            np.std(
                fold_results,
                ddof=1,
            )
        ),
    )


# ============================================================
# 7. Select identical evaluation participants
# ============================================================

evaluation_rng = np.random.default_rng(
    RANDOM_STATE
)

evaluation_indices = (
    evaluation_rng.choice(
        len(X_original),
        size=EVALUATION_N,
        replace=False,
    )
)

X_evaluation = X_original[
    evaluation_indices
]


print(
    "\nEvaluation participants:",
    EVALUATION_N,
)


# ============================================================
# 8. Calculate dimensionality metrics
# ============================================================

metric_rows = []


for n_dimensions in DIMENSIONS:

    print(
        f"\nCalculating {n_dimensions}D metrics..."
    )

    full_embedding = (
        dimension_embeddings[
            n_dimensions
        ]
    )

    evaluation_embedding = (
        full_embedding[
            evaluation_indices
        ]
    )


    (
        distance_spearman,
        normalized_stress,
    ) = calculate_distance_metrics(
        X_evaluation,
        evaluation_embedding,
    )


    for n_neighbors in K_VALUES:

        trustworthiness_value = (
            trustworthiness(
                X_evaluation,
                evaluation_embedding,
                n_neighbors=n_neighbors,
                metric="euclidean",
            )
        )

        # Continuity is obtained by reversing original and
        # embedded spaces in the trustworthiness calculation.
        continuity_value = (
            trustworthiness(
                evaluation_embedding,
                X_evaluation,
                n_neighbors=n_neighbors,
                metric="euclidean",
            )
        )

        knn_retention_value = (
            calculate_knn_retention(
                X_evaluation,
                evaluation_embedding,
                n_neighbors=n_neighbors,
            )
        )

        local_reconstruction_rmse = (
            calculate_local_reconstruction_rmse(
                X_evaluation,
                evaluation_embedding,
                n_neighbors=n_neighbors,
            )
        )

        (
            decoder_cv_rmse,
            decoder_cv_rmse_sd,
        ) = calculate_decoder_cv_rmse(
            X_evaluation,
            evaluation_embedding,
            n_neighbors=n_neighbors,
            n_splits=5,
        )


        metric_rows.append({
            "dimension": n_dimensions,
            "evaluation_n":
                EVALUATION_N,
            "k": n_neighbors,
            "distance_spearman":
                distance_spearman,
            "normalized_stress":
                normalized_stress,
            "trustworthiness":
                trustworthiness_value,
            "continuity":
                continuity_value,
            "knn_retention":
                knn_retention_value,
            "local_reconstruction_rmse":
                local_reconstruction_rmse,
            "fixed_embedding_decoder_cv_rmse":
                decoder_cv_rmse,
            "fixed_embedding_decoder_cv_rmse_sd":
                decoder_cv_rmse_sd,
        })


dimension_metrics = pd.DataFrame(
    metric_rows
)


metric_output_path = args.output_csv

dimension_metrics.to_csv(
    metric_output_path,
    index=False,
)


print(
    "\nPrimary results at k=15:"
)

primary_results = (
    dimension_metrics.loc[
        dimension_metrics[
            "k"
        ] == PRIMARY_K
    ]
    .sort_values(
        "dimension"
    )
    .reset_index(
        drop=True
    )
)

print(primary_results.to_string(index=False))

print(
    "\nSaved:",
    metric_output_path,
)
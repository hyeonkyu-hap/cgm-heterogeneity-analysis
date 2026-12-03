# Used by manuscript/response entries: TableS04, Response04_07
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# Selected source blocks; executed through RevisionPipeline.
# Block numbers retain source provenance, not execution order across responses.

# %% SOURCE_BLOCK 381
# ============================================================
# 03-1) Diffusion Map implementation
# ============================================================

def compute_diffusion_map(
    X_input,
    n_components=2,
    n_neighbors=30,
    alpha=0.5,
):
    """
    Diffusion Map using:
    1) kNN graph
    2) adaptive local Gaussian kernel
    3) alpha-normalization
    4) symmetric eigendecomposition
    """

    n_samples = X_input.shape[0]

    neighbors = NearestNeighbors(
        n_neighbors=n_neighbors + 1,
        metric="euclidean",
        n_jobs=-1,
    )

    neighbors.fit(X_input)

    distances, indices = (
        neighbors.kneighbors(X_input)
    )

    # Remove self-neighbor
    distances = distances[:, 1:]
    indices = indices[:, 1:]

    local_sigma = np.maximum(
        distances[:, -1],
        1e-12,
    )

    rows = np.repeat(
        np.arange(n_samples),
        n_neighbors,
    )

    cols = indices.reshape(-1)
    dists = distances.reshape(-1)

    sigma_i = np.repeat(
        local_sigma,
        n_neighbors,
    )

    sigma_j = local_sigma[cols]

    weights = np.exp(
        -(
            dists ** 2
        )
        / np.maximum(
            sigma_i * sigma_j,
            1e-12,
        )
    )

    affinity = sparse.csr_matrix(
        (
            weights,
            (rows, cols),
        ),
        shape=(
            n_samples,
            n_samples,
        ),
    )

    # Symmetrize
    affinity = (
        affinity
        + affinity.T
    ) * 0.5

    q = np.asarray(
        affinity.sum(axis=1)
    ).ravel()

    q_alpha = np.power(
        np.maximum(q, 1e-12),
        -alpha,
    )

    Q_alpha = sparse.diags(q_alpha)

    kernel_alpha = (
        Q_alpha
        @ affinity
        @ Q_alpha
    )

    d = np.asarray(
        kernel_alpha.sum(axis=1)
    ).ravel()

    d_inv_sqrt = np.power(
        np.maximum(d, 1e-12),
        -0.5,
    )

    D_inv_sqrt = sparse.diags(
        d_inv_sqrt
    )

    symmetric_operator = (
        D_inv_sqrt
        @ kernel_alpha
        @ D_inv_sqrt
    )

    eigenvalues, eigenvectors = eigsh(
        symmetric_operator,
        k=n_components + 1,
        which="LA",
    )

    order = np.argsort(
        eigenvalues
    )[::-1]

    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    # Convert symmetric eigenvectors to right eigenvectors
    right_eigenvectors = (
        D_inv_sqrt
        @ eigenvectors
    )

    # Exclude trivial first component
    diffusion_coordinates = (
        right_eigenvectors[:, 1:n_components + 1]
        * eigenvalues[1:n_components + 1]
    )

    return (
        diffusion_coordinates,
        eigenvalues,
    )

# %% SOURCE_BLOCK 382
# ============================================================
# 03-2) Fit alternative embeddings using common n=7,671
# ============================================================

# PCA
pca_model = PCA(
    n_components=2,
    random_state=RANDOM_STATE,
)

Y_pca = pca_model.fit_transform(
    X_common
)


# Diffusion Map
Y_diffusion, diffusion_eigenvalues = (
    compute_diffusion_map(
        X_common,
        n_components=2,
        n_neighbors=30,
        alpha=0.5,
    )
)


# Isomap
isomap_model = Isomap(
    n_neighbors=30,
    n_components=2,
    metric="euclidean",
    n_jobs=-1,
)

Y_isomap = isomap_model.fit_transform(
    X_common
)


# UMAP
umap_model = umap.UMAP(
    n_neighbors=30,
    min_dist=0.1,
    n_components=2,
    metric="euclidean",
    random_state=RANDOM_STATE,
    n_jobs=1,
)

Y_umap = umap_model.fit_transform(
    X_common
)


# All methods use exactly the same 7,671 participants
embeddings = {
    "DDRTree": Y_ddrtree,
    "PCA": Y_pca,
    "Diffusion Map": Y_diffusion,
    "Isomap": Y_isomap,
    "UMAP": Y_umap,
}


print("Embedding dimensions:")

for method_name, coordinates in embeddings.items():
    print(
        f"{method_name:15s}",
        coordinates.shape,
    )


# Add coordinates to the common analysis dataframe
for method_name, coordinates in embeddings.items():

    safe_name = (
        method_name
        .lower()
        .replace(" ", "_")
    )

    analysis_common[
        f"{safe_name}_dim1"
    ] = coordinates[:, 0]

    analysis_common[
        f"{safe_name}_dim2"
    ] = coordinates[:, 1]


analysis_common.to_csv(
    TABLEDIR
    / "alternative_embedding_coordinates_common_7671.csv",
    index=False,
)


print(
    "\nPCA explained variance ratio:",
    pca_model.explained_variance_ratio_,
)

print(
    "PCA cumulative explained variance:",
    pca_model
    .explained_variance_ratio_
    .sum(),
)

# %% SOURCE_BLOCK 383
# ============================================================
# 04) Alternative embeddings by clinical phenotype
#     Corrected EHH -> EHHR
# ============================================================

CLUSTER_ORDER = [
    "SE",
    "EHHR",
    "MH",
    "HHV",
    "HLV",
]

# 기존 figure에서 사용했던 색상을 우선 사용
if "cluster2_color_map" in globals():

    CLUSTER_COLORS = {
        cluster: cluster2_color_map.get(
            cluster,
            "#808080",
        )
        for cluster in CLUSTER_ORDER
    }

elif "cluster_color_map" in globals():

    CLUSTER_COLORS = {
        cluster: cluster_color_map.get(
            cluster,
            "#808080",
        )
        for cluster in CLUSTER_ORDER
    }

else:

    # Color-vision-friendly fallback
    CLUSTER_COLORS = dict(CGM_PHENOTYPE_COLORS)


cluster_values = (
    analysis_common[
        "clinical_cluster"
    ]
    .astype(str)
    .to_numpy()
)


print("Cluster counts used in figure:")

for cluster in CLUSTER_ORDER:
    print(
        cluster,
        np.sum(
            cluster_values == cluster
        ),
    )


def format_embedding_axis(
    ax,
    title,
):
    ax.set_title(
        title,
        fontsize=11,
        fontweight="bold",
    )

    ax.set_xlabel("Dimension 1")
    ax.set_ylabel("Dimension 2")

    ax.tick_params(
        axis="both",
        labelsize=8,
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


fig, axes = plt.subplots(
    1,
    5,
    figsize=(18, 4.1),
)


for ax, (
    method_name,
    coordinates,
) in zip(
    axes,
    embeddings.items(),
):

    for cluster in CLUSTER_ORDER:

        mask = (
            cluster_values
            == cluster
        )

        ax.scatter(
            coordinates[mask, 0],
            coordinates[mask, 1],
            s=8,
            color=CLUSTER_COLORS[cluster],
            alpha=0.68,
            edgecolors="none",
            rasterized=True,
            label=(
                f"{cluster} "
                f"(n={mask.sum():,})"
            ),
        )

    format_embedding_axis(
        ax,
        method_name,
    )


handles, labels = (
    axes[-1]
    .get_legend_handles_labels()
)

fig.legend(
    handles,
    labels,
    frameon=False,
    loc="lower center",
    ncol=5,
    bbox_to_anchor=(0.5, -0.03),
    fontsize=9,
)

fig.suptitle(
    "Alternative representations of the eight-dimensional CGM data",
    fontsize=13,
    fontweight="bold",
)

fig.tight_layout(
    rect=[0, 0.09, 1, 0.93]
)

save_figure(
    fig,
    "Reviewer4_Alternative_embeddings_by_phenotype_corrected",
)

plt.show()
plt.close(fig)

# %% SOURCE_BLOCK 384
# ============================================================
# 05-1) Embedding quality metrics
# ============================================================

def knn_retention(
    X_high,
    X_low,
    n_neighbors=15,
):
    high_nn = NearestNeighbors(
        n_neighbors=n_neighbors + 1,
        n_jobs=-1,
    ).fit(X_high)

    low_nn = NearestNeighbors(
        n_neighbors=n_neighbors + 1,
        n_jobs=-1,
    ).fit(X_low)

    high_indices = high_nn.kneighbors(
        return_distance=False
    )[:, 1:]

    low_indices = low_nn.kneighbors(
        return_distance=False
    )[:, 1:]

    retention = []

    for high_row, low_row in zip(
        high_indices,
        low_indices,
    ):

        overlap = len(
            set(high_row)
            & set(low_row)
        )

        retention.append(
            overlap / n_neighbors
        )

    return float(np.mean(retention))


def distance_metrics(
    X_high,
    X_low,
):
    high_dist = pdist(
        X_high,
        metric="euclidean",
    )

    low_dist = pdist(
        X_low,
        metric="euclidean",
    )

    distance_spearman = spearmanr(
        high_dist,
        low_dist,
    ).statistic

    # Optimally rescale low-dimensional distances
    scale_factor = (
        np.dot(high_dist, low_dist)
        / np.maximum(
            np.dot(low_dist, low_dist),
            1e-12,
        )
    )

    low_dist_scaled = (
        low_dist
        * scale_factor
    )

    normalized_stress = np.sqrt(
        np.sum(
            (
                high_dist
                - low_dist_scaled
            ) ** 2
        )
        / np.maximum(
            np.sum(high_dist ** 2),
            1e-12,
        )
    )

    return (
        float(distance_spearman),
        float(normalized_stress),
    )


def leave_self_out_reconstruction_rmse(
    X_original,
    coordinates,
    n_neighbors=15,
):
    """
    In-sample local reconstruction.
    Self-neighbor is excluded explicitly.
    """

    neighbors = NearestNeighbors(
        n_neighbors=n_neighbors + 1,
        n_jobs=-1,
    ).fit(coordinates)

    indices = neighbors.kneighbors(
        coordinates,
        return_distance=False,
    )[:, 1:]

    reconstructed = np.mean(
        X_original[indices],
        axis=1,
    )

    rmse = np.sqrt(
        np.mean(
            (
                X_original
                - reconstructed
            ) ** 2
        )
    )

    return float(rmse)


def cross_validated_reconstruction_rmse(
    X_original,
    coordinates,
    n_neighbors=15,
    n_splits=5,
):
    """
    Five-fold cross-validated reconstruction of the original
    standardized 8D features from the low-dimensional embedding.
    """

    splitter = KFold(
        n_splits=n_splits,
        shuffle=True,
        random_state=RANDOM_STATE,
    )

    fold_rmse = []

    for train_idx, test_idx in splitter.split(
        coordinates
    ):

        model = KNeighborsRegressor(
            n_neighbors=n_neighbors,
            weights="distance",
            n_jobs=-1,
        )

        model.fit(
            coordinates[train_idx],
            X_original[train_idx],
        )

        predicted = model.predict(
            coordinates[test_idx]
        )

        rmse = np.sqrt(
            np.mean(
                (
                    X_original[test_idx]
                    - predicted
                ) ** 2
            )
        )

        fold_rmse.append(rmse)

    return (
        float(np.mean(fold_rmse)),
        float(np.std(fold_rmse, ddof=1)),
    )

# %% SOURCE_BLOCK 385
# ============================================================
# 05-2) Calculate metrics using common n=7,671
# ============================================================

EVALUATION_N = min(
    2000,
    len(X_common),
)

metric_rng = np.random.default_rng(
    RANDOM_STATE
)

evaluation_indices = metric_rng.choice(
    len(X_common),
    size=EVALUATION_N,
    replace=False,
)

X_eval = X_common[
    evaluation_indices
]

K_VALUES = [
    10,
    15,
    30,
    50,
]

metric_results = []


for method_name, coordinates in embeddings.items():

    Y_eval = coordinates[
        evaluation_indices
    ]

    distance_corr, stress = (
        distance_metrics(
            X_eval,
            Y_eval,
        )
    )

    for k in K_VALUES:

        trust = trustworthiness(
            X_eval,
            Y_eval,
            n_neighbors=k,
            metric="euclidean",
        )

        # Reverse-space trustworthiness as continuity
        continuity = trustworthiness(
            Y_eval,
            X_eval,
            n_neighbors=k,
            metric="euclidean",
        )

        retention = knn_retention(
            X_eval,
            Y_eval,
            n_neighbors=k,
        )

        reconstruction_rmse = (
            leave_self_out_reconstruction_rmse(
                X_eval,
                Y_eval,
                n_neighbors=k,
            )
        )

        (
            cv_rmse_mean,
            cv_rmse_sd,
        ) = (
            cross_validated_reconstruction_rmse(
                X_eval,
                Y_eval,
                n_neighbors=k,
                n_splits=5,
            )
        )

        metric_results.append({
            "method": method_name,
            "evaluation_n": EVALUATION_N,
            "k": k,
            "distance_spearman": distance_corr,
            "normalized_stress": stress,
            "trustworthiness": trust,
            "continuity": continuity,
            "knn_retention": retention,
            "reconstruction_rmse": reconstruction_rmse,
            "cv_reconstruction_rmse": cv_rmse_mean,
            "cv_reconstruction_rmse_sd": cv_rmse_sd,
        })


embedding_metrics = pd.DataFrame(
    metric_results
)

embedding_metrics.to_csv(
    TABLEDIR
    / "embedding_quality_metrics_common_7671.csv",
    index=False,
)


display(
    embedding_metrics.loc[
        embedding_metrics["k"] == 15
    ]
    .sort_values(
        "trustworthiness",
        ascending=False,
    )
)

# %% SOURCE_BLOCK 386
# ============================================================
# 05-3) Plot embedding quality metrics
# ============================================================

primary_metrics = (
    embedding_metrics.loc[
        embedding_metrics["k"] == 15
    ]
    .set_index("method")
)

metric_columns = [
    "distance_spearman",
    "trustworthiness",
    "continuity",
    "knn_retention",
    "cv_reconstruction_rmse",
    "normalized_stress",
]

metric_titles = {
    "distance_spearman":
        "Pairwise-distance Spearman",
    "trustworthiness":
        "Trustworthiness",
    "continuity":
        "Continuity",
    "knn_retention":
        "kNN retention",
    "cv_reconstruction_rmse":
        "CV reconstruction RMSE",
    "normalized_stress":
        "Normalized stress",
}

METHOD_COLORS = {
    "DDRTree": "#0072B2",
    "PCA": "#E69F00",
    "Diffusion Map": "#009E73",
    "Isomap": "#CC79A7",
    "UMAP": "#56B4E9",
}

fig, axes = plt.subplots(
    2,
    3,
    figsize=(11, 7),
)

for ax, metric in zip(
    axes.flat,
    metric_columns,
):

    values = primary_metrics[
        metric
    ].reindex(
        embeddings.keys()
    )

    ax.bar(
        values.index,
        values.values,
        color=[
            METHOD_COLORS[x]
            for x in values.index
        ],
        edgecolor="black",
        linewidth=0.4,
    )

    ax.set_title(
        metric_titles[metric],
        fontsize=10,
        fontweight="bold",
    )

    ax.tick_params(
        axis="x",
        rotation=45,
        labelsize=8,
    )

    ax.tick_params(
        axis="y",
        labelsize=8,
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

fig.suptitle(
    "Preservation of the original eight-dimensional structure (k=15)",
    fontsize=12,
    fontweight="bold",
)

fig.tight_layout(
    rect=[0, 0, 1, 0.95]
)

save_figure(
    fig,
    "Reviewer4_Embedding_quality_metrics_k15",
)

plt.show()
plt.close(fig)

# %% SOURCE_BLOCK 387
# ============================================================
# 06-1) Gaussian mixture model selection
#       Original standardized 8D space, n=7,671
# ============================================================

GMM_COMPONENTS = range(
    1,
    11,
)

gmm_model_results = []
gmm_models = {}


for covariance_type in [
    "full",
    "tied",
    "diag",
    "spherical",
]:

    for n_components in GMM_COMPONENTS:

        model = GaussianMixture(
            n_components=n_components,
            covariance_type=covariance_type,
            n_init=10,
            max_iter=1000,
            reg_covar=1e-6,
            random_state=RANDOM_STATE,
        )

        model.fit(
            X_common
        )

        gmm_models[
            (
                covariance_type,
                n_components,
            )
        ] = model

        gmm_model_results.append({
            "covariance_type": covariance_type,
            "n_components": n_components,
            "AIC": model.aic(
                X_common
            ),
            "BIC": model.bic(
                X_common
            ),
            "converged": model.converged_,
            "n_iterations": model.n_iter_,
        })


gmm_selection = pd.DataFrame(
    gmm_model_results
)

gmm_selection.to_csv(
    TABLEDIR
    / "GMM_model_selection_AIC_BIC_common_7671.csv",
    index=False,
)


best_row = (
    gmm_selection
    .sort_values("BIC")
    .iloc[0]
)

BEST_COVARIANCE = (
    best_row[
        "covariance_type"
    ]
)

BEST_COMPONENTS = int(
    best_row[
        "n_components"
    ]
)

best_gmm = gmm_models[
    (
        BEST_COVARIANCE,
        BEST_COMPONENTS,
    )
]

gmm_labels = best_gmm.predict(
    X_common
)

gmm_probabilities = (
    best_gmm.predict_proba(
        X_common
    )
)

analysis_common[
    "GMM_cluster"
] = gmm_labels + 1

analysis_common[
    "GMM_max_probability"
] = gmm_probabilities.max(
    axis=1
)


print(
    "Best covariance:",
    BEST_COVARIANCE,
)

print(
    "Best number of components:",
    BEST_COMPONENTS,
)

print(
    "Best BIC:",
    best_row["BIC"],
)

display(
    gmm_selection
    .sort_values("BIC")
    .head(10)
)

# %% SOURCE_BLOCK 388
# ============================================================
# 06-2) Plot GMM selection
# ============================================================

fig, axes = plt.subplots(
    1,
    2,
    figsize=(10, 4),
)

for covariance_type, group in (
    gmm_selection
    .groupby("covariance_type")
):

    group = group.sort_values(
        "n_components"
    )

    axes[0].plot(
        group["n_components"],
        group["BIC"],
        marker="o",
        linewidth=1.4,
        markersize=4,
        label=covariance_type,
    )

    axes[1].plot(
        group["n_components"],
        group["AIC"],
        marker="o",
        linewidth=1.4,
        markersize=4,
        label=covariance_type,
    )

for ax, title in zip(
    axes,
    ["Bayesian information criterion",
     "Akaike information criterion"],
):

    ax.set_xlabel(
        "Number of GMM components"
    )

    ax.set_ylabel(
        title
    )

    ax.set_title(
        title,
        fontsize=10,
        fontweight="bold",
    )

    ax.set_xticks(
        list(GMM_COMPONENTS)
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axes[1].legend(
    frameon=False,
    title="Covariance",
    fontsize=8,
)

fig.tight_layout()

save_figure(
    fig,
    "Reviewer4_GMM_AIC_BIC",
)

plt.show()
plt.close(fig)

# %% SOURCE_BLOCK 389
# ============================================================
# 06-3) GMM subsampling stability
# ============================================================

N_GMM_REPEATS = 100
SUBSAMPLE_FRACTION = 0.8

reference_labels = best_gmm.predict(
    X_common
)

gmm_stability_results = []


for repeat in range(
    N_GMM_REPEATS
):

    repeat_rng = np.random.default_rng(
        RANDOM_STATE + repeat
    )

    subset_indices = repeat_rng.choice(
        len(X_common),
        size=int(
            len(X_common)
            * SUBSAMPLE_FRACTION
        ),
        replace=False,
    )

    repeated_model = GaussianMixture(
        n_components=BEST_COMPONENTS,
        covariance_type=BEST_COVARIANCE,
        n_init=10,
        max_iter=1000,
        reg_covar=1e-6,
        random_state=(
            RANDOM_STATE + repeat
        ),
    )

    repeated_model.fit(
        X_common[
            subset_indices
        ]
    )

    repeated_labels = (
        repeated_model.predict(
            X_common
        )
    )

    gmm_stability_results.append({
        "repeat": repeat + 1,
        "ARI": adjusted_rand_score(
            reference_labels,
            repeated_labels,
        ),
        "NMI": normalized_mutual_info_score(
            reference_labels,
            repeated_labels,
        ),
        "converged": repeated_model.converged_,
    })


gmm_stability = pd.DataFrame(
    gmm_stability_results
)

gmm_stability.to_csv(
    TABLEDIR
    / "GMM_subsampling_stability_common_7671.csv",
    index=False,
)

display(
    gmm_stability[
        ["ARI", "NMI"]
    ].describe()
)

# %% SOURCE_BLOCK 390
# ============================================================
# 06-4) GMM stability figure
# ============================================================

fig, ax = plt.subplots(
    figsize=(4.5, 4)
)

plot_data = gmm_stability[
    ["ARI", "NMI"]
].melt(
    var_name="Metric",
    value_name="Value",
)

sns.violinplot(
    data=plot_data,
    x="Metric",
    y="Value",
    color="#56B4E9",
    inner=None,
    cut=0,
    ax=ax,
)

sns.boxplot(
    data=plot_data,
    x="Metric",
    y="Value",
    width=0.22,
    color="white",
    showfliers=False,
    ax=ax,
)

ax.set_ylim(0, 1.05)
ax.set_xlabel("")
ax.set_ylabel("Stability")
ax.set_title(
    "GMM subsampling stability",
    fontweight="bold",
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

save_figure(
    fig,
    "Reviewer4_GMM_subsampling_stability",
)

plt.show()
plt.close(fig)

# %% SOURCE_BLOCK 391
# ============================================================
# 07-1) Five-component GMM vs five DDRTree phenotypes
# ============================================================

from sklearn.mixture import GaussianMixture
from sklearn.metrics import (
    adjusted_rand_score,
    normalized_mutual_info_score,
)

GMM5_COMPONENTS = 5

gmm_5 = GaussianMixture(
    n_components=GMM5_COMPONENTS,
    covariance_type="full",
    n_init=30,
    max_iter=2000,
    reg_covar=1e-6,
    random_state=RANDOM_STATE,
)

gmm_5.fit(
    X_common
)

gmm_5_labels = (
    gmm_5.predict(
        X_common
    )
)

gmm_5_probabilities = (
    gmm_5.predict_proba(
        X_common
    )
)

ddrtree_labels = (
    analysis_common[
        "clinical_cluster"
    ]
    .astype(str)
    .to_numpy()
)


ari_gmm5_vs_ddrtree = (
    adjusted_rand_score(
        ddrtree_labels,
        gmm_5_labels,
    )
)

nmi_gmm5_vs_ddrtree = (
    normalized_mutual_info_score(
        ddrtree_labels,
        gmm_5_labels,
    )
)


print(
    "GMM-5 vs DDRTree phenotype"
)

print(
    "ARI:",
    ari_gmm5_vs_ddrtree,
)

print(
    "NMI:",
    nmi_gmm5_vs_ddrtree,
)


analysis_common[
    "GMM5_component"
] = (
    gmm_5_labels + 1
)

analysis_common[
    "GMM5_max_probability"
] = (
    gmm_5_probabilities.max(
        axis=1
    )
)

# %% SOURCE_BLOCK 392
# Raw counts
gmm5_cross_counts = pd.crosstab(
    analysis_common[
        "clinical_cluster"
    ],
    analysis_common[
        "GMM5_component"
    ],
    rownames=[
        "DDRTree phenotype"
    ],
    colnames=[
        "GMM-5 component"
    ],
)

# Within-DDRTree-phenotype proportions
gmm5_cross_row_percent = (
    pd.crosstab(
        analysis_common[
            "clinical_cluster"
        ],
        analysis_common[
            "GMM5_component"
        ],
        normalize="index",
    )
    * 100
)

print("Counts:")
display(gmm5_cross_counts)

print(
    "Percentage within each DDRTree phenotype:"
)

display(
    gmm5_cross_row_percent.round(1)
)

# %% SOURCE_BLOCK 393
# ============================================================
# GMM-5 vs DDRTree phenotype heatmap
# ============================================================

fig, ax = plt.subplots(
    figsize=(6.0, 4.5)
)

sns.heatmap(
    gmm5_cross_row_percent.loc[
        [
            cluster
            for cluster in CLUSTER_ORDER
            if cluster
            in gmm5_cross_row_percent.index
        ]
    ],
    annot=True,
    fmt=".1f",
    cmap="viridis",
    vmin=0,
    vmax=100,
    linewidths=0.5,
    linecolor="white",
    cbar_kws={
        "label":
            "Within-phenotype proportion (%)"
    },
    ax=ax,
)

ax.set_xlabel(
    "Five-component Gaussian mixture model"
)

ax.set_ylabel(
    "DDRTree-derived phenotype"
)

ax.set_title(
    (
        "Agreement between GMM-5 and DDRTree phenotypes\n"
        f"ARI={ari_gmm5_vs_ddrtree:.3f}, "
        f"NMI={nmi_gmm5_vs_ddrtree:.3f}"
    ),
    fontsize=11,
    fontweight="bold",
)

fig.tight_layout()

save_figure(
    fig,
    "Reviewer4_GMM5_vs_DDRTree_heatmap",
)

plt.show()
plt.close(fig)

# %% SOURCE_BLOCK 394
# ============================================================
# 07-2) Subsampling stability of five-component GMM
# ============================================================

N_GMM5_REPEATS = 100
SUBSAMPLE_FRACTION = 0.8

reference_gmm5_labels = (
    gmm_5.predict(
        X_common
    )
)

gmm5_stability_results = []


for repeat in range(
    N_GMM5_REPEATS
):

    repeat_rng = np.random.default_rng(
        RANDOM_STATE + repeat
    )

    subset_indices = repeat_rng.choice(
        len(X_common),
        size=int(
            len(X_common)
            * SUBSAMPLE_FRACTION
        ),
        replace=False,
    )

    repeated_gmm5 = GaussianMixture(
        n_components=5,
        covariance_type="full",
        n_init=10,
        max_iter=2000,
        reg_covar=1e-6,
        random_state=(
            RANDOM_STATE + repeat
        ),
    )

    repeated_gmm5.fit(
        X_common[
            subset_indices
        ]
    )

    # Predict all participants to enable direct comparison
    repeated_labels = (
        repeated_gmm5.predict(
            X_common
        )
    )

    repeat_ari = (
        adjusted_rand_score(
            reference_gmm5_labels,
            repeated_labels,
        )
    )

    repeat_nmi = (
        normalized_mutual_info_score(
            reference_gmm5_labels,
            repeated_labels,
        )
    )

    gmm5_stability_results.append({
        "repeat": repeat + 1,
        "ARI": repeat_ari,
        "NMI": repeat_nmi,
        "converged":
            repeated_gmm5.converged_,
    })


gmm5_stability = pd.DataFrame(
    gmm5_stability_results
)

gmm5_stability.to_csv(
    TABLEDIR
    / "GMM5_subsampling_stability.csv",
    index=False,
)

display(
    gmm5_stability[
        ["ARI", "NMI"]
    ].describe()
)

# %% SOURCE_BLOCK 395
# ============================================================
# GMM-5 stability figure
# ============================================================

gmm5_stability_long = (
    gmm5_stability[
        ["ARI", "NMI"]
    ]
    .melt(
        var_name="Metric",
        value_name="Stability",
    )
)

fig, ax = plt.subplots(
    figsize=(4.5, 4.2)
)

sns.violinplot(
    data=gmm5_stability_long,
    x="Metric",
    y="Stability",
    color="#56B4E9",
    inner=None,
    cut=0,
    ax=ax,
)

sns.boxplot(
    data=gmm5_stability_long,
    x="Metric",
    y="Stability",
    width=0.22,
    color="white",
    showfliers=False,
    ax=ax,
)

ax.set_ylim(0, 1.05)
ax.set_xlabel("")
ax.set_ylabel("Stability")

ax.set_title(
    "Subsampling stability of the five-component GMM",
    fontsize=11,
    fontweight="bold",
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

save_figure(
    fig,
    "Reviewer4_GMM5_subsampling_stability",
)

plt.show()
plt.close(fig)

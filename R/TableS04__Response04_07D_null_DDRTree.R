# Used by manuscript/response entries: Response04_07
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: TableS04__Response04_07D_null_DDRTree.R
# 원본: Code_availability/R/run_null_ddrtree.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# DDRTree null simulations
#
# Null structures:
#   1. Single Gaussian cloud
#   2. Linear gradient
#   3. Two-dimensional nonlinear surface
#   4. Ring
#   5. Five separated clusters
#
# Each null:
#   n = 7,671
#   p = 8
#   DDRTree settings identical to canonical analysis
#   20 independent simulations
#
# orderCells() is not required.
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(DDRTree)
  library(igraph)
  library(data.table)
})

# ------------------------------------------------------------
# 1. User settings
# ------------------------------------------------------------
MODEL_FILE <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "ddrtree_gridsearch/rds/",
  "cds_ncenter_80_gamma_10.rds"
)

CANONICAL_FILE <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "ddrtree_inputs/ddrtree_output.csv"
)

OUTPUT_DIR <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "ddrtree_null_simulation"
)

TABLE_DIR <- file.path(
  OUTPUT_DIR,
  "tables"
)

FIGURE_DIR <- file.path(
  OUTPUT_DIR,
  "figures"
)

MODEL_DIR <- file.path(
  OUTPUT_DIR,
  "representative_models"
)

COORDINATE_DIR <- file.path(
  OUTPUT_DIR,
  "representative_coordinates"
)

dir.create(
  TABLE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  MODEL_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  COORDINATE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

N_REPLICATES <- 20L
BASE_SEED <- 20260911L

N_CENTER <- 80L
PARAM_GAMMA <- 10
MAX_COMPONENTS <- 2L

NULL_TYPES <- c(
  "Gaussian",
  "Linear_gradient",
  "Two_dimensional_surface",
  "Ring",
  "Separated_clusters"
)

# ------------------------------------------------------------
# 2. Load canonical model and restrict to canonical IDs
# ------------------------------------------------------------
cat("Loading canonical model...\n")

canonical_cds <- readRDS(
  MODEL_FILE
)

canonical_table <- fread(
  CANONICAL_FILE
)

if (!"id" %in% colnames(canonical_table)) {
  stop(
    "The canonical output must contain an id column."
  )
}

canonical_ids <- as.character(
  canonical_table$id
)

model_ids <- as.character(
  colnames(exprs(canonical_cds))
)

matched_indices <- match(
  canonical_ids,
  model_ids
)

if (any(is.na(matched_indices))) {
  missing_ids <- canonical_ids[
    is.na(matched_indices)
  ]

  stop(
    paste0(
      "Canonical IDs missing from original CDS: ",
      paste(
        head(missing_ids, 20),
        collapse = ", "
      )
    )
  )
}

observed_matrix <- as.matrix(
  exprs(canonical_cds)[
    ,
    matched_indices,
    drop = FALSE
  ]
)

rownames(observed_matrix) <- rownames(
  exprs(canonical_cds)
)

colnames(observed_matrix) <- canonical_ids

N_SAMPLES <- ncol(observed_matrix)
N_FEATURES <- nrow(observed_matrix)

cat("Matched observations:", N_SAMPLES, "\n")
cat("Features:", N_FEATURES, "\n")
cat("Feature names:\n")
print(rownames(observed_matrix))

if (N_SAMPLES != 7671L) {
  warning(
    paste0(
      "Expected 7,671 observations but obtained ",
      N_SAMPLES,
      "."
    )
  )
}

# ------------------------------------------------------------
# 3. Observed mean, covariance and PCA directions
# ------------------------------------------------------------
observed_by_patient <- t(
  observed_matrix
)

observed_mean <- colMeans(
  observed_by_patient
)

observed_covariance <- cov(
  observed_by_patient
)

covariance_eigen <- eigen(
  observed_covariance,
  symmetric = TRUE
)

eigenvalues <- pmax(
  covariance_eigen$values,
  1e-8
)

eigenvectors <- covariance_eigen$vectors

explained_variance <- (
  eigenvalues /
  sum(eigenvalues)
)

cat("\nObserved covariance eigenvalues:\n")
print(eigenvalues)

cat("\nObserved explained variance fractions:\n")
print(explained_variance)

effective_rank <- exp(
  -sum(
    explained_variance *
      log(
        pmax(
          explained_variance,
          1e-15
        )
      )
  )
)

cat(
  "\nObserved covariance effective rank:",
  effective_rank,
  "\n"
)

# ------------------------------------------------------------
# 4. Utility functions
# ------------------------------------------------------------
safe_standardize <- function(x) {
  x <- as.numeric(x)

  current_sd <- stats::sd(x)

  if (
    !is.finite(current_sd) ||
    current_sd < 1e-12
  ) {
    return(
      rep(
        0,
        length(x)
      )
    )
  }

  as.numeric(
    scale(x)
  )
}


scores_to_feature_space <- function(
  scores,
  tail_scale = 1
) {
  scores <- as.matrix(scores)

  if (ncol(scores) != N_FEATURES) {
    stop(
      "The score matrix has an incorrect number of columns."
    )
  }

  scaled_scores <- matrix(
    0,
    nrow = nrow(scores),
    ncol = ncol(scores)
  )

  for (j in seq_len(N_FEATURES)) {
    multiplier <- sqrt(
      eigenvalues[j]
    )

    if (j > 2L) {
      multiplier <- multiplier * tail_scale
    }

    scaled_scores[, j] <- (
      safe_standardize(
        scores[, j]
      ) *
        multiplier
    )
  }

  simulated_by_patient <- (
    scaled_scores %*%
      t(eigenvectors)
  )

  simulated_by_patient <- sweep(
    simulated_by_patient,
    2,
    observed_mean,
    FUN = "+"
  )

  colnames(simulated_by_patient) <- rownames(
    observed_matrix
  )

  simulated_matrix <- t(
    simulated_by_patient
  )

  rownames(simulated_matrix) <- rownames(
    observed_matrix
  )

  colnames(simulated_matrix) <- paste0(
    "sim_",
    seq_len(N_SAMPLES)
  )

  simulated_matrix
}


simulate_null_matrix <- function(
  null_type,
  seed
) {
  set.seed(seed)

  latent_scores <- matrix(
    rnorm(
      N_SAMPLES * N_FEATURES
    ),
    nrow = N_SAMPLES,
    ncol = N_FEATURES
  )

  tail_scale <- 1

  if (null_type == "Gaussian") {
    # Single multivariate Gaussian cloud with the observed
    # covariance eigenstructure.
    latent_scores <- matrix(
      rnorm(
        N_SAMPLES * N_FEATURES
      ),
      nrow = N_SAMPLES,
      ncol = N_FEATURES
    )

    tail_scale <- 1
  }

  if (null_type == "Linear_gradient") {
    # One continuous latent axis plus relatively small noise
    # in the remaining dimensions.
    latent_t <- runif(
      N_SAMPLES,
      min = -1,
      max = 1
    )

    latent_scores[, 1] <- latent_t

    for (j in 2:N_FEATURES) {
      latent_scores[, j] <- rnorm(
        N_SAMPLES
      )
    }

    tail_scale <- 0.20
  }

  if (null_type == "Two_dimensional_surface") {
    # A continuous warped two-dimensional surface.
    u <- runif(
      N_SAMPLES,
      min = -1,
      max = 1
    )

    v <- runif(
      N_SAMPLES,
      min = -1,
      max = 1
    )

    latent_scores[, 1] <- u
    latent_scores[, 2] <- v

    latent_scores[, 3] <- (
      0.75 * (u^2 - v^2) +
        rnorm(
          N_SAMPLES,
          sd = 0.05
        )
    )

    latent_scores[, 4] <- (
      u * v +
        rnorm(
          N_SAMPLES,
          sd = 0.05
        )
    )

    if (N_FEATURES >= 5L) {
      for (j in 5:N_FEATURES) {
        latent_scores[, j] <- rnorm(
          N_SAMPLES
        )
      }
    }

    tail_scale <- 0.15
  }

  if (null_type == "Ring") {
    # Circular topology without a biological root.
    theta <- runif(
      N_SAMPLES,
      min = 0,
      max = 2 * pi
    )

    radial_noise <- rnorm(
      N_SAMPLES,
      mean = 0,
      sd = 0.08
    )

    radius <- 1 + radial_noise

    latent_scores[, 1] <- (
      radius * cos(theta)
    )

    latent_scores[, 2] <- (
      radius * sin(theta)
    )

    for (j in 3:N_FEATURES) {
      latent_scores[, j] <- rnorm(
        N_SAMPLES
      )
    }

    tail_scale <- 0.10
  }

  if (null_type == "Separated_clusters") {
    # Five disconnected Gaussian clusters.
    cluster_id <- sample(
      1:5,
      size = N_SAMPLES,
      replace = TRUE
    )

    cluster_angles <- seq(
      0,
      2 * pi,
      length.out = 6
    )[1:5]

    center_1 <- 2.8 * cos(
      cluster_angles
    )

    center_2 <- 2.0 * sin(
      cluster_angles
    )

    latent_scores[, 1] <- (
      center_1[cluster_id] +
        rnorm(
          N_SAMPLES,
          sd = 0.30
        )
    )

    latent_scores[, 2] <- (
      center_2[cluster_id] +
        rnorm(
          N_SAMPLES,
          sd = 0.30
        )
    )

    for (j in 3:N_FEATURES) {
      latent_scores[, j] <- rnorm(
        N_SAMPLES
      )
    }

    tail_scale <- 0.15
  }

  scores_to_feature_space(
    scores = latent_scores,
    tail_scale = tail_scale
  )
}


build_cds <- function(simulated_matrix) {
  sample_metadata <- data.frame(
    sample_id = colnames(
      simulated_matrix
    ),
    row.names = colnames(
      simulated_matrix
    ),
    stringsAsFactors = FALSE
  )

  feature_metadata <- data.frame(
    gene_short_name = rownames(
      simulated_matrix
    ),
    row.names = rownames(
      simulated_matrix
    ),
    stringsAsFactors = FALSE
  )

  pd <- new(
    "AnnotatedDataFrame",
    data = sample_metadata
  )

  fd <- new(
    "AnnotatedDataFrame",
    data = feature_metadata
  )

  newCellDataSet(
    as.matrix(
      simulated_matrix
    ),
    phenoData = pd,
    featureData = fd,
    expressionFamily = uninormal()
  )
}


fit_ddrtree <- function(
  simulated_matrix,
  seed
) {
  set.seed(seed)

  cds <- build_cds(
    simulated_matrix
  )

  cds <- reduceDimension(
    cds,
    max_components = MAX_COMPONENTS,
    method = "DDRTree",
    norm_method = "none",
    pseudo_expr = 0,
    auto_param_selection = FALSE,
    scaling = FALSE,
    ncenter = N_CENTER,
    param.gamma = PARAM_GAMMA,
    verbose = FALSE
  )

  cds
}


get_topology_metrics <- function(
  cds,
  null_type,
  replicate,
  seed,
  elapsed_seconds
) {
  graph_object <- minSpanningTree(
    cds
  )

  graph_degree <- igraph::degree(
    graph_object,
    mode = "all"
  )

  n_tips <- sum(
    graph_degree == 1
  )

  n_branch_points <- sum(
    graph_degree > 2
  )

  maximum_degree <- max(
    graph_degree
  )

  coordinate_s <- t(
    reducedDimS(cds)
  )

  coordinate_k <- t(
    reducedDimK(cds)
  )

  # Distance from each observation to its nearest principal node.
  minimum_squared_distance <- rep(
    Inf,
    nrow(coordinate_s)
  )

  for (j in seq_len(nrow(coordinate_k))) {
    current_squared_distance <- rowSums(
      sweep(
        coordinate_s,
        2,
        coordinate_k[j, ],
        FUN = "-"
      )^2
    )

    minimum_squared_distance <- pmin(
      minimum_squared_distance,
      current_squared_distance
    )
  }

  principal_node_rmse <- sqrt(
    mean(
      minimum_squared_distance
    )
  )

  data.frame(
    null_type = null_type,
    replicate = replicate,
    seed = seed,
    n_samples = ncol(exprs(cds)),
    n_features = nrow(exprs(cds)),
    n_principal_nodes = igraph::vcount(
      graph_object
    ),
    n_tree_edges = igraph::ecount(
      graph_object
    ),
    n_tips = n_tips,
    n_branch_points = n_branch_points,
    maximum_degree = maximum_degree,
    has_branch = n_branch_points > 0,
    principal_node_rmse = principal_node_rmse,
    elapsed_seconds = elapsed_seconds,
    stringsAsFactors = FALSE
  )
}


save_coordinates <- function(
  cds,
  filename
) {
  coordinate_table <- data.frame(
    id = colnames(
      exprs(cds)
    ),
    DDR_dim1 = reducedDimS(cds)[1, ],
    DDR_dim2 = reducedDimS(cds)[2, ],
    stringsAsFactors = FALSE
  )

  fwrite(
    coordinate_table,
    filename
  )
}


plot_ddrtree_base <- function(
  cds,
  title_text,
  point_color = "#3B75AF"
) {
  sample_coordinates <- reducedDimS(
    cds
  )

  principal_coordinates <- reducedDimK(
    cds
  )

  graph_object <- minSpanningTree(
    cds
  )

  edge_matrix <- igraph::as_edgelist(
    graph_object,
    names = FALSE
  )

  cgm_base_plot(
    sample_coordinates[1, ],
    sample_coordinates[2, ],
    pch = 16,
    cex = 0.20,
    col = adjustcolor(
      point_color,
      alpha.f = 0.38
    ),
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = title_text
  )

  if (nrow(edge_matrix) > 0L) {
    for (edge_index in seq_len(nrow(edge_matrix))) {
      vertex_1 <- edge_matrix[
        edge_index,
        1
      ]

      vertex_2 <- edge_matrix[
        edge_index,
        2
      ]

      segments(
        principal_coordinates[
          1,
          vertex_1
        ],
        principal_coordinates[
          2,
          vertex_1
        ],
        principal_coordinates[
          1,
          vertex_2
        ],
        principal_coordinates[
          2,
          vertex_2
        ],
        col = "#202020",
        lwd = 1.2
      )
    }
  }

  cgm_base_points(
    principal_coordinates[1, ],
    principal_coordinates[2, ],
    pch = 21,
    cex = 0.45,
    bg = "white",
    col = "#202020",
    lwd = 0.7
  )
}

# ------------------------------------------------------------
# 5. Calculate canonical topology
# ------------------------------------------------------------
canonical_topology <- get_topology_metrics(
  cds = canonical_cds,
  null_type = "Observed_CGM",
  replicate = 0L,
  seed = NA_integer_,
  elapsed_seconds = NA_real_
)

cat("\nObserved CGM topology:\n")
print(canonical_topology)

fwrite(
  canonical_topology,
  file.path(
    TABLE_DIR,
    "observed_CGM_topology.csv"
  )
)

# ------------------------------------------------------------
# 6. Run all null simulations
# ------------------------------------------------------------
all_results <- list()
result_index <- 1L

total_runs <- (
  length(NULL_TYPES) *
    N_REPLICATES
)

current_run <- 0L

cat(
  "\nStarting",
  total_runs,
  "DDRTree null fits...\n"
)

for (null_index in seq_along(NULL_TYPES)) {
  null_type <- NULL_TYPES[
    null_index
  ]

  cat(
    "\n========================================\n"
  )

  cat(
    "Null type:",
    null_type,
    "\n"
  )

  cat(
    "========================================\n"
  )

  for (replicate_index in seq_len(N_REPLICATES)) {
    current_run <- current_run + 1L

    simulation_seed <- (
      BASE_SEED +
        null_index * 10000L +
        replicate_index * 10L
    )

    cat(
      sprintf(
        "[%d/%d] %s replicate %d, seed %d\n",
        current_run,
        total_runs,
        null_type,
        replicate_index,
        simulation_seed
      )
    )

    simulated_matrix <- simulate_null_matrix(
      null_type = null_type,
      seed = simulation_seed
    )

    start_time <- proc.time()[3]

    fitted_cds <- fit_ddrtree(
      simulated_matrix = simulated_matrix,
      seed = simulation_seed + 1L
    )

    elapsed_seconds <- (
      proc.time()[3] -
        start_time
    )

    current_metrics <- get_topology_metrics(
      cds = fitted_cds,
      null_type = null_type,
      replicate = replicate_index,
      seed = simulation_seed,
      elapsed_seconds = elapsed_seconds
    )

    all_results[[result_index]] <- current_metrics
    result_index <- result_index + 1L

    print(
      current_metrics[
        ,
        c(
          "n_tips",
          "n_branch_points",
          "maximum_degree",
          "principal_node_rmse",
          "elapsed_seconds"
        )
      ]
    )

    rm(
      fitted_cds,
      simulated_matrix
    )

    invisible(
      gc()
    )
  }
}

null_results <- rbindlist(
  all_results,
  fill = TRUE
)

fwrite(
  null_results,
  file.path(
    TABLE_DIR,
    "null_simulation_all_replicates.csv"
  )
)

# ------------------------------------------------------------
# 7. Summarize null distributions
# ------------------------------------------------------------
observed_tips <- canonical_topology$n_tips
observed_branches <- canonical_topology$n_branch_points
observed_maximum_degree <- canonical_topology$maximum_degree

null_summary <- null_results[
  ,
  .(
    n_replicates = .N,

    branch_frequency = mean(
      has_branch
    ),

    mean_tips = mean(
      n_tips
    ),

    sd_tips = stats::sd(
      n_tips
    ),

    median_tips = stats::median(
      n_tips
    ),

    minimum_tips = min(
      n_tips
    ),

    maximum_tips = max(
      n_tips
    ),

    mean_branch_points = mean(
      n_branch_points
    ),

    sd_branch_points = stats::sd(
      n_branch_points
    ),

    median_branch_points = stats::median(
      n_branch_points
    ),

    minimum_branch_points = min(
      n_branch_points
    ),

    maximum_branch_points = max(
      n_branch_points
    ),

    mean_maximum_degree = mean(
      maximum_degree
    ),

    mean_principal_node_rmse = mean(
      principal_node_rmse
    ),

    median_elapsed_seconds = stats::median(
      elapsed_seconds
    ),

    empirical_probability_branches_at_least_observed = (
      1 +
        sum(
          n_branch_points >= observed_branches
        )
    ) / (
      .N + 1
    ),

    empirical_probability_tips_at_least_observed = (
      1 +
        sum(
          n_tips >= observed_tips
        )
    ) / (
      .N + 1
    ),

    empirical_probability_degree_at_least_observed = (
      1 +
        sum(
          maximum_degree >= observed_maximum_degree
        )
    ) / (
      .N + 1
    )
  ),
  by = null_type
]

fwrite(
  null_summary,
  file.path(
    TABLE_DIR,
    "null_simulation_summary.csv"
  )
)

cat("\nNull simulation summary:\n")
print(null_summary)

# ------------------------------------------------------------
# 8. Select and refit representative simulations
# ------------------------------------------------------------
representative_information <- list()
representative_models <- list()

for (null_index in seq_along(NULL_TYPES)) {
  null_type <- NULL_TYPES[
    null_index
  ]

  type_results <- null_results[
    null_type == NULL_TYPES[null_index]
  ]

  target_branch_points <- stats::median(
    type_results$n_branch_points
  )

  target_tips <- stats::median(
    type_results$n_tips
  )

  type_results[
    ,
    representative_distance := (
      abs(
        n_branch_points -
          target_branch_points
      ) +
        abs(
          n_tips -
            target_tips
        )
    )
  ]

  setorder(
    type_results,
    representative_distance,
    replicate
  )

  selected_row <- type_results[
    1
  ]

  selected_seed <- selected_row$seed

  cat(
    "\nRefitting representative:",
    null_type,
    "replicate",
    selected_row$replicate,
    "seed",
    selected_seed,
    "\n"
  )

  selected_matrix <- simulate_null_matrix(
    null_type = null_type,
    seed = selected_seed
  )

  selected_cds <- fit_ddrtree(
    simulated_matrix = selected_matrix,
    seed = selected_seed + 1L
  )

  representative_models[[null_type]] <- selected_cds

  representative_information[[null_index]] <- data.frame(
    null_type = null_type,
    replicate = selected_row$replicate,
    seed = selected_seed,
    n_tips = selected_row$n_tips,
    n_branch_points = selected_row$n_branch_points,
    maximum_degree = selected_row$maximum_degree,
    stringsAsFactors = FALSE
  )

  saveRDS(
    selected_cds,
    file.path(
      MODEL_DIR,
      paste0(
        "representative_",
        null_type,
        "_DDRTree.rds"
      )
    )
  )

  save_coordinates(
    selected_cds,
    file.path(
      COORDINATE_DIR,
      paste0(
        "representative_",
        null_type,
        "_coordinates.csv"
      )
    )
  )
}

representative_table <- rbindlist(
  representative_information
)

fwrite(
  representative_table,
  file.path(
    TABLE_DIR,
    "representative_simulations.csv"
  )
)

# ------------------------------------------------------------
# 9. Combined representative figure
# ------------------------------------------------------------
draw_combined_figure <- function() {
  old_parameters <- par(
    no.readonly = TRUE
  )

  on.exit(
    par(
      old_parameters
    )
  )

  par(
    mfrow = c(2, 3),
    mar = c(4.4, 4.4, 3.5, 1.0),
    oma = c(0, 0, 3.0, 0)
  )

  observed_title <- paste0(
    "Observed CGM\n",
    "tips=",
    canonical_topology$n_tips,
    ", branches=",
    canonical_topology$n_branch_points
  )

  plot_ddrtree_base(
    canonical_cds,
    observed_title,
    point_color = "#7A4EAB"
  )

  null_colors <- c(
    Gaussian = "#4C78A8",
    Linear_gradient = "#F58518",
    Two_dimensional_surface = "#54A24B",
    Ring = "#E45756",
    Separated_clusters = "#B279A2"
  )

  for (null_index in seq_along(NULL_TYPES)) {
    null_type <- NULL_TYPES[null_index]
    selected_information <- representative_table[
      null_type == NULL_TYPES[null_index]
    ]

    panel_title <- paste0(
      gsub(
        "_",
        " ",
        null_type
      ),
      "\n",
      "tips=",
      selected_information$n_tips,
      ", branches=",
      selected_information$n_branch_points
    )

    plot_ddrtree_base(
      representative_models[[null_type]],
      panel_title,
      point_color = null_colors[
        null_type
      ]
    )
  }

  cgm_base_mtext(
    "DDRTree fitted to observed and non-tree simulated data",
    outer = TRUE,
    side = 3,
    line = 1,
    cex = 1.4,
    font = 2
  )
}

PDF_FILE <- file.path(
  FIGURE_DIR,
  "DDRTree_null_simulation_representative_examples.pdf"
)

PNG_FILE <- file.path(
  FIGURE_DIR,
  "DDRTree_null_simulation_representative_examples.png"
)

TIFF_FILE <- file.path(
  FIGURE_DIR,
  "DDRTree_null_simulation_representative_examples.tiff"
)

cgm_pdf(
  PDF_FILE,
  width = 15,
  height = 10,
  useDingbats = FALSE
)

draw_combined_figure()
dev.off()

cgm_png(
  PNG_FILE,
  width = 4500,
  height = 3000,
  res = 300
)

draw_combined_figure()
dev.off()

cgm_tiff(
  TIFF_FILE,
  width = 15,
  height = 10,
  units = "in",
  res = 600,
  compression = "lzw"
)

draw_combined_figure()
dev.off()

# Display in an interactive R session if available.
if (interactive()) {
  draw_combined_figure()
}

# ------------------------------------------------------------
# 10. Branch-count distribution figure
# ------------------------------------------------------------
draw_distribution_figure <- function() {
  type_positions <- seq_along(
    NULL_TYPES
  )

  jittered_x <- unlist(
    lapply(
      seq_along(NULL_TYPES),
      function(type_index) {
        number_in_type <- sum(
          null_results$null_type ==
            NULL_TYPES[type_index]
        )

        jitter(
          rep(
            type_index,
            number_in_type
          ),
          amount = 0.10
        )
      }
    )
  )

  ordered_branch_points <- unlist(
    lapply(
      NULL_TYPES,
      function(current_type) {
        null_results[
          null_type == current_type,
          n_branch_points
        ]
      }
    )
  )

  cgm_base_plot(
    jittered_x,
    ordered_branch_points,
    pch = 16,
    cex = 0.8,
    col = adjustcolor(
      "#3B75AF",
      alpha.f = 0.65
    ),
    xaxt = "n",
    xlab = "",
    ylab = "Number of DDRTree branch points",
    main = "Branches generated in non-tree null simulations",
    xlim = c(
      0.5,
      length(NULL_TYPES) + 0.5
    )
  )

  axis(
    1,
    at = type_positions,
    labels = gsub(
      "_",
      "\n",
      NULL_TYPES
    ),
    cex.axis = 0.8
  )

  abline(
    h = observed_branches,
    col = "#D62728",
    lwd = 2,
    lty = 2
  )

  cgm_base_legend(
    "topright",
    legend = paste0(
      "Observed CGM = ",
      observed_branches
    ),
    col = "#D62728",
    lwd = 2,
    lty = 2,
    bty = "n"
  )
}

DISTRIBUTION_PDF <- file.path(
  FIGURE_DIR,
  "DDRTree_null_simulation_branch_distribution.pdf"
)

DISTRIBUTION_PNG <- file.path(
  FIGURE_DIR,
  "DDRTree_null_simulation_branch_distribution.png"
)

DISTRIBUTION_TIFF <- file.path(
  FIGURE_DIR,
  "DDRTree_null_simulation_branch_distribution.tiff"
)

cgm_pdf(
  DISTRIBUTION_PDF,
  width = 10,
  height = 7,
  useDingbats = FALSE
)

draw_distribution_figure()
dev.off()

cgm_png(
  DISTRIBUTION_PNG,
  width = 3000,
  height = 2100,
  res = 300
)

draw_distribution_figure()
dev.off()

cgm_tiff(
  DISTRIBUTION_TIFF,
  width = 10,
  height = 7,
  units = "in",
  res = 600,
  compression = "lzw"
)

draw_distribution_figure()
dev.off()

# ------------------------------------------------------------
# 11. Save analysis metadata
# ------------------------------------------------------------
metadata_lines <- c(
  paste0(
    "R version: ",
    as.character(
      getRversion()
    )
  ),
  paste0(
    "monocle version: ",
    as.character(
      packageVersion(
        "monocle"
      )
    )
  ),
  paste0(
    "DDRTree version: ",
    as.character(
      packageVersion(
        "DDRTree"
      )
    )
  ),
  paste0(
    "igraph version: ",
    as.character(
      packageVersion(
        "igraph"
      )
    )
  ),
  paste0(
    "Observations per simulation: ",
    N_SAMPLES
  ),
  paste0(
    "Features per simulation: ",
    N_FEATURES
  ),
  paste0(
    "Replicates per null type: ",
    N_REPLICATES
  ),
  paste0(
    "ncenter: ",
    N_CENTER
  ),
  paste0(
    "param.gamma: ",
    PARAM_GAMMA
  ),
  paste0(
    "max_components: ",
    MAX_COMPONENTS
  ),
  paste0(
    "Base seed: ",
    BASE_SEED
  ),
  paste0(
    "Observed tips: ",
    observed_tips
  ),
  paste0(
    "Observed branch points: ",
    observed_branches
  ),
  paste0(
    "Observed maximum degree: ",
    observed_maximum_degree
  )
)

writeLines(
  metadata_lines,
  file.path(
    OUTPUT_DIR,
    "null_simulation_metadata.txt"
  )
)

cat("\n========================================\n")
cat("NULL SIMULATION COMPLETED\n")
cat("========================================\n")
cat("Output directory:", OUTPUT_DIR, "\n")
cat("\nObserved topology:\n")
print(canonical_topology)
cat("\nNull summary:\n")
print(null_summary)
cat("\nRepresentative simulations:\n")
print(representative_table)

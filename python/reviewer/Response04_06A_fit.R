# ============================================================
# Reviewer 4-6
# DDRTree dimensionality comparison: 1D, 2D, 3D, and 4D
#
# This script:
#   1) uses the same 7,671 participants
#   2) uses the same standardized eight CGM variables
#   3) fits DDRTree with 1-4 dimensions
#   4) calculates in-sample reconstruction performance
#   5) extracts principal-tree topology
#   6) saves coordinates, summaries, and fitted models
#
# orderCells() and root_state are intentionally not used.
# ============================================================


suppressPackageStartupMessages({
  library(monocle)
  library(data.table)
  library(igraph)
})


# ============================================================
# 1. Paths
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript ddrtree_dimensions_1to4.R STANDARDIZED_CSV CANONICAL_COORDINATES_CSV PRIVATE_OUTPUT_DIR")
}
input_path <- args[[1L]]
original_ddrtree_path <- args[[2L]]
output_dir <- args[[3L]]
# Fit outputs include participant-level records. Keep them private.

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. Analysis settings
# ============================================================

features <- c(
  "TITR",
  "70_to_180",
  "above_180",
  "hbgi",
  "below_70",
  "lbgi",
  "cv_glu",
  "mage"
)

dimensions_to_fit <- c(
  1,
  2,
  3,
  4
)

n_center_use <- 80
gamma_use <- 10
random_seed_use <- 20260910


# ============================================================
# 3. Check input files
# ============================================================

if (!file.exists(input_path)) {
  stop(
    paste0(
      "Input file was not found: ",
      input_path
    )
  )
}

if (!file.exists(original_ddrtree_path)) {
  stop(
    paste0(
      "Original DDRTree output was not found: ",
      original_ddrtree_path
    )
  )
}


# ============================================================
# 4. Load standardized input
# ============================================================

input_df <- fread(
  input_path
)

original_ddrtree <- fread(
  original_ddrtree_path
)


if (!"id" %in% names(input_df)) {
  stop(
    "The standardized input does not contain an id column."
  )
}

if (!"id" %in% names(original_ddrtree)) {
  stop(
    "The original DDRTree output does not contain an id column."
  )
}


missing_features <- setdiff(
  features,
  names(input_df)
)

if (length(missing_features) > 0) {
  stop(
    paste0(
      "Missing CGM features: ",
      paste(
        missing_features,
        collapse = ", "
      )
    )
  )
}


# ============================================================
# 5. Keep complete cases and common IDs
# ============================================================

complete_mask <- complete.cases(
  input_df[, ..features]
)

input_df <- input_df[
  complete_mask
]


input_df[, merge_id := as.character(id)]
original_ddrtree[, merge_id := as.character(id)]


input_df <- input_df[
  merge_id %in% original_ddrtree$merge_id
]


input_df[, merge_id := NULL]


# Keep deterministic order
setorder(
  input_df,
  id
)


# ============================================================
# 6. Construct analysis matrix
# ============================================================

X_sample_by_feature <- as.matrix(
  input_df[, ..features]
)

storage.mode(
  X_sample_by_feature
) <- "double"
if (nrow(X_sample_by_feature) != 7671L || anyDuplicated(input_df$id)) {
  stop("This study run requires 7,671 unique reference observations after matching.")
}


if (
  any(
    !is.finite(
      X_sample_by_feature
    )
  )
) {
  stop(
    "The analysis matrix contains non-finite values."
  )
}


cat(
  "Input observations:",
  nrow(X_sample_by_feature),
  "\n"
)

cat(
  "Input features:",
  ncol(X_sample_by_feature),
  "\n"
)

cat(
  "Maximum absolute feature mean:",
  max(
    abs(
      colMeans(
        X_sample_by_feature
      )
    )
  ),
  "\n"
)

cat(
  "Feature SD range:",
  paste(
    range(
      apply(
        X_sample_by_feature,
        2,
        sd
      )
    ),
    collapse = " "
  ),
  "\n"
)


if (nrow(X_sample_by_feature) != 7671) {
  warning(
    paste0(
      "Expected 7,671 participants, but found ",
      nrow(X_sample_by_feature),
      "."
    )
  )
}


# Monocle requires features x participants
expression_matrix <- t(
  X_sample_by_feature
)

rownames(
  expression_matrix
) <- features

colnames(
  expression_matrix
) <- as.character(
  input_df$id
)


# ============================================================
# 7. Construct Monocle metadata
# ============================================================

pheno_df <- data.frame(
  id = input_df$id,
  row.names = colnames(
    expression_matrix
  ),
  stringsAsFactors = FALSE
)

feature_df <- data.frame(
  gene_short_name = features,
  row.names = features,
  stringsAsFactors = FALSE
)


pheno_data <- new(
  "AnnotatedDataFrame",
  data = pheno_df
)

feature_data <- new(
  "AnnotatedDataFrame",
  data = feature_df
)


# ============================================================
# 8. Fit one DDRTree dimensionality
# ============================================================

fit_one_dimension <- function(
  n_dimensions
) {

  cat("\n")
  cat("==================================================\n")
  cat(
    "Fitting DDRTree:",
    n_dimensions,
    "dimension(s)\n"
  )
  cat("==================================================\n")


  # ----------------------------------------------------------
  # CellDataSet
  # ----------------------------------------------------------

  cds <- newCellDataSet(
    as.matrix(
      expression_matrix
    ),
    phenoData = pheno_data,
    featureData = feature_data,
    expressionFamily = uninormal()
  )


  # ----------------------------------------------------------
  # DDRTree fitting
  # ----------------------------------------------------------

  set.seed(
    random_seed_use
  )

  start_time <- Sys.time()


  cds <- reduceDimension(
    cds,
    max_components = n_dimensions,
    method = "DDRTree",
    norm_method = "none",
    pseudo_expr = 0,
    auto_param_selection = FALSE,
    scaling = FALSE,
    ncenter = n_center_use,
    param.gamma = gamma_use,
    verbose = TRUE
  )


  end_time <- Sys.time()

  elapsed_seconds <- as.numeric(
    difftime(
      end_time,
      start_time,
      units = "secs"
    )
  )


  # ----------------------------------------------------------
  # Extract model matrices
  # ----------------------------------------------------------

  Z <- reducedDimS(
    cds
  )

  W <- reducedDimW(
    cds
  )

  K <- reducedDimK(
    cds
  )


  cat(
    "Reduced sample coordinates:",
    paste(
      dim(Z),
      collapse = " x "
    ),
    "\n"
  )

  cat(
    "Projection matrix:",
    paste(
      dim(W),
      collapse = " x "
    ),
    "\n"
  )

  cat(
    "Principal node coordinates:",
    paste(
      dim(K),
      collapse = " x "
    ),
    "\n"
  )


  if (nrow(Z) != n_dimensions) {
    stop(
      paste0(
        "Expected ",
        n_dimensions,
        " dimensions, but reducedDimS contains ",
        nrow(Z),
        "."
      )
    )
  }


  # ----------------------------------------------------------
  # Sample coordinates
  # ----------------------------------------------------------

  sample_coordinate_matrix <- t(
    Z
  )

  sample_coordinate_df <- data.frame(
    id = pData(cds)$id,
    sample_coordinate_matrix,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  sample_coordinate_names <- c(
    "id",
    paste0(
      "DDR_dim",
      seq_len(
        n_dimensions
      )
    )
  )

  names(
    sample_coordinate_df
  ) <- sample_coordinate_names


  # ----------------------------------------------------------
  # Reconstruct original standardized 8D input
  #
  # X_hat = W %*% Z
  # ----------------------------------------------------------

  reconstructed_matrix <- W %*% Z


  if (
    !all(
      dim(reconstructed_matrix)
      == dim(expression_matrix)
    )
  ) {
    stop(
      paste0(
        "Unexpected reconstruction dimension: ",
        paste(
          dim(reconstructed_matrix),
          collapse = " x "
        ),
        "; expected ",
        paste(
          dim(expression_matrix),
          collapse = " x "
        ),
        "."
      )
    )
  }


  residual_matrix <- (
    expression_matrix
    - reconstructed_matrix
  )


  reconstruction_sse <- sum(
    residual_matrix ^ 2
  )

  total_sse <- sum(
    expression_matrix ^ 2
  )

  reconstruction_mse <- mean(
    residual_matrix ^ 2
  )

  reconstruction_rmse <- sqrt(
    reconstruction_mse
  )

  normalized_reconstruction_error <- (
    reconstruction_sse
    / total_sse
  )

  reconstructed_variance_fraction <- (
    1
    - normalized_reconstruction_error
  )


  # ----------------------------------------------------------
  # Participant-level reconstruction errors
  # ----------------------------------------------------------

  participant_rmse <- sqrt(
    colMeans(
      residual_matrix ^ 2
    )
  )

  participant_error_df <- data.frame(
    id = pData(cds)$id,
    dimension = rep(
      n_dimensions,
      length(
        participant_rmse
      )
    ),
    reconstruction_rmse = as.numeric(
      participant_rmse
    ),
    stringsAsFactors = FALSE
  )


  # ----------------------------------------------------------
  # Feature-level reconstruction errors
  # ----------------------------------------------------------

  feature_rmse <- sqrt(
    rowMeans(
      residual_matrix ^ 2
    )
  )

  feature_error_df <- data.frame(
    feature = rownames(
      residual_matrix
    ),
    dimension = rep(
      n_dimensions,
      length(
        feature_rmse
      )
    ),
    reconstruction_rmse = as.numeric(
      feature_rmse
    ),
    stringsAsFactors = FALSE
  )


  # ----------------------------------------------------------
  # Principal-tree topology
  # ----------------------------------------------------------

  principal_tree <- minSpanningTree(
    cds
  )


  if (
    !inherits(
      principal_tree,
      "igraph"
    )
  ) {
    stop(
      "minSpanningTree(cds) did not return an igraph object."
    )
  }


  adjacency_matrix <- as.matrix(
    igraph::as_adjacency_matrix(
      principal_tree,
      sparse = FALSE
    )
  )


  degree_vector <- rowSums(
    adjacency_matrix != 0
  )

  n_principal_nodes <- nrow(
    adjacency_matrix
  )

  n_tree_edges <- sum(
    upper.tri(
      adjacency_matrix
    )
    & adjacency_matrix != 0
  )

  n_tips <- sum(
    degree_vector == 1
  )

  n_branch_points <- sum(
    degree_vector >= 3
  )

  maximum_degree <- max(
    degree_vector
  )


  # ----------------------------------------------------------
  # Principal-node coordinates
  # ----------------------------------------------------------

  principal_coordinate_matrix <- t(
    K
  )


  if (
    nrow(principal_coordinate_matrix)
    != length(degree_vector)
  ) {
    stop(
      paste0(
        "Principal-node mismatch: ",
        nrow(principal_coordinate_matrix),
        " coordinate rows vs ",
        length(degree_vector),
        " graph nodes."
      )
    )
  }


  principal_node_df <- data.frame(
    principal_node = seq_len(
      nrow(
        principal_coordinate_matrix
      )
    ),
    degree = as.numeric(
      degree_vector
    ),
    principal_coordinate_matrix,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  principal_coordinate_names <- c(
    "principal_node",
    "degree",
    paste0(
      "DDR_dim",
      seq_len(
        n_dimensions
      )
    )
  )

  names(
    principal_node_df
  ) <- principal_coordinate_names


  # ----------------------------------------------------------
  # Summary table
  # ----------------------------------------------------------

  summary_df <- data.frame(
    dimension = n_dimensions,
    n_samples = ncol(
      Z
    ),
    n_original_features = nrow(
      expression_matrix
    ),
    n_principal_nodes = n_principal_nodes,
    n_tree_edges = n_tree_edges,
    n_tips = n_tips,
    n_branch_points = n_branch_points,
    maximum_degree = maximum_degree,
    reconstruction_sse = reconstruction_sse,
    reconstruction_mse = reconstruction_mse,
    reconstruction_rmse = reconstruction_rmse,
    normalized_reconstruction_error =
      normalized_reconstruction_error,
    reconstructed_variance_fraction =
      reconstructed_variance_fraction,
    elapsed_seconds = elapsed_seconds,
    stringsAsFactors = FALSE
  )


  # ----------------------------------------------------------
  # Output filenames
  # ----------------------------------------------------------

  dimension_label <- paste0(
    n_dimensions,
    "D"
  )

  coordinate_path <- file.path(
    output_dir,
    paste0(
      "DDRTree_",
      dimension_label,
      "_coordinates.csv"
    )
  )

  participant_error_path <- file.path(
    output_dir,
    paste0(
      "DDRTree_",
      dimension_label,
      "_participant_reconstruction.csv"
    )
  )

  feature_error_path <- file.path(
    output_dir,
    paste0(
      "DDRTree_",
      dimension_label,
      "_feature_reconstruction.csv"
    )
  )

  principal_node_path <- file.path(
    output_dir,
    paste0(
      "DDRTree_",
      dimension_label,
      "_principal_nodes.csv"
    )
  )

  summary_path <- file.path(
    output_dir,
    paste0(
      "DDRTree_",
      dimension_label,
      "_summary.csv"
    )
  )

  model_path <- file.path(
    output_dir,
    paste0(
      "DDRTree_",
      dimension_label,
      "_model.rds"
    )
  )


  # ----------------------------------------------------------
  # Save outputs
  # ----------------------------------------------------------

  fwrite(
    sample_coordinate_df,
    coordinate_path
  )

  fwrite(
    participant_error_df,
    participant_error_path
  )

  fwrite(
    feature_error_df,
    feature_error_path
  )

  fwrite(
    principal_node_df,
    principal_node_path
  )

  fwrite(
    summary_df,
    summary_path
  )

  saveRDS(
    cds,
    model_path,
    compress = FALSE
  )


  cat("\nSaved outputs:\n")
  cat(coordinate_path, "\n")
  cat(summary_path, "\n")
  cat(model_path, "\n")

  cat("\nModel summary:\n")
  print(
    summary_df
  )


  # ----------------------------------------------------------
  # Memory cleanup
  # ----------------------------------------------------------

  rm(
    cds,
    Z,
    W,
    K,
    sample_coordinate_matrix,
    principal_coordinate_matrix,
    reconstructed_matrix,
    residual_matrix,
    principal_tree,
    adjacency_matrix
  )

  invisible(
    gc()
  )


  return(
    summary_df
  )
}


# ============================================================
# 9. Run DDRTree from 1D to 4D
# ============================================================

all_summary_results <- vector(
  mode = "list",
  length = length(
    dimensions_to_fit
  )
)


for (
  result_index in seq_along(
    dimensions_to_fit
  )
) {

  current_dimension <- dimensions_to_fit[
    result_index
  ]

  all_summary_results[
    result_index
  ] <- list(
    fit_one_dimension(
      current_dimension
    )
  )
}


# ============================================================
# 10. Combine summaries
# ============================================================

dimension_summary <- rbindlist(
  all_summary_results,
  use.names = TRUE,
  fill = TRUE
)


summary_output_path <- file.path(
  output_dir,
  "DDRTree_1D_to_4D_summary.csv"
)


fwrite(
  dimension_summary,
  summary_output_path
)


cat("\n")
cat("==================================================\n")
cat("All DDRTree dimensional models completed.\n")
cat("==================================================\n")

print(
  dimension_summary
)

cat(
  "\nCombined summary saved to:\n",
  summary_output_path,
  "\n"
)
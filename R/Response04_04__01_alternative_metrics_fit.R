# Used by manuscript/response entries: Response04_04
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_04__01_alternative_metrics_fit.R
# 원본: Code_availability/R/reviewer_4_3_newmetrics_fit_ddrtree.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# Reviewer 4-3
# Fit DDRTree using the revised alternative eight CGM metrics
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(data.table)
  library(igraph)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------
INPUT_FILE <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "reviewer_4_3_newmetrics/qc/",
  "revised_new_8metrics_paired_input.csv"
)

OUTPUT_DIR <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "reviewer_4_3_newmetrics"
)

MODEL_DIR <- file.path(
  OUTPUT_DIR,
  "models"
)

COORDINATE_DIR <- file.path(
  OUTPUT_DIR,
  "coordinates"
)

TABLE_DIR <- file.path(
  OUTPUT_DIR,
  "tables"
)

FIGURE_DIR <- file.path(
  OUTPUT_DIR,
  "figures"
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

# ------------------------------------------------------------
# 2. Metric definitions
# ------------------------------------------------------------
ALL_METRICS <- c(
  "a70_to_180",
  "GRADE",
  "SD",
  "LBGI",
  "hypo_index",
  "GRADE_eugly",
  "CV",
  "GVP"
)

LOG1P_METRICS <- c(
  "GRADE",
  "SD",
  "LBGI",
  "hypo_index",
  "CV",
  "GVP"
)

UNTRANSFORMED_METRICS <- c(
  "a70_to_180",
  "GRADE_eugly"
)

RANDOM_SEED <- 1234L
N_CENTER <- 80L
PARAM_GAMMA <- 10
MAX_COMPONENTS <- 2L

# ------------------------------------------------------------
# 3. Load paired data
# ------------------------------------------------------------
if (!file.exists(INPUT_FILE)) {
  stop(
    paste0(
      "Input file does not exist: ",
      INPUT_FILE
    )
  )
}

raw_data <- fread(
  INPUT_FILE
)

cat("Input file:", INPUT_FILE, "\n")
cat("Input rows:", nrow(raw_data), "\n")
cat("Input columns:", ncol(raw_data), "\n")

if (!"id_key" %in% colnames(raw_data)) {
  stop(
    "The input data must contain an id_key column."
  )
}

missing_metrics <- setdiff(
  ALL_METRICS,
  colnames(raw_data)
)

if (length(missing_metrics) > 0L) {
  stop(
    paste0(
      "Missing metrics: ",
      paste(
        missing_metrics,
        collapse = ", "
      )
    )
  )
}

# ------------------------------------------------------------
# 4. Validate IDs
# ------------------------------------------------------------
raw_data[, id_key := as.character(id_key)]
raw_data[, id_key := trimws(id_key)]
raw_data[, id_key := sub("\\.0+$", "", id_key)]

if (anyDuplicated(raw_data$id_key) > 0L) {
  duplicated_ids <- unique(
    raw_data$id_key[
      duplicated(raw_data$id_key)
      | duplicated(
        raw_data$id_key,
        fromLast = TRUE
      )
    ]
  )

  stop(
    paste0(
      "Duplicated IDs detected: ",
      paste(
        head(duplicated_ids, 20),
        collapse = ", "
      )
    )
  )
}

cat("Unique IDs:", uniqueN(raw_data$id_key), "\n")

# ------------------------------------------------------------
# 5. Convert metrics to numeric
# ------------------------------------------------------------
for (metric in ALL_METRICS) {
  set(
    raw_data,
    j = metric,
    value = as.numeric(
      raw_data[[metric]]
    )
  )
}

input_matrix <- as.matrix(
  raw_data[, ..ALL_METRICS]
)

if (any(!is.finite(input_matrix))) {
  invalid_count <- sum(
    !is.finite(input_matrix)
  )

  stop(
    paste0(
      "Non-finite values detected: ",
      invalid_count
    )
  )
}

if (any(input_matrix < 0)) {
  negative_locations <- which(
    input_matrix < 0,
    arr.ind = TRUE
  )

  stop(
    paste0(
      "Negative metric values detected. First location: row ",
      negative_locations[1, 1],
      ", column ",
      colnames(input_matrix)[negative_locations[1, 2]]
    )
  )
}

# ------------------------------------------------------------
# 6. Preserve raw values separately
# ------------------------------------------------------------
raw_metric_data <- copy(
  raw_data[
    ,
    c(
      "id_key",
      ALL_METRICS
    ),
    with = FALSE
  ]
)

fwrite(
  raw_metric_data,
  file.path(
    TABLE_DIR,
    "new_8metrics_raw_values_7671.csv"
  )
)

# ------------------------------------------------------------
# 7. log1p transformation
# ------------------------------------------------------------
model_data <- copy(
  raw_metric_data
)

for (metric in LOG1P_METRICS) {
  model_data[
    ,
    (metric) := log1p(
      get(metric)
    )
  ]
}

transformed_matrix <- as.matrix(
  model_data[, ..ALL_METRICS]
)

# ------------------------------------------------------------
# 8. Z-standardization
# ------------------------------------------------------------
feature_means <- colMeans(
  transformed_matrix
)

feature_sds <- apply(
  transformed_matrix,
  2,
  stats::sd
)

if (any(!is.finite(feature_sds))) {
  stop(
    "At least one feature SD is non-finite."
  )
}

if (any(feature_sds == 0)) {
  constant_features <- names(
    feature_sds[
      feature_sds == 0
    ]
  )

  stop(
    paste0(
      "Constant features detected: ",
      paste(
        constant_features,
        collapse = ", "
      )
    )
  )
}

scaled_matrix <- scale(
  transformed_matrix,
  center = feature_means,
  scale = feature_sds
)

scaled_matrix <- as.matrix(
  scaled_matrix
)

rownames(scaled_matrix) <- raw_data$id_key
colnames(scaled_matrix) <- ALL_METRICS

cat(
  "Maximum absolute scaled feature mean:",
  max(
    abs(
      colMeans(scaled_matrix)
    )
  ),
  "\n"
)

cat(
  "Scaled feature SD range:",
  range(
    apply(
      scaled_matrix,
      2,
      stats::sd
    )
  ),
  "\n"
)

# Save transformed but unscaled values
transformed_output <- data.frame(
  id_key = raw_data$id_key,
  transformed_matrix,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

fwrite(
  transformed_output,
  file.path(
    TABLE_DIR,
    "new_8metrics_log1p_transformed_values_7671.csv"
  )
)

# Save scaled model input
scaled_output <- data.frame(
  id_key = raw_data$id_key,
  scaled_matrix,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

fwrite(
  scaled_output,
  file.path(
    TABLE_DIR,
    "new_8metrics_scaled_model_input_7671.csv"
  )
)

# Save transformation parameters
transformation_parameters <- data.frame(
  metric = ALL_METRICS,
  transformation = ifelse(
    ALL_METRICS %in% LOG1P_METRICS,
    "log1p",
    "none"
  ),
  transformed_mean = feature_means,
  transformed_sd = feature_sds,
  stringsAsFactors = FALSE
)

fwrite(
  transformation_parameters,
  file.path(
    TABLE_DIR,
    "new_8metrics_transformation_parameters.csv"
  )
)

cat("\nTransformation parameters:\n")
print(transformation_parameters)

# ------------------------------------------------------------
# 9. Construct the Monocle CellDataSet
# ------------------------------------------------------------
# Monocle requires features x observations.
expression_matrix <- t(
  scaled_matrix
)

rownames(expression_matrix) <- ALL_METRICS
colnames(expression_matrix) <- raw_data$id_key

phenotype_metadata <- data.frame(
  id = raw_data$id_key,
  row.names = raw_data$id_key,
  stringsAsFactors = FALSE
)

feature_metadata <- data.frame(
  gene_short_name = ALL_METRICS,
  transformation = ifelse(
    ALL_METRICS %in% LOG1P_METRICS,
    "log1p",
    "none"
  ),
  row.names = ALL_METRICS,
  stringsAsFactors = FALSE
)

pd <- new(
  "AnnotatedDataFrame",
  data = phenotype_metadata
)

fd <- new(
  "AnnotatedDataFrame",
  data = feature_metadata
)

cds_newmetrics <- newCellDataSet(
  expression_matrix,
  phenoData = pd,
  featureData = fd,
  expressionFamily = uninormal()
)

# ------------------------------------------------------------
# 10. Fit two-dimensional DDRTree
# ------------------------------------------------------------
set.seed(
  RANDOM_SEED
)

cat("\nFitting DDRTree...\n")

start_time <- proc.time()[3]

cds_newmetrics <- reduceDimension(
  cds_newmetrics,
  max_components = MAX_COMPONENTS,
  method = "DDRTree",
  norm_method = "none",
  pseudo_expr = 0,
  auto_param_selection = FALSE,
  scaling = FALSE,
  ncenter = N_CENTER,
  param.gamma = PARAM_GAMMA,
  verbose = TRUE
)

elapsed_seconds <- (
  proc.time()[3]
  - start_time
)

cat(
  "\nDDRTree completed in",
  elapsed_seconds,
  "seconds.\n"
)

# ------------------------------------------------------------
# 11. Extract coordinates
# ------------------------------------------------------------
sample_coordinates <- reducedDimS(
  cds_newmetrics
)

if (nrow(sample_coordinates) != 2L) {
  stop(
    paste0(
      "Expected two dimensions but obtained ",
      nrow(sample_coordinates),
      "."
    )
  )
}

coordinate_table <- data.frame(
  id = colnames(
    expression_matrix
  ),
  DDR_dim1 = sample_coordinates[1, ],
  DDR_dim2 = sample_coordinates[2, ],
  stringsAsFactors = FALSE
)

fwrite(
  coordinate_table,
  file.path(
    COORDINATE_DIR,
    "new_8metrics_DDRTree_2D_coordinates_7671.csv"
  )
)

# ------------------------------------------------------------
# 12. Extract principal-tree topology
# ------------------------------------------------------------
principal_tree <- minSpanningTree(
  cds_newmetrics
)

tree_degree <- igraph::degree(
  principal_tree,
  mode = "all"
)

n_principal_nodes <- igraph::vcount(
  principal_tree
)

n_tree_edges <- igraph::ecount(
  principal_tree
)

n_tips <- sum(
  tree_degree == 1
)

n_branch_points <- sum(
  tree_degree > 2
)

maximum_degree <- max(
  tree_degree
)

topology_summary <- data.frame(
  model = "Alternative 8-metric DDRTree",
  n_samples = ncol(expression_matrix),
  n_features = nrow(expression_matrix),
  n_principal_nodes = n_principal_nodes,
  n_tree_edges = n_tree_edges,
  n_tips = n_tips,
  n_branch_points = n_branch_points,
  maximum_degree = maximum_degree,
  elapsed_seconds = elapsed_seconds,
  random_seed = RANDOM_SEED,
  ncenter = N_CENTER,
  param_gamma = PARAM_GAMMA,
  stringsAsFactors = FALSE
)

fwrite(
  topology_summary,
  file.path(
    TABLE_DIR,
    "new_8metrics_DDRTree_topology_summary.csv"
  )
)

cat("\nTopology summary:\n")
print(topology_summary)

# ------------------------------------------------------------
# 13. Save model
# ------------------------------------------------------------
MODEL_FILE <- file.path(
  MODEL_DIR,
  "new_8metrics_DDRTree_2D_before_orderCells.rds"
)

saveRDS(
  cds_newmetrics,
  MODEL_FILE
)

cat("\nModel saved:", MODEL_FILE, "\n")

# ------------------------------------------------------------
# 14. Base-R plotting function
# ------------------------------------------------------------
draw_ddrtree <- function() {
  sample_coordinates <- reducedDimS(
    cds_newmetrics
  )

  principal_coordinates <- reducedDimK(
    cds_newmetrics
  )

  principal_tree <- minSpanningTree(
    cds_newmetrics
  )

  edge_matrix <- igraph::as_edgelist(
    principal_tree,
    names = FALSE
  )

  cgm_base_plot(
    sample_coordinates[1, ],
    sample_coordinates[2, ],
    pch = 16,
    cex = 0.24,
    col = adjustcolor(
      "#3B75AF",
      alpha.f = 0.55
    ),
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = paste0(
      "DDRTree using the alternative eight CGM metrics\n",
      "tips=",
      n_tips,
      ", branch points=",
      n_branch_points
    )
  )

  if (nrow(edge_matrix) > 0L) {
    for (edge_index in seq_len(nrow(edge_matrix))) {
      vertex_1 <- edge_matrix[edge_index, 1]
      vertex_2 <- edge_matrix[edge_index, 2]

      segments(
        principal_coordinates[1, vertex_1],
        principal_coordinates[2, vertex_1],
        principal_coordinates[1, vertex_2],
        principal_coordinates[2, vertex_2],
        col = "#202020",
        lwd = 1.25
      )
    }
  }

  cgm_base_points(
    principal_coordinates[1, ],
    principal_coordinates[2, ],
    pch = 21,
    cex = 0.50,
    bg = "white",
    col = "#202020",
    lwd = 0.7
  )
}

# ------------------------------------------------------------
# 15. Save plots
# ------------------------------------------------------------
PDF_FILE <- file.path(
  FIGURE_DIR,
  "new_8metrics_DDRTree_2D.pdf"
)

PNG_FILE <- file.path(
  FIGURE_DIR,
  "new_8metrics_DDRTree_2D.png"
)

TIFF_FILE <- file.path(
  FIGURE_DIR,
  "new_8metrics_DDRTree_2D.tiff"
)

cgm_pdf(
  PDF_FILE,
  width = 8,
  height = 7,
  useDingbats = FALSE
)

draw_ddrtree()
dev.off()

cgm_png(
  PNG_FILE,
  width = 2400,
  height = 2100,
  res = 300
)

draw_ddrtree()
dev.off()

cgm_tiff(
  TIFF_FILE,
  width = 8,
  height = 7,
  units = "in",
  res = 600,
  compression = "lzw"
)

draw_ddrtree()
dev.off()

# Show figure when the script is sourced interactively in R.
if (interactive()) {
  draw_ddrtree()
}

# ------------------------------------------------------------
# 16. Save metadata
# ------------------------------------------------------------
metadata_lines <- c(
  paste0(
    "Input file: ",
    INPUT_FILE
  ),
  paste0(
    "Number of observations: ",
    ncol(expression_matrix)
  ),
  paste0(
    "Metrics: ",
    paste(
      ALL_METRICS,
      collapse = ", "
    )
  ),
  paste0(
    "log1p metrics: ",
    paste(
      LOG1P_METRICS,
      collapse = ", "
    )
  ),
  paste0(
    "Untransformed metrics: ",
    paste(
      UNTRANSFORMED_METRICS,
      collapse = ", "
    )
  ),
  paste0(
    "Random seed: ",
    RANDOM_SEED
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
    "igraph version: ",
    as.character(
      packageVersion(
        "igraph"
      )
    )
  )
)

writeLines(
  metadata_lines,
  file.path(
    OUTPUT_DIR,
    "new_8metrics_DDRTree_metadata.txt"
  )
)

cat("\n========================================\n")
cat("NEW 8-METRIC DDRTREE FIT COMPLETED\n")
cat("========================================\n")
cat("Model:", MODEL_FILE, "\n")
cat("Coordinates:", COORDINATE_DIR, "\n")
cat("Tables:", TABLE_DIR, "\n")
cat("Figures:", FIGURE_DIR, "\n")

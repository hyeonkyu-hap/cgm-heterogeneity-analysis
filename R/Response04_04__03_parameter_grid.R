# Used by manuscript/response entries: Response04_04
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_04__03_parameter_grid.R
# 원본: Code_availability/R/reviewer_4_3_newmetrics_parameter_grid.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

#!/usr/bin/env Rscript

options(
  stringsAsFactors = FALSE,
  warn = 1
)

suppressPackageStartupMessages({
  library(monocle)
  library(data.table)
})

cat("R:", as.character(getRversion()), "\n")
cat("monocle:", as.character(packageVersion("monocle")), "\n")

# ============================================================
# 1. Paths
# ============================================================

project_dir <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2"
)

analysis_dir <- file.path(
  project_dir,
  "reviewer_4_3_newmetrics"
)

alternative_model_path <- file.path(
  analysis_dir,
  "models",
  "new_8metrics_DDRTree_2D_before_orderCells.rds"
)

canonical_coordinate_path <- file.path(
  project_dir,
  "ddrtree_TIR_ablation",
  "coordinates",
  "DDRTree_canonical_coordinates_7671.csv"
)

output_dir <- file.path(
  analysis_dir,
  "parameter_grid"
)

model_dir <- file.path(
  output_dir,
  "models"
)

coordinate_dir <- file.path(
  output_dir,
  "coordinates"
)

figure_dir <- file.path(
  output_dir,
  "figures"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  model_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  coordinate_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

required_files <- c(
  alternative_model_path,
  canonical_coordinate_path
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    "Required files are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

# ============================================================
# 2. Parameter grid
# ============================================================

ncenter_grid <- c(
  20,
  40,
  60,
  80,
  100,
  120,
  160
)

gamma_grid <- c(
  1,
  2,
  5,
  10,
  20,
  50
)

fixed_seed <- 1234L
distance_sample_n <- 2000L

parameter_grid <- expand.grid(
  ncenter = ncenter_grid,
  gamma = gamma_grid,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

parameter_grid <- parameter_grid[
  order(
    parameter_grid$gamma,
    parameter_grid$ncenter
  ),
  ,
  drop = FALSE
]

cat(
  "Number of parameter combinations:",
  nrow(parameter_grid),
  "\n"
)

# ============================================================
# 3. Utility functions
# ============================================================

clean_id <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.0+$", "", x)
}

find_first_column <- function(
  column_names,
  candidates,
  description
) {
  detected <- candidates[
    candidates %in% column_names
  ]

  if (length(detected) == 0L) {
    stop(
      "Could not identify ",
      description,
      ". Available columns: ",
      paste(column_names, collapse = ", ")
    )
  }

  detected[1L]
}

minmax_scale <- function(x) {
  x <- as.numeric(x)

  value_min <- min(
    x,
    na.rm = TRUE
  )

  value_max <- max(
    x,
    na.rm = TRUE
  )

  if (!is.finite(value_min) || !is.finite(value_max)) {
    return(
      rep(0.5, length(x))
    )
  }

  if (value_max <= value_min) {
    return(
      rep(0.5, length(x))
    )
  }

  (x - value_min) / (value_max - value_min)
}

# Align candidate coordinates X to canonical coordinates Y.
# Translation, rotation/reflection and uniform scaling are allowed.
procrustes_align <- function(
  candidate_coordinates,
  canonical_coordinates
) {
  X <- as.matrix(candidate_coordinates)
  Y <- as.matrix(canonical_coordinates)

  if (ncol(X) != 2L || ncol(Y) != 2L) {
    stop(
      "Both coordinate matrices must have two columns."
    )
  }

  if (nrow(X) != nrow(Y)) {
    stop(
      "Candidate and canonical matrices have different row counts."
    )
  }

  X_center <- colMeans(X)
  Y_center <- colMeans(Y)

  X_centered <- sweep(
    X,
    2L,
    X_center,
    FUN = "-"
  )

  Y_centered <- sweep(
    Y,
    2L,
    Y_center,
    FUN = "-"
  )

  cross_product <- crossprod(
    X_centered,
    Y_centered
  )

  svd_result <- svd(
    cross_product
  )

  rotation_matrix <- svd_result$u %*%
    t(svd_result$v)

  denominator <- sum(
    X_centered ^ 2
  )

  if (
    !is.finite(denominator) ||
    denominator <= 0
  ) {
    stop(
      "Candidate coordinates have zero variance."
    )
  }

  scaling_factor <- sum(
    svd_result$d
  ) / denominator

  aligned_centered <- scaling_factor *
    X_centered %*%
    rotation_matrix

  aligned_coordinates <- sweep(
    aligned_centered,
    2L,
    Y_center,
    FUN = "+"
  )

  residuals <- aligned_coordinates - Y

  squared_error <- sum(
    residuals ^ 2
  )

  canonical_total_variation <- sum(
    Y_centered ^ 2
  )

  procrustes_disparity <- squared_error /
    canonical_total_variation

  procrustes_similarity <- 1 -
    procrustes_disparity

  procrustes_rmse <- sqrt(
    mean(
      rowSums(
        residuals ^ 2
      )
    )
  )

  list(
    aligned = aligned_coordinates,
    rotation = rotation_matrix,
    scale = scaling_factor,
    disparity = procrustes_disparity,
    similarity = procrustes_similarity,
    rmse = procrustes_rmse
  )
}

calculate_distance_metrics <- function(
  canonical_coordinates,
  aligned_coordinates,
  sample_indices
) {
  canonical_sample <- canonical_coordinates[
    sample_indices,
    ,
    drop = FALSE
  ]

  aligned_sample <- aligned_coordinates[
    sample_indices,
    ,
    drop = FALSE
  ]

  canonical_distances <- as.numeric(
    dist(canonical_sample)
  )

  alternative_distances <- as.numeric(
    dist(aligned_sample)
  )

  distance_spearman <- suppressWarnings(
    cor(
      canonical_distances,
      alternative_distances,
      method = "spearman",
      use = "complete.obs"
    )
  )

  normalized_stress <- sqrt(
    sum(
      (
        canonical_distances -
          alternative_distances
      ) ^ 2
    ) /
      sum(
        canonical_distances ^ 2
      )
  )

  list(
    spearman = distance_spearman,
    stress = normalized_stress
  )
}

draw_embedding <- function(
  coordinate_table,
  point_colors,
  plot_title,
  subtitle_text = NULL,
  point_cex = 0.22
) {
  full_title <- plot_title

  if (!is.null(subtitle_text)) {
    full_title <- paste0(
      plot_title,
      "\n",
      subtitle_text
    )
  }

  cgm_base_plot(
    coordinate_table$aligned_dim1,
    coordinate_table$aligned_dim2,
    pch = 16,
    cex = point_cex,
    col = point_colors,
    xlab = "Aligned DDR dimension 1",
    ylab = "Aligned DDR dimension 2",
    main = full_title,
    asp = 1
  )
}

# ============================================================
# 4. Load alternative CellDataSet
# ============================================================

base_cds <- readRDS(
  alternative_model_path
)

model_ids <- rownames(
  pData(base_cds)
)

if (is.null(model_ids)) {
  stop(
    "The alternative CellDataSet has no observation IDs."
  )
}

model_ids <- as.character(model_ids)
model_id_key <- clean_id(model_ids)

if (anyDuplicated(model_id_key)) {
  stop(
    "Duplicated observation IDs were detected in the model."
  )
}

cat(
  "Alternative model observations:",
  length(model_id_key),
  "\n"
)

cat(
  "Alternative model features:",
  nrow(exprs(base_cds)),
  "\n"
)

cat(
  "Feature names:\n"
)

print(
  rownames(exprs(base_cds))
)

# ============================================================
# 5. Load canonical coordinates
# ============================================================

canonical_raw <- fread(
  canonical_coordinate_path,
  data.table = FALSE
)

canonical_id_column <- find_first_column(
  colnames(canonical_raw),
  c(
    "id_key",
    "id",
    "ID",
    "original_id"
  ),
  "canonical ID column"
)

canonical_dim1_column <- find_first_column(
  colnames(canonical_raw),
  c(
    "DDR_dim1",
    "DDR_dimension_1",
    "Dim1",
    "dimension_1",
    "Component_1"
  ),
  "canonical dimension 1 column"
)

canonical_dim2_column <- find_first_column(
  colnames(canonical_raw),
  c(
    "DDR_dim2",
    "DDR_dimension_2",
    "Dim2",
    "dimension_2",
    "Component_2"
  ),
  "canonical dimension 2 column"
)

canonical_pseudotime_candidates <- c(
  "Pseudotime",
  "pseudotime"
)

canonical_pseudotime_columns <-
  canonical_pseudotime_candidates[
    canonical_pseudotime_candidates %in%
      colnames(canonical_raw)
  ]

canonical_raw$id_key <- clean_id(
  canonical_raw[[canonical_id_column]]
)

if (anyDuplicated(canonical_raw$id_key)) {
  stop(
    "Duplicated canonical IDs were detected."
  )
}

canonical_match <- match(
  model_id_key,
  canonical_raw$id_key
)

if (any(is.na(canonical_match))) {
  stop(
    "Some alternative-model IDs were not found in canonical coordinates. ",
    "Number unmatched: ",
    sum(is.na(canonical_match))
  )
}

canonical_matched <- canonical_raw[
  canonical_match,
  ,
  drop = FALSE
]

canonical_coordinates <- cbind(
  as.numeric(
    canonical_matched[[canonical_dim1_column]]
  ),
  as.numeric(
    canonical_matched[[canonical_dim2_column]]
  )
)

colnames(canonical_coordinates) <- c(
  "canonical_dim1",
  "canonical_dim2"
)

if (any(!is.finite(canonical_coordinates))) {
  stop(
    "Canonical coordinates contain non-finite values."
  )
}

cat(
  "Matched canonical observations:",
  nrow(canonical_coordinates),
  "\n"
)

# ============================================================
# 6. Point colors
#
# Canonical pseudotime colors are used for every candidate.
# Thus, the same participant has the same color in every panel.
# ============================================================

if (length(canonical_pseudotime_columns) > 0L) {
  canonical_pseudotime <- as.numeric(
    canonical_matched[[canonical_pseudotime_columns[1L]]]
  )

  canonical_color_values <- minmax_scale(
    canonical_pseudotime
  )

  color_label <- "canonical pseudotime"
} else {
  canonical_color_values <- minmax_scale(
    canonical_coordinates[, 1L]
  )

  color_label <- "canonical DDR dimension 1"
}

point_palette <- hcl.colors(
  256L,
  palette = "Viridis"
)

color_indices <- floor(
  canonical_color_values * 255
) + 1L

color_indices <- pmax(
  1L,
  pmin(
    256L,
    color_indices
  )
)

point_colors <- point_palette[
  color_indices
]

# ============================================================
# 7. Fixed sample for pairwise-distance comparisons
# ============================================================

set.seed(20260915L)

distance_sample_size <- min(
  distance_sample_n,
  length(model_id_key)
)

distance_sample_indices <- sort(
  sample(
    seq_along(model_id_key),
    size = distance_sample_size,
    replace = FALSE
  )
)

fwrite(
  data.frame(
    id_key = model_id_key[
      distance_sample_indices
    ],
    stringsAsFactors = FALSE
  ),
  file.path(
    output_dir,
    "pairwise_distance_sample_ids.csv"
  )
)

cat(
  "Pairwise-distance sample size:",
  distance_sample_size,
  "\n"
)

# ============================================================
# 8. Fit all DDRTree parameter combinations
# ============================================================

result_list <- vector(
  mode = "list",
  length = nrow(parameter_grid)
)

coordinate_list <- vector(
  mode = "list",
  length = nrow(parameter_grid)
)

start_time_all <- proc.time()[["elapsed"]]

for (
  grid_index in seq_len(
    nrow(parameter_grid)
  )
) {
  current_ncenter <- parameter_grid$ncenter[
    grid_index
  ]

  current_gamma <- parameter_grid$gamma[
    grid_index
  ]

  model_name <- sprintf(
    "ncenter_%03d_gamma_%g",
    current_ncenter,
    current_gamma
  )

  cat(
    "\n[",
    grid_index,
    "/",
    nrow(parameter_grid),
    "] ",
    model_name,
    "\n",
    sep = ""
  )

  set.seed(fixed_seed)

  current_cds <- base_cds

  model_start_time <- proc.time()[["elapsed"]]

  current_cds <- reduceDimension(
    current_cds,
    max_components = 2,
    method = "DDRTree",
    norm_method = "none",
    pseudo_expr = 0,
    auto_param_selection = FALSE,
    scaling = FALSE,
    ncenter = current_ncenter,
    param.gamma = current_gamma,
    verbose = FALSE
  )

  elapsed_seconds <- proc.time()[["elapsed"]] -
    model_start_time

  current_coordinates <- t(
    reducedDimS(current_cds)
  )

  if (
    nrow(current_coordinates) !=
      length(model_id_key)
  ) {
    stop(
      "Unexpected number of observations for ",
      model_name
    )
  }

  if (ncol(current_coordinates) != 2L) {
    stop(
      "Unexpected number of dimensions for ",
      model_name
    )
  }

  alignment <- procrustes_align(
    candidate_coordinates =
      current_coordinates,
    canonical_coordinates =
      canonical_coordinates
  )

  distance_metrics <- calculate_distance_metrics(
    canonical_coordinates =
      canonical_coordinates,
    aligned_coordinates =
      alignment$aligned,
    sample_indices =
      distance_sample_indices
  )

  coordinate_table <- data.frame(
    id_key = model_id_key,
    raw_dim1 = current_coordinates[, 1L],
    raw_dim2 = current_coordinates[, 2L],
    aligned_dim1 = alignment$aligned[, 1L],
    aligned_dim2 = alignment$aligned[, 2L],
    canonical_dim1 = canonical_coordinates[, 1L],
    canonical_dim2 = canonical_coordinates[, 2L],
    canonical_color_value = canonical_color_values,
    stringsAsFactors = FALSE
  )

  coordinate_path <- file.path(
    coordinate_dir,
    paste0(
      model_name,
      "_coordinates.csv"
    )
  )

  model_path <- file.path(
    model_dir,
    paste0(
      model_name,
      ".rds"
    )
  )

  fwrite(
    coordinate_table,
    coordinate_path
  )

  saveRDS(
    current_cds,
    model_path
  )

  result_list[[grid_index]] <- data.frame(
    model_name = model_name,
    ncenter = current_ncenter,
    gamma = current_gamma,
    seed = fixed_seed,
    n_observations = nrow(current_coordinates),
    procrustes_similarity =
      alignment$similarity,
    procrustes_disparity =
      alignment$disparity,
    procrustes_rmse =
      alignment$rmse,
    distance_spearman =
      distance_metrics$spearman,
    normalized_stress =
      distance_metrics$stress,
    elapsed_seconds =
      elapsed_seconds,
    model_path =
      model_path,
    coordinate_path =
      coordinate_path,
    stringsAsFactors = FALSE
  )

  coordinate_list[[grid_index]] <-
    coordinate_table

  cat(
    "Procrustes similarity:",
    sprintf("%.4f", alignment$similarity),
    "\n"
  )

  cat(
    "Procrustes RMSE:",
    sprintf("%.5f", alignment$rmse),
    "\n"
  )

  cat(
    "Distance Spearman:",
    sprintf("%.4f", distance_metrics$spearman),
    "\n"
  )

  cat(
    "Normalized stress:",
    sprintf("%.4f", distance_metrics$stress),
    "\n"
  )

  cat(
    "Elapsed seconds:",
    sprintf("%.2f", elapsed_seconds),
    "\n"
  )

  rm(current_cds)
  invisible(gc())
}

total_elapsed_seconds <- proc.time()[["elapsed"]] -
  start_time_all

grid_results <- rbindlist(
  result_list,
  use.names = TRUE,
  fill = TRUE
)

grid_results[, rank_procrustes := frank(
  procrustes_rmse,
  ties.method = "min"
)]

grid_results[, rank_distance := frank(
  -distance_spearman,
  ties.method = "min"
)]

grid_results[, rank_stress := frank(
  normalized_stress,
  ties.method = "min"
)]

grid_results[, combined_rank := (
  rank_procrustes +
    rank_distance +
    rank_stress
) / 3]

setorder(
  grid_results,
  combined_rank,
  procrustes_rmse,
  -distance_spearman
)

grid_results[, overall_rank := seq_len(.N)]

fwrite(
  grid_results,
  file.path(
    output_dir,
    "alternative_8metric_DDRTree_parameter_grid_results.csv"
  )
)

cat(
  "\nTotal elapsed seconds:",
  total_elapsed_seconds,
  "\n"
)

cat("\nTop parameter combinations:\n")

print(
  grid_results[
    1:min(15L, .N),
    .(
      overall_rank,
      ncenter,
      gamma,
      procrustes_similarity,
      procrustes_rmse,
      distance_spearman,
      normalized_stress,
      elapsed_seconds
    )
  ]
)

# ============================================================
# 9. Reorder coordinate list according to ranking
# ============================================================

original_model_order <- vapply(
  result_list,
  function(x) {
    x$model_name[1L]
  },
  character(1L)
)

ranked_coordinate_list <- lapply(
  grid_results$model_name,
  function(current_model_name) {
    list_index <- match(
      current_model_name,
      original_model_order
    )

    coordinate_list[[list_index]]
  }
)

# ============================================================
# 10. Full 42-model overview figure
# ============================================================

plot_all_models <- function() {
  old_par <- par(
    mfrow = c(
      length(gamma_grid),
      length(ncenter_grid)
    ),
    mar = c(1.2, 1.2, 2.7, 0.4),
    oma = c(3, 3, 4, 1)
  )

  on.exit(
    par(old_par),
    add = TRUE
  )

  for (
    current_gamma in gamma_grid
  ) {
    for (
      current_ncenter in ncenter_grid
    ) {
      result_row <- grid_results[
        ncenter == current_ncenter &
          gamma == current_gamma
      ]

      coordinate_index <- match(
        result_row$model_name,
        grid_results$model_name
      )

      coordinate_table <-
        ranked_coordinate_list[[coordinate_index]]

      panel_title <- paste0(
        "n=",
        current_ncenter,
        ", gamma=",
        current_gamma,
        "\n",
        "rho=",
        sprintf(
          "%.3f",
          result_row$distance_spearman
        ),
        ", RMSE=",
        sprintf(
          "%.3f",
          result_row$procrustes_rmse
        )
      )

      cgm_base_plot(
        coordinate_table$aligned_dim1,
        coordinate_table$aligned_dim2,
        pch = 16,
        cex = 0.08,
        col = point_colors,
        axes = FALSE,
        xlab = "",
        ylab = "",
        main = panel_title,
        asp = 1
      )

      box(
        col = "#999999",
        lwd = 0.5
      )
    }
  }

  cgm_base_mtext(
    "Alternative 8-metric DDRTree parameter grid aligned to the canonical model",
    outer = TRUE,
    side = 3,
    line = 1.5,
    cex = 1.4,
    font = 2
  )

  cgm_base_mtext(
    paste0(
      "All models: 2 dimensions, seed=",
      fixed_seed,
      "; point color=",
      color_label
    ),
    outer = TRUE,
    side = 1,
    line = 1,
    cex = 0.9
  )
}

cgm_pdf(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_all.pdf"
  ),
  width = 21,
  height = 18
)

plot_all_models()
dev.off()

cgm_png(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_all.png"
  ),
  width = 6300,
  height = 5400,
  res = 300
)

plot_all_models()
dev.off()

cgm_tiff(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_all.tiff"
  ),
  width = 21,
  height = 18,
  units = "in",
  res = 600,
  compression = "lzw"
)

plot_all_models()
dev.off()

# ============================================================
# 11. Top 12 models plus canonical reference
# ============================================================

number_of_top_models <- min(
  12L,
  nrow(grid_results)
)

plot_top_models <- function() {
  old_par <- par(
    mfrow = c(4L, 4L),
    mar = c(2.3, 2.3, 3.2, 0.8),
    oma = c(3, 3, 4, 1)
  )

  on.exit(
    par(old_par),
    add = TRUE
  )

  canonical_plot_table <- data.frame(
    aligned_dim1 = canonical_coordinates[, 1L],
    aligned_dim2 = canonical_coordinates[, 2L]
  )

  draw_embedding(
    coordinate_table =
      canonical_plot_table,
    point_colors =
      point_colors,
    plot_title =
      "Canonical 8-metric DDRTree",
    subtitle_text =
      "Reference",
    point_cex = 0.18
  )

  for (
    rank_index in seq_len(
      number_of_top_models
    )
  ) {
    result_row <- grid_results[
      rank_index
    ]

    coordinate_table <-
      ranked_coordinate_list[[rank_index]]

    title_text <- paste0(
      "Rank ",
      rank_index,
      ": ncenter=",
      result_row$ncenter,
      ", gamma=",
      result_row$gamma
    )

    subtitle_text <- paste0(
      "rho=",
      sprintf(
        "%.3f",
        result_row$distance_spearman
      ),
      ", stress=",
      sprintf(
        "%.3f",
        result_row$normalized_stress
      ),
      "\nRMSE=",
      sprintf(
        "%.4f",
        result_row$procrustes_rmse
      )
    )

    draw_embedding(
      coordinate_table =
        coordinate_table,
      point_colors =
        point_colors,
      plot_title =
        title_text,
      subtitle_text =
        subtitle_text,
      point_cex = 0.18
    )
  }

  number_used_panels <- 1L +
    number_of_top_models

  number_empty_panels <- 16L -
    number_used_panels

  if (number_empty_panels > 0L) {
    for (
      empty_index in seq_len(
        number_empty_panels
      )
    ) {
      plot.new()
    }
  }

  cgm_base_mtext(
    "Top alternative-metric DDRTree models aligned to the canonical embedding",
    outer = TRUE,
    side = 3,
    line = 1.5,
    cex = 1.4,
    font = 2
  )

  cgm_base_mtext(
    paste0(
      "Ranking combines Procrustes RMSE, ",
      "pairwise-distance Spearman correlation and normalized stress"
    ),
    outer = TRUE,
    side = 1,
    line = 1,
    cex = 0.9
  )
}

cgm_pdf(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_top12.pdf"
  ),
  width = 16,
  height = 16
)

plot_top_models()
dev.off()

cgm_png(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_top12.png"
  ),
  width = 4800,
  height = 4800,
  res = 300
)

plot_top_models()
dev.off()

cgm_tiff(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_top12.tiff"
  ),
  width = 16,
  height = 16,
  units = "in",
  res = 600,
  compression = "lzw"
)

plot_top_models()
dev.off()

# ============================================================
# 12. Metric ranking figure
# ============================================================

top_plot_data <- as.data.frame(
  grid_results[
    1:number_of_top_models
  ]
)

top_plot_data$model_label <- paste0(
  "n",
  top_plot_data$ncenter,
  "_g",
  top_plot_data$gamma
)

plot_metric_ranking <- function() {
  old_par <- par(
    mfrow = c(1L, 3L),
    mar = c(8, 4.5, 3.5, 1)
  )

  on.exit(
    par(old_par),
    add = TRUE
  )

  barplot(
    height =
      top_plot_data$procrustes_rmse,
    names.arg =
      top_plot_data$model_label,
    las = 2,
    col = "#4477AA",
    border = NA,
    ylab = "Procrustes RMSE",
    main = "Lower is better"
  )

  barplot(
    height =
      top_plot_data$distance_spearman,
    names.arg =
      top_plot_data$model_label,
    las = 2,
    col = "#228833",
    border = NA,
    ylab = "Pairwise-distance Spearman",
    main = "Higher is better",
    ylim = c(
      0,
      max(
        1,
        top_plot_data$distance_spearman
      )
    )
  )

  barplot(
    height =
      top_plot_data$normalized_stress,
    names.arg =
      top_plot_data$model_label,
    las = 2,
    col = "#CC6677",
    border = NA,
    ylab = "Normalized stress",
    main = "Lower is better"
  )
}

cgm_pdf(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_metrics.pdf"
  ),
  width = 15,
  height = 6
)

plot_metric_ranking()
dev.off()

cgm_png(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_metrics.png"
  ),
  width = 4500,
  height = 1800,
  res = 300
)

plot_metric_ranking()
dev.off()

cgm_tiff(
  file.path(
    figure_dir,
    "alternative_8metric_DDRTree_parameter_grid_metrics.tiff"
  ),
  width = 15,
  height = 6,
  units = "in",
  res = 600,
  compression = "lzw"
)

plot_metric_ranking()
dev.off()

# ============================================================
# 13. Save analysis metadata
# ============================================================

metadata_lines <- c(
  paste0(
    "Alternative source model: ",
    alternative_model_path
  ),
  paste0(
    "Canonical coordinates: ",
    canonical_coordinate_path
  ),
  paste0(
    "Number of observations: ",
    length(model_id_key)
  ),
  paste0(
    "Number of features: ",
    nrow(exprs(base_cds))
  ),
  paste0(
    "DDRTree dimensions: 2"
  ),
  paste0(
    "ncenter grid: ",
    paste(ncenter_grid, collapse = ", ")
  ),
  paste0(
    "gamma grid: ",
    paste(gamma_grid, collapse = ", ")
  ),
  paste0(
    "Fixed random seed: ",
    fixed_seed
  ),
  paste0(
    "Distance sample size: ",
    distance_sample_size
  ),
  paste0(
    "Total combinations: ",
    nrow(parameter_grid)
  ),
  paste0(
    "Total elapsed seconds: ",
    round(total_elapsed_seconds, 3)
  ),
  paste0(
    "Best ncenter: ",
    grid_results$ncenter[1L]
  ),
  paste0(
    "Best gamma: ",
    grid_results$gamma[1L]
  ),
  paste0(
    "Best Procrustes RMSE: ",
    grid_results$procrustes_rmse[1L]
  ),
  paste0(
    "Best distance Spearman: ",
    grid_results$distance_spearman[1L]
  ),
  paste0(
    "Best normalized stress: ",
    grid_results$normalized_stress[1L]
  )
)

writeLines(
  metadata_lines,
  file.path(
    output_dir,
    "alternative_8metric_DDRTree_parameter_grid_metadata.txt"
  )
)

cat("\nBest model:\n")

print(
  grid_results[
    1L,
    .(
      overall_rank,
      model_name,
      ncenter,
      gamma,
      procrustes_similarity,
      procrustes_rmse,
      distance_spearman,
      normalized_stress,
      model_path
    )
  ]
)

cat("\nSaved output directory:\n")
cat(output_dir, "\n")

cat("\nCompleted successfully.\n")

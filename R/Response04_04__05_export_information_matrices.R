# Used by manuscript/response entries: Response04_04
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_04__05_export_information_matrices.R
# 원본: Code_availability/R/reviewer_4_3_export_information_matrices.R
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

# ============================================================
# 1. Paths
# ============================================================

project_dir <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2"
)

canonical_model_path <- file.path(
  project_dir,
  "ddrtree_gridsearch",
  "rds",
  "cds_ncenter_80_gamma_10.rds"
)

alternative_model_path <- file.path(
  project_dir,
  "reviewer_4_3_newmetrics",
  "selected_ncenter40_gamma5",
  "alternative_40_5_ordered_SE_root.rds"
)

output_dir <- file.path(
  project_dir,
  "reviewer_4_3_newmetrics",
  "information_preservation"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(canonical_model_path)) {
  stop(
    "Canonical model not found: ",
    canonical_model_path
  )
}

if (!file.exists(alternative_model_path)) {
  stop(
    "Alternative model not found: ",
    alternative_model_path
  )
}

# ============================================================
# 2. ID cleaning
# ============================================================

clean_id <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.0+$", "", x)
}

# ============================================================
# 3. Load models
# ============================================================

canonical_cds <- readRDS(
  canonical_model_path
)

alternative_cds <- readRDS(
  alternative_model_path
)

cat(
  "Canonical observations:",
  ncol(exprs(canonical_cds)),
  "\n"
)

cat(
  "Alternative observations:",
  ncol(exprs(alternative_cds)),
  "\n"
)

cat(
  "Canonical features:",
  nrow(exprs(canonical_cds)),
  "\n"
)

cat(
  "Alternative features:",
  nrow(exprs(alternative_cds)),
  "\n"
)

cat("\nCanonical feature names:\n")
print(rownames(exprs(canonical_cds)))

cat("\nAlternative feature names:\n")
print(rownames(exprs(alternative_cds)))

# ============================================================
# 4. Extract exact model input matrices
# ============================================================

canonical_expression <- as.matrix(
  exprs(canonical_cds)
)

alternative_expression <- as.matrix(
  exprs(alternative_cds)
)

canonical_ids <- clean_id(
  colnames(canonical_expression)
)

alternative_ids <- clean_id(
  colnames(alternative_expression)
)

if (anyDuplicated(canonical_ids)) {
  stop(
    "Canonical model contains duplicated IDs."
  )
}

if (anyDuplicated(alternative_ids)) {
  stop(
    "Alternative model contains duplicated IDs."
  )
}

common_ids <- intersect(
  canonical_ids,
  alternative_ids
)

common_ids <- alternative_ids[
  alternative_ids %in% common_ids
]

cat(
  "\nMatched observations:",
  length(common_ids),
  "\n"
)

if (length(common_ids) != 7671L) {
  warning(
    "Expected 7671 matched observations, but found ",
    length(common_ids),
    "."
  )
}

canonical_match <- match(
  common_ids,
  canonical_ids
)

alternative_match <- match(
  common_ids,
  alternative_ids
)

canonical_expression_matched <-
  canonical_expression[
    ,
    canonical_match,
    drop = FALSE
  ]

alternative_expression_matched <-
  alternative_expression[
    ,
    alternative_match,
    drop = FALSE
  ]

# Convert from features x patients to patients x features
canonical_input_matrix <- t(
  canonical_expression_matched
)

alternative_input_matrix <- t(
  alternative_expression_matched
)

# ============================================================
# 5. Extract 2D coordinates
# ============================================================

canonical_coordinates_all <- t(
  reducedDimS(canonical_cds)
)

alternative_coordinates_all <- t(
  reducedDimS(alternative_cds)
)

canonical_coordinates <- canonical_coordinates_all[
  canonical_match,
  1:2,
  drop = FALSE
]

alternative_coordinates <- alternative_coordinates_all[
  alternative_match,
  1:2,
  drop = FALSE
]

# ============================================================
# 6. Create export tables
# ============================================================

canonical_input_table <- data.frame(
  id_key = common_ids,
  canonical_input_matrix,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

alternative_input_table <- data.frame(
  id_key = common_ids,
  alternative_input_matrix,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

canonical_coordinate_table <- data.frame(
  id_key = common_ids,
  DDR_dim1 = canonical_coordinates[, 1L],
  DDR_dim2 = canonical_coordinates[, 2L],
  stringsAsFactors = FALSE
)

alternative_coordinate_table <- data.frame(
  id_key = common_ids,
  DDR_dim1 = alternative_coordinates[, 1L],
  DDR_dim2 = alternative_coordinates[, 2L],
  stringsAsFactors = FALSE
)

# ============================================================
# 7. Validate values
# ============================================================

canonical_input_values <- as.matrix(
  canonical_input_table[
    ,
    setdiff(
      colnames(canonical_input_table),
      "id_key"
    ),
    drop = FALSE
  ]
)

alternative_input_values <- as.matrix(
  alternative_input_table[
    ,
    setdiff(
      colnames(alternative_input_table),
      "id_key"
    ),
    drop = FALSE
  ]
)

validation_summary <- data.frame(
  model = c(
    "Canonical 8 metrics",
    "Alternative 8 metrics (40/5)"
  ),
  n_observations = c(
    nrow(canonical_input_table),
    nrow(alternative_input_table)
  ),
  n_features = c(
    ncol(canonical_input_values),
    ncol(alternative_input_values)
  ),
  n_missing_input = c(
    sum(is.na(canonical_input_values)),
    sum(is.na(alternative_input_values))
  ),
  n_nonfinite_input = c(
    sum(!is.finite(canonical_input_values)),
    sum(!is.finite(alternative_input_values))
  ),
  input_minimum = c(
    min(canonical_input_values, na.rm = TRUE),
    min(alternative_input_values, na.rm = TRUE)
  ),
  input_maximum = c(
    max(canonical_input_values, na.rm = TRUE),
    max(alternative_input_values, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)

cat("\nValidation summary:\n")
print(validation_summary)

if (
  any(validation_summary$n_missing_input > 0) ||
  any(validation_summary$n_nonfinite_input > 0)
) {
  stop(
    "Missing or non-finite model inputs were detected."
  )
}

# ============================================================
# 8. Save tables
# ============================================================

fwrite(
  canonical_input_table,
  file.path(
    output_dir,
    "canonical_8metric_exact_model_input_7671.csv"
  )
)

fwrite(
  alternative_input_table,
  file.path(
    output_dir,
    "alternative_8metric_40_5_exact_model_input_7671.csv"
  )
)

fwrite(
  canonical_coordinate_table,
  file.path(
    output_dir,
    "canonical_8metric_DDRTree_coordinates_7671.csv"
  )
)

fwrite(
  alternative_coordinate_table,
  file.path(
    output_dir,
    "alternative_8metric_40_5_DDRTree_coordinates_7671.csv"
  )
)

fwrite(
  validation_summary,
  file.path(
    output_dir,
    "information_preservation_input_validation.csv"
  )
)

# ============================================================
# 9. Save matched ID list
# ============================================================

fwrite(
  data.frame(
    id_key = common_ids,
    stringsAsFactors = FALSE
  ),
  file.path(
    output_dir,
    "information_preservation_common_ids_7671.csv"
  )
)

cat("\nSaved files:\n")

print(
  list.files(
    output_dir,
    full.names = TRUE
  )
)

cat("\nCompleted successfully.\n")

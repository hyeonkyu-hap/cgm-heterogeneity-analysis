# Used by manuscript/response entries: Response04_03
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_03__03_ILR_fit.R
# 원본: Code_availability/R/ddrtree_ILR_step1.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

#!/usr/bin/env Rscript

# ============================================================
# Reviewer 4-3
# Compositional sensitivity analysis
#
# Seven-feature ILR DDRTree model:
#   TITR
#   HBGI
#   LBGI
#   CV
#   MAGE
#   ILR1: TAR relative to TBR
#   ILR2: TIR relative to out-of-range exposure
#
# Settings are matched to the previous TIR-ablation model:
#   random seed = 1234
#   ncenter = 80
#   gamma = 10
#   dimensions = 2
# ============================================================


# ============================================================
# 01) Libraries
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(data.table)
  library(Biobase)
})

cat("R:", as.character(getRversion()), "\n")
cat("monocle:", as.character(packageVersion("monocle")), "\n")


# ============================================================
# 02) Paths
# ============================================================

PROJECT_DIR <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2"
)

INPUT_FILE <- file.path(
  PROJECT_DIR,
  "reviewer_4_3_compositional_sensitivity",
  "REF_mapped_obs_with_clinical_cluster_ILR.csv"
)

CANONICAL_FILE <- file.path(
  PROJECT_DIR,
  "ddrtree_inputs",
  "ddrtree_output.csv"
)

OUTPUT_DIR <- file.path(
  PROJECT_DIR,
  "reviewer_4_3_compositional_sensitivity",
  "ILR_7feature_DDRTree"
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

dir.create(
  OUTPUT_DIR,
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

dir.create(
  TABLE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


if (!file.exists(INPUT_FILE)) {
  stop(
    paste(
      "ILR input file not found:",
      INPUT_FILE
    )
  )
}

if (!file.exists(CANONICAL_FILE)) {
  stop(
    paste(
      "Canonical reference file not found:",
      CANONICAL_FILE
    )
  )
}


# ============================================================
# 03) Model settings
# ============================================================

RANDOM_SEED <- 1234
NCENTER <- 80
PARAM_GAMMA <- 10
MAX_COMPONENTS <- 2

FEATURE_COLUMNS <- c(
  "TITR",
  "HBGI",
  "LBGI",
  "CV",
  "MAGE",
  "range_ILR1_TAR_vs_TBR",
  "range_ILR2_TIR_vs_out_of_range"
)


# ============================================================
# 04) Utility functions
# ============================================================

normalize_id <- function(x) {

  x <- trimws(
    as.character(x)
  )

  sub(
    "\\.0+$",
    "",
    x
  )
}


standardize_feature <- function(x) {

  x <- as.numeric(x)

  feature_mean <- mean(
    x,
    na.rm = TRUE
  )

  feature_sd <- sd(
    x,
    na.rm = TRUE
  )

  if (
    !is.finite(feature_sd) ||
    feature_sd == 0
  ) {
    stop(
      "A feature has zero or invalid standard deviation."
    )
  }

  (
    x - feature_mean
  ) / feature_sd
}


extract_coordinates <- function(
  cds_object,
  model_label
) {

  coordinates <- t(
    reducedDimS(cds_object)
  )

  if (ncol(coordinates) != 2) {
    stop(
      paste(
        "Expected two DDRTree dimensions but found",
        ncol(coordinates)
      )
    )
  }

  coordinate_ids <- rownames(
    coordinates
  )

  if (
    is.null(coordinate_ids) ||
    any(coordinate_ids == "")
  ) {
    coordinate_ids <- colnames(
      exprs(cds_object)
    )
  }

  result <- data.table(
    id = normalize_id(
      coordinate_ids
    ),
    model = model_label,
    DDR_dim1 = coordinates[, 1],
    DDR_dim2 = coordinates[, 2]
  )

  if (anyDuplicated(result$id)) {
    stop(
      "Duplicated IDs were found in the extracted coordinates."
    )
  }

  result
}


# ============================================================
# 05) Load ILR-transformed reference data
# ============================================================

ref_data <- fread(
  INPUT_FILE
)

cat("\nInput rows:", nrow(ref_data), "\n")
cat("Input columns:", ncol(ref_data), "\n")


required_columns <- c(
  "id",
  FEATURE_COLUMNS
)

missing_columns <- setdiff(
  required_columns,
  names(ref_data)
)

if (length(missing_columns) > 0) {
  stop(
    paste(
      "Missing required columns:",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  )
}


ref_data[
  ,
  id := normalize_id(id)
]


if (anyDuplicated(ref_data$id)) {
  stop(
    "Duplicated participant IDs were detected."
  )
}


for (feature_name in FEATURE_COLUMNS) {

  ref_data[
    ,
    (feature_name) := suppressWarnings(
      as.numeric(
        get(feature_name)
      )
    )
  ]
}


complete_feature_mask <- complete.cases(
  ref_data[
    ,
    ..FEATURE_COLUMNS
  ]
)


cat(
  "Rows with complete seven-feature data:",
  sum(complete_feature_mask),
  "/",
  nrow(ref_data),
  "\n"
)


if (!all(complete_feature_mask)) {

  missing_summary <- ref_data[
    ,
    lapply(
      .SD,
      function(x) sum(is.na(x))
    ),
    .SDcols = FEATURE_COLUMNS
  ]

  print(missing_summary)

  stop(
    "Missing values were detected in the ILR feature set."
  )
}


if (nrow(ref_data) != 7671) {
  stop(
    paste(
      "Expected 7,671 participants but found",
      nrow(ref_data)
    )
  )
}


# ============================================================
# 06) Restrict and order participants using canonical IDs
# ============================================================

canonical_data <- fread(
  CANONICAL_FILE
)

if (!"id" %in% names(canonical_data)) {
  stop(
    "The canonical file does not contain an id column."
  )
}

canonical_data[
  ,
  id := normalize_id(id)
]

canonical_ids <- canonical_data$id


if (anyDuplicated(canonical_ids)) {
  stop(
    "Duplicated IDs were detected in the canonical data."
  )
}


missing_from_ilr <- setdiff(
  canonical_ids,
  ref_data$id
)

if (length(missing_from_ilr) > 0) {
  stop(
    paste(
      length(missing_from_ilr),
      "canonical IDs were not found in the ILR data."
    )
  )
}


ref_data[
  ,
  canonical_order := match(
    id,
    canonical_ids
  )
]

ref_data <- ref_data[
  !is.na(canonical_order)
]

setorder(
  ref_data,
  canonical_order
)


if (!identical(
  ref_data$id,
  canonical_ids
)) {
  stop(
    "ILR data could not be ordered identically to canonical data."
  )
}


cat(
  "Participants matched to canonical order:",
  nrow(ref_data),
  "\n"
)


# ============================================================
# 07) Standardize the seven features
# ============================================================

standardized_data <- copy(
  ref_data[
    ,
    c(
      "id",
      FEATURE_COLUMNS
    ),
    with = FALSE
  ]
)


for (feature_name in FEATURE_COLUMNS) {

  standardized_data[
    ,
    (feature_name) := standardize_feature(
      get(feature_name)
    )
  ]
}


standardization_summary <- rbindlist(
  lapply(
    FEATURE_COLUMNS,
    function(feature_name) {

      original_values <- ref_data[[feature_name]]

      standardized_values <- standardized_data[[feature_name]]

      data.table(
        feature = feature_name,
        original_mean = mean(
          original_values
        ),
        original_sd = sd(
          original_values
        ),
        standardized_mean = mean(
          standardized_values
        ),
        standardized_sd = sd(
          standardized_values
        ),
        original_minimum = min(
          original_values
        ),
        original_maximum = max(
          original_values
        )
      )
    }
  )
)


cat("\nStandardization summary:\n")
print(standardization_summary)


fwrite(
  standardization_summary,
  file.path(
    TABLE_DIR,
    "ILR_7feature_standardization_summary.csv"
  )
)


# ============================================================
# 08) Construct feature-by-participant matrix
# ============================================================

feature_matrix <- t(
  as.matrix(
    standardized_data[
      ,
      ..FEATURE_COLUMNS
    ]
  )
)

storage.mode(
  feature_matrix
) <- "double"


rownames(
  feature_matrix
) <- FEATURE_COLUMNS

colnames(
  feature_matrix
) <- standardized_data$id


if (
  nrow(feature_matrix) != 7 ||
  ncol(feature_matrix) != 7671
) {
  stop(
    paste(
      "Unexpected feature-matrix dimensions:",
      paste(
        dim(feature_matrix),
        collapse = " x "
      )
    )
  )
}


if (any(!is.finite(feature_matrix))) {
  stop(
    "The standardized feature matrix contains non-finite values."
  )
}


cat(
  "\nFeature matrix dimensions:",
  nrow(feature_matrix),
  "features x",
  ncol(feature_matrix),
  "participants\n"
)


# ============================================================
# 09) Construct Monocle CellDataSet
# ============================================================

participant_metadata <- data.frame(
  id = standardized_data$id,
  row.names = standardized_data$id,
  stringsAsFactors = FALSE
)


feature_metadata <- data.frame(
  feature_short_name = FEATURE_COLUMNS,
  row.names = FEATURE_COLUMNS,
  stringsAsFactors = FALSE
)


pd <- new(
  "AnnotatedDataFrame",
  data = participant_metadata
)

fd <- new(
  "AnnotatedDataFrame",
  data = feature_metadata
)


cds_ilr <- newCellDataSet(
  feature_matrix,
  phenoData = pd,
  featureData = fd,
  lowerDetectionLimit = 0,
  expressionFamily = uninormal()
)


# All seven features are used for ordering
cds_ilr <- setOrderingFilter(
  cds_ilr,
  FEATURE_COLUMNS
)


# ============================================================
# 10) Fit DDRTree
# ============================================================

set.seed(
  RANDOM_SEED
)

cat("\nFitting seven-feature ILR DDRTree model...\n")
start_time <- Sys.time()


cds_ilr <- reduceDimension(
  cds_ilr,
  max_components = MAX_COMPONENTS,
  reduction_method = "DDRTree",
  norm_method = "none",
  pseudo_expr = 0,
  relative_expr = FALSE,
  auto_param_selection = FALSE,
  ncenter = NCENTER,
  gamma = PARAM_GAMMA,
  verbose = TRUE
)


elapsed_seconds <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)


cat(
  "\nILR DDRTree model completed in",
  round(
    elapsed_seconds,
    2
  ),
  "seconds.\n"
)


# ============================================================
# 11) Validate fitted model
# ============================================================

reduced_coordinates <- t(
  reducedDimS(cds_ilr)
)


cat(
  "Reduced coordinate dimensions:",
  paste(
    dim(reduced_coordinates),
    collapse = " x "
  ),
  "\n"
)


if (
  nrow(reduced_coordinates) != 7671 ||
  ncol(reduced_coordinates) != 2
) {
  stop(
    "Unexpected DDRTree coordinate dimensions."
  )
}


if (any(!is.finite(reduced_coordinates))) {
  stop(
    "Non-finite DDRTree coordinates were detected."
  )
}


# ============================================================
# 12) Save fitted model and coordinates
# ============================================================

MODEL_FILE <- file.path(
  MODEL_DIR,
  "DDRTree_2D_7features_ILR_seed1234.rds"
)


COORDINATE_FILE <- file.path(
  COORDINATE_DIR,
  "DDRTree_7features_ILR_coordinates_7671.csv"
)


saveRDS(
  cds_ilr,
  MODEL_FILE
)


coordinates_ilr <- extract_coordinates(
  cds_object = cds_ilr,
  model_label = "7-feature ILR compositional model"
)


coordinates_ilr[
  ,
  canonical_order := match(
    id,
    canonical_ids
  )
]

setorder(
  coordinates_ilr,
  canonical_order
)

coordinates_ilr[
  ,
  canonical_order := NULL
]


if (
  nrow(coordinates_ilr) != 7671 ||
  uniqueN(coordinates_ilr$id) != 7671
) {
  stop(
    "The final ILR coordinate file does not contain 7,671 unique participants."
  )
}


if (!identical(
  coordinates_ilr$id,
  canonical_ids
)) {
  stop(
    "The ILR coordinate order does not match the canonical order."
  )
}


fwrite(
  coordinates_ilr,
  COORDINATE_FILE
)


model_metadata <- data.table(
  model = "7-feature ILR compositional model",
  n_participants = nrow(coordinates_ilr),
  n_features = length(FEATURE_COLUMNS),
  feature_names = paste(
    FEATURE_COLUMNS,
    collapse = "; "
  ),
  random_seed = RANDOM_SEED,
  ncenter = NCENTER,
  gamma = PARAM_GAMMA,
  max_components = MAX_COMPONENTS,
  zero_replacement_percent = 0.01,
  elapsed_seconds = elapsed_seconds,
  model_file = MODEL_FILE,
  coordinate_file = COORDINATE_FILE
)


fwrite(
  model_metadata,
  file.path(
    TABLE_DIR,
    "ILR_7feature_model_metadata.csv"
  )
)


# ============================================================
# 13) Completion summary
# ============================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("ILR DDRTree fitting completed successfully\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

cat("Participants:", nrow(coordinates_ilr), "\n")
cat("Features:", length(FEATURE_COLUMNS), "\n")

cat("\nSaved model:\n")
cat(MODEL_FILE, "\n")

cat("\nSaved coordinates:\n")
cat(COORDINATE_FILE, "\n")

cat("\nOutput directory:\n")
cat(OUTPUT_DIR, "\n")

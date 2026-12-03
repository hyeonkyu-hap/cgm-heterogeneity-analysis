# Used by manuscript/response entries: Response04_03
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_03__01_TIR_ablation_fit.R
# 원본: Code_availability/R/ddrtree_TIR_ablation_step1.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# TIR-ablation sensitivity analysis: Step 1
#
# Generate paired 2D DDRTree models using:
#   A) Original eight features
#   B) Seven features after excluding TIR (70_to_180)
#
# Both models use:
#   - Exact processed matrix from the recovered original CDS
#   - The same 7,676 observations
#   - The same seed and DDRTree parameters
#
# orderCells() is not performed in this step.
# ============================================================


# ============================================================
# 01) Libraries
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(data.table)
})

cat("R:", as.character(getRversion()), "\n")
cat("monocle:", as.character(packageVersion("monocle")), "\n")


# ============================================================
# 02) Paths
# ============================================================

PROJECT_DIR <- "/CGM_PROJECT/results_ref_query_pipeline_v2"

ORIGINAL_MODEL_PATH <- file.path(
  PROJECT_DIR,
  "ddrtree_gridsearch",
  "rds",
  "cds_ncenter_80_gamma_10.rds"
)

CANONICAL_PATH <- file.path(
  PROJECT_DIR,
  "ddrtree_inputs",
  "ddrtree_output.csv"
)

OUTPUT_DIR <- file.path(
  PROJECT_DIR,
  "ddrtree_TIR_ablation"
)

MODEL_DIR <- file.path(
  OUTPUT_DIR,
  "models"
)

COORDINATE_DIR <- file.path(
  OUTPUT_DIR,
  "coordinates"
)

FIGURE_DIR <- file.path(
  OUTPUT_DIR,
  "figures"
)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(MODEL_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(COORDINATE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(ORIGINAL_MODEL_PATH)) {
  stop(paste("Original CDS not found:", ORIGINAL_MODEL_PATH))
}

if (!file.exists(CANONICAL_PATH)) {
  stop(paste("Canonical output not found:", CANONICAL_PATH))
}


# ============================================================
# 03) Model settings
# ============================================================

RANDOM_SEED <- 1234
NCENTER <- 80
PARAM_GAMMA <- 10
MAX_COMPONENTS <- 2

TIR_FEATURE <- "70_to_180"


# ============================================================
# 04) Helpers
# ============================================================

normalize_id <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.0+$", "", x)
}

normalize_01 <- function(x) {
  x <- as.numeric(x)

  minimum <- min(x, na.rm = TRUE)
  maximum <- max(x, na.rm = TRUE)

  if (!is.finite(minimum) || !is.finite(maximum) || maximum == minimum) {
    return(rep(0.5, length(x)))
  }

  (x - minimum) / (maximum - minimum)
}

make_point_colors <- function(values, palette) {
  normalized <- normalize_01(values)

  index <- floor(
    normalized * (length(palette) - 1)
  ) + 1

  index <- pmax(
    1,
    pmin(length(palette), index)
  )

  palette[index]
}

create_clean_cds <- function(expression_matrix, pd_dataframe, fd_dataframe) {
  pd_object <- new(
    "AnnotatedDataFrame",
    data = pd_dataframe
  )

  fd_object <- new(
    "AnnotatedDataFrame",
    data = fd_dataframe
  )

  newCellDataSet(
    as.matrix(expression_matrix),
    phenoData = pd_object,
    featureData = fd_object,
    expressionFamily = uninormal()
  )
}

fit_ddrtree_2d <- function(cds_object, random_seed) {
  set.seed(random_seed)

  reduceDimension(
    cds_object,
    max_components = MAX_COMPONENTS,
    method = "DDRTree",
    norm_method = "none",
    pseudo_expr = 0,
    auto_param_selection = FALSE,
    scaling = FALSE,
    ncenter = NCENTER,
    param.gamma = PARAM_GAMMA,
    verbose = TRUE
  )
}

extract_coordinates <- function(cds_object, model_ids, model_label) {
  coordinates <- t(reducedDimS(cds_object))

  if (ncol(coordinates) != 2) {
    stop(
      paste(
        model_label,
        "did not generate two dimensions."
      )
    )
  }

  data.table(
    id = model_ids,
    model = model_label,
    DDR_dim1 = coordinates[, 1],
    DDR_dim2 = coordinates[, 2]
  )
}


# ============================================================
# 05) Load recovered original CDS
# ============================================================

cds_original <- readRDS(
  ORIGINAL_MODEL_PATH
)

expression_original <- exprs(
  cds_original
)

pd_original <- pData(
  cds_original
)

fd_original <- pData(
  featureData(cds_original)
)

cat("\nRecovered original CDS\n")
cat("Observations:", ncol(expression_original), "\n")
cat("Features:", nrow(expression_original), "\n")
cat("Feature names:\n")
print(rownames(expression_original))


# ============================================================
# 06) Validate and normalize model IDs
# ============================================================

if ("id" %in% colnames(pd_original)) {
  model_ids <- normalize_id(pd_original$id)
} else {
  model_ids <- normalize_id(colnames(expression_original))
}

if (length(model_ids) != ncol(expression_original)) {
  stop("Model IDs do not match expression matrix columns.")
}

if (anyDuplicated(model_ids) > 0) {
  stop("Duplicated model IDs detected.")
}

colnames(expression_original) <- model_ids
rownames(pd_original) <- model_ids

if (!TIR_FEATURE %in% rownames(expression_original)) {
  stop(
    paste(
      "TIR feature not found. Available features:",
      paste(rownames(expression_original), collapse = ", ")
    )
  )
}


# ============================================================
# 07) Define 8-feature and 7-feature matrices
# ============================================================

features_8 <- rownames(
  expression_original
)

features_7 <- setdiff(
  features_8,
  TIR_FEATURE
)

expression_8 <- expression_original[
  features_8,
  ,
  drop = FALSE
]

expression_7 <- expression_original[
  features_7,
  ,
  drop = FALSE
]

fd_8 <- fd_original[
  features_8,
  ,
  drop = FALSE
]

fd_7 <- fd_original[
  features_7,
  ,
  drop = FALSE
]

cat("\nEight-feature model:\n")
print(features_8)

cat("\nSeven-feature model without TIR:\n")
print(features_7)

cat("\nExcluded feature:", TIR_FEATURE, "\n")


# ============================================================
# 08) Create clean CellDataSet objects
# ============================================================

cds_8_refit <- create_clean_cds(
  expression_matrix = expression_8,
  pd_dataframe = pd_original,
  fd_dataframe = fd_8
)

cds_7_refit <- create_clean_cds(
  expression_matrix = expression_7,
  pd_dataframe = pd_original,
  fd_dataframe = fd_7
)


# ============================================================
# 09) Paired DDRTree fitting
# ============================================================

cat("\n")
cat("============================================\n")
cat("Fitting paired eight-feature model\n")
cat("============================================\n")

start_8 <- Sys.time()

cds_8_refit <- fit_ddrtree_2d(
  cds_object = cds_8_refit,
  random_seed = RANDOM_SEED
)

elapsed_8 <- as.numeric(
  difftime(
    Sys.time(),
    start_8,
    units = "secs"
  )
)

cat(
  "Eight-feature model completed in",
  round(elapsed_8, 2),
  "seconds.\n"
)


cat("\n")
cat("============================================\n")
cat("Fitting paired seven-feature model\n")
cat("============================================\n")

start_7 <- Sys.time()

cds_7_refit <- fit_ddrtree_2d(
  cds_object = cds_7_refit,
  random_seed = RANDOM_SEED
)

elapsed_7 <- as.numeric(
  difftime(
    Sys.time(),
    start_7,
    units = "secs"
  )
)

cat(
  "Seven-feature model completed in",
  round(elapsed_7, 2),
  "seconds.\n"
)


# ============================================================
# 10) Save fitted models
# ============================================================

MODEL_8_PATH <- file.path(
  MODEL_DIR,
  "DDRTree_2D_8features_paired_seed1234.rds"
)

MODEL_7_PATH <- file.path(
  MODEL_DIR,
  "DDRTree_2D_7features_without_TIR_paired_seed1234.rds"
)

saveRDS(
  cds_8_refit,
  MODEL_8_PATH
)

saveRDS(
  cds_7_refit,
  MODEL_7_PATH
)

cat("\nSaved 8-feature model:\n")
cat(MODEL_8_PATH, "\n")

cat("\nSaved 7-feature model:\n")
cat(MODEL_7_PATH, "\n")


# ============================================================
# 11) Extract all 7,676 coordinates
# ============================================================

coordinates_8_all <- extract_coordinates(
  cds_object = cds_8_refit,
  model_ids = model_ids,
  model_label = "8-feature paired refit"
)

coordinates_7_all <- extract_coordinates(
  cds_object = cds_7_refit,
  model_ids = model_ids,
  model_label = "7-feature without TIR"
)

coordinates_canonical_all <- extract_coordinates(
  cds_object = cds_original,
  model_ids = model_ids,
  model_label = "Canonical 8-feature model"
)

fwrite(
  coordinates_8_all,
  file.path(
    COORDINATE_DIR,
    "DDRTree_8features_coordinates_7676.csv"
  )
)

fwrite(
  coordinates_7_all,
  file.path(
    COORDINATE_DIR,
    "DDRTree_7features_without_TIR_coordinates_7676.csv"
  )
)

fwrite(
  coordinates_canonical_all,
  file.path(
    COORDINATE_DIR,
    "DDRTree_canonical_coordinates_7676.csv"
  )
)


# ============================================================
# 12) Restrict to canonical 7,671 subjects
# ============================================================

canonical <- fread(
  CANONICAL_PATH
)

canonical[, id := normalize_id(id)]

canonical_ids <- canonical$id

canonical_annotation <- canonical[
  ,
  .(
    id,
    canonical_Pseudotime = Pseudotime,
    canonical_State = State
  )
]

coordinates_8 <- coordinates_8_all[
  id %in% canonical_ids
]

coordinates_7 <- coordinates_7_all[
  id %in% canonical_ids
]

coordinates_canonical <- coordinates_canonical_all[
  id %in% canonical_ids
]

coordinates_8[
  ,
  canonical_order := match(id, canonical_ids)
]

coordinates_7[
  ,
  canonical_order := match(id, canonical_ids)
]

coordinates_canonical[
  ,
  canonical_order := match(id, canonical_ids)
]

setorder(
  coordinates_8,
  canonical_order
)

setorder(
  coordinates_7,
  canonical_order
)

setorder(
  coordinates_canonical,
  canonical_order
)

coordinates_8[, canonical_order := NULL]
coordinates_7[, canonical_order := NULL]
coordinates_canonical[, canonical_order := NULL]

coordinates_8 <- merge(
  coordinates_8,
  canonical_annotation,
  by = "id",
  all.x = TRUE,
  sort = FALSE
)

coordinates_7 <- merge(
  coordinates_7,
  canonical_annotation,
  by = "id",
  all.x = TRUE,
  sort = FALSE
)

coordinates_canonical <- merge(
  coordinates_canonical,
  canonical_annotation,
  by = "id",
  all.x = TRUE,
  sort = FALSE
)

coordinates_8[
  ,
  canonical_order := match(id, canonical_ids)
]

coordinates_7[
  ,
  canonical_order := match(id, canonical_ids)
]

coordinates_canonical[
  ,
  canonical_order := match(id, canonical_ids)
]

setorder(
  coordinates_8,
  canonical_order
)

setorder(
  coordinates_7,
  canonical_order
)

setorder(
  coordinates_canonical,
  canonical_order
)

coordinates_8[, canonical_order := NULL]
coordinates_7[, canonical_order := NULL]
coordinates_canonical[, canonical_order := NULL]


# ============================================================
# 13) Validate final subject sets
# ============================================================

validation_summary <- data.table(
  model = c(
    "Canonical 8-feature",
    "Paired 8-feature refit",
    "Paired 7-feature without TIR"
  ),
  n_rows = c(
    nrow(coordinates_canonical),
    nrow(coordinates_8),
    nrow(coordinates_7)
  ),
  n_unique_ids = c(
    uniqueN(coordinates_canonical$id),
    uniqueN(coordinates_8$id),
    uniqueN(coordinates_7$id)
  )
)

cat("\nFinal coordinate validation:\n")
print(validation_summary)

if (
  any(validation_summary$n_rows != 7671) ||
  any(validation_summary$n_unique_ids != 7671)
) {
  stop(
    "The final comparison sets do not contain exactly 7,671 unique IDs."
  )
}


# ============================================================
# 14) Save canonical 7,671 coordinates
# ============================================================

fwrite(
  coordinates_canonical,
  file.path(
    COORDINATE_DIR,
    "DDRTree_canonical_coordinates_7671.csv"
  )
)

fwrite(
  coordinates_8,
  file.path(
    COORDINATE_DIR,
    "DDRTree_8features_coordinates_7671.csv"
  )
)

fwrite(
  coordinates_7,
  file.path(
    COORDINATE_DIR,
    "DDRTree_7features_without_TIR_coordinates_7671.csv"
  )
)

fwrite(
  validation_summary,
  file.path(
    OUTPUT_DIR,
    "step1_validation_summary.csv"
  )
)


# ============================================================
# 15) Plot color based on canonical pseudotime
# ============================================================

pseudotime_palette <- hcl.colors(
  256,
  palette = "Viridis"
)

point_colors <- make_point_colors(
  coordinates_canonical$canonical_Pseudotime,
  pseudotime_palette
)

draw_panel <- function(
  coordinate_data,
  panel_title
) {
  cgm_base_plot(
    coordinate_data$DDR_dim1,
    coordinate_data$DDR_dim2,
    col = point_colors,
    pch = 16,
    cex = 0.3,
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = panel_title
  )
}


# ============================================================
# 16) Combined PDF
# ============================================================

COMBINED_PDF_PATH <- file.path(
  FIGURE_DIR,
  "DDRTree_TIR_ablation_step1_embeddings.pdf"
)

cgm_pdf(
  COMBINED_PDF_PATH,
  width = 15,
  height = 5,
  useDingbats = FALSE
)

par(
  mfrow = c(1, 3),
  mar = c(4.2, 4.2, 3, 1)
)

draw_panel(
  coordinates_canonical,
  "Canonical 8-feature DDRTree"
)

draw_panel(
  coordinates_8,
  "Paired 8-feature refit"
)

draw_panel(
  coordinates_7,
  "Paired 7-feature DDRTree\n(TIR excluded)"
)

dev.off()


# ============================================================
# 17) Combined PNG
# ============================================================

COMBINED_PNG_PATH <- file.path(
  FIGURE_DIR,
  "DDRTree_TIR_ablation_step1_embeddings.png"
)

cgm_png(
  COMBINED_PNG_PATH,
  width = 4500,
  height = 1500,
  res = 300
)

par(
  mfrow = c(1, 3),
  mar = c(4.2, 4.2, 3, 1)
)

draw_panel(
  coordinates_canonical,
  "Canonical 8-feature DDRTree"
)

draw_panel(
  coordinates_8,
  "Paired 8-feature refit"
)

draw_panel(
  coordinates_7,
  "Paired 7-feature DDRTree\n(TIR excluded)"
)

dev.off()


# ============================================================
# 18) Combined 600-dpi TIFF
# ============================================================

COMBINED_TIFF_PATH <- file.path(
  FIGURE_DIR,
  "DDRTree_TIR_ablation_step1_embeddings.tiff"
)

cgm_tiff(
  COMBINED_TIFF_PATH,
  width = 9000,
  height = 3000,
  res = 600,
  compression = "lzw"
)

par(
  mfrow = c(1, 3),
  mar = c(4.2, 4.2, 3, 1)
)

draw_panel(
  coordinates_canonical,
  "Canonical 8-feature DDRTree"
)

draw_panel(
  coordinates_8,
  "Paired 8-feature refit"
)

draw_panel(
  coordinates_7,
  "Paired 7-feature DDRTree\n(TIR excluded)"
)

dev.off()


# ============================================================
# 19) Save metadata
# ============================================================

metadata_lines <- c(
  paste("Original model:", ORIGINAL_MODEL_PATH),
  paste("Original observations:", ncol(expression_original)),
  paste("Canonical comparison observations:", nrow(canonical)),
  paste("Random seed:", RANDOM_SEED),
  paste("ncenter:", NCENTER),
  paste("param.gamma:", PARAM_GAMMA),
  paste("max_components:", MAX_COMPONENTS),
  paste("Eight features:", paste(features_8, collapse = ", ")),
  paste("Seven features:", paste(features_7, collapse = ", ")),
  paste("Excluded feature:", TIR_FEATURE),
  paste("Eight-feature elapsed seconds:", elapsed_8),
  paste("Seven-feature elapsed seconds:", elapsed_7)
)

writeLines(
  metadata_lines,
  file.path(
    OUTPUT_DIR,
    "step1_analysis_metadata.txt"
  )
)


# ============================================================
# 20) Final status
# ============================================================

cat("\n============================================\n")
cat("TIR-ablation Step 1 completed successfully.\n")
cat("============================================\n")

cat("\nCombined PDF:\n")
cat(COMBINED_PDF_PATH, "\n")

cat("\nCombined PNG:\n")
cat(COMBINED_PNG_PATH, "\n")

cat("\nCombined TIFF:\n")
cat(COMBINED_TIFF_PATH, "\n")

cat("\nModels:\n")
cat(MODEL_DIR, "\n")

cat("\nCoordinates:\n")
cat(COORDINATE_DIR, "\n")

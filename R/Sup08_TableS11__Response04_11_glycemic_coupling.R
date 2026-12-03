# CMC_RETAIN_MEASUREMENTS_ADJUST_MEDS_V1
# Used by manuscript/response entries: Sup08, TableS11, Response04_11
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Sup08_TableS11__Response04_11_glycemic_coupling.R
# 원본: Code_availability/R/reviewer_4_11_mathematical_coupling_final.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# Reviewer 4-11: Mathematical coupling sensitivity analysis
#
# Clean outcomes:
#   reviewer_4_10_integrated_CMC_data.csv
#
# Glycemic covariates:
#   0606_heterogenity_full_cohort_gmi_FIX.csv
#
# Pseudotime:
#   CMC_patient_TOTAL_FINAL_mapped_obs.csv
#
# Outcomes:
#   HOMA-B, IGI, CPI, DI
#
# Models:
#   1. Clinical covariates
#   2. Clinical covariates + fasting glucose
#   3. Clinical covariates + HbA1c
#   4. Clinical covariates + mean
#
# Adjust on the measured mean CGM glucose column, independently of GMI.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(mgcv)
})

options(stringsAsFactors = FALSE)
set.seed(1234)

# ------------------------------------------------------------
# 1. File paths
# ------------------------------------------------------------

outcome_file <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "reviewer_4_10_integrated_CMC_data.csv"
)

glycemia_file <- paste0(
  "/CGM_PROJECT/",
  "0606_heterogenity_full_cohort_gmi_FIX.csv"
)

mapping_file <- paste0(
  "/CGM_PROJECT/",
  "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

output_dir <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "reviewer_4_11_mathematical_coupling_final"
)

figure_dir <- file.path(output_dir, "figures")
table_dir  <- file.path(output_dir, "tables")
model_dir  <- file.path(output_dir, "models")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

for (file_name in c(
  outcome_file,
  glycemia_file,
  mapping_file
)) {

  if (!file.exists(file_name)) {
    stop("Input file does not exist:\n", file_name)
  }
}

# ------------------------------------------------------------
# 2. Helper functions
# ------------------------------------------------------------

find_id_column <- function(data_object, dataset_name) {

  candidates <- c(
    "merge_id",
    "merge_id_internal",
    "id",
    "original_id",
    "ID",
    "patient_id",
    "Patient_ID"
  )

  matched <- candidates[
    candidates %in% names(data_object)
  ]

  if (length(matched) == 0) {
    stop(
      "Could not identify ID column in ",
      dataset_name,
      ".\nAvailable columns:\n",
      paste(names(data_object), collapse = "\n")
    )
  }

  matched[1]
}


normalize_id <- function(x) {

  output <- trimws(as.character(x))

  output <- sub(
    "\\.0+$",
    "",
    output
  )

  output[
    output %in% c(
      "",
      "NA",
      "NaN",
      "NULL",
      "<NA>"
    )
  ] <- NA_character_

  output
}


clean_binary <- function(x) {

  if (is.logical(x)) {
    return(as.numeric(x))
  }

  x_character <- trimws(
    tolower(as.character(x))
  )

  output <- suppressWarnings(
    as.numeric(x_character)
  )

  output[
    x_character %in% c(
      "no",
      "n",
      "false",
      "none",
      "non-user",
      "nonuser",
      "negative"
    )
  ] <- 0

  output[
    x_character %in% c(
      "yes",
      "y",
      "true",
      "user",
      "positive"
    )
  ] <- 1

  output[
    !is.na(output) &
    output > 0
  ] <- 1

  output[
    !is.na(output) &
    output == 0
  ] <- 0

  output
}


format_p <- function(p_value) {

  if (is.na(p_value)) {
    return("NA")
  }

  if (p_value < 0.001) {
    return("<0.001")
  }

  sprintf("%.3f", p_value)
}


save_figure <- function(
    plot_object,
    filename,
    width,
    height
) {

  pdf_file <- file.path(
    figure_dir,
    paste0(filename, ".pdf")
  )

  png_file <- file.path(
    figure_dir,
    paste0(filename, ".png")
  )

  tiff_file <- file.path(
    figure_dir,
    paste0(filename, ".tiff")
  )

  cgm_ggsave(
    filename = pdf_file,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf,
    bg = "white"
  )

  cgm_ggsave(
    filename = png_file,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )

  cgm_ggsave(
    filename = tiff_file,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )

  message("Saved: ", pdf_file)
  message("Saved: ", png_file)
  message("Saved: ", tiff_file)
}


partial_rank_correlation <- function(
    model_data,
    outcome_column,
    adjustment_columns
) {

  local_data <- as.data.frame(model_data)

  local_data$outcome_rank <- rank(
    local_data[[outcome_column]],
    ties.method = "average"
  )

  local_data$pseudotime_rank <- rank(
    local_data$pseudotime,
    ties.method = "average"
  )

  adjustment_text <- paste(
    adjustment_columns,
    collapse = " + "
  )

  outcome_formula <- as.formula(
    paste(
      "outcome_rank ~",
      adjustment_text
    )
  )

  pseudotime_formula <- as.formula(
    paste(
      "pseudotime_rank ~",
      adjustment_text
    )
  )

  outcome_model <- lm(
    outcome_formula,
    data = local_data
  )

  pseudotime_model <- lm(
    pseudotime_formula,
    data = local_data
  )

  correlation_test <- cor.test(
    residuals(outcome_model),
    residuals(pseudotime_model),
    method = "pearson"
  )

  list(
    rho = unname(correlation_test$estimate),
    p_value = correlation_test$p.value
  )
}

# ------------------------------------------------------------
# 3. Read files
# ------------------------------------------------------------

outcome_data  <- fread(outcome_file)
glycemia_data <- fread(glycemia_file)
mapping_data  <- fread(mapping_file)

cat("Outcome-data rows:", nrow(outcome_data), "\n")
cat("Glycemia-data rows:", nrow(glycemia_data), "\n")
cat("Mapping-data rows:", nrow(mapping_data), "\n")

# ------------------------------------------------------------
# 4. Validate required columns
# ------------------------------------------------------------

required_outcome_columns <- c(
  "Age",
  "Sex",
  "BMI",
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD", "Insulin_Code_yes",
  "HOMA_B",
  "IGI",
  "CPI",
  "DI"
)

required_glycemia_columns <- c(
  "FBS",
  "HbA1c",
  "mean"
)

required_mapping_columns <- c(
  "mapped_Pseudotime"
)

missing_outcome_columns <- setdiff(
  required_outcome_columns,
  names(outcome_data)
)

missing_glycemia_columns <- setdiff(
  required_glycemia_columns,
  names(glycemia_data)
)

missing_mapping_columns <- setdiff(
  required_mapping_columns,
  names(mapping_data)
)

if (length(missing_outcome_columns) > 0) {
  stop(
    "Missing outcome-data columns:\n",
    paste(
      missing_outcome_columns,
      collapse = "\n"
    )
  )
}

if (length(missing_glycemia_columns) > 0) {
  stop(
    "Missing glycemia-data columns:\n",
    paste(
      missing_glycemia_columns,
      collapse = "\n"
    )
  )
}

if (length(missing_mapping_columns) > 0) {
  stop(
    "Missing mapping-data columns:\n",
    paste(
      missing_mapping_columns,
      collapse = "\n"
    )
  )
}

# ------------------------------------------------------------
# 5. Identify and standardize IDs
# ------------------------------------------------------------

outcome_id_column <- find_id_column(
  outcome_data,
  "outcome data"
)

glycemia_id_column <- find_id_column(
  glycemia_data,
  "glycemia data"
)

mapping_id_column <- find_id_column(
  mapping_data,
  "mapping data"
)

cat("\nSelected ID columns:\n")
cat("Outcome data:", outcome_id_column, "\n")
cat("Glycemia data:", glycemia_id_column, "\n")
cat("Mapping data:", mapping_id_column, "\n")

outcome_data[
  ,
  analysis_id := normalize_id(
    outcome_data[[outcome_id_column]]
  )
]

glycemia_data[
  ,
  analysis_id := normalize_id(
    glycemia_data[[glycemia_id_column]]
  )
]

mapping_data[
  ,
  analysis_id := normalize_id(
    mapping_data[[mapping_id_column]]
  )
]

# ------------------------------------------------------------
# 6. Ensure unique patient IDs
# ------------------------------------------------------------

check_duplicates <- function(
    data_object,
    dataset_name
) {

  duplicates <- data_object[
    !is.na(analysis_id),
    .N,
    by = analysis_id
  ][N > 1]

  if (nrow(duplicates) > 0) {
    stop(
      "Duplicated IDs in ",
      dataset_name,
      ": ",
      nrow(duplicates)
    )
  }
}

check_duplicates(
  outcome_data,
  "outcome data"
)

check_duplicates(
  glycemia_data,
  "glycemia data"
)

check_duplicates(
  mapping_data,
  "mapping data"
)

# ------------------------------------------------------------
# 7. Select authoritative variables
# ------------------------------------------------------------

outcome_selected <- outcome_data[
  ,
  .(
    analysis_id,

    Age = suppressWarnings(
      as.numeric(Age)
    ),

    Sex = as.character(Sex),

    BMI = suppressWarnings(
      as.numeric(BMI)
    ),

    Metformin =
      clean_binary(Metformin),

    Dppiv =
      clean_binary(Dppiv),

    SU =
      clean_binary(SU),

    SGLT2i =
      clean_binary(SGLT2i),

    TZD =
      clean_binary(TZD),

    Insulin_Code_yes =
      clean_binary(Insulin_Code_yes),

    HOMA_B =
      suppressWarnings(
        as.numeric(HOMA_B)
      ),

    IGI =
      suppressWarnings(
        as.numeric(IGI)
      ),

    CPI =
      suppressWarnings(
        as.numeric(CPI)
      ),

    DI =
      suppressWarnings(
        as.numeric(DI)
      )
  )
]

glycemia_selected <- glycemia_data[
  ,
  .(
    analysis_id,

    FBS = suppressWarnings(
      as.numeric(FBS)
    ),

    HbA1c = suppressWarnings(
      as.numeric(HbA1c)
    ),

    mean = suppressWarnings(
      as.numeric(mean)
    )
  )
]

mapping_selected <- mapping_data[
  ,
  .(
    analysis_id,

    pseudotime_raw =
      suppressWarnings(
        as.numeric(mapped_Pseudotime)
      )
  )
]

# ------------------------------------------------------------
# 8. Merge three sources
# ------------------------------------------------------------

analysis_data <- merge(
  outcome_selected,
  glycemia_selected,
  by = "analysis_id",
  all.x = TRUE,
  sort = FALSE
)

analysis_data <- merge(
  analysis_data,
  mapping_selected,
  by = "analysis_id",
  all.x = TRUE,
  sort = FALSE
)

cat("\nMerged rows:", nrow(analysis_data), "\n")

cat(
  "Matched FBS:",
  sum(!is.na(analysis_data$FBS)),
  "\n"
)

cat(
  "Matched HbA1c:",
  sum(!is.na(analysis_data$HbA1c)),
  "\n"
)

cat(
  "Matched mean:",
  sum(!is.na(analysis_data$mean)),
  "\n"
)

cat(
  "Matched pseudotime:",
  sum(!is.na(analysis_data$pseudotime_raw)),
  "\n"
)

if (nrow(analysis_data) != 832) {
  stop(
    "Expected 832 merged rows but obtained ",
    nrow(analysis_data)
  )
}

# ------------------------------------------------------------
# 9. Clean variables
# ------------------------------------------------------------

for (outcome_column in c(
  "HOMA_B",
  "IGI",
  "CPI",
  "DI"
)) {

  invalid_index <- (
    !is.finite(analysis_data[[outcome_column]]) |
    analysis_data[[outcome_column]] <= 0
  )

  set(
    analysis_data,
    i = which(invalid_index),
    j = outcome_column,
    value = NA_real_
  )
}

for (glycemia_column in c(
  "FBS",
  "HbA1c",
  "mean"
)) {

  invalid_index <- (
    !is.finite(analysis_data[[glycemia_column]]) |
    analysis_data[[glycemia_column]] <= 0
  )

  set(
    analysis_data,
    i = which(invalid_index),
    j = glycemia_column,
    value = NA_real_
  )
}

analysis_data[, Sex := factor(Sex)]

analysis_data[, log_HOMA_B := log(HOMA_B)]
analysis_data[, log_IGI := log(IGI)]
analysis_data[, log_CPI := log(CPI)]
analysis_data[, log_DI := log(DI)]

# Normalize pseudotime to 0-1
valid_pseudotime <- analysis_data$pseudotime_raw[
  is.finite(analysis_data$pseudotime_raw)
]

pseudotime_minimum <- min(
  valid_pseudotime
)

pseudotime_maximum <- max(
  valid_pseudotime
)

analysis_data[
  ,
  pseudotime :=
    (pseudotime_raw - pseudotime_minimum) /
    (pseudotime_maximum - pseudotime_minimum)
]

# Standardize continuous covariates
analysis_data[
  ,
  Age_z := as.numeric(
    scale(Age)
  )
]

analysis_data[
  ,
  BMI_z := as.numeric(
    scale(BMI)
  )
]

analysis_data[
  ,
  FBS_z := as.numeric(
    scale(FBS)
  )
]

analysis_data[
  ,
  HbA1c_z := as.numeric(
    scale(HbA1c)
  )
]

analysis_data[
  ,
  mean_glucose_z := as.numeric(
    scale(mean)
  )
]

# ------------------------------------------------------------
# 10. Mandatory outcome validation
# ------------------------------------------------------------

outcome_validation <- data.table(

  outcome = c(
    "HOMA-B",
    "IGI",
    "CPI",
    "DI"
  ),

  n_nonmissing = c(
    sum(!is.na(analysis_data$HOMA_B)),
    sum(!is.na(analysis_data$IGI)),
    sum(!is.na(analysis_data$CPI)),
    sum(!is.na(analysis_data$DI))
  ),

  n_unique = c(
    uniqueN(
      analysis_data$HOMA_B,
      na.rm = TRUE
    ),
    uniqueN(
      analysis_data$IGI,
      na.rm = TRUE
    ),
    uniqueN(
      analysis_data$CPI,
      na.rm = TRUE
    ),
    uniqueN(
      analysis_data$DI,
      na.rm = TRUE
    )
  )
)

cat("\n============================================================\n")
cat("Validated outcome distributions\n")
cat("============================================================\n")

print(outcome_validation)

expected_counts <- c(
  435L,
  325L,
  325L,
  325L
)

observed_counts <- as.integer(
  outcome_validation$n_nonmissing
)

if (!identical(
  observed_counts,
  expected_counts
)) {

  stop(
    "Outcome counts do not match expected cleaned counts.\n",
    "Observed: ",
    paste(
      observed_counts,
      collapse = ", "
    ),
    "\nExpected: 435, 325, 325, 325"
  )
}

outcome_correlations <- cor(
  analysis_data[
    ,
    .(
      HOMA_B,
      IGI,
      CPI,
      DI
    )
  ],
  use = "pairwise.complete.obs",
  method = "spearman"
)

cat("\nOutcome Spearman correlation matrix:\n")
print(outcome_correlations)

# ------------------------------------------------------------
# 11. Validate glycemic covariates
# ------------------------------------------------------------

glycemia_validation <- data.table(

  variable = c(
    "FBS",
    "HbA1c",
    "mean"
  ),

  n_nonmissing = c(
    sum(!is.na(analysis_data$FBS)),
    sum(!is.na(analysis_data$HbA1c)),
    sum(!is.na(analysis_data$mean))
  ),

  median = c(
    median(
      analysis_data$FBS,
      na.rm = TRUE
    ),
    median(
      analysis_data$HbA1c,
      na.rm = TRUE
    ),
    median(
      analysis_data$mean,
      na.rm = TRUE
    )
  )
)

cat("\nGlycemic covariate validation:\n")
print(glycemia_validation)

# ------------------------------------------------------------
# 12. Pseudotime-glycemia correlations
# ------------------------------------------------------------

pseudotime_glycemia <- rbindlist(
  lapply(
    c(
      "FBS",
      "HbA1c",
      "mean"
    ),
    function(variable_name) {

      complete_index <- complete.cases(
        analysis_data[
          ,
          c(
            "pseudotime",
            variable_name
          ),
          with = FALSE
        ]
      )

      correlation_test <- cor.test(
        analysis_data$pseudotime[complete_index],
        analysis_data[[variable_name]][complete_index],
        method = "spearman",
        exact = FALSE
      )

      data.table(
        glycemic_variable =
          variable_name,
        n =
          sum(complete_index),
        spearman_rho =
          unname(
            correlation_test$estimate
          ),
        p_value =
          correlation_test$p.value
      )
    }
  )
)

pseudotime_glycemia[
  ,
  p_FDR := p.adjust(
    p_value,
    method = "BH"
  )
]

cat("\nPseudotime-glycemia correlations:\n")
print(pseudotime_glycemia)

# ------------------------------------------------------------
# 13. Define outcomes and models
# ------------------------------------------------------------

outcome_definitions <- list(

  HOMA_B = list(
    outcome_column = "log_HOMA_B",
    display_name = "HOMA-B"
  ),

  IGI = list(
    outcome_column = "log_IGI",
    display_name = "Insulinogenic index"
  ),

  CPI = list(
    outcome_column = "log_CPI",
    display_name = "C-peptide index"
  ),

  DI = list(
    outcome_column = "log_DI",
    display_name = "Disposition index"
  )
)

base_covariates <- c(
  "Age_z",
  "Sex",
  "BMI_z",
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD", "Insulin_Code_yes"
)

adjustment_definitions <- list(

  Clinical = list(
    display_name =
      "Clinical covariates",
    additional_covariates =
      character(0)
  ),

  FBS = list(
    display_name =
      "+ Fasting glucose",
    additional_covariates =
      "FBS_z"
  ),

  HbA1c = list(
    display_name =
      "+ HbA1c",
    additional_covariates =
      "HbA1c_z"
  ),

  Mean_CGM = list(
    display_name =
      "+ Mean CGM glucose",
    additional_covariates =
      "mean_glucose_z"
  )
)

# ------------------------------------------------------------
# 14. Fit models
# ------------------------------------------------------------

result_list <- list()
prediction_list <- list()
model_objects <- list()

result_counter <- 1
prediction_counter <- 1

for (outcome_name in names(outcome_definitions)) {

  outcome_information <-
    outcome_definitions[[outcome_name]]

  outcome_column <-
    outcome_information$outcome_column

  for (adjustment_name in names(adjustment_definitions)) {

    adjustment_information <-
      adjustment_definitions[[adjustment_name]]

    adjustment_columns <- c(
      base_covariates,
      adjustment_information$additional_covariates
    )

    required_columns <- c(
      outcome_column,
      "pseudotime",
      adjustment_columns
    )

    complete_index <- complete.cases(
      analysis_data[
        ,
        ..required_columns
      ]
    )

    model_data <- as.data.frame(
      analysis_data[complete_index]
    )

    if (nrow(model_data) < 30) {
      warning(
        "Skipping ",
        outcome_name,
        " / ",
        adjustment_name,
        ": N < 30"
      )
      next
    }

    # --------------------------------------------------------
    # Partial rank correlation
    # --------------------------------------------------------

    partial_result <- partial_rank_correlation(
      model_data = model_data,
      outcome_column = outcome_column,
      adjustment_columns = adjustment_columns
    )

    # --------------------------------------------------------
    # Standardized linear model
    # --------------------------------------------------------

    model_data$outcome_z <- as.numeric(
      scale(
        model_data[[outcome_column]]
      )
    )

    model_data$pseudotime_z <- as.numeric(
      scale(
        model_data$pseudotime
      )
    )

    linear_formula <- as.formula(
      paste(
        "outcome_z ~ pseudotime_z +",
        paste(
          adjustment_columns,
          collapse = " + "
        )
      )
    )

    linear_model <- lm(
      linear_formula,
      data = model_data
    )

    coefficient_table <- coef(
      summary(linear_model)
    )

    standardized_beta <- coefficient_table[
      "pseudotime_z",
      "Estimate"
    ]

    beta_standard_error <- coefficient_table[
      "pseudotime_z",
      "Std. Error"
    ]

    beta_p_value <- coefficient_table[
      "pseudotime_z",
      "Pr(>|t|)"
    ]

    beta_lower <-
      standardized_beta -
      1.96 * beta_standard_error

    beta_upper <-
      standardized_beta +
      1.96 * beta_standard_error

    # --------------------------------------------------------
    # GAM model
    # --------------------------------------------------------

    gam_formula <- as.formula(
      paste(
        outcome_column,
        "~ s(pseudotime, k = 6, bs = 'cr') +",
        paste(
          adjustment_columns,
          collapse = " + "
        )
      )
    )

    gam_model <- gam(
      gam_formula,
      data = model_data,
      method = "REML"
    )

    smooth_table <- summary(gam_model)$s.table

    smooth_edf <- as.numeric(
      smooth_table[1, "edf"]
    )

    smooth_F <- as.numeric(
      smooth_table[1, "F"]
    )

    smooth_p_value <- as.numeric(
      smooth_table[1, "p-value"]
    )

    # --------------------------------------------------------
    # Adjusted predictions
    # --------------------------------------------------------

    prediction_data <- data.frame(
      pseudotime = seq(
        0,
        1,
        length.out = 201
      )
    )

    prediction_data$Age_z <- 0
    prediction_data$BMI_z <- 0

    prediction_data$Sex <- factor(
      levels(model_data$Sex)[1],
      levels = levels(model_data$Sex)
    )

    for (medication_column in c(
      "Metformin",
      "Dppiv",
      "SU",
      "SGLT2i",
      "TZD", "Insulin_Code_yes"
    )) {

      prediction_data[[medication_column]] <-
        mean(
          model_data[[medication_column]],
          na.rm = TRUE
        )
    }

    if ("FBS_z" %in% adjustment_columns) {
      prediction_data$FBS_z <- 0
    }

    if ("HbA1c_z" %in% adjustment_columns) {
      prediction_data$HbA1c_z <- 0
    }

    if ("mean_glucose_z" %in% adjustment_columns) {
      prediction_data$mean_glucose_z <- 0
    }

    predicted_link <- predict(
      gam_model,
      newdata = prediction_data,
      type = "link",
      se.fit = TRUE
    )

    prediction_data$predicted_log <-
      as.numeric(
        predicted_link$fit
      )

    prediction_data$predicted_log_lower <-
      prediction_data$predicted_log -
      1.96 * as.numeric(
        predicted_link$se.fit
      )

    prediction_data$predicted_log_upper <-
      prediction_data$predicted_log +
      1.96 * as.numeric(
        predicted_link$se.fit
      )

    prediction_data$predicted_value <-
      exp(
        prediction_data$predicted_log
      )

    prediction_data$predicted_lower <-
      exp(
        prediction_data$predicted_log_lower
      )

    prediction_data$predicted_upper <-
      exp(
        prediction_data$predicted_log_upper
      )

    prediction_data$outcome <-
      outcome_name

    prediction_data$outcome_display <-
      outcome_information$display_name

    prediction_data$adjustment <-
      adjustment_name

    prediction_data$adjustment_display <-
      adjustment_information$display_name

    prediction_list[[prediction_counter]] <-
      as.data.table(
        prediction_data
      )

    # --------------------------------------------------------
    # Collect results
    # --------------------------------------------------------

    result_list[[result_counter]] <- data.table(

      outcome =
        outcome_name,

      outcome_display =
        outcome_information$display_name,

      adjustment =
        adjustment_name,

      adjustment_display =
        adjustment_information$display_name,

      n =
        nrow(model_data),

      partial_spearman_rho =
        partial_result$rho,

      partial_spearman_p_value =
        partial_result$p_value,

      standardized_beta =
        standardized_beta,

      beta_standard_error =
        beta_standard_error,

      beta_lower =
        beta_lower,

      beta_upper =
        beta_upper,

      beta_p_value =
        beta_p_value,

      smooth_edf =
        smooth_edf,

      smooth_F =
        smooth_F,

      smooth_p_value =
        smooth_p_value,

      adjusted_R_squared =
        summary(gam_model)$r.sq,

      deviance_explained =
        summary(gam_model)$dev.expl
    )

    model_key <- paste(
      outcome_name,
      adjustment_name,
      sep = "_"
    )

    model_objects[[model_key]] <- list(
      linear_model = linear_model,
      gam_model = gam_model
    )

    cat("\n")
    cat(
      outcome_information$display_name,
      " / ",
      adjustment_information$display_name,
      "\n",
      sep = ""
    )

    cat(
      "N = ",
      nrow(model_data),
      "\n",
      sep = ""
    )

    cat(
      "Partial rho = ",
      round(
        partial_result$rho,
        3
      ),
      "; P = ",
      format_p(
        partial_result$p_value
      ),
      "\n",
      sep = ""
    )

    cat(
      "Standardized beta = ",
      round(
        standardized_beta,
        3
      ),
      "; 95% CI ",
      round(
        beta_lower,
        3
      ),
      " to ",
      round(
        beta_upper,
        3
      ),
      "; P = ",
      format_p(
        beta_p_value
      ),
      "\n",
      sep = ""
    )

    cat(
      "GAM smooth edf = ",
      round(
        smooth_edf,
        2
      ),
      "; P = ",
      format_p(
        smooth_p_value
      ),
      "\n",
      sep = ""
    )

    result_counter <- result_counter + 1
    prediction_counter <- prediction_counter + 1
  }
}

results <- rbindlist(
  result_list,
  use.names = TRUE,
  fill = TRUE
)

predictions <- rbindlist(
  prediction_list,
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------
# 15. Multiple-testing correction
# ------------------------------------------------------------

results[
  ,
  partial_spearman_p_FDR :=
    p.adjust(
      partial_spearman_p_value,
      method = "BH"
    ),
  by = adjustment
]

results[
  ,
  beta_p_FDR :=
    p.adjust(
      beta_p_value,
      method = "BH"
    ),
  by = adjustment
]

results[
  ,
  smooth_p_FDR :=
    p.adjust(
      smooth_p_value,
      method = "BH"
    ),
  by = adjustment
]

# ------------------------------------------------------------
# 16. Save tables and models
# ------------------------------------------------------------

fwrite(
  analysis_data,
  file.path(
    table_dir,
    "Reviewer4_11_integrated_analysis_data.csv"
  )
)

fwrite(
  outcome_validation,
  file.path(
    table_dir,
    "Reviewer4_11_outcome_validation.csv"
  )
)

fwrite(
  as.data.table(
    outcome_correlations,
    keep.rownames = "outcome"
  ),
  file.path(
    table_dir,
    "Reviewer4_11_outcome_correlations.csv"
  )
)

fwrite(
  pseudotime_glycemia,
  file.path(
    table_dir,
    "Reviewer4_11_pseudotime_glycemia_correlations.csv"
  )
)

fwrite(
  results,
  file.path(
    table_dir,
    "Reviewer4_11_glucose_adjusted_associations.csv"
  )
)

fwrite(
  predictions,
  file.path(
    table_dir,
    "Reviewer4_11_adjusted_predictions.csv"
  )
)

saveRDS(
  model_objects,
  file.path(
    model_dir,
    "Reviewer4_11_models.rds"
  )
)

# ------------------------------------------------------------
# 17. Plot settings
# ------------------------------------------------------------

adjustment_order <- c(
  "Clinical covariates",
  "+ Fasting glucose",
  "+ HbA1c",
  "+ Mean CGM glucose"
)

outcome_order <- c(
  "HOMA-B",
  "Insulinogenic index",
  "C-peptide index",
  "Disposition index"
)

adjustment_colors <- c(
  "Clinical covariates" = "#4C78A8",
  "+ Fasting glucose" = "#F58518",
  "+ HbA1c" = "#54A24B",
  "+ Mean CGM glucose" = "#B279A2"
)

outcome_colors <- c(
  "HOMA-B" = "#0072B2",
  "Insulinogenic index" = "#D55E00",
  "C-peptide index" = "#009E73",
  "Disposition index" = "#CC79A7"
)

results[
  ,
  adjustment_display := factor(
    adjustment_display,
    levels = adjustment_order
  )
]

results[
  ,
  outcome_display := factor(
    outcome_display,
    levels = outcome_order
  )
]

predictions[
  ,
  adjustment_display := factor(
    adjustment_display,
    levels = adjustment_order
  )
]

predictions[
  ,
  outcome_display := factor(
    outcome_display,
    levels = outcome_order
  )
]

# ------------------------------------------------------------
# 18. Partial-correlation comparison figure
# ------------------------------------------------------------

correlation_plot <- ggplot(
  results,
  aes(
    x = adjustment_display,
    y = partial_spearman_rho,
    color = outcome_display,
    group = outcome_display
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_line(
    linewidth = 0.9,
    alpha = 0.8
  ) +
  geom_point(
    size = 3.5
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        partial_spearman_rho
      )
    ),
    position = position_nudge(
      y = -0.035
    ),
    size = 3.2,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = outcome_colors
  ) +
  labs(
    title = paste0(
      "Pseudotime associations after adjustment ",
      "for glycemic exposure"
    ),
    subtitle = paste0(
      "Partial rank correlations adjusted for age, sex, BMI, ",
      "and glucose-lowering medications"
    ),
    x = NULL,
    y = "Partial Spearman correlation",
    color = "Metabolic index"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 17,
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 11,
      hjust = 0.5
    ),
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    ),
    legend.position = "top"
  )

print(correlation_plot)

save_figure(
  correlation_plot,
  "Reviewer4_11_partial_correlations",
  width = 11,
  height = 7.5
)

# ------------------------------------------------------------
# 19. Standardized coefficient figure
# ------------------------------------------------------------

coefficient_plot <- ggplot(
  results,
  aes(
    x = standardized_beta,
    y = outcome_display,
    color = adjustment_display
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_errorbar(
    aes(
      xmin = beta_lower,
      xmax = beta_upper
    ),
    orientation = "y",
    width = 0.16,
    position = position_dodge(
      width = 0.65
    )
  ) +
  geom_point(
    size = 3,
    position = position_dodge(
      width = 0.65
    )
  ) +
  scale_color_manual(
    values = adjustment_colors
  ) +
  labs(
    title = paste0(
      "Independent associations between pseudotime ",
      "and metabolic indices"
    ),
    subtitle = paste0(
      "Standardized coefficients with 95% confidence intervals"
    ),
    x = "Standardized pseudotime coefficient",
    y = NULL,
    color = "Adjustment"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 17,
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 11,
      hjust = 0.5
    ),
    legend.position = "top"
  )

print(coefficient_plot)

save_figure(
  coefficient_plot,
  "Reviewer4_11_standardized_coefficients",
  width = 11,
  height = 7.5
)

# ------------------------------------------------------------
# 20. Adjusted pseudotime curves
# ------------------------------------------------------------

curve_plot <- ggplot(
  predictions,
  aes(
    x = pseudotime,
    y = predicted_value,
    color = adjustment_display,
    fill = adjustment_display
  )
) +
  geom_ribbon(
    aes(
      ymin = predicted_lower,
      ymax = predicted_upper
    ),
    alpha = 0.08,
    color = NA
  ) +
  geom_line(
    linewidth = 1.05
  ) +
  facet_wrap(
    vars(outcome_display),
    scales = "free_y",
    ncol = 2
  ) +
  scale_color_manual(
    values = adjustment_colors
  ) +
  scale_fill_manual(
    values = adjustment_colors
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +
  labs(
    title = "Adjusted metabolic indices across pseudotime",
    subtitle = paste0(
      "Lines show adjusted geometric means; ",
      "shaded areas indicate 95% confidence intervals"
    ),
    x = "Normalized pseudotime",
    y = "Adjusted geometric mean",
    color = "Adjustment",
    fill = "Adjustment"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 17,
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 11,
      hjust = 0.5
    ),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "bottom",
    panel.spacing = unit(
      1,
      "lines"
    )
  )

print(curve_plot)

save_figure(
  curve_plot,
  "Reviewer4_11_adjusted_pseudotime_curves",
  width = 12,
  height = 9.5
)

# ------------------------------------------------------------
# 21. Final console output
# ------------------------------------------------------------

cat("\n============================================================\n")
cat("Reviewer 4-11 final results\n")
cat("============================================================\n")

print(
  results[
    order(
      outcome_display,
      adjustment_display
    ),
    .(
      outcome = outcome_display,
      adjustment = adjustment_display,
      n,
      partial_spearman_rho,
      partial_spearman_p_value,
      partial_spearman_p_FDR,
      standardized_beta,
      beta_lower,
      beta_upper,
      beta_p_value,
      beta_p_FDR,
      smooth_edf,
      smooth_F,
      smooth_p_value,
      smooth_p_FDR,
      adjusted_R_squared,
      deviance_explained
    )
  ]
)

cat("\nOutput directory:\n")
cat(output_dir, "\n")
cat("\nCompleted successfully.\n")

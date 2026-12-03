# CMC_MINIMAL_MEDICATION_V4
# Drug variables may be retained as input metadata, but not as covariates here.
# CMC_RETAIN_MEASUREMENTS_ADJUST_MEDS_V1
# R410_LAYOUT_ORDER_V2
source(file.path(Sys.getenv("CGM_CODE_ROOT", unset = getwd()), "R", "common", "response410_panel_layout.R"))
# Used by manuscript/response entries: Fig04EFG, Sup06ABC, Sup08, TableS11, Response04_10, Response04_11
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Fig04EFG_Sup06ABC__Response04_10__00_prepare_data.R
# 원본: Code_availability/R/reviewer_4_10_prepare_data.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

# ============================================================
# Reviewer 4-10
# Prepare integrated CMC data for secretion-sensitivity analyses
# ============================================================

CLINICAL_FILE <- paste0(
  "/CGM_PROJECT/",
  "0606_heterogenity_full_cohort_gmi_FIX.csv"
)

MAPPING_FILE <- paste0(
  "/CGM_PROJECT/",
  "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

OUTPUT_DIR <- paste0(
  "/CGM_PROJECT/results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity"
)

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. Utility functions
# ------------------------------------------------------------

normalize_id <- function(x) {
  trimws(as.character(x))
}

find_column <- function(
  column_names,
  exact_candidates = character(0),
  regex_candidates = character(0),
  required = TRUE,
  label = "column"
) {

  lower_names <- tolower(column_names)
  lower_exact <- tolower(exact_candidates)

  exact_index <- match(
    lower_exact,
    lower_names,
    nomatch = 0
  )

  exact_index <- exact_index[
    exact_index > 0
  ]

  if (length(exact_index) > 0) {
    selected <- column_names[exact_index[1]]
    cat(label, ":", selected, "\n")
    return(selected)
  }

  regex_matches <- character(0)

  for (pattern in regex_candidates) {
    current <- grep(
      pattern,
      column_names,
      value = TRUE,
      ignore.case = TRUE,
      perl = TRUE
    )

    regex_matches <- c(
      regex_matches,
      current
    )
  }

  regex_matches <- unique(regex_matches)

  if (length(regex_matches) > 0) {

    if (length(regex_matches) > 1) {
      cat(
        "Multiple candidates for",
        label,
        ":",
        paste(regex_matches, collapse = ", "),
        "\n"
      )
    }

    selected <- regex_matches[1]
    cat(label, ":", selected, "\n")
    return(selected)
  }

  if (required) {
    stop(
      paste0(
        "Could not identify ",
        label,
        ". Available columns:\n",
        paste(column_names, collapse = "\n")
      )
    )
  }

  cat(label, ": not found\n")
  return(NA_character_)
}

to_binary <- function(x, variable_name) {

  if (is.logical(x)) {
    return(as.integer(x))
  }

  if (is.numeric(x) || is.integer(x)) {

    result <- as.numeric(x)

    valid_values <- unique(
      result[
        is.finite(result)
      ]
    )

    if (all(valid_values %in% c(0, 1))) {
      return(result)
    }
  }

  x_character <- tolower(
    trimws(
      as.character(x)
    )
  )

  result <- rep(
    NA_real_,
    length(x_character)
  )

  result[
    x_character %in% c(
      "0",
      "no",
      "n",
      "false",
      "none",
      "non-user",
      "nonuser"
    )
  ] <- 0

  result[
    x_character %in% c(
      "1",
      "yes",
      "y",
      "true",
      "user"
    )
  ] <- 1

  unidentified <- unique(
    x_character[
      is.na(result) &
      !is.na(x_character) &
      x_character != ""
    ]
  )

  if (length(unidentified) > 0) {
    warning(
      paste0(
        variable_name,
        ": unrecognized values: ",
        paste(unidentified, collapse = ", ")
      )
    )
  }

  result
}

numeric_summary <- function(data, variable_name) {

  values <- suppressWarnings(
    as.numeric(data[[variable_name]])
  )

  finite_values <- values[
    is.finite(values)
  ]

  if (length(finite_values) == 0) {

    return(
      data.table(
        variable = variable_name,
        n_total = length(values),
        n_valid = 0L,
        n_missing = sum(is.na(values)),
        n_nonfinite = sum(!is.na(values) & !is.finite(values)),
        n_zero = NA_integer_,
        n_negative = NA_integer_,
        minimum = NA_real_,
        q01 = NA_real_,
        q05 = NA_real_,
        q25 = NA_real_,
        median = NA_real_,
        mean = NA_real_,
        q75 = NA_real_,
        q95 = NA_real_,
        q99 = NA_real_,
        maximum = NA_real_
      )
    )
  }

  quantiles <- quantile(
    finite_values,
    probs = c(
      0,
      0.01,
      0.05,
      0.25,
      0.50,
      0.75,
      0.95,
      0.99,
      1
    ),
    na.rm = TRUE,
    names = FALSE,
    type = 7
  )

  data.table(
    variable = variable_name,
    n_total = length(values),
    n_valid = length(finite_values),
    n_missing = sum(is.na(values)),
    n_nonfinite = sum(!is.na(values) & !is.finite(values)),
    n_zero = sum(finite_values == 0),
    n_negative = sum(finite_values < 0),
    minimum = quantiles[1],
    q01 = quantiles[2],
    q05 = quantiles[3],
    q25 = quantiles[4],
    median = quantiles[5],
    mean = mean(finite_values),
    q75 = quantiles[6],
    q95 = quantiles[7],
    q99 = quantiles[8],
    maximum = quantiles[9]
  )
}

# ------------------------------------------------------------
# 2. Read data
# ------------------------------------------------------------

clinical <- fread(
  CLINICAL_FILE,
  showProgress = FALSE
)

mapping <- fread(
  MAPPING_FILE,
  showProgress = FALSE
)

cat("Clinical rows:", nrow(clinical), "\n")
cat("Clinical columns:", ncol(clinical), "\n")
cat("Mapping rows:", nrow(mapping), "\n")
cat("Mapping columns:", ncol(mapping), "\n\n")

# ------------------------------------------------------------
# 3. Determine the best common patient ID
# ------------------------------------------------------------

common_id_candidates <- intersect(
  c(
    "original_id",
    "id",
    "patient_id",
    "subject_id",
    "participant_id"
  ),
  intersect(
    names(clinical),
    names(mapping)
  )
)

if (length(common_id_candidates) == 0) {
  stop(
    "No common patient identifier was found between the two files."
  )
}

id_evaluation <- rbindlist(
  lapply(
    common_id_candidates,
    function(current_id) {

      clinical_ids <- normalize_id(
        clinical[[current_id]]
      )

      mapping_ids <- normalize_id(
        mapping[[current_id]]
      )

      data.table(
        id_column = current_id,
        clinical_unique = uniqueN(clinical_ids),
        mapping_unique = uniqueN(mapping_ids),
        clinical_duplicates = sum(duplicated(clinical_ids)),
        mapping_duplicates = sum(duplicated(mapping_ids)),
        n_shared_unique = length(
          intersect(
            unique(clinical_ids),
            unique(mapping_ids)
          )
        )
      )
    }
  )
)

setorder(
  id_evaluation,
  -n_shared_unique,
  mapping_duplicates,
  clinical_duplicates
)

cat("ID evaluation:\n")
print(id_evaluation)

ID_COLUMN <- id_evaluation$id_column[1]

cat("\nSelected ID column:", ID_COLUMN, "\n\n")

clinical[, merge_id := normalize_id(get(ID_COLUMN))]
mapping[, merge_id := normalize_id(get(ID_COLUMN))]

if (anyDuplicated(clinical$merge_id) > 0) {
  stop(
    paste0(
      "Duplicate IDs in clinical data using ",
      ID_COLUMN
    )
  )
}

if (anyDuplicated(mapping$merge_id) > 0) {
  stop(
    paste0(
      "Duplicate IDs in mapping data using ",
      ID_COLUMN
    )
  )
}

# ------------------------------------------------------------
# 4. Identify mapping columns
# ------------------------------------------------------------

cat("Selected mapping columns:\n")

PHENOTYPE_COLUMN <- find_column(
  names(mapping),
  exact_candidates = c(
    "mapped_clinical_cluster",
    "clinical_cluster",
    "clinical_phenotype",
    "cluster",
    "phenotype",
    "predicted_cluster"
  ),
  regex_candidates = c(
    "mapped.*clinical.*cluster",
    "clinical.*cluster",
    "clinical.*phenotype"
  ),
  required = TRUE,
  label = "Clinical phenotype"
)

PSEUDOTIME_COLUMN <- find_column(
  names(mapping),
  exact_candidates = c(
    "mapped_Pseudotime",
    "Pseudotime",
    "pseudotime",
    "canonical_pseudotime"
  ),
  regex_candidates = c(
    "pseudo.*time"
  ),
  required = TRUE,
  label = "Pseudotime"
)

DDR1_COLUMN <- find_column(
  names(mapping),
  exact_candidates = c(
    "snap_dim1",
    "pred_dim1",
    "DDR1",
    "DDR_1",
    "DDRTree1",
    "DDRTree_1",
    "DDR_dimension_1",
    "DDR_dim_1",
    "dimension_1",
    "dim_1"
  ),
  regex_candidates = c(
    "^pred[_\\.]*dim[_\\.]*1$",
    "ddr.*(dimension|dim|component|coordinate|coord).*1$",
    "ddr.*1$"
  ),
  required = TRUE,
  label = "DDR dimension 1"
)

DDR2_COLUMN <- find_column(
  names(mapping),
  exact_candidates = c(
    "snap_dim2",
    "pred_dim2",
    "DDR2",
    "DDR_2",
    "DDRTree2",
    "DDRTree_2",
    "DDR_dimension_2",
    "DDR_dim_2",
    "dimension_2",
    "dim_2"
  ),
  regex_candidates = c(
    "^pred[_\\.]*dim[_\\.]*2$",
    "ddr.*(dimension|dim|component|coordinate|coord).*2$",
    "ddr.*2$"
  ),
  required = TRUE,
  label = "DDR dimension 2"
)

STATE_COLUMN <- find_column(
  names(mapping),
  exact_candidates = c(
    "State",
    "state",
    "mapped_State",
    "canonical_State"
  ),
  regex_candidates = c(
    "(^|_)state$"
  ),
  required = FALSE,
  label = "DDRTree State"
)

BRANCH_COLUMN <- find_column(
  names(mapping),
  exact_candidates = c(
    "Branch",
    "branch",
    "terminal_branch",
    "lineage"
  ),
  regex_candidates = c(
    "(^|_)branch$",
    "lineage"
  ),
  required = FALSE,
  label = "DDRTree branch"
)

# ------------------------------------------------------------
# 5. Prepare mapping table
# ------------------------------------------------------------

mapping_columns <- c(
  "merge_id",
  PHENOTYPE_COLUMN,
  PSEUDOTIME_COLUMN,
  DDR1_COLUMN,
  DDR2_COLUMN
)

if (!is.na(STATE_COLUMN)) {
  mapping_columns <- c(
    mapping_columns,
    STATE_COLUMN
  )
}

if (!is.na(BRANCH_COLUMN)) {
  mapping_columns <- c(
    mapping_columns,
    BRANCH_COLUMN
  )
}

mapping_selected <- mapping[
  ,
  ..mapping_columns
]

setnames(
  mapping_selected,
  old = PHENOTYPE_COLUMN,
  new = "clinical_phenotype"
)

setnames(
  mapping_selected,
  old = PSEUDOTIME_COLUMN,
  new = "Pseudotime"
)

setnames(
  mapping_selected,
  old = DDR1_COLUMN,
  new = "DDR1"
)

setnames(
  mapping_selected,
  old = DDR2_COLUMN,
  new = "DDR2"
)

if (!is.na(STATE_COLUMN)) {
  setnames(
    mapping_selected,
    old = STATE_COLUMN,
    new = "State"
  )
}

if (!is.na(BRANCH_COLUMN)) {
  setnames(
    mapping_selected,
    old = BRANCH_COLUMN,
    new = "Branch"
  )
}

# ------------------------------------------------------------
# 6. Select clinical variables
# ------------------------------------------------------------

required_clinical_columns <- c(
  "merge_id",
  "Age",
  "Sex",
  "BMI",
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD",
  "Insulin_Code_yes",
  "HOMA_IR",
  "HOMA_B",
  "IGI",
  "CPI",
  "Matsuda",
  "DI"
)

missing_clinical_columns <- setdiff(
  required_clinical_columns,
  names(clinical)
)

if (length(missing_clinical_columns) > 0) {
  stop(
    paste0(
      "Missing clinical columns: ",
      paste(
        missing_clinical_columns,
        collapse = ", "
      )
    )
  )
}

clinical_selected <- clinical[
  ,
  ..required_clinical_columns
]

# ------------------------------------------------------------
# 7. Merge clinical and DDRTree data
# ------------------------------------------------------------

analysis_data <- merge(
  clinical_selected,
  mapping_selected,
  by = "merge_id",
  all = FALSE,
  sort = FALSE
)

cat("\nMerged observations:", nrow(analysis_data), "\n")
cat(
  "Clinical observations not matched:",
  nrow(clinical_selected) - nrow(analysis_data),
  "\n"
)
cat(
  "Mapping observations not matched:",
  nrow(mapping_selected) - nrow(analysis_data),
  "\n"
)

# ------------------------------------------------------------
# 8. Standardize phenotype labels
# ------------------------------------------------------------

analysis_data[
  ,
  clinical_phenotype := trimws(
    as.character(clinical_phenotype)
  )
]

analysis_data[
  clinical_phenotype == "EHH",
  clinical_phenotype := "EHHR"
]

phenotype_order <- c(
  "SE",
  "EHHR",
  "MH",
  "HHV",
  "HLV"
)

analysis_data[
  ,
  clinical_phenotype := factor(
    clinical_phenotype,
    levels = phenotype_order
  )
]

# ------------------------------------------------------------
# 9. Clean covariates and medication variables
# ------------------------------------------------------------

analysis_data[, Age := as.numeric(Age)]
analysis_data[, BMI := as.numeric(BMI)]

analysis_data[
  ,
  Sex := factor(
    trimws(
      as.character(Sex)
    )
  )
]

medication_columns <- c(
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD",
  "Insulin_Code_yes"
)

for (variable_name in medication_columns) {
  analysis_data[
    ,
    (variable_name) := to_binary(
      get(variable_name),
      variable_name
    )
  ]
}

# ------------------------------------------------------------
# 10. Convert OGTT-derived indices to numeric
# ------------------------------------------------------------

outcome_columns <- c(
  "IGI",
  "Matsuda",
  "DI",
  "CPI",
  "HOMA_B",
  "HOMA_IR"
)

for (variable_name in outcome_columns) {
  analysis_data[
    ,
    (variable_name) := suppressWarnings(
      as.numeric(
        get(variable_name)
      )
    )
  ]
}

# Preserve original values before exclusions
for (variable_name in outcome_columns) {

  raw_column <- paste0(
    variable_name,
    "_raw"
  )

  analysis_data[
    ,
    (raw_column) := get(variable_name)
  ]
}

# ------------------------------------------------------------
# 11. Preserve recorded measurements irrespective of insulin use
analysis_data[, insulin_ogtt_excluded := FALSE]
cat("\nRecorded values and missingness retained; age/sex/BMI adjustment is applied in these models.\n")
# ------------------------------------------------------------
# 12. Mark nonpositive and nonfinite values
# ------------------------------------------------------------

for (variable_name in outcome_columns) {

  invalid_column <- paste0(
    variable_name,
    "_invalid_for_log"
  )

  analysis_data[
    ,
    (invalid_column) := (
      !is.na(get(variable_name)) &
      (
        !is.finite(get(variable_name)) |
        get(variable_name) <= 0
      )
    )
  ]
}

# Primary analysis uses positive finite values
for (variable_name in outcome_columns) {

  invalid_column <- paste0(
    variable_name,
    "_invalid_for_log"
  )

  analysis_data[
    get(invalid_column) == TRUE,
    (variable_name) := NA_real_
  ]
}

# ------------------------------------------------------------
# 13. Natural-log transformations
# ------------------------------------------------------------

for (variable_name in outcome_columns) {

  log_column <- paste0(
    "log_",
    variable_name
  )

  analysis_data[
    ,
    (log_column) := log(
      get(variable_name)
    )
  ]
}

# ------------------------------------------------------------
# 14. Check whether DI agrees with IGI × Matsuda
# ------------------------------------------------------------

analysis_data[
  ,
  DI_calculated := IGI * Matsuda
]

di_complete <- analysis_data[
  is.finite(DI) &
  is.finite(DI_calculated) &
  DI > 0 &
  DI_calculated > 0
]

if (nrow(di_complete) >= 3) {

  di_spearman <- cor(
    di_complete$DI,
    di_complete$DI_calculated,
    method = "spearman"
  )

  di_log_pearson <- cor(
    log(di_complete$DI),
    log(di_complete$DI_calculated),
    method = "pearson"
  )

  di_ratio_median <- median(
    di_complete$DI /
    di_complete$DI_calculated,
    na.rm = TRUE
  )

} else {

  di_spearman <- NA_real_
  di_log_pearson <- NA_real_
  di_ratio_median <- NA_real_
}

di_validation <- data.table(
  n_complete = nrow(di_complete),
  spearman_DI_vs_IGI_times_Matsuda = di_spearman,
  pearson_log_DI_vs_log_IGI_times_Matsuda = di_log_pearson,
  median_DI_divided_by_IGI_times_Matsuda = di_ratio_median
)

# ------------------------------------------------------------
# 15. QC summaries
# ------------------------------------------------------------

raw_outcome_columns <- paste0(
  outcome_columns,
  "_raw"
)

raw_summary <- rbindlist(
  lapply(
    raw_outcome_columns,
    function(variable_name) {
      numeric_summary(
        analysis_data,
        variable_name
      )
    }
  )
)

analysis_summary <- rbindlist(
  lapply(
    outcome_columns,
    function(variable_name) {
      numeric_summary(
        analysis_data,
        variable_name
      )
    }
  )
)

phenotype_summary <- analysis_data[
  ,
  .(
    n_total = .N,
    n_noninsulin = sum(
      Insulin_Code_yes == 0,
      na.rm = TRUE
    ),
    n_insulin = sum(
      Insulin_Code_yes == 1,
      na.rm = TRUE
    ),
    n_complete_IGI_Matsuda = sum(
      complete.cases(
        IGI,
        Matsuda
      )
    ),
    n_complete_primary_covariates = sum(
      complete.cases(
        IGI,
        Matsuda,
        Age,
        Sex,
        BMI,
        Metformin,
        Dppiv,
        SU,
        SGLT2i,
        TZD
      )
    )
  ),
  by = clinical_phenotype
]

medication_summary <- rbindlist(
  lapply(
    medication_columns,
    function(variable_name) {

      values <- analysis_data[[variable_name]]

      data.table(
        medication = variable_name,
        n_total = length(values),
        n_no = sum(values == 0, na.rm = TRUE),
        n_yes = sum(values == 1, na.rm = TRUE),
        n_missing = sum(is.na(values))
      )
    }
  )
)

missingness_summary <- data.table(
  variable = c(
    "Age",
    "Sex",
    "BMI",
    medication_columns,
    outcome_columns,
    "clinical_phenotype",
    "Pseudotime",
    "DDR1",
    "DDR2"
  )
)

missingness_summary[
  ,
  n_missing := vapply(
    variable,
    function(variable_name) {
      sum(
        is.na(
          analysis_data[[variable_name]]
        )
      )
    },
    numeric(1)
  )
]

missingness_summary[
  ,
  missing_percent := 100 *
    n_missing /
    nrow(analysis_data)
]

# ------------------------------------------------------------
# 16. Define primary complete-case dataset
# ------------------------------------------------------------

primary_required_columns <- c(
  "IGI",
  "Matsuda",
  "Age",
  "Sex",
  "BMI",
  "clinical_phenotype",
  "Pseudotime",
  "DDR1",
  "DDR2"
)

primary_analysis_data <- analysis_data[
  complete.cases(
    analysis_data[
      ,
      ..primary_required_columns
    ]
  )
]

cat(
  "\nPrimary IGI-Matsuda complete-case sample:",
  nrow(primary_analysis_data),
  "\n"
)

# ------------------------------------------------------------
# 17. Save outputs
# ------------------------------------------------------------

integrated_output <- file.path(
  OUTPUT_DIR,
  "reviewer_4_10_integrated_CMC_data.csv"
)

primary_output <- file.path(
  OUTPUT_DIR,
  "reviewer_4_10_primary_IGI_Matsuda_complete_cases.csv"
)

raw_summary_output <- file.path(
  OUTPUT_DIR,
  "reviewer_4_10_raw_outcome_QC.csv"
)

analysis_summary_output <- file.path(
  OUTPUT_DIR,
  "reviewer_4_10_analysis_outcome_QC.csv"
)

phenotype_summary_output <- file.path(
  OUTPUT_DIR,
  "reviewer_4_10_phenotype_sample_summary.csv"
)

medication_summary_output <- file.path(
  OUTPUT_DIR,
  "reviewer_4_10_medication_summary.csv"
)

missingness_output <- file.path(
  OUTPUT_DIR,
  "reviewer_4_10_missingness_summary.csv"
)

di_validation_output <- file.path(
  OUTPUT_DIR,
  "reviewer_4_10_DI_validation.csv"
)

fwrite(
  analysis_data,
  integrated_output
)

fwrite(
  primary_analysis_data,
  primary_output
)

fwrite(
  raw_summary,
  raw_summary_output
)

fwrite(
  analysis_summary,
  analysis_summary_output
)

fwrite(
  phenotype_summary,
  phenotype_summary_output
)

fwrite(
  medication_summary,
  medication_summary_output
)

fwrite(
  missingness_summary,
  missingness_output
)

fwrite(
  di_validation,
  di_validation_output
)

# ------------------------------------------------------------
# 18. Print major results
# ------------------------------------------------------------

cat("\n============================================================\n")
cat("Raw outcome QC\n")
cat("============================================================\n")
print(raw_summary)

cat("\n============================================================\n")
cat("Analysis outcome QC after insulin and invalid-value exclusion\n")
cat("============================================================\n")
print(analysis_summary)

cat("\n============================================================\n")
cat("Phenotype sample summary\n")
cat("============================================================\n")
print(phenotype_summary)

cat("\n============================================================\n")
cat("Medication summary\n")
cat("============================================================\n")
print(medication_summary)

cat("\n============================================================\n")
cat("DI validation\n")
cat("============================================================\n")
print(di_validation)

cat("\n============================================================\n")
cat("Saved files\n")
cat("============================================================\n")
cat(integrated_output, "\n")
cat(primary_output, "\n")
cat(raw_summary_output, "\n")
cat(analysis_summary_output, "\n")
cat(phenotype_summary_output, "\n")
cat(medication_summary_output, "\n")
cat(missingness_output, "\n")
cat(di_validation_output, "\n")

cat("\nCompleted successfully.\n")

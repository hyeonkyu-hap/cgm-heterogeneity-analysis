# CMC_MINIMAL_MEDICATION_V4
# Drug variables may be retained as input metadata, but not as covariates here.
# CMC_RETAIN_MEASUREMENTS_ADJUST_MEDS_V1
# R410_LAYOUT_ORDER_V2
source(file.path(Sys.getenv("CGM_CODE_ROOT", unset = getwd()), "R", "common", "response410_panel_layout.R"))
# Used by manuscript/response entries: Fig04EFG, Sup06ABC, Response04_10
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_10__04_branch_physiology_GAM.R
# 원본: Code_availability/R/reviewer_4_10_branch_physiology_GAM.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# Reviewer 4-10
# Branch-specific insulin secretion and sensitivity analysis
#
# Prespecified trajectories:
#   1. Euglycemic:       SE -> EHHR
#   2. High variability: SE -> MH -> HHV
#   3. Low variability:  SE -> MH -> HLV
#
# Outcomes:
#   IGI     = early insulin secretion
#   Matsuda = whole-body insulin sensitivity
#
# Covariates:
#   Age, Sex, BMI, Metformin, Dppiv, SU, SGLT2i, TZD
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(mgcv)
  library(patchwork)
  library(scales)
})

options(stringsAsFactors = FALSE)
set.seed(1234)

# ------------------------------------------------------------
# ------------------------------------------------------------
# 1. File paths
# ------------------------------------------------------------

clinical_file <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "reviewer_4_10_integrated_CMC_data.csv"
)

mapping_file <- paste0(
  "/CGM_PROJECT/",
  "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

output_dir <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "branch_specific_physiology"
)

figure_dir <- file.path(output_dir, "figures")
table_dir  <- file.path(output_dir, "tables")
model_dir  <- file.path(output_dir, "models")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(clinical_file)) {
  stop("Clinical input file does not exist:\n", clinical_file)
}

if (!file.exists(mapping_file)) {
  stop("Mapping input file does not exist:\n", mapping_file)
}

# ------------------------------------------------------------
# 2. Helper functions
# ------------------------------------------------------------

save_figure <- function(
    plot_object,
    filename,
    width,
    height
) {

  pdf_file <- file.path(figure_dir, paste0(filename, ".pdf"))
  png_file <- file.path(figure_dir, paste0(filename, ".png"))
  tif_file <- file.path(figure_dir, paste0(filename, ".tiff"))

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
    filename = tif_file,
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
  message("Saved: ", tif_file)
}


clean_binary <- function(x) {

  if (is.logical(x)) {
    return(as.numeric(x))
  }

  x_character <- trimws(tolower(as.character(x)))
  output <- rep(NA_real_, length(x_character))

  output[x_character %in% c(
    "0", "no", "n", "false", "none",
    "non-user", "nonuser", "negative"
  )] <- 0

  output[x_character %in% c(
    "1", "yes", "y", "true", "user",
    "positive"
  )] <- 1

  numeric_version <- suppressWarnings(as.numeric(x_character))

  replace_index <- is.na(output) & !is.na(numeric_version)
  output[replace_index] <- numeric_version[replace_index]

  output[output > 0] <- 1
  output[output == 0] <- 0

  return(output)
}


format_p_value <- function(p) {

  if (is.na(p)) {
    return("NA")
  }

  if (p < 0.001) {
    return("<0.001")
  }

  return(sprintf("%.3f", p))
}


extract_smooth_statistics <- function(model_object) {

  smooth_table <- summary(model_object)$s.table

  if (is.null(smooth_table) || nrow(smooth_table) < 1) {
    return(list(
      edf = NA_real_,
      F_value = NA_real_,
      p_value = NA_real_
    ))
  }

  list(
    edf = as.numeric(smooth_table[1, "edf"]),
    F_value = as.numeric(smooth_table[1, "F"]),
    p_value = as.numeric(smooth_table[1, "p-value"])
  )
}

# ------------------------------------------------------------
# 3. Read and integrate the two source files
# ------------------------------------------------------------

clinical_data <- fread(clinical_file)
mapping_data  <- fread(mapping_file)

cat("Clinical rows:", nrow(clinical_data), "\n")
cat("Mapping rows:", nrow(mapping_data), "\n")

# ------------------------------------------------------------
# 3A. Identify ID columns
# ------------------------------------------------------------

find_id_column <- function(column_names) {

  candidates <- c(
    "merge_id",
    "id",
    "original_id",
    "ID",
    "patient_id",
    "Patient_ID"
  )

  matched <- candidates[candidates %in% column_names]

  if (length(matched) == 0) {
    stop(
      "Could not identify an ID column. Available columns:\n",
      paste(column_names, collapse = "\n")
    )
  }

  matched[1]
}

clinical_id_column <- find_id_column(names(clinical_data))
mapping_id_column  <- find_id_column(names(mapping_data))

cat("Clinical ID column:", clinical_id_column, "\n")
cat("Mapping ID column:", mapping_id_column, "\n")

clinical_data[
  ,
  merge_id_internal := trimws(
    as.character(get(clinical_id_column))
  )
]

mapping_data[
  ,
  merge_id_internal := trimws(
    as.character(get(mapping_id_column))
  )
]

# Remove strings representing missing values
invalid_ids <- c("", "NA", "NaN", "NULL", "<NA>")

clinical_data[
  merge_id_internal %in% invalid_ids,
  merge_id_internal := NA_character_
]

mapping_data[
  merge_id_internal %in% invalid_ids,
  merge_id_internal := NA_character_
]

# ------------------------------------------------------------
# 3B. Extract only necessary mapping variables
# ------------------------------------------------------------

mapping_required <- c(
  "merge_id_internal",
  "mapped_clinical_cluster",
  "branch_eug_pt_norm",
  "branch_highCV_pt_norm",
  "branch_lowCV_pt_norm"
)

mapping_missing <- setdiff(
  mapping_required,
  names(mapping_data)
)

if (length(mapping_missing) > 0) {
  stop(
    "Missing required columns from mapping file:\n",
    paste(mapping_missing, collapse = "\n")
  )
}

mapping_selected <- mapping_data[
  ,
  ..mapping_required
]

# One mapping row per patient
mapping_duplicate_summary <- mapping_selected[
  !is.na(merge_id_internal),
  .N,
  by = merge_id_internal
][N > 1]

if (nrow(mapping_duplicate_summary) > 0) {

  cat(
    "Warning: duplicated IDs in mapping file:",
    nrow(mapping_duplicate_summary),
    "\n"
  )

  # Keep the first nonmissing mapping record for each ID
  setorder(
    mapping_selected,
    merge_id_internal,
    -branch_eug_pt_norm,
    -branch_highCV_pt_norm,
    -branch_lowCV_pt_norm,
    na.last = TRUE
  )

  mapping_selected <- unique(
    mapping_selected,
    by = "merge_id_internal"
  )
}

# If the clinical file already contains these columns, remove them
# so that the mapping file is the authoritative source.
mapping_variables <- setdiff(
  mapping_required,
  "merge_id_internal"
)

existing_mapping_variables <- intersect(
  mapping_variables,
  names(clinical_data)
)

if (length(existing_mapping_variables) > 0) {
  clinical_data[
    ,
    (existing_mapping_variables) := NULL
  ]
}

# Left join: preserve the full clinical dataset
data_all <- merge(
  clinical_data,
  mapping_selected,
  by = "merge_id_internal",
  all.x = TRUE,
  sort = FALSE
)

cat("Integrated rows:", nrow(data_all), "\n")

cat(
  "Matched phenotype:",
  sum(!is.na(data_all$mapped_clinical_cluster)),
  "\n"
)

cat(
  "Matched euglycemic trajectory:",
  sum(!is.na(data_all$branch_eug_pt_norm)),
  "\n"
)

cat(
  "Matched high-variability trajectory:",
  sum(!is.na(data_all$branch_highCV_pt_norm)),
  "\n"
)

cat(
  "Matched low-variability trajectory:",
  sum(!is.na(data_all$branch_lowCV_pt_norm)),
  "\n"
)

# ------------------------------------------------------------
# 3C. Validate required analysis variables
# ------------------------------------------------------------

required_columns <- c(
  "IGI",
  "Matsuda",
  "Age",
  "Sex",
  "BMI",
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD", "Insulin_Code_yes",
  "mapped_clinical_cluster",
  "branch_eug_pt_norm",
  "branch_highCV_pt_norm",
  "branch_lowCV_pt_norm"
)

missing_columns <- setdiff(
  required_columns,
  names(data_all)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns after integration:\n",
    paste(missing_columns, collapse = "\n")
  )
}

# ------------------------------------------------------------
# 3D. Standardize variables
# ------------------------------------------------------------

data_all[
  mapped_clinical_cluster == "EHH",
  mapped_clinical_cluster := "EHHR"
]

data_all[
  ,
  clinical_phenotype := factor(
    mapped_clinical_cluster,
    levels = c("SE", "EHHR", "MH", "HHV", "HLV")
  )
]

numeric_columns <- c(
  "IGI",
  "Matsuda",
  "Age",
  "BMI",
  "branch_eug_pt_norm",
  "branch_highCV_pt_norm",
  "branch_lowCV_pt_norm"
)

for (column_name in numeric_columns) {
  data_all[
    ,
    (column_name) := suppressWarnings(
      as.numeric(get(column_name))
    )
  ]
}

medication_columns <- c(
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD", "Insulin_Code_yes"
)

for (column_name in medication_columns) {
  data_all[
    ,
    (column_name) := clean_binary(get(column_name))
  ]
}

data_all[, Sex := factor(Sex)]

data_all[
  !is.finite(IGI) | IGI <= 0,
  IGI := NA_real_
]

data_all[
  !is.finite(Matsuda) | Matsuda <= 0,
  Matsuda := NA_real_
]

data_all[, log_IGI := log(IGI)]
data_all[, log_Matsuda := log(Matsuda)]

cat("\nPhenotype distribution after integration:\n")
print(table(data_all$clinical_phenotype, useNA = "ifany"))

cat("\nBranch-variable availability:\n")
print(
  data.table(
    trajectory = c(
      "Euglycemic",
      "High variability",
      "Low variability"
    ),
    n_nonmissing = c(
      sum(!is.na(data_all$branch_eug_pt_norm)),
      sum(!is.na(data_all$branch_highCV_pt_norm)),
      sum(!is.na(data_all$branch_lowCV_pt_norm))
    )
  )
)

# ------------------------------------------------------------
# 4. Define prespecified trajectories
# ------------------------------------------------------------

trajectory_definitions <- list(

  euglycemic = list(
    display_name = "Euglycemic trajectory",
    short_name = "Euglycemic",
    pseudotime_column = "branch_eug_pt_norm",
    phenotypes = c("SE", "EHHR"),
    direction_label = "SE to EHHR"
  ),

  high_variability = list(
    display_name = "High-variability trajectory",
    short_name = "High variability",
    pseudotime_column = "branch_highCV_pt_norm",
    phenotypes = c("SE", "MH", "HHV"),
    direction_label = "SE to MH to HHV"
  ),

  low_variability = list(
    display_name = "Low-variability trajectory",
    short_name = "Low variability",
    pseudotime_column = "branch_lowCV_pt_norm",
    phenotypes = c("SE", "MH", "HLV"),
    direction_label = "SE to MH to HLV"
  )
)

outcome_definitions <- list(

  IGI = list(
    log_column = "log_IGI",
    raw_column = "IGI",
    display_name = "Insulinogenic index",
    physiological_axis = "Insulin secretion"
  ),

  Matsuda = list(
    log_column = "log_Matsuda",
    raw_column = "Matsuda",
    display_name = "Matsuda index",
    physiological_axis = "Insulin sensitivity"
  )
)

trajectory_colors <- c("Euglycemic"=CGM_PHENOTYPE[["EHHR"]], "High variability"=CGM_PHENOTYPE[["HHV"]], "Low variability"=CGM_PHENOTYPE[["HLV"]])

phenotype_colors <- CGM_PHENOTYPE

# ------------------------------------------------------------
# 5. Common complete-case population
# ------------------------------------------------------------

common_model_columns <- c(
  "IGI",
  "Matsuda",
  "log_IGI",
  "log_Matsuda",
  "Age",
  "Sex",
  "BMI",
  "clinical_phenotype"
)

common_data <- data_all[
  complete.cases(data_all[, ..common_model_columns])
]

cat("\n============================================================\n")
cat("Common IGI-Matsuda analysis population\n")
cat("============================================================\n")
cat("N:", nrow(common_data), "\n\n")

print(
  common_data[
    ,
    .N,
    by = clinical_phenotype
  ]
)

if (nrow(common_data) == 0) {
  stop("No complete observations available.")
}

# ------------------------------------------------------------
# 6. Fit branch-specific GAMs
# ------------------------------------------------------------

model_results <- list()
prediction_results <- list()
model_objects <- list()
sample_results <- list()

result_counter <- 1
prediction_counter <- 1
sample_counter <- 1

covariate_terms <- "Age + Sex + BMI"

for (trajectory_name in names(trajectory_definitions)) {

  trajectory_info <- trajectory_definitions[[trajectory_name]]

  pseudotime_column <- trajectory_info$pseudotime_column

  trajectory_data <- copy(
    common_data[
      clinical_phenotype %in% trajectory_info$phenotypes &
      !is.na(get(pseudotime_column))
    ]
  )

  setnames(
    trajectory_data,
    old = pseudotime_column,
    new = "branch_pseudotime"
  )

  trajectory_data <- trajectory_data[
    is.finite(branch_pseudotime) &
    branch_pseudotime >= 0 &
    branch_pseudotime <= 1
  ]

  trajectory_data[
    ,
    trajectory := trajectory_info$short_name
  ]

  trajectory_data[
    ,
    trajectory_direction := trajectory_info$direction_label
  ]

  cat("\n============================================================\n")
  cat(trajectory_info$display_name, "\n")
  cat("Direction:", trajectory_info$direction_label, "\n")
  cat("N:", nrow(trajectory_data), "\n")
  cat("Pseudotime range:",
      min(trajectory_data$branch_pseudotime),
      "to",
      max(trajectory_data$branch_pseudotime),
      "\n")
  cat("============================================================\n")

  print(
    trajectory_data[
      ,
      .N,
      by = clinical_phenotype
    ]
  )

  sample_results[[sample_counter]] <- trajectory_data[
    ,
    .(
      trajectory = trajectory_info$short_name,
      trajectory_direction = trajectory_info$direction_label,
      clinical_phenotype,
      n = .N,
      pseudotime_min = min(branch_pseudotime),
      pseudotime_median = median(branch_pseudotime),
      pseudotime_max = max(branch_pseudotime)
    ),
    by = clinical_phenotype
  ]

  sample_counter <- sample_counter + 1

  if (nrow(trajectory_data) < 20) {
    warning(
      "Trajectory omitted because N < 20: ",
      trajectory_info$display_name
    )
    next
  }

  number_unique_pt <- uniqueN(trajectory_data$branch_pseudotime)

  smooth_k <- min(
    6,
    max(3, number_unique_pt - 1)
  )

  for (outcome_name in names(outcome_definitions)) {

    outcome_info <- outcome_definitions[[outcome_name]]

    log_outcome <- outcome_info$log_column

    model_data <- trajectory_data[
      !is.na(get(log_outcome))
    ]

    full_formula <- as.formula(
      paste0(
        log_outcome,
        " ~ s(branch_pseudotime, k = ",
        smooth_k,
        ", bs = 'cr') + ",
        covariate_terms
      )
    )

    covariate_formula <- as.formula(
      paste0(
        log_outcome,
        " ~ ",
        covariate_terms
      )
    )

    full_model <- gam(
      formula = full_formula,
      data = model_data,
      method = "REML"
    )

    covariate_model <- gam(
      formula = covariate_formula,
      data = model_data,
      method = "REML"
    )

    smooth_statistics <- extract_smooth_statistics(full_model)

    full_deviance <- summary(full_model)$dev.expl
    covariate_deviance <- summary(covariate_model)$dev.expl

    incremental_deviance <- full_deviance - covariate_deviance

    # --------------------------------------------------------
    # Prediction data:
    # continuous covariates at their means
    # medication covariates at observed proportions
    # sex at reference level
    # --------------------------------------------------------

    prediction_data <- data.table(
      branch_pseudotime = seq(0, 1, length.out = 201)
    )

    prediction_data[, Age := mean(model_data$Age, na.rm = TRUE)]
    prediction_data[, BMI := mean(model_data$BMI, na.rm = TRUE)]

    prediction_data[
      ,
      Sex := factor(
        levels(model_data$Sex)[1],
        levels = levels(model_data$Sex)
      )
    ]

    for (medication_name in medication_columns) {
      prediction_data[
        ,
        (medication_name) :=
          mean(model_data[[medication_name]], na.rm = TRUE)
      ]
    }

    prediction_link <- predict(
      full_model,
      newdata = prediction_data,
      type = "link",
      se.fit = TRUE
    )

    prediction_data[
      ,
      predicted_log := as.numeric(prediction_link$fit)
    ]

    prediction_data[
      ,
      predicted_log_lower :=
        predicted_log - 1.96 * as.numeric(prediction_link$se.fit)
    ]

    prediction_data[
      ,
      predicted_log_upper :=
        predicted_log + 1.96 * as.numeric(prediction_link$se.fit)
    ]

    prediction_data[
      ,
      predicted_value := exp(predicted_log)
    ]

    prediction_data[
      ,
      predicted_lower := exp(predicted_log_lower)
    ]

    prediction_data[
      ,
      predicted_upper := exp(predicted_log_upper)
    ]

    prediction_data[
      ,
      trajectory := trajectory_info$short_name
    ]

    prediction_data[
      ,
      trajectory_direction := trajectory_info$direction_label
    ]

    prediction_data[
      ,
      outcome := outcome_name
    ]

    prediction_data[
      ,
      outcome_display := outcome_info$display_name
    ]

    prediction_data[
      ,
      physiological_axis := outcome_info$physiological_axis
    ]

    # Start and end adjusted estimates
    start_prediction <- prediction_data[
      which.min(branch_pseudotime),
      predicted_value
    ]

    end_prediction <- prediction_data[
      which.max(branch_pseudotime),
      predicted_value
    ]

    end_to_start_ratio <- end_prediction / start_prediction
    percent_change <- 100 * (end_to_start_ratio - 1)

    result_row <- data.table(
      trajectory = trajectory_info$short_name,
      trajectory_direction = trajectory_info$direction_label,
      outcome = outcome_name,
      outcome_display = outcome_info$display_name,
      physiological_axis = outcome_info$physiological_axis,
      n = nrow(model_data),
      n_unique_pseudotime = number_unique_pt,
      smooth_k = smooth_k,
      smooth_edf = smooth_statistics$edf,
      smooth_F = smooth_statistics$F_value,
      smooth_p_value = smooth_statistics$p_value,
      adjusted_R_squared = summary(full_model)$r.sq,
      full_deviance_explained = full_deviance,
      covariate_deviance_explained = covariate_deviance,
      incremental_deviance_explained = incremental_deviance,
      adjusted_value_at_start = start_prediction,
      adjusted_value_at_end = end_prediction,
      end_to_start_ratio = end_to_start_ratio,
      percent_change_start_to_end = percent_change
    )

    model_results[[result_counter]] <- result_row
    prediction_results[[prediction_counter]] <- prediction_data

    model_key <- paste(
      trajectory_name,
      outcome_name,
      sep = "_"
    )

    model_objects[[model_key]] <- full_model

    cat("\nOutcome:", outcome_info$display_name, "\n")
    cat("N:", nrow(model_data), "\n")
    cat(
      "Smooth P value:",
      format_p_value(smooth_statistics$p_value),
      "\n"
    )
    cat(
      "Adjusted R-squared:",
      round(summary(full_model)$r.sq, 3),
      "\n"
    )
    cat(
      "Deviance explained:",
      round(100 * full_deviance, 1),
      "%\n"
    )
    cat(
      "Start-to-end ratio:",
      round(end_to_start_ratio, 3),
      "\n"
    )
    cat(
      "Start-to-end change:",
      round(percent_change, 1),
      "%\n"
    )

    result_counter <- result_counter + 1
    prediction_counter <- prediction_counter + 1
  }
}

model_summary <- rbindlist(
  model_results,
  use.names = TRUE,
  fill = TRUE
)

prediction_table <- rbindlist(
  prediction_results,
  use.names = TRUE,
  fill = TRUE
)

sample_summary <- rbindlist(
  sample_results,
  use.names = TRUE,
  fill = TRUE
)

# FDR correction across six primary trajectory-outcome tests
model_summary[
  ,
  smooth_p_FDR := p.adjust(
    smooth_p_value,
    method = "BH"
  )
]

model_summary[
  ,
  smooth_significance := fifelse(
    smooth_p_FDR < 0.001,
    "***",
    fifelse(
      smooth_p_FDR < 0.01,
      "**",
      fifelse(
        smooth_p_FDR < 0.05,
        "*",
        "ns"
      )
    )
  )
]

# ------------------------------------------------------------
# 7. Save tables and model objects
# ------------------------------------------------------------

fwrite(
  model_summary,
  file.path(
    table_dir,
    "Reviewer4_10_branch_specific_GAM_summary.csv"
  )
)

fwrite(
  prediction_table,
  file.path(
    table_dir,
    "Reviewer4_10_branch_specific_adjusted_predictions.csv"
  )
)

fwrite(
  sample_summary,
  file.path(
    table_dir,
    "Reviewer4_10_branch_specific_sample_summary.csv"
  )
)

saveRDS(
  model_objects,
  file.path(
    model_dir,
    "Reviewer4_10_branch_specific_GAM_models.rds"
  )
)

# ------------------------------------------------------------
# 8. Prepare plotting data
# ------------------------------------------------------------

trajectory_order <- c(
  "Euglycemic",
  "High variability",
  "Low variability"
)

outcome_order <- c("Matsuda", "IGI")

prediction_table[
  ,
  trajectory := factor(
    trajectory,
    levels = trajectory_order
  )
]

prediction_table[
  ,
  outcome := factor(
    outcome,
    levels = outcome_order
  )
]

# Data for patient-level rug marks
plot_observations <- list()
observation_counter <- 1

for (trajectory_name in names(trajectory_definitions)) {

  trajectory_info <- trajectory_definitions[[trajectory_name]]
  pseudotime_column <- trajectory_info$pseudotime_column

  temp_data <- copy(
    common_data[
      clinical_phenotype %in% trajectory_info$phenotypes &
      !is.na(get(pseudotime_column))
    ]
  )

  temp_data[
    ,
    branch_pseudotime := get(pseudotime_column)
  ]

  temp_data[
    ,
    trajectory := trajectory_info$short_name
  ]

  plot_observations[[observation_counter]] <- temp_data
  observation_counter <- observation_counter + 1
}

observation_table <- rbindlist(
  plot_observations,
  use.names = TRUE,
  fill = TRUE
)

observation_table[
  ,
  trajectory := factor(
    trajectory,
    levels = trajectory_order
  )
]

# Labels containing statistics
plot_statistics <- copy(model_summary)

plot_statistics[
  ,
  trajectory := factor(
    trajectory,
    levels = trajectory_order
  )
]

plot_statistics[
  ,
  outcome := factor(
    outcome,
    levels = outcome_order
  )
]

plot_statistics[
  ,
  statistics_label := paste0(
    "FDR P ",
    vapply(
      smooth_p_FDR,
      format_p_value,
      character(1)
    ),
    "; end/start = ",
    sprintf("%.2f", end_to_start_ratio)
  )
]

# Attach labels to prediction data
prediction_table <- merge(
  prediction_table,
  plot_statistics[
    ,
    .(
      trajectory,
      outcome,
      statistics_label
    )
  ],
  by = c("trajectory", "outcome"),
  all.x = TRUE,
  sort = FALSE
)

# ------------------------------------------------------------
# 9. Main six-panel figure
# ------------------------------------------------------------

main_plot <- ggplot(
  prediction_table,
  aes(
    x = branch_pseudotime,
    y = predicted_value,
    color = trajectory,
    fill = trajectory
  )
) +
  geom_ribbon(
    aes(
      ymin = predicted_lower,
      ymax = predicted_upper
    ),
    alpha = 0.18,
    color = NA
  ) +
  geom_line(
    linewidth = 1.25
  ) +
  geom_rug(
    data = observation_table,
    aes(
      x = branch_pseudotime,
      color = trajectory
    ),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.22,
    linewidth = 0.3
  ) +
  geom_text(
    data = unique(
      prediction_table[
        ,
        .(
          trajectory,
          outcome,
          statistics_label
        )
      ]
    ),
    aes(
      x = 0.04,
      y = Inf,
      label = statistics_label
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.5,
    size = 3.5,
    color = "black"
  ) +
  facet_grid(
    rows = vars(outcome_display),
    cols = vars(trajectory_direction),
    scales = "free_y"
  ) +
  scale_color_manual(
    values = trajectory_colors,
    guide = "none"
  ) +
  scale_fill_manual(
    values = trajectory_colors,
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  labs(
    title = paste0(
      "Insulin secretion and sensitivity along ",
      "prespecified clinical trajectories"
    ),
    subtitle = paste0(
      "Adjusted for age, sex and BMI; ",
      "shaded areas indicate 95% confidence intervals"
    ),
    x = "Normalized trajectory-specific pseudotime",
    y = "Adjusted geometric mean"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 5)
    ),
    plot.subtitle = element_text(
      size = 11,
      hjust = 0.5,
      margin = margin(b = 12)
    ),
    strip.text.x = element_text(
      size = 12,
      face = "bold"
    ),
    strip.text.y = element_text(
      size = 12,
      face = "bold"
    ),
    axis.title = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text = element_text(
      size = 10
    ),
    panel.spacing.x = unit(1.0, "lines"),
    panel.spacing.y = unit(1.0, "lines"),
    plot.margin = margin(15, 15, 15, 15)
  )

print(main_plot)

save_figure(
  main_plot,
  "Reviewer4_10_branch_specific_IGI_Matsuda_trajectories",
  width = 15,
  height = 8.5
)

# ------------------------------------------------------------
# 10. Separate outcome figures
# ------------------------------------------------------------

make_outcome_plot <- function(
    selected_outcome,
    figure_title,
    y_axis_title
) {

  selected_predictions <- prediction_table[
    outcome == selected_outcome
  ]

  selected_observations <- copy(observation_table)

  plot_object <- ggplot(
    selected_predictions,
    aes(
      x = branch_pseudotime,
      y = predicted_value,
      color = trajectory,
      fill = trajectory
    )
  ) +
    geom_ribbon(
      aes(
        ymin = predicted_lower,
        ymax = predicted_upper
      ),
      alpha = 0.18,
      color = NA
    ) +
    geom_line(
      linewidth = 1.3
    ) +
    geom_rug(
      data = selected_observations,
      aes(
        x = branch_pseudotime,
        color = trajectory
      ),
      inherit.aes = FALSE,
      sides = "b",
      alpha = 0.22,
      linewidth = 0.3
    ) +
    geom_text(
      data = unique(
        selected_predictions[
          ,
          .(
            trajectory,
            trajectory_direction,
            statistics_label
          )
        ]
      ),
      aes(
        x = 0.04,
        y = Inf,
        label = statistics_label
      ),
      inherit.aes = FALSE,
      hjust = 0,
      vjust = 1.5,
      size = 3.4,
      color = "black"
    ) +
    facet_wrap(
      vars(trajectory_direction),
      nrow = 1,
      scales = "free_y"
    ) +
    scale_color_manual(
      values = trajectory_colors,
      guide = "none"
    ) +
    scale_fill_manual(
      values = trajectory_colors,
      guide = "none"
    ) +
    scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25)
    ) +
    labs(
      title = figure_title,
      subtitle = paste0(
        "Covariate-adjusted GAM estimates; ",
        "shaded areas indicate 95% confidence intervals"
      ),
      x = "Normalized trajectory-specific pseudotime",
      y = y_axis_title
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(
        size = 17,
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = 11,
        hjust = 0.5,
        margin = margin(b = 10)
      ),
      strip.text = element_text(
        size = 12,
        face = "bold"
      ),
      axis.title = element_text(
        size = 12,
        face = "bold"
      ),
      panel.spacing.x = unit(1.1, "lines"),
      plot.margin = margin(15, 15, 15, 15)
    )

  return(plot_object)
}

IGI_plot <- make_outcome_plot(
  selected_outcome = "IGI",
  figure_title = paste0(
    "Insulin secretion along prespecified clinical trajectories"
  ),
  y_axis_title = "Adjusted insulinogenic index"
)

Matsuda_plot <- make_outcome_plot(
  selected_outcome = "Matsuda",
  figure_title = paste0(
    "Insulin sensitivity along prespecified clinical trajectories"
  ),
  y_axis_title = "Adjusted Matsuda index"
)

print(IGI_plot)

save_figure(
  IGI_plot,
  "Reviewer4_10_branch_specific_IGI",
  width = 14,
  height = 5.8
)

print(Matsuda_plot)

save_figure(
  Matsuda_plot,
  "Reviewer4_10_branch_specific_Matsuda",
  width = 14,
  height = 5.8
)

# ------------------------------------------------------------
# 11. Start-to-end change summary
# ------------------------------------------------------------

change_plot_data <- copy(model_summary)

change_plot_data[
  ,
  trajectory := factor(
    trajectory,
    levels = trajectory_order
  )
]

change_plot_data[
  ,
  physiological_axis := factor(
    physiological_axis,
    levels = c(
      "Insulin secretion",
      "Insulin sensitivity"
    )
  )
]

change_plot <- ggplot(
  change_plot_data,
  aes(
    x = trajectory,
    y = percent_change_start_to_end,
    fill = physiological_axis
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.6
  ) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65,
    color = "black",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = paste0(
        sprintf("%.1f", percent_change_start_to_end),
        "%"
      )
    ),
    position = position_dodge(width = 0.75),
    vjust = ifelse(
      change_plot_data$percent_change_start_to_end >= 0,
      -0.4,
      1.4
    ),
    size = 3.8
  ) +
  scale_fill_manual(
    values = c(
      "Insulin secretion" = "#0072B2",
      "Insulin sensitivity" = "#E69F00"
    )
  ) +
  labs(
    title = "Adjusted physiological change across each trajectory",
    subtitle = paste0(
      "Percentage change from normalized pseudotime 0 to 1"
    ),
    x = NULL,
    y = "Adjusted change from trajectory start (%)",
    fill = "Physiological axis"
  ) +
  theme_classic(base_size = 13) +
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
      size = 11,
      face = "bold"
    ),
    legend.position = "top"
  )

print(change_plot)

save_figure(
  change_plot,
  "Reviewer4_10_branch_specific_start_to_end_changes",
  width = 9,
  height = 6.5
)

# ------------------------------------------------------------
# 12. Console summary
# ------------------------------------------------------------

cat("\n============================================================\n")
cat("Final branch-specific GAM summary\n")
cat("============================================================\n")

print(
  model_summary[
    ,
    .(
      trajectory,
      trajectory_direction,
      outcome,
      n,
      smooth_edf,
      smooth_F,
      smooth_p_value,
      smooth_p_FDR,
      adjusted_R_squared,
      full_deviance_explained,
      incremental_deviance_explained,
      adjusted_value_at_start,
      adjusted_value_at_end,
      end_to_start_ratio,
      percent_change_start_to_end
    )
  ]
)

cat("\nOutput directory:\n")
cat(output_dir, "\n")
cat("\nCompleted successfully.\n")

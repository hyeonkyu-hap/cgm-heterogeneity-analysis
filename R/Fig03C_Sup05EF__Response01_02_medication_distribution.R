# SUP05EF_SHARED_DISPLAY_V1: retain R statistical tables; manuscript exports use shared panels.
# Used by manuscript/response entries: Fig03C, Sup05F, Response01_02
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Fig03C_Sup05EF__Response01_02_medication_distribution.R
# 원본: Code_availability/R/reviewer_1_2_medication_distribution.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# Reviewer 1-2
# Medication distribution across projected CMC phenotypes
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)

# ============================================================
# 1. File paths
# ============================================================

base_directory <- "/CGM_PROJECT"

ref_file <- file.path(
  base_directory,
  "results_ref_query_pipeline_v2",
  "reviewer_1_2_medication_distribution",
  "REF_7671_clinical_phenotype_labels.csv"
)

cmc_mapping_file <- file.path(
  base_directory,
  "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

cmc_clinical_file <- file.path(
  base_directory,
  "0606_heterogenity_full_cohort_gmi_FIX.csv"
)

output_directory <- file.path(
  base_directory,
  "results_ref_query_pipeline_v2",
  "reviewer_1_2_medication_distribution"
)

table_directory <- file.path(output_directory, "tables")
figure_directory <- file.path(output_directory, "figures")

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
dir.create(table_directory, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2. Helper functions
# ============================================================

find_column <- function(
    data,
    candidates,
    description,
    required = TRUE
) {
  available_columns <- names(data)

  # Exact match
  exact_match <- candidates[candidates %in% available_columns]

  if (length(exact_match) > 0) {
    return(exact_match[1])
  }

  # Case-insensitive exact match
  lower_available <- tolower(available_columns)
  lower_candidates <- tolower(candidates)

  match_index <- match(lower_candidates, lower_available)
  match_index <- match_index[!is.na(match_index)]

  if (length(match_index) > 0) {
    return(available_columns[match_index[1]])
  }

  if (required) {
    stop(
      paste0(
        "Could not identify ", description, ".\n",
        "Candidate columns:\n",
        paste(candidates, collapse = "\n"),
        "\n\nAvailable columns:\n",
        paste(available_columns, collapse = "\n")
      )
    )
  }

  return(NA_character_)
}


normalize_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("\\.0+$", "", x)
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  x
}


normalize_phenotype <- function(x) {
  x <- toupper(trimws(as.character(x)))

  x[x %in% c("EHH", "EUGLYCEMIC HIGH HYPO RISK")] <- "EHHR"
  x[x %in% c("STABLE EUGLYCEMIA")] <- "SE"
  x[x %in% c("MILD HYPERGLYCEMIA")] <- "MH"
  x[x %in% c("HIGH HYPERGLYCEMIC VARIABILITY")] <- "HHV"
  x[x %in% c("HIGH GLYCEMIA LOW VARIABILITY")] <- "HLV"

  x[!x %in% c("SE", "EHHR", "MH", "HHV", "HLV")] <- NA_character_

  factor(
    x,
    levels = c("SE", "EHHR", "MH", "HHV", "HLV")
  )
}


clean_binary <- function(x) {
  if (is.logical(x)) {
    return(as.integer(x))
  }

  if (is.numeric(x) || is.integer(x)) {
    z <- suppressWarnings(as.numeric(x))

    result <- rep(NA_integer_, length(z))
    result[!is.na(z) & z <= 0] <- 0L
    result[!is.na(z) & z > 0] <- 1L

    return(result)
  }

  z <- tolower(trimws(as.character(x)))

  result <- rep(NA_integer_, length(z))

  result[z %in% c(
    "0", "no", "n", "false", "none", "negative",
    "not used", "non-user", "nonuser"
  )] <- 0L

  result[z %in% c(
    "1", "yes", "y", "true", "positive",
    "used", "user"
  )] <- 1L

  numeric_z <- suppressWarnings(as.numeric(z))

  result[
    is.na(result) &
      !is.na(numeric_z) &
      numeric_z <= 0
  ] <- 0L

  result[
    is.na(result) &
      !is.na(numeric_z) &
      numeric_z > 0
  ] <- 1L

  result
}


format_p_value <- function(p) {
  if (is.na(p)) {
    return(NA_character_)
  }

  if (p < 0.001) {
    return("<0.001")
  }

  sprintf("%.3f", p)
}


save_figure <- function(
    plot_object,
    file_stem,
    width,
    height
) {
  cgm_ggsave(
    filename = file.path(
      figure_directory,
      paste0(file_stem, ".pdf")
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf
  )

  cgm_ggsave(
    filename = file.path(
      figure_directory,
      paste0(file_stem, ".png")
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 300
  )

  cgm_ggsave(
    filename = file.path(
      figure_directory,
      paste0(file_stem, ".tiff")
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
}

# ============================================================
# 3. Read data
# ============================================================

if (!file.exists(ref_file)) {
  stop("REF phenotype file does not exist:\n", ref_file)
}

if (!file.exists(cmc_mapping_file)) {
  stop("CMC mapping file does not exist:\n", cmc_mapping_file)
}

if (!file.exists(cmc_clinical_file)) {
  stop("CMC clinical file does not exist:\n", cmc_clinical_file)
}

ref_data <- fread(ref_file)
cmc_mapping <- fread(cmc_mapping_file)
cmc_clinical <- fread(cmc_clinical_file)

cat("REF rows:", nrow(ref_data), "\n")
cat("CMC mapping rows:", nrow(cmc_mapping), "\n")
cat("CMC clinical rows:", nrow(cmc_clinical), "\n")

# ============================================================
# 4. Identify columns
# ============================================================

ref_id_column <- find_column(
  ref_data,
  candidates = c(
    "id",
    "original_id",
    "merge_id",
    "patient_id"
  ),
  description = "REF patient ID"
)

ref_phenotype_column <- find_column(
  ref_data,
  candidates = c(
    "clinical_phenotype",
    "phenotype",
    "clinical_cluster",
    "predicted_phenotype",
    "cluster"
  ),
  description = "REF phenotype"
)

mapping_id_column <- find_column(
  cmc_mapping,
  candidates = c(
    "id",
    "original_id",
    "merge_id",
    "patient_id"
  ),
  description = "CMC mapping patient ID"
)

mapping_phenotype_column <- find_column(
  cmc_mapping,
  candidates = c(
    "mapped_clinical_cluster",
    "clinical_cluster",
    "clinical_phenotype",
    "cluster"
  ),
  description = "CMC mapped phenotype"
)

clinical_id_column <- find_column(
  cmc_clinical,
  candidates = c(
    "id",
    "original_id",
    "merge_id",
    "patient_id"
  ),
  description = "CMC clinical patient ID"
)

medication_source_columns <- list(
  Metformin = find_column(
    cmc_clinical,
    c("Metformin", "metformin"),
    "metformin column"
  ),

  DPP4i = find_column(
    cmc_clinical,
    c("Dppiv", "DPP4i", "DPPIV", "DPP_4i"),
    "DPP-4 inhibitor column"
  ),

  SU = find_column(
    cmc_clinical,
    c("SU", "Sulfonylurea"),
    "sulfonylurea column"
  ),

  SGLT2i = find_column(
    cmc_clinical,
    c("SGLT2i", "SGLT2", "SGLT_2i"),
    "SGLT2 inhibitor column"
  ),

  TZD = find_column(
    cmc_clinical,
    c("TZD", "Thiazolidinedione"),
    "TZD column"
  ),

  Insulin = find_column(
    cmc_clinical,
    c(
      "Insulin_Code_yes",
      "Insulin",
      "insulin_user",
      "insulin_use"
    ),
    "insulin-use column"
  )
)

cat("\nSelected columns\n")
cat("REF ID:", ref_id_column, "\n")
cat("REF phenotype:", ref_phenotype_column, "\n")
cat("CMC mapping ID:", mapping_id_column, "\n")
cat("CMC mapped phenotype:", mapping_phenotype_column, "\n")
cat("CMC clinical ID:", clinical_id_column, "\n")

print(medication_source_columns)

# ============================================================
# 5. Prepare REF phenotype data
# ============================================================

ref_analysis <- data.table(
  analysis_id = normalize_id(ref_data[[ref_id_column]]),
  clinical_phenotype = normalize_phenotype(
    ref_data[[ref_phenotype_column]]
  )
)

ref_analysis <- ref_analysis[
  !is.na(analysis_id) &
    !is.na(clinical_phenotype)
]

ref_analysis <- unique(
  ref_analysis,
  by = "analysis_id"
)

cat("\nValid REF phenotype rows:", nrow(ref_analysis), "\n")

# ============================================================
# 6. Prepare CMC mapping data
# ============================================================

cmc_mapping_analysis <- data.table(
  analysis_id = normalize_id(
    cmc_mapping[[mapping_id_column]]
  ),
  clinical_phenotype = normalize_phenotype(
    cmc_mapping[[mapping_phenotype_column]]
  )
)

cmc_mapping_analysis <- cmc_mapping_analysis[
  !is.na(analysis_id)
]

if (anyDuplicated(cmc_mapping_analysis$analysis_id)) {
  stop("CMC mapping ID is not unique: use the patient-level id column, not original_id")
}

if (nrow(cmc_mapping_analysis) != nrow(cmc_mapping)) {
  stop("CMC mapping lost rows after patient ID validation")
}

clinical_ids <- normalize_id(cmc_clinical[[clinical_id_column]])
if (anyNA(clinical_ids) || anyDuplicated(clinical_ids) ||
    !setequal(cmc_mapping_analysis$analysis_id, clinical_ids)) {
  stop("CMC mapping and medication IDs do not match one-to-one")
}

# ============================================================
# 7. Prepare CMC medication data
# ============================================================

cmc_medication <- data.table(
  analysis_id = normalize_id(
    cmc_clinical[[clinical_id_column]]
  ),

  Metformin = clean_binary(
    cmc_clinical[[medication_source_columns$Metformin]]
  ),

  DPP4i = clean_binary(
    cmc_clinical[[medication_source_columns$DPP4i]]
  ),

  SU = clean_binary(
    cmc_clinical[[medication_source_columns$SU]]
  ),

  SGLT2i = clean_binary(
    cmc_clinical[[medication_source_columns$SGLT2i]]
  ),

  TZD = clean_binary(
    cmc_clinical[[medication_source_columns$TZD]]
  ),

  Insulin = clean_binary(
    cmc_clinical[[medication_source_columns$Insulin]]
  )
)

cmc_medication <- cmc_medication[
  !is.na(analysis_id)
]

# Keep one row per participant
cmc_medication <- cmc_medication[
  ,
  .(
    Metformin = as.integer(max(Metformin, na.rm = TRUE)),
    DPP4i = as.integer(max(DPP4i, na.rm = TRUE)),
    SU = as.integer(max(SU, na.rm = TRUE)),
    SGLT2i = as.integer(max(SGLT2i, na.rm = TRUE)),
    TZD = as.integer(max(TZD, na.rm = TRUE)),
    Insulin = as.integer(max(Insulin, na.rm = TRUE))
  ),
  by = analysis_id
]

# Replace results generated entirely from missing values
medication_columns <- c(
  "Metformin",
  "DPP4i",
  "SU",
  "SGLT2i",
  "TZD",
  "Insulin"
)

for (column_name in medication_columns) {
  set(
    cmc_medication,
    i = which(
      !is.finite(cmc_medication[[column_name]])
    ),
    j = column_name,
    value = NA_integer_
  )
}

# ============================================================
# 8. Integrate CMC mapping and medications
# ============================================================

cmc_analysis <- merge(
  cmc_mapping_analysis,
  cmc_medication,
  by = "analysis_id",
  all.x = TRUE,
  sort = FALSE
)

cat("CMC integrated rows:", nrow(cmc_analysis), "\n")

cat("\nCMC phenotype distribution:\n")
print(
  table(
    cmc_analysis$clinical_phenotype,
    useNA = "ifany"
  )
)

# Medication counts
cmc_analysis[
  ,
  oral_medication_count :=
    rowSums(
      .SD,
      na.rm = TRUE
    ),
  .SDcols = c(
    "Metformin",
    "DPP4i",
    "SU",
    "SGLT2i",
    "TZD"
  )
]

cmc_analysis[
  ,
  total_medication_count :=
    rowSums(
      .SD,
      na.rm = TRUE
    ),
  .SDcols = medication_columns
]

# ============================================================
# Validate medication-data matching
# ============================================================

cmc_analysis[
  ,
  has_any_medication_data :=
    rowSums(
      !is.na(.SD)
    ) > 0,
  .SDcols = medication_columns
]

n_medication_matched <- cmc_analysis[
  has_any_medication_data == TRUE,
  .N
]

medication_match_rate <- (
  100 * n_medication_matched / nrow(cmc_analysis)
)

cat("\nMedication-data matching:\n")
cat(
  n_medication_matched,
  "/",
  nrow(cmc_analysis),
  sprintf("(%.1f%%)\n", medication_match_rate)
)

if (medication_match_rate < 90) {
  stop(
    paste0(
      "Medication-data matching rate is only ",
      sprintf("%.1f%%", medication_match_rate),
      ". Check the CMC mapping and clinical ID columns."
    )
  )
}

# ============================================================
# 9. REF versus CMC phenotype composition
# ============================================================

ref_phenotype_summary <- ref_analysis[
  ,
  .(n = as.integer(.N)),
  by = clinical_phenotype
][
  ,
  cohort := "KP-CGM reference"
]

cmc_phenotype_summary <- cmc_analysis[
  !is.na(clinical_phenotype),
  .(n = as.integer(.N)),
  by = clinical_phenotype
][
  ,
  cohort := "CMC-T2D"
]

phenotype_composition <- rbindlist(
  list(
    ref_phenotype_summary,
    cmc_phenotype_summary
  ),
  use.names = TRUE,
  fill = TRUE
)

phenotype_composition[
  ,
  total := as.integer(sum(n)),
  by = cohort
]

phenotype_composition[
  ,
  percent := as.numeric(100 * n / total)
]

setcolorder(
  phenotype_composition,
  c(
    "cohort",
    "clinical_phenotype",
    "n",
    "total",
    "percent"
  )
)

cat("\n")
cat("============================================================\n")
cat("Phenotype composition\n")
cat("============================================================\n")
print(phenotype_composition)

phenotype_contingency <- table(
  phenotype_composition$cohort[
    rep(seq_len(nrow(phenotype_composition)),
        phenotype_composition$n)
  ],
  phenotype_composition$clinical_phenotype[
    rep(seq_len(nrow(phenotype_composition)),
        phenotype_composition$n)
  ]
)

phenotype_composition_test <- chisq.test(
  phenotype_contingency
)

cat("\nREF versus CMC phenotype composition test:\n")
print(phenotype_composition_test)

fwrite(
  phenotype_composition,
  file.path(
    table_directory,
    "Reviewer1_2_REF_CMC_phenotype_composition.csv"
  )
)

# ============================================================
# 10. Overall medication prevalence
# ============================================================

overall_medication_prevalence <- rbindlist(
  lapply(
    medication_columns,
    function(medication_name) {
      values <- cmc_analysis[[medication_name]]
      valid_values <- values[!is.na(values)]

      data.table(
        medication = medication_name,
        users = as.integer(sum(valid_values == 1L)),
        total = as.integer(length(valid_values)),
        percent = as.numeric(
          100 * mean(valid_values == 1L)
        )
      )
    }
  )
)

cat("\n")
cat("============================================================\n")
cat("Overall CMC medication prevalence\n")
cat("============================================================\n")
print(overall_medication_prevalence)

fwrite(
  overall_medication_prevalence,
  file.path(
    table_directory,
    "Reviewer1_2_overall_medication_prevalence.csv"
  )
)

# ============================================================
# 11. Medication prevalence by phenotype
# ============================================================

medication_by_phenotype <- rbindlist(
  lapply(
    medication_columns,
    function(medication_name) {
      cmc_analysis[
        !is.na(clinical_phenotype) &
          !is.na(get(medication_name)),
        .(
          users = as.integer(
            sum(get(medication_name) == 1L)
          ),
          total = as.integer(.N),
          percent = as.numeric(
            100 * mean(get(medication_name) == 1L)
          )
        ),
        by = clinical_phenotype
      ][
        ,
        medication := medication_name
      ]
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

setcolorder(
  medication_by_phenotype,
  c(
    "medication",
    "clinical_phenotype",
    "users",
    "total",
    "percent"
  )
)

# Overall phenotype effect for each medication
medication_overall_tests <- rbindlist(
  lapply(
    medication_columns,
    function(medication_name) {

      test_data <- cmc_analysis[
        !is.na(clinical_phenotype) &
          !is.na(get(medication_name))
      ]

      # 항상 phenotype 5행 × medication 2열로 생성
      contingency_table <- table(
        factor(
          test_data$clinical_phenotype,
          levels = c("SE", "EHHR", "MH", "HHV", "HLV")
        ),
        factor(
          test_data[[medication_name]],
          levels = c(0, 1)
        )
      )

      # 대상자가 전혀 없는 phenotype 행 제거
      contingency_table <- contingency_table[
        rowSums(contingency_table) > 0,
        ,
        drop = FALSE
      ]

      total_users <- sum(contingency_table[, "1"])
      total_nonusers <- sum(contingency_table[, "0"])

      # 전체가 사용자 또는 전체가 비사용자인 경우 검정 불가능
      if (
        nrow(contingency_table) < 2 ||
        total_users == 0 ||
        total_nonusers == 0
      ) {
        return(
          data.table(
            medication = medication_name,
            test = "Not estimable",
            statistic = NA_real_,
            p_value = NA_real_
          )
        )
      }

      expected_counts <- suppressWarnings(
        chisq.test(
          contingency_table,
          correct = FALSE
        )$expected
      )

      if (any(expected_counts < 5)) {

        # Rx2 표에서도 안정적으로 작동하도록 Monte Carlo Fisher test
        set.seed(20260916)

        test_result <- fisher.test(
          contingency_table,
          simulate.p.value = TRUE,
          B = 100000
        )

        return(
          data.table(
            medication = medication_name,
            test = "Fisher exact test, Monte Carlo",
            statistic = NA_real_,
            p_value = as.numeric(test_result$p.value)
          )
        )

      } else {

        test_result <- chisq.test(
          contingency_table,
          correct = FALSE
        )

        return(
          data.table(
            medication = medication_name,
            test = "Pearson chi-square test",
            statistic = as.numeric(test_result$statistic),
            p_value = as.numeric(test_result$p.value)
          )
        )
      }
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

medication_overall_tests[
  ,
  p_FDR := p.adjust(
    p_value,
    method = "BH"
  )
]

cat("\n")
cat("============================================================\n")
cat("Medication prevalence by phenotype\n")
cat("============================================================\n")
print(medication_by_phenotype)

cat("\nOverall phenotype effects:\n")
print(medication_overall_tests)

fwrite(
  medication_by_phenotype,
  file.path(
    table_directory,
    "Reviewer1_2_medication_prevalence_by_phenotype.csv"
  )
)

fwrite(
  medication_overall_tests,
  file.path(
    table_directory,
    "Reviewer1_2_medication_overall_phenotype_tests.csv"
  )
)

# ============================================================
# 12. EHHR versus HHV/HLV comparisons
#
# OR is explicitly reported as:
# HHV relative to EHHR or HLV relative to EHHR
# ============================================================

compare_medication_groups <- function(
    data,
    medication_name,
    reference_group = "EHHR",
    comparison_group
) {
  reference_values <- data[
    clinical_phenotype == reference_group,
    get(medication_name)
  ]

  comparison_values <- data[
    clinical_phenotype == comparison_group,
    get(medication_name)
  ]

  reference_values <- reference_values[
    !is.na(reference_values)
  ]

  comparison_values <- comparison_values[
    !is.na(comparison_values)
  ]

  reference_users <- sum(reference_values == 1L)
  reference_nonusers <- sum(reference_values == 0L)

  comparison_users <- sum(comparison_values == 1L)
  comparison_nonusers <- sum(comparison_values == 0L)

  # Rows:
  # 1 = comparison group (HHV or HLV)
  # 2 = reference group (EHHR)
  #
  # Columns:
  # 1 = medication user
  # 2 = non-user

  contingency_table <- matrix(
    c(
      comparison_users,
      comparison_nonusers,
      reference_users,
      reference_nonusers
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      group = c(comparison_group, reference_group),
      medication_use = c("User", "Non-user")
    )
  )

  fisher_result <- fisher.test(
    contingency_table
  )

  data.table(
    medication = medication_name,

    comparison = paste0(
      comparison_group,
      " vs ",
      reference_group
    ),

    reference_group = reference_group,

    reference_users =
      as.integer(reference_users),

    reference_total =
      as.integer(length(reference_values)),

    reference_percent =
      as.numeric(
        100 * mean(reference_values == 1L)
      ),

    comparison_group = comparison_group,

    comparison_users =
      as.integer(comparison_users),

    comparison_total =
      as.integer(length(comparison_values)),

    comparison_percent =
      as.numeric(
        100 * mean(comparison_values == 1L)
      ),

    odds_ratio_comparison_vs_reference =
      as.numeric(
        unname(fisher_result$estimate)
      ),

    confidence_lower_comparison_vs_reference =
      as.numeric(
        fisher_result$conf.int[1]
      ),

    confidence_upper_comparison_vs_reference =
      as.numeric(
        fisher_result$conf.int[2]
      ),

    p_value =
      as.numeric(fisher_result$p.value)
  )
}

ehhr_comparisons <- rbindlist(
  lapply(
    medication_columns,
    function(medication_name) {
      rbindlist(
        list(
          compare_medication_groups(
            cmc_analysis,
            medication_name,
            reference_group = "EHHR",
            comparison_group = "HHV"
          ),

          compare_medication_groups(
            cmc_analysis,
            medication_name,
            reference_group = "EHHR",
            comparison_group = "HLV"
          )
        )
      )
    }
  )
)

# FDR correction within all 12 comparisons
ehhr_comparisons[
  ,
  p_FDR := p.adjust(
    p_value,
    method = "BH"
  )
]

ehhr_comparisons[
  ,
  significance := fifelse(
    p_FDR < 0.001,
    "***",
    fifelse(
      p_FDR < 0.01,
      "**",
      fifelse(
        p_FDR < 0.05,
        "*",
        "ns"
      )
    )
  )
]

cat("\n")
cat("============================================================\n")
cat("HHV/HLV relative to EHHR medication comparisons\n")
cat("============================================================\n")
print(ehhr_comparisons)

fwrite(
  ehhr_comparisons,
  file.path(
    table_directory,
    "Reviewer1_2_HHV_HLV_relative_to_EHHR_medication_comparisons.csv"
  )
)

# ============================================================
# 13. Medication-count summaries
# ============================================================

medication_count_summary <- cmc_analysis[
  !is.na(clinical_phenotype),
  {
    oral_values <- as.numeric(oral_medication_count)
    total_values <- as.numeric(total_medication_count)

    list(
      n = as.integer(.N),

      oral_count_mean =
        as.numeric(mean(oral_values, na.rm = TRUE)),

      oral_count_sd =
        as.numeric(sd(oral_values, na.rm = TRUE)),

      oral_count_median =
        as.numeric(median(oral_values, na.rm = TRUE)),

      oral_count_q25 =
        as.numeric(
          quantile(
            oral_values,
            probs = 0.25,
            na.rm = TRUE,
            names = FALSE
          )
        ),

      oral_count_q75 =
        as.numeric(
          quantile(
            oral_values,
            probs = 0.75,
            na.rm = TRUE,
            names = FALSE
          )
        ),

      total_count_mean =
        as.numeric(mean(total_values, na.rm = TRUE)),

      total_count_sd =
        as.numeric(sd(total_values, na.rm = TRUE)),

      total_count_median =
        as.numeric(median(total_values, na.rm = TRUE)),

      total_count_q25 =
        as.numeric(
          quantile(
            total_values,
            probs = 0.25,
            na.rm = TRUE,
            names = FALSE
          )
        ),

      total_count_q75 =
        as.numeric(
          quantile(
            total_values,
            probs = 0.75,
            na.rm = TRUE,
            names = FALSE
          )
        )
    )
  },
  by = clinical_phenotype
]

oral_count_test <- kruskal.test(
  oral_medication_count ~ clinical_phenotype,
  data = cmc_analysis[
    !is.na(clinical_phenotype) &
      !is.na(oral_medication_count)
  ]
)

total_count_test <- kruskal.test(
  total_medication_count ~ clinical_phenotype,
  data = cmc_analysis[
    !is.na(clinical_phenotype) &
      !is.na(total_medication_count)
  ]
)

medication_count_tests <- data.table(
  outcome = c(
    "Oral medication count",
    "Total medication count including insulin"
  ),

  test = "Kruskal-Wallis",

  statistic = c(
    as.numeric(oral_count_test$statistic),
    as.numeric(total_count_test$statistic)
  ),

  degrees_of_freedom = c(
    as.numeric(oral_count_test$parameter),
    as.numeric(total_count_test$parameter)
  ),

  p_value = c(
    as.numeric(oral_count_test$p.value),
    as.numeric(total_count_test$p.value)
  )
)

medication_count_tests[
  ,
  p_FDR := p.adjust(
    p_value,
    method = "BH"
  )
]

cat("\n")
cat("============================================================\n")
cat("Medication-count distribution by phenotype\n")
cat("============================================================\n")
print(medication_count_summary)

cat("\nMedication-count tests:\n")
print(medication_count_tests)

fwrite(
  medication_count_summary,
  file.path(
    table_directory,
    "Reviewer1_2_medication_count_by_phenotype.csv"
  )
)

fwrite(
  medication_count_tests,
  file.path(
    table_directory,
    "Reviewer1_2_medication_count_tests.csv"
  )
)

# ============================================================
# 14. Reviewer-ready compact table
# ============================================================

reviewer_compact_table <- ehhr_comparisons[
  ,
  .(
    medication,
    comparison,

    EHHR_users = reference_users,
    EHHR_total = reference_total,
    EHHR_percent = reference_percent,

    advanced_group_users = comparison_users,
    advanced_group_total = comparison_total,
    advanced_group_percent = comparison_percent,

    odds_ratio_advanced_vs_EHHR =
      odds_ratio_comparison_vs_reference,

    confidence_lower =
      confidence_lower_comparison_vs_reference,

    confidence_upper =
      confidence_upper_comparison_vs_reference,

    p_value,
    p_FDR,
    significance
  )
]

fwrite(
  reviewer_compact_table,
  file.path(
    table_directory,
    "Reviewer1_2_reviewer_ready_medication_comparison.csv"
  )
)

# ============================================================
# 15. Figures
# ============================================================

phenotype_colors <- CGM_PHENOTYPE

# Figure 1: phenotype composition
phenotype_plot <- ggplot(
  phenotype_composition,
  aes(
    x = clinical_phenotype,
    y = percent,
    fill = clinical_phenotype
  )
) +
  geom_col(
    width = 0.72,
    color = "black",
    linewidth = 0.35
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.1f%%\n(n=%d)",
        percent,
        n
      )
    ),
    vjust = -0.25,
    size = 3.4
  ) +
  facet_wrap(
    ~ cohort,
    nrow = 1
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = c(
      0,
      max(phenotype_composition$percent) * 1.18
    ),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Clinical phenotype composition",
    subtitle = paste0(
      "KP-CGM reference versus projected CMC-T2D cohort; ",
      "chi-square P ",
      format_p_value(
        phenotype_composition_test$p.value
      )
    ),
    x = NULL,
    y = "Participants (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    plot.title = element_text(
      face = "bold",
      size = 15
    )
  )

save_figure(
  phenotype_plot,
  "Reviewer1_2_REF_CMC_phenotype_composition",
  width = 10,
  height = 5.5
)

# Figure 2: medication prevalence by phenotype
medication_plot_data <- copy(
  medication_by_phenotype
)

medication_plot_data[
  ,
  medication := factor(
    medication,
    levels = medication_columns
  )
]

medication_plot <- ggplot(
  medication_plot_data,
  aes(
    x = clinical_phenotype,
    y = percent,
    fill = clinical_phenotype
  )
) +
  geom_col(
    width = 0.72,
    color = "black",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = sprintf("%.1f", percent)
    ),
    vjust = -0.25,
    size = 2.8
  ) +
  facet_wrap(
    ~ medication,
    ncol = 3,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.15)
    )
  ) +
  labs(
    title = "Medication use across projected clinical phenotypes",
    subtitle = "Values indicate the percentage of medication users within each phenotype",
    x = NULL,
    y = "Medication users (%)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_rect(
      fill = "grey95",
      color = "black",
      linewidth = 0.3
    ),
    strip.text = element_text(
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    plot.title = element_text(
      face = "bold",
      size = 15
    )
  )

# Export supplied by shared Sup5E/F Python panel code.

# Figure 3: oral medication-count distribution
medication_count_plot <- ggplot(
  cmc_analysis[
    !is.na(clinical_phenotype)
  ],
  aes(
    x = clinical_phenotype,
    y = oral_medication_count,
    fill = clinical_phenotype
  )
) +
  geom_violin(
    trim=TRUE, adjust=CGM_STYLE$violin$bw_adjust,
    width=CGM_STYLE$violin$width, scale="area",
    alpha=CGM_STYLE$violin$alpha, colour=CGM_STYLE$violin$edgecolor,
    linewidth=CGM_STYLE$violin$linewidth/(72.27/25.4)
  ) +
  geom_point(
    aes(colour=clinical_phenotype),
    position=position_jitter(width=CGM_STYLE$violin$jitter,height=0,seed=20261119),
    alpha=CGM_STYLE$violin$point_alpha,
    size=sqrt(CGM_STYLE$violin$point_area)/(72.27/25.4)
  ) +
  stat_summary(
    fun=median, fun.min=median, fun.max=median,
    geom="crossbar", width=2*CGM_STYLE$violin$median_halfwidth,
    linewidth=CGM_STYLE$violin$median_linewidth/(72.27/25.4),
    colour="black", fill=NA
  ) +
  scale_colour_manual(values=phenotype_colors,drop=FALSE) +
  scale_y_continuous(expand=expansion(mult=c(CGM_STYLE$violin$lower_padding,CGM_STYLE$violin$upper_padding))) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  labs(
    title = "Oral glucose-lowering medication burden",
    subtitle = paste0(
      "Kruskal-Wallis P ",
      format_p_value(
        oral_count_test$p.value
      )
    ),
    x = NULL,
    y = "Number of oral medication classes"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      face = "bold",
      size = 15
    )
  )

# Export supplied by shared Sup5E/F Python panel code.

# ============================================================
# 16. Save integrated analysis data
# ============================================================

fwrite(
  cmc_analysis,
  file.path(
    table_directory,
    "Reviewer1_2_CMC_integrated_medication_analysis_data.csv"
  )
)


# 17. Final summary
# ============================================================

cat("\n")
cat("============================================================\n")
cat("Reviewer 1-2 analysis completed successfully\n")
cat("============================================================\n")

cat("\nOutput directory:\n")
cat(output_directory, "\n")

cat("\nKey interpretation:\n")
cat(
  paste0(
    "- Odds ratios are reported for HHV or HLV relative to EHHR.\n",
    "- OR > 1 indicates that medication use is more frequent ",
    "in the advanced phenotype than in EHHR.\n",
    "- The CMC projection cohort includes insulin-treated participants; ",
    "insulin-treated participants were excluded only from analyses ",
    "requiring OGTT-derived physiological indices.\n"
  )
)


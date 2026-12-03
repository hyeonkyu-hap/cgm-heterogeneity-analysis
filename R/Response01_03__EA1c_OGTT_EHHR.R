# Used by manuscript/response entries: Response01_03
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response01_03__EA1c_OGTT_EHHR.R
# 원본: Code_availability/R/reviewer_1_3_eA1c_OGTT_EHHR.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# Reviewer 1-3
# eA1c strata, OGTT-defined glycemic status, and EHHR
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)

# ============================================================
# 1. Paths
# ============================================================

input_file <- paste0(
  "/CGM_PROJECT/",
  "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

output_directory <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2/",
  "reviewer_1_3_eA1c_OGTT_EHHR"
)

table_directory <- file.path(output_directory, "tables")
figure_directory <- file.path(output_directory, "figures")

dir.create(table_directory, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)

# Cutoffs used in the manuscript
EA1C_LOWER_CUTOFF <- 5.7
EA1C_UPPER_CUTOFF <- 6.5

# ============================================================
# 2. Functions
# ============================================================

find_column <- function(
    data,
    candidates,
    description,
    required = TRUE
) {
  available <- names(data)

  exact_match <- candidates[candidates %in% available]

  if (length(exact_match) > 0) {
    return(exact_match[1])
  }

  lower_available <- tolower(available)
  lower_candidates <- tolower(candidates)

  matched_index <- match(
    lower_candidates,
    lower_available
  )

  matched_index <- matched_index[
    !is.na(matched_index)
  ]

  if (length(matched_index) > 0) {
    return(available[matched_index[1]])
  }

  if (required) {
    stop(
      paste0(
        "Could not identify ", description, ".\n",
        "Available columns:\n",
        paste(available, collapse = "\n")
      )
    )
  }

  NA_character_
}


clean_numeric <- function(x) {
  suppressWarnings(
    as.numeric(
      gsub(",", "", as.character(x))
    )
  )
}


clean_binary <- function(x) {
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
    "0", "no", "n", "false", "none",
    "not used", "non-user", "nonuser"
  )] <- 0L

  result[z %in% c(
    "1", "yes", "y", "true",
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


normalize_phenotype <- function(x) {
  z <- toupper(trimws(as.character(x)))
  z[z == "EHH"] <- "EHHR"

  z[
    !z %in% c(
      "SE", "EHHR", "MH", "HHV", "HLV"
    )
  ] <- NA_character_

  factor(
    z,
    levels = c("SE", "EHHR", "MH", "HHV", "HLV")
  )
}


normalize_ogtt_status <- function(x) {
  z_character <- toupper(trimws(as.character(x)))
  z_numeric <- suppressWarnings(as.numeric(z_character))

  result <- rep(NA_character_, length(x))

  # Previously defined coding:
  # 1 = NGT, 2 = T2D, 3 = Prediabetes
  result[!is.na(z_numeric) & z_numeric == 1] <- "NGT"
  result[!is.na(z_numeric) & z_numeric == 2] <- "T2D"
  result[!is.na(z_numeric) & z_numeric == 3] <- "Prediabetes"

  result[
    z_character %in% c(
      "NGT",
      "NORMAL",
      "NORMAL GLUCOSE TOLERANCE"
    )
  ] <- "NGT"

  result[
    z_character %in% c(
      "PREDM",
      "PREDIABETES",
      "PRE-DIABETES",
      "IFG",
      "IGT"
    )
  ] <- "Prediabetes"

  result[
    z_character %in% c(
      "DM",
      "T2D",
      "T2DM",
      "DIABETES",
      "TYPE 2 DIABETES"
    )
  ] <- "T2D"

  factor(
    result,
    levels = c("NGT", "Prediabetes", "T2D")
  )
}


format_p <- function(p) {
  if (is.na(p)) {
    return("NA")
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
    file.path(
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
    file.path(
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
    file.path(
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


make_composition_table <- function(
    data,
    stratification_variable,
    stratification_name
) {
  result <- data[
    !is.na(clinical_phenotype) &
      !is.na(get(stratification_variable)),
    .(
      n = as.integer(.N)
    ),
    by = c(
      stratification_variable,
      "clinical_phenotype"
    )
  ]

  result[
    ,
    total := as.integer(sum(n)),
    by = stratification_variable
  ]

  result[
    ,
    percent := as.numeric(100 * n / total)
  ]

  setnames(
    result,
    stratification_variable,
    stratification_name
  )

  result
}


test_composition <- function(
    data,
    stratification_variable
) {
  test_data <- data[
    !is.na(clinical_phenotype) &
      !is.na(get(stratification_variable))
  ]

  contingency_table <- table(
    test_data[[stratification_variable]],
    test_data$clinical_phenotype
  )

  expected_counts <- suppressWarnings(
    chisq.test(
      contingency_table,
      correct = FALSE
    )$expected
  )

  if (any(expected_counts < 5)) {
    set.seed(20260916)

    result <- chisq.test(
      contingency_table,
      simulate.p.value = TRUE,
      B = 100000
    )

    test_name <- "Chi-square test with Monte Carlo P value"
  } else {
    result <- chisq.test(
      contingency_table,
      correct = FALSE
    )

    test_name <- "Pearson chi-square test"
  }

  list(
    table = contingency_table,
    test_name = test_name,
    statistic = as.numeric(result$statistic),
    p_value = as.numeric(result$p.value)
  )
}


compare_two_groups <- function(
    data,
    subset_name,
    group_1 = "SE",
    group_2 = "EHHR",
    metric_columns
) {
  subset_data <- data[
    clinical_phenotype %in% c(group_1, group_2)
  ]

  results <- rbindlist(
    lapply(
      names(metric_columns),
      function(display_name) {
        column_name <- metric_columns[[display_name]]

        group_1_values <- subset_data[
          clinical_phenotype == group_1,
          get(column_name)
        ]

        group_2_values <- subset_data[
          clinical_phenotype == group_2,
          get(column_name)
        ]

        group_1_values <- group_1_values[
          !is.na(group_1_values)
        ]

        group_2_values <- group_2_values[
          !is.na(group_2_values)
        ]

        if (
          length(group_1_values) < 2 ||
          length(group_2_values) < 2
        ) {
          p_value <- NA_real_
        } else {
          p_value <- wilcox.test(
            group_1_values,
            group_2_values,
            exact = FALSE
          )$p.value
        }

        data.table(
          subset = subset_name,
          variable = display_name,

          SE_n = as.integer(length(group_1_values)),
          SE_median = as.numeric(
            median(group_1_values, na.rm = TRUE)
          ),
          SE_q25 = as.numeric(
            quantile(
              group_1_values,
              0.25,
              na.rm = TRUE,
              names = FALSE
            )
          ),
          SE_q75 = as.numeric(
            quantile(
              group_1_values,
              0.75,
              na.rm = TRUE,
              names = FALSE
            )
          ),

          EHHR_n = as.integer(length(group_2_values)),
          EHHR_median = as.numeric(
            median(group_2_values, na.rm = TRUE)
          ),
          EHHR_q25 = as.numeric(
            quantile(
              group_2_values,
              0.25,
              na.rm = TRUE,
              names = FALSE
            )
          ),
          EHHR_q75 = as.numeric(
            quantile(
              group_2_values,
              0.75,
              na.rm = TRUE,
              names = FALSE
            )
          ),

          p_value = as.numeric(p_value)
        )
      }
    ),
    use.names = TRUE,
    fill = TRUE
  )

  results[
    ,
    p_FDR := p.adjust(
      p_value,
      method = "BH"
    )
  ]

  results
}

# ============================================================
# 3. Read data
# ============================================================

if (!file.exists(input_file)) {
  stop("Input file does not exist:\n", input_file)
}

data <- fread(input_file)

cat("Input rows:", nrow(data), "\n")

# ============================================================
# 4. Identify columns
# ============================================================

phenotype_column <- find_column(
  data,
  c(
    "mapped_clinical_cluster",
    "clinical_cluster",
    "clinical_phenotype",
    "cluster"
  ),
  "clinical phenotype"
)

ea1c_column <- find_column(
  data,
  c(
    "GMI",
    "eA1c",
    "EA1C",
    "estimated_HbA1c",
    "estimated_A1c"
  ),
  "eA1c/GMI"
)

ogtt_status_column <- find_column(
  data,
  c(
    "DM_Type",
    "OGTT_status",
    "glucose_tolerance_status",
    "Glycemic_status"
  ),
  "OGTT-defined glycemic status"
)

# Variables used to identify the common OGTT analysis population
igi_column <- find_column(
  data,
  c("IGI", "IGI_raw", "log_IGI"),
  "IGI",
  required = FALSE
)

matsuda_column <- find_column(
  data,
  c("Matsuda", "Matsuda_raw", "log_Matsuda"),
  "Matsuda index",
  required = FALSE
)

metric_columns <- list(
  "Time below range <70 mg/dL (%)" = find_column(
    data,
    c("below_70", "TBR", "tbr"),
    "time below range",
    required = FALSE
  ),

  "Low blood glucose index" = find_column(
    data,
    c("LBGI", "lbgi"),
    "LBGI",
    required = FALSE
  ),

  "Coefficient of variation (%)" = find_column(
    data,
    c("CV", "cv_glu", "cv"),
    "glucose coefficient of variation",
    required = FALSE
  ),

  "Mean amplitude of glycemic excursions" = find_column(
    data,
    c("MAGE", "mage"),
    "MAGE",
    required = FALSE
  )
)

metric_columns <- metric_columns[
  !is.na(unlist(metric_columns))
]

insulin_column <- find_column(
  data,
  c(
    "Insulin_Code_yes",
    "Insulin",
    "insulin_user"
  ),
  "insulin use",
  required = FALSE
)

su_column <- find_column(
  data,
  c("SU", "Sulfonylurea"),
  "sulfonylurea use",
  required = FALSE
)

cat("\nSelected columns:\n")
cat("Phenotype:", phenotype_column, "\n")
cat("eA1c/GMI:", ea1c_column, "\n")
cat("OGTT status:", ogtt_status_column, "\n")
cat("IGI:", igi_column, "\n")
cat("Matsuda:", matsuda_column, "\n")
cat("Insulin:", insulin_column, "\n")
cat("SU:", su_column, "\n")
print(metric_columns)

# ============================================================
# 5. Prepare analysis data
# ============================================================

analysis <- copy(data)

analysis[
  ,
  clinical_phenotype :=
    normalize_phenotype(
      get(phenotype_column)
    )
]

analysis[
  ,
  eA1c :=
    clean_numeric(
      get(ea1c_column)
    )
]

analysis[
  ,
  eA1c_stratum := fcase(
    is.na(eA1c),
    NA_character_,

    eA1c < EA1C_LOWER_CUTOFF,
    "<5.7%",

    eA1c < EA1C_UPPER_CUTOFF,
    "5.7–<6.5%",

    default = "≥6.5%"
  )
]

analysis[
  ,
  eA1c_stratum := factor(
    eA1c_stratum,
    levels = c(
      "<5.7%",
      "5.7–<6.5%",
      "≥6.5%"
    )
  )
]

analysis[
  ,
  OGTT_status :=
    normalize_ogtt_status(
      get(ogtt_status_column)
    )
]

# Define the common OGTT subset
if (
  !is.na(igi_column) &&
  !is.na(matsuda_column)
) {
  analysis[
    ,
    common_OGTT_population :=
      !is.na(clean_numeric(get(igi_column))) &
      !is.na(clean_numeric(get(matsuda_column))) &
      !is.na(OGTT_status)
  ]
} else {
  analysis[
    ,
    common_OGTT_population :=
      !is.na(OGTT_status)
  ]
}

# Convert CGM metrics to numeric
for (column_name in unlist(metric_columns)) {
  analysis[
    ,
    (column_name) :=
      clean_numeric(get(column_name))
  ]
}

if (!is.na(insulin_column)) {
  analysis[
    ,
    Insulin_use :=
      clean_binary(get(insulin_column))
  ]
}

if (!is.na(su_column)) {
  analysis[
    ,
    SU_use :=
      clean_binary(get(su_column))
  ]
}

cat("\n")
cat("============================================================\n")
cat("Analysis populations\n")
cat("============================================================\n")

cat(
  "Participants with eA1c:",
  analysis[!is.na(eA1c_stratum), .N],
  "\n"
)

cat(
  "Participants with OGTT status:",
  analysis[!is.na(OGTT_status), .N],
  "\n"
)

cat(
  "Common OGTT analysis population:",
  analysis[common_OGTT_population == TRUE, .N],
  "\n"
)

# ============================================================
# 6. eA1c-stratum phenotype composition
# ============================================================

ea1c_composition <- make_composition_table(
  analysis,
  "eA1c_stratum",
  "eA1c_stratum"
)

ea1c_test <- test_composition(
  analysis,
  "eA1c_stratum"
)

cat("\n")
cat("============================================================\n")
cat("Phenotype distribution by eA1c stratum\n")
cat("============================================================\n")
print(ea1c_composition)

cat("\nContingency table:\n")
print(ea1c_test$table)

cat("\nTest:\n")
cat(ea1c_test$test_name, "\n")
cat("P =", ea1c_test$p_value, "\n")

fwrite(
  ea1c_composition,
  file.path(
    table_directory,
    "Reviewer1_3_phenotype_by_eA1c_stratum.csv"
  )
)

# ============================================================
# 7. OGTT-defined phenotype composition
# ============================================================

ogtt_analysis <- analysis[
  common_OGTT_population == TRUE
]

ogtt_composition <- make_composition_table(
  ogtt_analysis,
  "OGTT_status",
  "OGTT_status"
)

ogtt_test <- test_composition(
  ogtt_analysis,
  "OGTT_status"
)

cat("\n")
cat("============================================================\n")
cat("Phenotype distribution by OGTT-defined status\n")
cat("============================================================\n")
print(ogtt_composition)

cat("\nContingency table:\n")
print(ogtt_test$table)

cat("\nTest:\n")
cat(ogtt_test$test_name, "\n")
cat("P =", ogtt_test$p_value, "\n")

fwrite(
  ogtt_composition,
  file.path(
    table_directory,
    "Reviewer1_3_phenotype_by_OGTT_status.csv"
  )
)

# ============================================================
# 8. SE versus EHHR in eA1c <5.7%
# ============================================================

low_ea1c_data <- analysis[
  eA1c_stratum == "<5.7%" &
    clinical_phenotype %in% c("SE", "EHHR")
]

low_ea1c_comparison <- compare_two_groups(
  low_ea1c_data,
  subset_name = "eA1c <5.7%",
  metric_columns = metric_columns
)

cat("\n")
cat("============================================================\n")
cat("SE versus EHHR among participants with eA1c <5.7%\n")
cat("============================================================\n")
print(
  table(
    low_ea1c_data$clinical_phenotype,
    useNA = "ifany"
  )
)
print(low_ea1c_comparison)

fwrite(
  low_ea1c_comparison,
  file.path(
    table_directory,
    "Reviewer1_3_SE_vs_EHHR_eA1c_below_5_7.csv"
  )
)

# ============================================================
# 9. SE versus EHHR among OGTT-defined NGT
# ============================================================

ngt_data <- ogtt_analysis[
  OGTT_status == "NGT" &
    clinical_phenotype %in% c("SE", "EHHR")
]

ngt_comparison <- compare_two_groups(
  ngt_data,
  subset_name = "OGTT-defined NGT",
  metric_columns = metric_columns
)

cat("\n")
cat("============================================================\n")
cat("SE versus EHHR among OGTT-defined NGT\n")
cat("============================================================\n")
print(
  table(
    ngt_data$clinical_phenotype,
    useNA = "ifany"
  )
)
print(ngt_comparison)

fwrite(
  ngt_comparison,
  file.path(
    table_directory,
    "Reviewer1_3_SE_vs_EHHR_OGTT_NGT.csv"
  )
)

# ============================================================
# 10. Insulin/SU use in eA1c <5.7 and OGTT-defined NGT
# ============================================================

medication_results <- list()

if (
  "Insulin_use" %in% names(analysis) &&
  "SU_use" %in% names(analysis)
) {
  summarize_medication <- function(
      subset_data,
      subset_label
  ) {
    rbindlist(
      lapply(
        c("Insulin_use", "SU_use"),
        function(medication_name) {
          subset_data[
            clinical_phenotype %in% c("SE", "EHHR") &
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
            `:=`(
              subset = subset_label,
              medication = medication_name
            )
          ]
        }
      ),
      use.names = TRUE,
      fill = TRUE
    )
  }

  medication_results <- rbindlist(
    list(
      summarize_medication(
        analysis[
          eA1c_stratum == "<5.7%"
        ],
        "eA1c <5.7%"
      ),

      summarize_medication(
        ogtt_analysis[
          OGTT_status == "NGT"
        ],
        "OGTT-defined NGT"
      )
    ),
    use.names = TRUE,
    fill = TRUE
  )

  setcolorder(
    medication_results,
    c(
      "subset",
      "medication",
      "clinical_phenotype",
      "users",
      "total",
      "percent"
    )
  )

  cat("\n")
  cat("============================================================\n")
  cat("Insulin and SU use in SE/EHHR subgroups\n")
  cat("============================================================\n")
  print(medication_results)

  fwrite(
    medication_results,
    file.path(
      table_directory,
      "Reviewer1_3_SE_EHHR_medication_summary.csv"
    )
  )
}

# ============================================================
# 11. Figures
# ============================================================

phenotype_colors <- CGM_PHENOTYPE

# Figure A: eA1c strata
figure_ea1c <- ggplot(
  ea1c_composition,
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
      label = sprintf(
        "%.1f%%\n(n=%d)",
        percent,
        n
      )
    ),
    vjust = -0.2,
    size = 3
  ) +
  facet_wrap(
    ~ eA1c_stratum,
    nrow = 1
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.18)
    )
  ) +
  labs(
    title = "Clinical phenotype distribution by CGM-derived eA1c",
    subtitle = paste0(
      "Complete CMC mapping cohort; ",
      ea1c_test$test_name,
      ", P ",
      format_p(ea1c_test$p_value)
    ),
    x = NULL,
    y = "Participants within eA1c stratum (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    strip.background = element_rect(
      fill = "grey95",
      color = "black"
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    plot.title = element_text(
      face = "bold",
      size = 15
    )
  )

save_figure(
  figure_ea1c,
  "Reviewer1_3_phenotype_by_eA1c_stratum",
  width = 12,
  height = 5.8
)

# Figure B: OGTT-defined status
figure_ogtt <- ggplot(
  ogtt_composition,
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
      label = sprintf(
        "%.1f%%\n(n=%d)",
        percent,
        n
      )
    ),
    vjust = -0.2,
    size = 3
  ) +
  facet_wrap(
    ~ OGTT_status,
    nrow = 1
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.18)
    )
  ) +
  labs(
    title = "Clinical phenotype distribution by OGTT-defined glycemic status",
    subtitle = paste0(
      "Restricted to the common OGTT analysis population; ",
      ogtt_test$test_name,
      ", P ",
      format_p(ogtt_test$p_value)
    ),
    x = NULL,
    y = "Participants within OGTT category (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    strip.background = element_rect(
      fill = "grey95",
      color = "black"
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    plot.title = element_text(
      face = "bold",
      size = 15
    )
  )

save_figure(
  figure_ogtt,
  "Reviewer1_3_phenotype_by_OGTT_status",
  width = 12,
  height = 5.8
)

# Figure C: CGM differences between SE and EHHR
if (
  length(metric_columns) > 0 &&
  nrow(low_ea1c_data) > 0
) {
  plot_long <- melt(
    low_ea1c_data,
    id.vars = "clinical_phenotype",
    measure.vars = unlist(metric_columns),
    variable.name = "source_variable",
    value.name = "value",
    variable.factor = FALSE
  )

  metric_lookup <- data.table(
    source_variable = unlist(metric_columns),
    display_name = names(metric_columns)
  )

  plot_long <- merge(
    plot_long,
    metric_lookup,
    by = "source_variable",
    all.x = TRUE
  )

  plot_long[
    ,
    display_name := factor(
      display_name,
      levels = names(metric_columns)
    )
  ]

  figure_low_ea1c <- ggplot(
    plot_long[
      !is.na(value)
    ],
    aes(
      x = clinical_phenotype,
      y = value,
      fill = clinical_phenotype
    )
  ) +
    geom_boxplot(
      width = 0.55,
      outlier.shape = NA,
      alpha = 0.75
    ) +
    geom_jitter(
      width = 0.12,
      alpha = 0.45,
      size = 1.5
    ) +
    facet_wrap(
      ~ display_name,
      scales = "free_y",
      ncol = 2
    ) +
    scale_fill_manual(
      values = phenotype_colors,
      drop = FALSE
    ) +
    labs(
      title = "CGM characteristics of SE and EHHR among participants with eA1c <5.7%",
      subtitle = "Boxes indicate medians and interquartile ranges; points indicate individual participants",
      x = NULL,
      y = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      strip.background = element_rect(
        fill = "grey95",
        color = "black"
      ),
      strip.text = element_text(
        face = "bold"
      ),
      plot.title = element_text(
        face = "bold",
        size = 14
      )
    )

  save_figure(
    figure_low_ea1c,
    "Reviewer1_3_SE_vs_EHHR_eA1c_below_5_7",
    width = 9,
    height = 7
  )
}

# ============================================================
# 12. Final summary
# ============================================================

cat("\n")
cat("============================================================\n")
cat("Reviewer 1-3 analysis completed successfully\n")
cat("============================================================\n")

cat("\nOutput directory:\n")
cat(output_directory, "\n")

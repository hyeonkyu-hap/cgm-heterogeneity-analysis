# CMC_MINIMAL_MEDICATION_V4
# Drug variables may be retained as input metadata, but not as covariates here.
# CMC_RETAIN_MEASUREMENTS_ADJUST_MEDS_V1
# R410_LAYOUT_ORDER_V2
source(file.path(Sys.getenv("CGM_CODE_ROOT", unset = getwd()), "R", "common", "response410_panel_layout.R"))
# Used by manuscript/response entries: Fig04EFG, Sup06ABC, Response04_10
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Fig04EFG__Response04_10A__02_IGI_Matsuda_statistics.R
# 원본: Code_availability/R/reviewer_4_10_IGI_Matsuda_statistics.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ============================================================
# Reviewer 4-10
# Multivariate and pairwise statistical analysis of the
# IGI-Matsuda secretion-sensitivity plane
# ============================================================

INPUT_FILE <- paste0(
  "/CGM_PROJECT/results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "IGI_Matsuda_plane/",
  "Reviewer4_10_IGI_Matsuda_analysis_population.csv"
)

OUTPUT_DIR <- paste0(
  "/CGM_PROJECT/results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "IGI_Matsuda_statistics"
)

FIGURE_DIR <- file.path(
  OUTPUT_DIR,
  "figures"
)

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

save_figure <- function(
  figure,
  filename,
  width,
  height
) {

  cgm_ggsave(
    file.path(FIGURE_DIR, paste0(filename, ".pdf")),
    plot = figure,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf
  )

  cgm_ggsave(
    file.path(FIGURE_DIR, paste0(filename, ".png")),
    plot = figure,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )

  cgm_ggsave(
    file.path(FIGURE_DIR, paste0(filename, ".tiff")),
    plot = figure,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
}

# ------------------------------------------------------------
# 1. Read and format data
# ------------------------------------------------------------

data <- fread(
  INPUT_FILE,
  showProgress = FALSE
)

phenotype_order <- c(
  "SE",
  "EHHR",
  "MH",
  "HHV",
  "HLV"
)

phenotype_colors <- CGM_PHENOTYPE

data[
  clinical_phenotype == "EHH",
  clinical_phenotype := "EHHR"
]

data[
  ,
  clinical_phenotype := factor(
    clinical_phenotype,
    levels = phenotype_order
  )
]

data[
  ,
  Sex := factor(Sex)
]

required_columns <- c(
  "log_IGI",
  "log_Matsuda",
  "clinical_phenotype",
  "Age",
  "Sex",
  "BMI"
)

missing_columns <- setdiff(
  required_columns,
  names(data)
)

if (length(missing_columns) > 0) {
  stop(
    paste0(
      "Missing columns: ",
      paste(missing_columns, collapse = ", ")
    )
  )
}

analysis_data <- data[
  complete.cases(
    data[
      ,
      ..required_columns
    ]
  )
]

cat("Analysis observations:", nrow(analysis_data), "\n")

print(
  analysis_data[
    ,
    .N,
    by = clinical_phenotype
  ]
)

# ------------------------------------------------------------
# 2. Adjusted overall MANCOVA
#
# Phenotype is entered last so its Pillai test evaluates its
# contribution after age, sex and BMI covariates.
# ------------------------------------------------------------

multivariate_model <- manova(
  cbind(
    log_IGI,
    log_Matsuda
  ) ~
    Age +
    Sex +
    BMI       +
    clinical_phenotype,
  data = analysis_data
)

multivariate_result <- summary(
  multivariate_model,
  test = "Pillai"
)

cat("\n============================================================\n")
cat("Overall adjusted MANCOVA\n")
cat("============================================================\n")

print(multivariate_result)

multivariate_table <- as.data.table(
  as.data.frame(
    multivariate_result$stats
  ),
  keep.rownames = "term"
)

setnames(
  multivariate_table,
  old = names(multivariate_table),
  new = make.names(
    names(multivariate_table)
  )
)

# ------------------------------------------------------------
# 3. Outcome-specific overall tests
# ------------------------------------------------------------

igi_model <- lm(
  log_IGI ~
    Age +
    Sex +
    BMI       +
    clinical_phenotype,
  data = analysis_data
)

matsuda_model <- lm(
  log_Matsuda ~
    Age +
    Sex +
    BMI       +
    clinical_phenotype,
  data = analysis_data
)

extract_partial_test <- function(
  model,
  outcome
) {

  test_table <- as.data.frame(
    drop1(
      model,
      test = "F"
    ),
    check.names = FALSE
  )

  test_table$term <- rownames(
    test_table
  )

  phenotype_row <- test_table[
    test_table$term == "clinical_phenotype",
    ,
    drop = FALSE
  ]

  if (nrow(phenotype_row) != 1) {
    stop(
      paste0(
        "Could not identify the clinical_phenotype row for ",
        outcome
      )
    )
  }

  f_column <- grep(
    "^F",
    names(phenotype_row),
    value = TRUE
  )

  p_column <- grep(
    "^Pr",
    names(phenotype_row),
    value = TRUE
  )

  if (length(f_column) != 1) {
    stop(
      paste0(
        "Could not identify the F-value column for ",
        outcome,
        ". Columns: ",
        paste(names(phenotype_row), collapse = ", ")
      )
    )
  }

  if (length(p_column) != 1) {
    stop(
      paste0(
        "Could not identify the P-value column for ",
        outcome,
        ". Columns: ",
        paste(names(phenotype_row), collapse = ", ")
      )
    )
  }

  data.table(
    outcome = outcome,
    degrees_of_freedom = as.numeric(
      phenotype_row[["Df"]]
    ),
    F_value = as.numeric(
      phenotype_row[[f_column]]
    ),
    p_value = as.numeric(
      phenotype_row[[p_column]]
    )
  )
}

univariate_overall <- rbindlist(
  list(
    extract_partial_test(
      igi_model,
      "IGI"
    ),
    extract_partial_test(
      matsuda_model,
      "Matsuda"
    )
  )
)

univariate_overall[
  ,
  p_FDR := p.adjust(
    p_value,
    method = "BH"
  )
]

# ------------------------------------------------------------
# 4. Marginal-standardized pairwise contrasts
# ------------------------------------------------------------

pairwise_contrasts <- function(
  model,
  model_data,
  phenotype_levels,
  outcome_name
) {

  pair_matrix <- combn(
    phenotype_levels,
    2
  )

  model_covariance <- vcov(
    model
  )

  model_df <- df.residual(
    model
  )

  results <- vector(
    mode = "list",
    length = ncol(pair_matrix)
  )

  for (i in seq_len(ncol(pair_matrix))) {

    group_1 <- pair_matrix[1, i]
    group_2 <- pair_matrix[2, i]

    data_1 <- copy(
      model_data
    )

    data_2 <- copy(
      model_data
    )

    data_1[
      ,
      clinical_phenotype := factor(
        group_1,
        levels = phenotype_levels
      )
    ]

    data_2[
      ,
      clinical_phenotype := factor(
        group_2,
        levels = phenotype_levels
      )
    ]

    matrix_1 <- model.matrix(
      delete.response(
        terms(model)
      ),
      data = data_1
    )

    matrix_2 <- model.matrix(
      delete.response(
        terms(model)
      ),
      data = data_2
    )

    contrast_vector <- colMeans(
      matrix_1
    ) - colMeans(
      matrix_2
    )

    estimate <- as.numeric(
      contrast_vector %*% coef(model)
    )

    standard_error <- sqrt(
      as.numeric(
        t(contrast_vector) %*%
          model_covariance %*%
          contrast_vector
      )
    )

    t_value <- estimate /
      standard_error

    p_value <- 2 * pt(
      abs(t_value),
      df = model_df,
      lower.tail = FALSE
    )

    lower <- estimate -
      1.96 * standard_error

    upper <- estimate +
      1.96 * standard_error

    results[[i]] <- data.table(
      outcome = outcome_name,
      group_1 = group_1,
      group_2 = group_2,
      comparison = paste0(
        group_1,
        " vs ",
        group_2
      ),
      log_difference = estimate,
      standard_error = standard_error,
      t_value = t_value,
      p_value = p_value,
      geometric_mean_ratio = exp(estimate),
      ratio_lower = exp(lower),
      ratio_upper = exp(upper)
    )
  }

  result <- rbindlist(
    results
  )

  result[
    ,
    p_FDR := p.adjust(
      p_value,
      method = "BH"
    )
  ]

  result[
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

  result
}

igi_pairwise <- pairwise_contrasts(
  model = igi_model,
  model_data = analysis_data,
  phenotype_levels = phenotype_order,
  outcome_name = "IGI"
)

matsuda_pairwise <- pairwise_contrasts(
  model = matsuda_model,
  model_data = analysis_data,
  phenotype_levels = phenotype_order,
  outcome_name = "Matsuda"
)

pairwise_results <- rbindlist(
  list(
    igi_pairwise,
    matsuda_pairwise
  )
)

# ------------------------------------------------------------
# 5. Pairwise adjusted two-dimensional MANCOVA
# ------------------------------------------------------------

pair_matrix <- combn(
  phenotype_order,
  2
)

joint_pairwise_results <- vector(
  mode = "list",
  length = ncol(pair_matrix)
)

for (i in seq_len(ncol(pair_matrix))) {

  group_1 <- pair_matrix[1, i]
  group_2 <- pair_matrix[2, i]

  pair_data <- analysis_data[
    clinical_phenotype %in% c(
      group_1,
      group_2
    )
  ]

  pair_data[
    ,
    clinical_phenotype := droplevels(
      clinical_phenotype
    )
  ]

  pair_model <- manova(
    cbind(
      log_IGI,
      log_Matsuda
    ) ~
      Age +
      Sex +
      BMI       +
      clinical_phenotype,
    data = pair_data
  )

  pair_summary <- summary(
    pair_model,
    test = "Pillai"
  )

  pair_stats <- as.data.frame(
    pair_summary$stats
  )

  phenotype_stats <- pair_stats[
    "clinical_phenotype",
    ,
    drop = FALSE
  ]

  joint_pairwise_results[[i]] <- data.table(
    group_1 = group_1,
    group_2 = group_2,
    comparison = paste0(
      group_1,
      " vs ",
      group_2
    ),
    n = nrow(pair_data),
    Pillai_trace = phenotype_stats[1, "Pillai"],
    approximate_F = phenotype_stats[1, "approx F"],
    numerator_df = phenotype_stats[1, "num Df"],
    denominator_df = phenotype_stats[1, "den Df"],
    p_value = phenotype_stats[1, "Pr(>F)"]
  )
}

joint_pairwise_results <- rbindlist(
  joint_pairwise_results
)

joint_pairwise_results[
  ,
  p_FDR := p.adjust(
    p_value,
    method = "BH"
  )
]

joint_pairwise_results[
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

# ------------------------------------------------------------
# 6. Forest plot of adjusted pairwise ratios
# ------------------------------------------------------------

plot_data <- copy(
  pairwise_results
)

plot_data[
  ,
  comparison := factor(
    comparison,
    levels = rev(
      unique(comparison)
    )
  )
]

plot_data[, outcome := factor(outcome, levels=c("Matsuda", "IGI"))]
pairwise_figure <- ggplot(
  plot_data,
  aes(
    x = comparison,
    y = geometric_mean_ratio,
    ymin = ratio_lower,
    ymax = ratio_upper,
    color = outcome
  )
) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "grey45",
    linewidth = 0.6
  ) +
  geom_errorbar(
    width = 0.15,
    position = position_dodge(
      width = 0.55
    ),
    linewidth = 0.7
  ) +
  geom_point(
    position = position_dodge(
      width = 0.55
    ),
    size = 2.8
  ) +
  geom_text(
    aes(
      label = significance
    ),
    position = position_dodge(
      width = 0.55
    ),
    hjust = -0.2,
    size = 3.3,
    show.legend = FALSE
  ) +
  coord_flip() +
  scale_y_log10() +
  scale_color_manual(
    values = c(
      "IGI" = "#0072B2",
      "Matsuda" = "#D55E00"
    )
  ) +
  labs(
    title = "Adjusted pairwise comparisons in the secretion–sensitivity plane",
    subtitle = paste0(
      "Geometric mean ratio for the first phenotype relative ",
      "to the second; adjusted for age, sex and BMI"
    ),
    x = NULL,
    y = "Adjusted geometric mean ratio (log scale)",
    color = "Outcome"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10
    ),
    legend.position = "top"
  )

print(pairwise_figure)

save_figure(
  pairwise_figure,
  "Reviewer4_10_adjusted_pairwise_IGI_Matsuda",
  width = 9.5,
  height = 7.5
)

# ------------------------------------------------------------
# 7. Save results
# ------------------------------------------------------------

fwrite(
  multivariate_table,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_overall_MANCOVA.csv"
  )
)

fwrite(
  univariate_overall,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_overall_univariate_tests.csv"
  )
)

fwrite(
  pairwise_results,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_adjusted_pairwise_contrasts.csv"
  )
)

fwrite(
  joint_pairwise_results,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_pairwise_joint_MANCOVA.csv"
  )
)

saveRDS(
  list(
    multivariate_model = multivariate_model,
    IGI_model = igi_model,
    Matsuda_model = matsuda_model
  ),
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_statistical_models.rds"
  )
)

# ------------------------------------------------------------
# 8. Print key results
# ------------------------------------------------------------

cat("\n============================================================\n")
cat("Outcome-specific overall phenotype effects\n")
cat("============================================================\n")

print(univariate_overall)

cat("\n============================================================\n")
cat("HHV versus HLV outcome-specific contrasts\n")
cat("============================================================\n")

print(
  pairwise_results[
    group_1 == "HHV" &
    group_2 == "HLV"
  ]
)

cat("\n============================================================\n")
cat("HHV versus HLV joint two-dimensional comparison\n")
cat("============================================================\n")

print(
  joint_pairwise_results[
    group_1 == "HHV" &
    group_2 == "HLV"
  ]
)

cat("\nAll pairwise joint comparisons:\n")

print(
  joint_pairwise_results[
    order(p_FDR)
  ]
)

cat("\nOutput directory:\n")
cat(OUTPUT_DIR, "\n")
cat("\nCompleted successfully.\n")

# STORED_DI_OUTCOME_V1
# CMC_MINIMAL_MEDICATION_V4
# Drug variables may be retained as input metadata, but not as covariates here.
# CMC_RETAIN_MEASUREMENTS_ADJUST_MEDS_V1
# R410_LAYOUT_ORDER_V2
source(file.path(Sys.getenv("CGM_CODE_ROOT", unset = getwd()), "R", "common", "response410_panel_layout.R"))
# Used by manuscript/response entries: Fig04EFG, Sup06ABC, Response04_10
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Fig04EFG__Response04_10A__01_IGI_Matsuda_plane.R
# 원본: Code_availability/R/reviewer_4_10_IGI_Matsuda_plane.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ============================================================
# Reviewer 4-10
# IGI-Matsuda pathophysiologic plane
# Raw observations and covariate-adjusted phenotype centroids
# ============================================================

INPUT_FILE <- paste0(
  "/CGM_PROJECT/results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "reviewer_4_10_integrated_CMC_data.csv"
)

OUTPUT_DIR <- paste0(
  "/CGM_PROJECT/results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "IGI_Matsuda_plane"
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

# ------------------------------------------------------------
# 1. Figure-saving function
# ------------------------------------------------------------

save_figure <- function(
  figure,
  filename,
  width,
  height
) {

  pdf_file <- file.path(
    FIGURE_DIR,
    paste0(filename, ".pdf")
  )

  png_file <- file.path(
    FIGURE_DIR,
    paste0(filename, ".png")
  )

  tiff_file <- file.path(
    FIGURE_DIR,
    paste0(filename, ".tiff")
  )

  cgm_ggsave(
    filename = pdf_file,
    plot = figure,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf
  )

  cgm_ggsave(
    filename = png_file,
    plot = figure,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )

  cgm_ggsave(
    filename = tiff_file,
    plot = figure,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )

  cat("Saved:", pdf_file, "\n")
  cat("Saved:", png_file, "\n")
  cat("Saved:", tiff_file, "\n")
}

# ------------------------------------------------------------
# 2. Read integrated data
# ------------------------------------------------------------

data <- fread(
  INPUT_FILE,
  showProgress = FALSE
)

required_columns <- c(
  "clinical_phenotype",
  "IGI",
  "Matsuda",
  "DI",
  "Age",
  "Sex",
  "BMI",
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD",
  "Insulin_Code_yes"
)

missing_columns <- setdiff(
  required_columns,
  names(data)
)

if (length(missing_columns) > 0) {
  stop(
    paste0(
      "Missing columns: ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  )
}

# ------------------------------------------------------------
# 3. Variable formatting
# ------------------------------------------------------------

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
  Sex := factor(
    Sex
  )
]

numeric_columns <- c(
  "IGI",
  "Matsuda",
  "DI",
  "Age",
  "BMI",
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD",
  "Insulin_Code_yes"
)

for (variable_name in numeric_columns) {
  data[
    ,
    (variable_name) := suppressWarnings(
      as.numeric(
        get(variable_name)
      )
    )
  ]
}

# ------------------------------------------------------------
# 4. Complete-case population for primary analysis
# ------------------------------------------------------------

analysis_variables <- c(
  "clinical_phenotype",
  "IGI",
  "Matsuda",
  "Age",
  "Sex",
  "BMI"
)

analysis_data <- data[
  complete.cases(
    data[
      ,
      ..analysis_variables
    ]
  ) &
  is.finite(IGI) &
  is.finite(Matsuda) &
  IGI > 0 &
  Matsuda > 0
]

analysis_data[
  ,
  log_IGI := log(IGI)
]

analysis_data[
  ,
  log_Matsuda := log(Matsuda)
]

analysis_data[
  ,
  DI_product := IGI * Matsuda
]

analysis_data[
  ,
  log_DI := { z <- rep(NA_real_, .N); ok <- is.finite(DI) & DI > 0; z[ok] <- log(DI[ok]); z }
]

cat("Total integrated observations:", nrow(data), "\n")
cat(
  "Primary IGI-Matsuda analysis observations:",
  nrow(analysis_data),
  "\n"
)

cat("\nSample size by phenotype:\n")

print(
  analysis_data[
    ,
    .N,
    by = clinical_phenotype
  ]
)

if (nrow(analysis_data) < 20) {
  stop(
    "Too few complete observations for IGI-Matsuda analysis."
  )
}

# ------------------------------------------------------------
# 5. Raw phenotype summaries
# ------------------------------------------------------------

raw_centroids <- analysis_data[
  ,
  .(
    n = .N,
    median_IGI = median(
      IGI,
      na.rm = TRUE
    ),
    q25_IGI = quantile(
      IGI,
      0.25,
      na.rm = TRUE
    ),
    q75_IGI = quantile(
      IGI,
      0.75,
      na.rm = TRUE
    ),
    median_Matsuda = median(
      Matsuda,
      na.rm = TRUE
    ),
    q25_Matsuda = quantile(
      Matsuda,
      0.25,
      na.rm = TRUE
    ),
    q75_Matsuda = quantile(
      Matsuda,
      0.75,
      na.rm = TRUE
    ),
    median_DI_product = median(
      DI_product,
      na.rm = TRUE
    )
  ),
  by = clinical_phenotype
]

raw_centroids[
  ,
  log_median_IGI := log(
    median_IGI
  )
]

raw_centroids[
  ,
  log_median_Matsuda := log(
    median_Matsuda
  )
]

# ------------------------------------------------------------
# 6. DI-product contour values
# ------------------------------------------------------------

di_contour_values <- as.numeric(
  quantile(
    analysis_data$DI_product,
    probs = c(
      0.25,
      0.50,
      0.75
    ),
    na.rm = TRUE,
    names = FALSE
  )
)

di_contours <- data.table(
  DI_product = di_contour_values,
  intercept = log(
    di_contour_values
  ),
  slope = -1
)

cat("\nIGI × Matsuda contour values:\n")
print(di_contours)

# ------------------------------------------------------------
# 7. Raw IGI-Matsuda figure
# ------------------------------------------------------------

raw_figure <- ggplot(
  analysis_data,
  aes(
    x = log_Matsuda,
    y = log_IGI,
    color = clinical_phenotype
  )
) +
  geom_abline(
    data = di_contours,
    aes(
      intercept = intercept,
      slope = slope
    ),
    inherit.aes = FALSE,
    color = "grey55",
    linewidth = 0.45,
    linetype = "dashed"
  ) +
  stat_ellipse(
    aes(
      group = clinical_phenotype
    ),
    type = "norm",
    level = 0.80,
    linewidth = 0.8,
    alpha = 0.9,
    show.legend = FALSE
  ) +
  geom_point(
    size = 1.5,
    alpha = 0.62
  ) +
  geom_point(
    data = raw_centroids,
    aes(
      x = log_median_Matsuda,
      y = log_median_IGI,
      fill = clinical_phenotype
    ),
    shape = 21,
    size = 5.0,
    stroke = 1.2,
    color = "black",
    inherit.aes = FALSE
  ) +
  geom_text(
    data = raw_centroids,
    aes(
      x = log_median_Matsuda,
      y = log_median_IGI,
      label = clinical_phenotype
    ),
    color = "black",
    size = 4.2,
    fontface = "bold",
    nudge_y = 0.13,
    show.legend = FALSE,
    inherit.aes = FALSE
  ) +
  scale_color_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_x_continuous(
    name = "Matsuda index (log scale)",
    labels = function(x) {
      format(
        exp(x),
        digits = 3,
        trim = TRUE
      )
    }
  ) +
  scale_y_continuous(
    name = "Insulinogenic index (log scale)",
    labels = function(x) {
      format(
        exp(x),
        digits = 3,
        trim = TRUE
      )
    }
  ) +
  labs(
    title = "Insulin secretion–sensitivity plane",
    subtitle = paste0(
      "Dashed lines indicate equal IGI × Matsuda values; ",
      "large points indicate phenotype medians"
    ),
    color = "Clinical phenotype"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 17
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 11
    ),
    legend.position = "right",
    axis.title = element_text(
      face = "bold"
    )
  )

print(raw_figure)

save_figure(
  raw_figure,
  "Reviewer4_10_raw_IGI_Matsuda_plane",
  width = 8.5,
  height = 7.0
)

# ------------------------------------------------------------
# 8. Covariate-adjusted regression models
# ------------------------------------------------------------

covariate_formula_text <- "clinical_phenotype + Age + Sex + BMI"

igi_formula <- as.formula(
  paste0(
    "log_IGI ~ ",
    covariate_formula_text
  )
)

matsuda_formula <- as.formula(
  paste0(
    "log_Matsuda ~ ",
    covariate_formula_text
  )
)

igi_model <- lm(
  formula = igi_formula,
  data = analysis_data
)

matsuda_model <- lm(
  formula = matsuda_formula,
  data = analysis_data
)

cat("\n============================================================\n")
cat("Adjusted IGI model\n")
cat("============================================================\n")

print(
  summary(igi_model)
)

cat("\n============================================================\n")
cat("Adjusted Matsuda model\n")
cat("============================================================\n")

print(
  summary(matsuda_model)
)

# ------------------------------------------------------------
# 9. Model coefficient tables
# ------------------------------------------------------------

extract_lm_coefficients <- function(
  model,
  outcome_name
) {

  coefficient_matrix <- summary(model)$coefficients

  result <- as.data.table(
    coefficient_matrix,
    keep.rownames = "term"
  )

  setnames(
    result,
    old = c(
      "Estimate",
      "Std. Error",
      "t value",
      "Pr(>|t|)"
    ),
    new = c(
      "estimate",
      "standard_error",
      "t_value",
      "p_value"
    )
  )

  result[
    ,
    outcome := outcome_name
  ]

  result
}

model_coefficients <- rbindlist(
  list(
    extract_lm_coefficients(
      igi_model,
      "log_IGI"
    ),
    extract_lm_coefficients(
      matsuda_model,
      "log_Matsuda"
    )
  ),
  fill = TRUE
)

model_coefficients[
  ,
  p_FDR := p.adjust(
    p_value,
    method = "BH"
  ),
  by = outcome
]

# ------------------------------------------------------------
# 10. Marginal standardized adjusted phenotype means
# ------------------------------------------------------------

marginal_adjusted_mean <- function(
  model,
  model_data,
  phenotype_levels,
  outcome_name
) {

  model_vcov <- vcov(model)

  results <- vector(
    mode = "list",
    length = length(phenotype_levels)
  )

  for (i in seq_along(phenotype_levels)) {

    current_phenotype <- phenotype_levels[i]

    new_data <- copy(
      model_data
    )

    new_data[
      ,
      clinical_phenotype := factor(
        current_phenotype,
        levels = phenotype_levels
      )
    ]

    design_matrix <- model.matrix(
      delete.response(
        terms(model)
      ),
      data = new_data
    )

    mean_design <- colMeans(
      design_matrix
    )

    adjusted_log_mean <- as.numeric(
      mean_design %*% coef(model)
    )

    adjusted_log_se <- sqrt(
      as.numeric(
        t(mean_design) %*%
          model_vcov %*%
          mean_design
      )
    )

    results[[i]] <- data.table(
      clinical_phenotype = current_phenotype,
      outcome = outcome_name,
      adjusted_log_mean = adjusted_log_mean,
      adjusted_log_se = adjusted_log_se,
      adjusted_log_lower = adjusted_log_mean -
        1.96 * adjusted_log_se,
      adjusted_log_upper = adjusted_log_mean +
        1.96 * adjusted_log_se,
      adjusted_geometric_mean = exp(
        adjusted_log_mean
      ),
      adjusted_geometric_lower = exp(
        adjusted_log_mean -
          1.96 * adjusted_log_se
      ),
      adjusted_geometric_upper = exp(
        adjusted_log_mean +
          1.96 * adjusted_log_se
      )
    )
  }

  rbindlist(
    results
  )
}

adjusted_igi <- marginal_adjusted_mean(
  model = igi_model,
  model_data = analysis_data,
  phenotype_levels = phenotype_order,
  outcome_name = "IGI"
)

adjusted_matsuda <- marginal_adjusted_mean(
  model = matsuda_model,
  model_data = analysis_data,
  phenotype_levels = phenotype_order,
  outcome_name = "Matsuda"
)

adjusted_centroids <- merge(
  adjusted_igi,
  adjusted_matsuda,
  by = "clinical_phenotype",
  suffixes = c(
    "_IGI",
    "_Matsuda"
  )
)

# ============================================================
# Additional adjusted DI analysis and figure
# ============================================================

# The plane retains its original cohort. DI additionally requires a valid stored DI.
di_analysis_data <- analysis_data[is.finite(log_DI)]
if (nrow(di_analysis_data) == 0L) stop("No positive finite stored DI values")
fwrite(di_analysis_data, file.path(OUTPUT_DIR, "Reviewer4_10_stored_DI_analysis_population.csv"))
di_model <- lm(
  log_DI ~
    clinical_phenotype +
    Age +
    Sex +
    BMI      ,
  data = di_analysis_data
)

adjusted_di <- marginal_adjusted_mean(
  model = di_model,
  model_data = di_analysis_data,
  phenotype_levels = phenotype_order,
  outcome_name = "DI"
)

adjusted_di[
  ,
  clinical_phenotype := factor(
    clinical_phenotype,
    levels = phenotype_order
  )
]

# Direct adjusted DI plot.
# The y-axis is logarithmic and spans the observed adjusted
# confidence intervals rather than starting at zero.
di_figure <- ggplot(
  adjusted_di,
  aes(
    x = clinical_phenotype,
    y = adjusted_geometric_mean,
    color = clinical_phenotype,
    fill = clinical_phenotype
  )
) +
  geom_errorbar(
    aes(
      ymin = adjusted_geometric_lower,
      ymax = adjusted_geometric_upper
    ),
    width = 0.16,
    linewidth = 0.9
  ) +
  geom_point(
    shape = 21,
    size = 5.5,
    stroke = 1.1,
    color = "black"
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        adjusted_geometric_mean
      )
    ),
    vjust = -1.2,
    color = "black",
    size = 3.8,
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_y_log10(
    labels = scales::label_number(
      accuracy = 0.01
    ),
    expand = expansion(
      mult = c(0.08, 0.18)
    )
  ) +
  labs(
    title = "Covariate-adjusted disposition index",
    subtitle = paste0(
      "Adjusted geometric means and 95% confidence intervals"
    ),
    x = NULL,
    y = "Adjusted disposition index (log scale)"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 16
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10.5
    ),
    axis.title.y = element_text(
      face = "bold"
    ),
    axis.text.x = element_text(
      face = "bold"
    ),
    legend.position = "none"
  )

print(di_figure)

save_figure(
  di_figure,
  "Reviewer4_10_adjusted_DI_by_phenotype",
  width = 5.5,
  height = 6.5
)

fwrite(
  adjusted_di,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_adjusted_DI_by_phenotype.csv"
  )
)

adjusted_centroids[
  ,
  clinical_phenotype := factor(
    clinical_phenotype,
    levels = phenotype_order
  )
]

# ------------------------------------------------------------
# 11. Adjusted centroid figure
# ------------------------------------------------------------

adjusted_figure <- ggplot(
  adjusted_centroids,
  aes(
    x = adjusted_log_mean_Matsuda,
    y = adjusted_log_mean_IGI,
    color = clinical_phenotype,
    fill = clinical_phenotype
  )
) +
  geom_abline(
    data = di_contours,
    aes(
      intercept = intercept,
      slope = slope
    ),
    inherit.aes = FALSE,
    color = "grey65",
    linewidth = 0.45,
    linetype = "dashed"
  ) +
  geom_errorbar(
    aes(
      ymin = adjusted_log_lower_IGI,
      ymax = adjusted_log_upper_IGI
    ),
    width = 0,
    linewidth = 0.9
  ) +
  geom_errorbarh(
    aes(
      xmin = adjusted_log_lower_Matsuda,
      xmax = adjusted_log_upper_Matsuda
    ),
    height = 0,
    linewidth = 0.9
  ) +
  geom_point(
    shape = 21,
    size = 6,
    stroke = 1.2,
    color = "black"
  ) +
  geom_text(
    aes(
      label = clinical_phenotype
    ),
    color = "black",
    fontface = "bold",
    size = 4.4,
    nudge_y = 0.08,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_x_continuous(
    name = "Adjusted Matsuda index (log scale)",
    labels = function(x) {
      format(
        exp(x),
        digits = 3,
        trim = TRUE
      )
    }
  ) +
  scale_y_continuous(
    name = "Adjusted insulinogenic index (log scale)",
    labels = function(x) {
      format(
        exp(x),
        digits = 3,
        trim = TRUE
      )
    }
  ) +
  labs(
    title = "Covariate-adjusted secretion–sensitivity plane",
    subtitle = paste0(
      "Adjusted for age, sex and BMI; ",
      "bars indicate 95% confidence intervals"
    )
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 17
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10.5
    ),
    legend.position = "none",
    axis.title = element_text(
      face = "bold"
    )
  )

print(adjusted_figure)

save_figure(
  adjusted_figure,
  "Reviewer4_10_adjusted_IGI_Matsuda_plane",
  width = 8.5,
  height = 7.0
)

if (requireNamespace(
  "patchwork",
  quietly = TRUE
)) {

  combined_adjusted_figure <- (
    adjusted_figure |
    di_figure
  ) +
    patchwork::plot_layout(
      widths = c(1.65, 1)
    ) +
    patchwork::plot_annotation(
      tag_levels = "A"
    )

  print(
    combined_adjusted_figure
  )

  save_figure(
    combined_adjusted_figure,
    "Reviewer4_10_adjusted_plane_with_DI",
    width = 13,
    height = 6.5
  )
}


# ------------------------------------------------------------
# 12. Save tables and models
# ------------------------------------------------------------

fwrite(
  analysis_data,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_IGI_Matsuda_analysis_population.csv"
  )
)

fwrite(
  raw_centroids,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_raw_phenotype_centroids.csv"
  )
)

fwrite(
  adjusted_centroids,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_adjusted_phenotype_centroids.csv"
  )
)

fwrite(
  model_coefficients,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_adjusted_model_coefficients.csv"
  )
)

fwrite(
  di_contours,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_DI_product_contours.csv"
  )
)

saveRDS(
  list(
    IGI_model = igi_model,
    Matsuda_model = matsuda_model
  ),
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_IGI_Matsuda_adjusted_models.rds"
  )
)

cat("\n============================================================\n")
cat("Raw phenotype centroids\n")
cat("============================================================\n")

print(raw_centroids)

cat("\n============================================================\n")
cat("Adjusted phenotype centroids\n")
cat("============================================================\n")

print(
  adjusted_centroids[
    ,
    .(
      clinical_phenotype,
      adjusted_IGI = adjusted_geometric_mean_IGI,
      IGI_lower = adjusted_geometric_lower_IGI,
      IGI_upper = adjusted_geometric_upper_IGI,
      adjusted_Matsuda = adjusted_geometric_mean_Matsuda,
      Matsuda_lower = adjusted_geometric_lower_Matsuda,
      Matsuda_upper = adjusted_geometric_upper_Matsuda
    )
  ]
)

cat("\nOutput directory:\n")
cat(OUTPUT_DIR, "\n")
cat("\nCompleted successfully.\n")

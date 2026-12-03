# CMC_MINIMAL_MEDICATION_V4
# Drug variables may be retained as input metadata, but not as covariates here.
# CMC_RETAIN_MEASUREMENTS_ADJUST_MEDS_V1
# R410_LAYOUT_ORDER_V2
source(file.path(Sys.getenv("CGM_CODE_ROOT", unset = getwd()), "R", "common", "response410_panel_layout.R"))
# Used by manuscript/response entries: Fig04EFG, Sup06ABC, Response04_10
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Sup06ABC__Response04_10B__03_snap_graph_GAM.R
# 원본: Code_availability/R/reviewer_4_10_snap_graph_GAM.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(mgcv)
})

# ============================================================
# Reviewer 4-10
# Fixed-reference snapped DDRTree analysis
#
# Gray background:
#   Fixed DDRTree constructed from 7,671 REF participants
#
# Colored points:
#   832 CMC participants snapped onto the fixed REF graph
#
# Black outlines:
#   Common 325-participant OGTT analysis population
#
# Models:
#   IGI, Matsuda and DI modeled using snap_dim1 and snap_dim2
#   with adjustment for age, sex and BMI
# ============================================================

REFERENCE_FILE <- paste0(
  "/CGM_PROJECT/results_ref_query_pipeline_v2/",
  "ddrtree_TIR_ablation/coordinates/",
  "DDRTree_canonical_coordinates_7671.csv"
)

MAPPING_FILE <- paste0(
  "/CGM_PROJECT/",
  "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

INTEGRATED_FILE <- paste0(
  "/CGM_PROJECT/results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "reviewer_4_10_integrated_CMC_data.csv"
)

OUTPUT_DIR <- paste0(
  "/CGM_PROJECT/results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "fixed_reference_snap_graph"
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
# 1. Figure saving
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
# 2. Read files
# ------------------------------------------------------------

reference <- fread(
  REFERENCE_FILE,
  showProgress = FALSE
)

mapping <- fread(
  MAPPING_FILE,
  showProgress = FALSE
)

clinical <- fread(
  INTEGRATED_FILE,
  showProgress = FALSE
)

cat("REF coordinate rows:", nrow(reference), "\n")
cat("CMC mapping rows:", nrow(mapping), "\n")
cat("CMC integrated rows:", nrow(clinical), "\n")

# ------------------------------------------------------------
# 3. Check required columns
# ------------------------------------------------------------

reference_required <- c(
  "DDR_dim1",
  "DDR_dim2"
)

mapping_required <- c(
  "id",
  "snap_dim1",
  "snap_dim2",
  "mapped_State",
  "mapped_Pseudotime",
  "mapped_clinical_cluster"
)

clinical_required <- c(
  "merge_id",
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

missing_reference <- setdiff(
  reference_required,
  names(reference)
)

missing_mapping <- setdiff(
  mapping_required,
  names(mapping)
)

missing_clinical <- setdiff(
  clinical_required,
  names(clinical)
)

if (length(missing_reference) > 0) {
  stop(
    paste0(
      "Missing REF columns: ",
      paste(missing_reference, collapse = ", ")
    )
  )
}

if (length(missing_mapping) > 0) {
  stop(
    paste0(
      "Missing mapping columns: ",
      paste(missing_mapping, collapse = ", ")
    )
  )
}

if (length(missing_clinical) > 0) {
  stop(
    paste0(
      "Missing clinical columns: ",
      paste(missing_clinical, collapse = ", ")
    )
  )
}

# ------------------------------------------------------------
# 4. Fixed REF geometry
# ------------------------------------------------------------

reference_geometry <- reference[
  ,
  .(
    REF_DDR1 = as.numeric(
      DDR_dim1
    ),
    REF_DDR2 = as.numeric(
      DDR_dim2
    )
  )
]

reference_geometry <- reference_geometry[
  complete.cases(
    REF_DDR1,
    REF_DDR2
  ) &
  is.finite(REF_DDR1) &
  is.finite(REF_DDR2)
]

cat(
  "Valid REF geometry rows:",
  nrow(reference_geometry),
  "\n"
)

# ------------------------------------------------------------
# 5. Prepare CMC snapped coordinates
# ------------------------------------------------------------

phenotype_order <- c(
  "SE",
  "EHHR",
  "MH",
  "HHV",
  "HLV"
)

phenotype_colors <- CGM_PHENOTYPE

mapping[
  ,
  merge_id := trimws(
    as.character(id)
  )
]

mapping[
  mapped_clinical_cluster == "EHH",
  mapped_clinical_cluster := "EHHR"
]

snap_data <- mapping[
  ,
  .(
    merge_id,
    snap_dim1 = as.numeric(
      snap_dim1
    ),
    snap_dim2 = as.numeric(
      snap_dim2
    ),
    State = mapped_State,
    Pseudotime = as.numeric(
      mapped_Pseudotime
    ),
    clinical_phenotype =
      mapped_clinical_cluster
  )
]

snap_data[
  ,
  clinical_phenotype := factor(
    clinical_phenotype,
    levels = phenotype_order
  )
]

if (anyDuplicated(snap_data$merge_id) > 0) {
  stop("Duplicate IDs were found in the CMC mapping file.")
}

# ------------------------------------------------------------
# 6. Select clinical variables and merge
# ------------------------------------------------------------

clinical[
  ,
  merge_id := trimws(
    as.character(merge_id)
  )
]

clinical_selected <- clinical[
  ,
  .(
    merge_id,
    IGI,
    Matsuda,
    DI,
    Age,
    Sex,
    BMI,
    Metformin,
    Dppiv,
    SU,
    SGLT2i,
    TZD,
    Insulin_Code_yes
  )
]

if (anyDuplicated(clinical_selected$merge_id) > 0) {
  stop("Duplicate IDs were found in the integrated clinical file.")
}

data <- merge(
  snap_data,
  clinical_selected,
  by = "merge_id",
  all.x = TRUE,
  sort = FALSE
)

cat(
  "CMC observations after merging:",
  nrow(data),
  "\n"
)

# ------------------------------------------------------------
# 7. Format variables
# ------------------------------------------------------------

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
  "snap_dim1",
  "snap_dim2",
  "Pseudotime",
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
# 8. Full mapped CMC cohort
# ------------------------------------------------------------

full_CMC <- data[
  complete.cases(
    snap_dim1,
    snap_dim2,
    clinical_phenotype
  ) &
  is.finite(snap_dim1) &
  is.finite(snap_dim2)
]

cat(
  "CMC participants snapped to fixed REF graph:",
  nrow(full_CMC),
  "\n"
)

cat("\nCMC phenotype distribution:\n")

print(
  full_CMC[
    ,
    .N,
    by = clinical_phenotype
  ]
)

# ------------------------------------------------------------
# 9. Common OGTT analysis population
#
# Exactly the same patients are used for IGI, Matsuda and DI.
# ------------------------------------------------------------

analysis_required <- c(
  "snap_dim1",
  "snap_dim2",
  "clinical_phenotype",
  "IGI",
  "Matsuda",
  "DI",
  "Age",
  "Sex",
  "BMI"
)

analysis_data <- data[
  complete.cases(
    data[
      ,
      ..analysis_required
    ]
  ) &
  is.finite(IGI) &
  is.finite(Matsuda) &
  is.finite(DI) &
  IGI > 0 &
  Matsuda > 0 &
  DI > 0
]

analysis_data[
  ,
  log_IGI := log(
    IGI
  )
]

analysis_data[
  ,
  log_Matsuda := log(
    Matsuda
  )
]

analysis_data[
  ,
  log_DI := log(
    DI
  )
]

cat(
  "\nCommon OGTT analysis population:",
  nrow(analysis_data),
  "\n"
)

cat("\nAnalysis population by phenotype:\n")

print(
  analysis_data[
    ,
    .N,
    by = clinical_phenotype
  ]
)

if (nrow(analysis_data) < 50) {
  stop("Too few observations for graph-coordinate GAM analysis.")
}

data[
  ,
  in_common_OGTT_analysis := (
    merge_id %in%
      analysis_data$merge_id
  )
]

fwrite(
  data,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_CMC_fixed_graph_integrated_data.csv"
  )
)

fwrite(
  analysis_data,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_common_OGTT_analysis_population.csv"
  )
)

# ------------------------------------------------------------
# 10. Fixed-reference geometry figure
# ------------------------------------------------------------

geometry_figure <- ggplot() +
  geom_point(
    data = reference_geometry,
    aes(
      x = REF_DDR1,
      y = REF_DDR2
    ),
    color = "grey82",
    size = 0.38,
    alpha = 0.55
  ) +
  geom_point(
    data = full_CMC,
    aes(
      x = snap_dim1,
      y = snap_dim2,
      color = clinical_phenotype
    ),
    size = 1.5,
    alpha = 0.85
  ) +
  geom_point(
    data = analysis_data,
    aes(
      x = snap_dim1,
      y = snap_dim2
    ),
    shape = 21,
    fill = NA,
    color = "black",
    size = 2.2,
    stroke = 0.5
  ) +
  scale_color_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  coord_equal() +
  labs(
    title = "CMC cohort projected onto the fixed reference DDRTree",
    subtitle = paste0(
      "Light gray: REF cohort (n=",
      nrow(reference_geometry),
      "); colored: mapped CMC cohort (n=",
      nrow(full_CMC),
      "); black outlines: OGTT analysis population (n=",
      nrow(analysis_data),
      ")"
    ),
    x = "Reference DDR dimension 1",
    y = "Reference DDR dimension 2",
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
      size = 10.5
    ),
    axis.title = element_text(
      face = "bold"
    ),
    legend.position = "right"
  )

print(geometry_figure)

save_figure(
  geometry_figure,
  "Reviewer4_10_fixed_REF_graph_CMC_projection",
  width = 10,
  height = 6.5
)

# ------------------------------------------------------------
# 11. Model settings
# ------------------------------------------------------------

outcome_information <- data.table(
  outcome = c(
    "log_IGI",
    "log_Matsuda",
    "log_DI"
  ),
  display_name = c(
    "Insulinogenic index",
    "Matsuda index",
    "Disposition index"
  ),
  short_name = c(
    "IGI",
    "Matsuda",
    "DI"
  )
)

covariate_formula <- "Age + Sex + BMI"

# ------------------------------------------------------------
# 12. Create covariate-adjusted prediction dataset
#
# Predictions are made at the snapped locations of all
# 832 participants, while holding covariates constant.
# ------------------------------------------------------------

most_common_sex <- names(
  sort(
    table(
      analysis_data$Sex
    ),
    decreasing = TRUE
  )
)[1]

prediction_data <- copy(
  full_CMC
)

prediction_data[
  ,
  Age := median(
    analysis_data$Age,
    na.rm = TRUE
  )
]

prediction_data[
  ,
  BMI := median(
    analysis_data$BMI,
    na.rm = TRUE
  )
]

prediction_data[
  ,
  Sex := factor(
    most_common_sex,
    levels = levels(
      analysis_data$Sex
    )
  )
]

medication_columns <- c(
  "Metformin",
  "Dppiv",
  "SU",
  "SGLT2i",
  "TZD", "Insulin_Code_yes"
)

for (medication_name in medication_columns) {

  prediction_data[
    ,
    (medication_name) := mean(
      analysis_data[[medication_name]],
      na.rm = TRUE
    )
  ]
}

# ------------------------------------------------------------
# 13. Fit one snapped-coordinate model
# ------------------------------------------------------------

fit_graph_model <- function(
  outcome_name,
  display_name,
  short_name
) {

  full_formula <- as.formula(
    paste0(
      outcome_name,
      " ~ te(snap_dim1, snap_dim2, k = c(6, 6)) + ",
      covariate_formula
    )
  )

  reduced_formula <- as.formula(
    paste0(
      outcome_name,
      " ~ ",
      covariate_formula
    )
  )

  # Final model
  final_model <- gam(
    formula = full_formula,
    data = analysis_data,
    method = "REML"
  )

  final_summary <- summary(
    final_model
  )

  # ML models for incremental DDR-coordinate test
  full_ml_model <- gam(
    formula = full_formula,
    data = analysis_data,
    method = "ML"
  )

  reduced_ml_model <- gam(
    formula = reduced_formula,
    data = analysis_data,
    method = "ML"
  )

  model_comparison <- anova(
    reduced_ml_model,
    full_ml_model,
    test = "F"
  )

  comparison_table <- as.data.frame(
    model_comparison,
    check.names = FALSE
  )

  f_column <- grep(
    "^F$",
    names(comparison_table),
    value = TRUE
  )

  p_column <- grep(
    "^Pr",
    names(comparison_table),
    value = TRUE
  )

  if (
    length(f_column) == 1 &&
    length(p_column) == 1 &&
    nrow(comparison_table) >= 2
  ) {

    incremental_F <- as.numeric(
      comparison_table[
        2,
        f_column
      ]
    )

    incremental_p <- as.numeric(
      comparison_table[
        2,
        p_column
      ]
    )

  } else {

    incremental_F <- NA_real_
    incremental_p <- NA_real_
  }

  reduced_deviance <- deviance(
    reduced_ml_model
  )

  full_deviance <- deviance(
    full_ml_model
  )

  partial_deviance_fraction <- (
    reduced_deviance -
      full_deviance
  ) /
    reduced_deviance

  smooth_table <- as.data.frame(
    final_summary$s.table,
    check.names = FALSE
  )

  smooth_edf_column <- grep(
    "^edf$",
    names(smooth_table),
    value = TRUE
  )

  smooth_f_column <- grep(
    "^F$",
    names(smooth_table),
    value = TRUE
  )

  smooth_p_column <- grep(
    "p-value|p.value",
    names(smooth_table),
    value = TRUE,
    ignore.case = TRUE
  )

  smooth_edf <- as.numeric(
    smooth_table[
      1,
      smooth_edf_column[1]
    ]
  )

  smooth_F <- as.numeric(
    smooth_table[
      1,
      smooth_f_column[1]
    ]
  )

  smooth_p <- as.numeric(
    smooth_table[
      1,
      smooth_p_column[1]
    ]
  )

  predictions <- predict(
    final_model,
    newdata = prediction_data,
    type = "response",
    se.fit = TRUE
  )

  graph_predictions <- copy(
    prediction_data
  )

  graph_predictions[
    ,
    predicted_log := as.numeric(
      predictions$fit
    )
  ]

  graph_predictions[
    ,
    prediction_se := as.numeric(
      predictions$se.fit
    )
  ]

  graph_predictions[
    ,
    predicted_value := exp(
      predicted_log
    )
  ]

  graph_predictions[
    ,
    predicted_lower := exp(
      predicted_log -
        1.96 * prediction_se
    )
  ]

  graph_predictions[
    ,
    predicted_upper := exp(
      predicted_log +
        1.96 * prediction_se
    )
  ]

  graph_predictions[
    ,
    in_common_OGTT_analysis := (
      merge_id %in%
        analysis_data$merge_id
    )
  ]

  fitted_values <- data.table(
    merge_id =
      analysis_data$merge_id,
    clinical_phenotype =
      analysis_data$clinical_phenotype,
    snap_dim1 =
      analysis_data$snap_dim1,
    snap_dim2 =
      analysis_data$snap_dim2,
    observed_log =
      analysis_data[[outcome_name]],
    fitted_log = as.numeric(
      fitted(
        final_model
      )
    ),
    observed_value = exp(
      analysis_data[[outcome_name]]
    ),
    fitted_value = exp(
      fitted(
        final_model
      )
    )
  )

  model_result <- data.table(
    outcome = short_name,
    display_name = display_name,
    n_reference =
      nrow(reference_geometry),
    n_external_mapping =
      nrow(full_CMC),
    n_model =
      nrow(analysis_data),
    adjusted_R_squared =
      final_summary$r.sq,
    deviance_explained =
      final_summary$dev.expl,
    smooth_edf = smooth_edf,
    smooth_F = smooth_F,
    smooth_p_value = smooth_p,
    incremental_F = incremental_F,
    incremental_p_value =
      incremental_p,
    partial_deviance_fraction =
      partial_deviance_fraction
  )

  fwrite(
    graph_predictions,
    file.path(
      OUTPUT_DIR,
      paste0(
        "Reviewer4_10_",
        short_name,
        "_predicted_on_fixed_graph.csv"
      )
    )
  )

  fwrite(
    fitted_values,
    file.path(
      OUTPUT_DIR,
      paste0(
        "Reviewer4_10_",
        short_name,
        "_observed_and_fitted_325.csv"
      )
    )
  )

  cat("\n============================================================\n")
  cat(display_name, "\n")
  cat("============================================================\n")

  print(final_summary)

  cat("\nIncremental snapped-coordinate test:\n")

  print(model_comparison)

  cat(
    "\nPartial deviance fraction:",
    round(
      partial_deviance_fraction,
      4
    ),
    "\n"
  )

  list(
    final_model = final_model,
    full_ml_model = full_ml_model,
    reduced_ml_model = reduced_ml_model,
    graph_predictions =
      graph_predictions,
    fitted_values = fitted_values,
    model_result = model_result
  )
}

# ------------------------------------------------------------
# 14. Fit IGI, Matsuda and DI models
# ------------------------------------------------------------

model_results <- vector(
  mode = "list",
  length = nrow(outcome_information)
)

for (i in seq_len(nrow(outcome_information))) {

  model_results[[i]] <- fit_graph_model(
    outcome_name =
      outcome_information$outcome[i],
    display_name =
      outcome_information$display_name[i],
    short_name =
      outcome_information$short_name[i]
  )
}

names(model_results) <-
  outcome_information$short_name

# ------------------------------------------------------------
# 15. Phenotype positions for individual figures
# ------------------------------------------------------------

phenotype_positions <- full_CMC[
  ,
  .(
    snap_dim1 = median(
      snap_dim1,
      na.rm = TRUE
    ),
    snap_dim2 = median(
      snap_dim2,
      na.rm = TRUE
    )
  ),
  by = clinical_phenotype
]

# ------------------------------------------------------------
# 16. Graph plotting
# ------------------------------------------------------------

make_graph_figure <- function(
  graph_predictions,
  display_name,
  show_labels = TRUE,
  show_subtitle = TRUE
) {

  figure <- ggplot() +

    # Fixed REF cohort
    geom_point(
      data = reference_geometry,
      aes(
        x = REF_DDR1,
        y = REF_DDR2
      ),
      color = "grey82",
      size = 0.35,
      alpha = 0.45
    ) +

    # All 832 mapped CMC participants
    geom_point(
      data = graph_predictions,
      aes(
        x = snap_dim1,
        y = snap_dim2,
        fill = predicted_value
      ),
      shape = 21,
      color = NA,
      size = 2.5,
      stroke = 0,
      alpha = 0.95
    ) +

    # Common 325-participant analysis population
    # The predicted-value fill is retained.
    geom_point(
      data = graph_predictions[
        in_common_OGTT_analysis == TRUE
      ],
      aes(
        x = snap_dim1,
        y = snap_dim2,
        fill = predicted_value
      ),
      shape = 21,
      color = "black",
      size = 3.0,
      stroke = 0.55,
      alpha = 1
    ) +

    scale_fill_viridis_c(
      option = "C",
      direction = 1,
      name = paste0(
        "Adjusted ",
        display_name
      )
    ) +

    coord_equal() +

    labs(
      title = display_name,
      subtitle = if (show_subtitle) {
        paste0(
          "Predicted along the fixed reference graph using ",
          "the common OGTT population (n=",
          nrow(analysis_data),
          ")"
        )
      } else {
        NULL
      },
      x = "Reference DDR dimension 1",
      y = "Reference DDR dimension 2"
    ) +

    theme_classic(
      base_size = 13
    ) +

    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 15
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 10
      ),
      axis.title = element_text(
        face = "bold"
      ),
      legend.position = "right"
    )

  if (show_labels) {

    figure <- figure +
      geom_label(
        data = phenotype_positions,
        aes(
          x = snap_dim1,
          y = snap_dim2,
          label = clinical_phenotype
        ),
        color = "black",
        fill = "white",
        fontface = "bold",
        size = 3.3,
        label.size = 0.2,
        alpha = 0.8,
        inherit.aes = FALSE
      )
  }

  figure
}

# ------------------------------------------------------------
# 17. Individual figures
# ------------------------------------------------------------

# Display order only; fitted models and statistical tables are unchanged.
outcome_information <- outcome_information[
  match(c("Matsuda", "DI", "IGI"), short_name)]
stopifnot(identical(as.character(outcome_information$short_name),
                    c("Matsuda", "DI", "IGI")))
individual_figures <- vector(
  mode = "list",
  length = nrow(outcome_information)
)

for (i in seq_len(nrow(outcome_information))) {

  current_name <-
    outcome_information$short_name[i]

  individual_figures[[i]] <- make_graph_figure(
    graph_predictions =
      model_results[[current_name]]$graph_predictions,
    display_name =
      outcome_information$display_name[i],
    show_labels = TRUE,
    show_subtitle = TRUE
  )

  print(
    individual_figures[[i]]
  )

  save_figure(
    individual_figures[[i]],
    paste0(
      "Reviewer4_10_",
      current_name,
      "_fixed_reference_graph"
    ),
    width = 10,
    height = 6.3
  )
}

names(individual_figures) <-
  outcome_information$short_name

# ------------------------------------------------------------
# 18. Clean combined figure
# ------------------------------------------------------------

if (requireNamespace("patchwork", quietly = TRUE)) {

  combined_figures <- vector(
    mode = "list",
    length = nrow(outcome_information)
  )

  for (i in seq_len(nrow(outcome_information))) {

    current_name <-
      outcome_information$short_name[i]

    combined_figures[[i]] <- make_graph_figure(
      graph_predictions =
        model_results[[current_name]]$graph_predictions,
      display_name =
        outcome_information$display_name[i],
      show_labels = FALSE,
      show_subtitle = FALSE
    ) +
      theme(
        plot.margin = margin(
          4,
          4,
          4,
          4
        ),
        plot.title = element_text(
          face = "bold",
          hjust = 0.5,
          size = 13
        ),
        axis.title = element_text(
          size = 10,
          face = "bold"
        ),
        axis.text = element_text(
          size = 8
        ),
        legend.title = element_text(
          size = 8.5
        ),
        legend.text = element_text(
          size = 8
        )
      )
  }

  combined_figure <- patchwork::wrap_plots(
    combined_figures,
    ncol = 3
  ) +
    patchwork::plot_annotation(
      title = paste0(
        "Insulin secretion and sensitivity along ",
        "the fixed reference DDRTree"
      ),
      subtitle = paste0(
        "Models were estimated in the common OGTT population (n=",
        nrow(analysis_data),
        ") and projected onto the mapped CMC cohort"
      ),
      caption = paste0(
        "Light gray: REF cohort; colored points: mapped CMC cohort; ",
        "black outlines: participants used to estimate the models"
      ),
      theme = theme(
        plot.title = element_text(
          face = "bold",
          hjust = 0.5,
          size = 17
        ),
        plot.subtitle = element_text(
          hjust = 0.5,
          size = 10
        ),
        plot.caption = element_text(
          hjust = 0.5,
          size = 8.5
        )
      )
    )

  print(combined_figure)

  save_figure(
    combined_figure,
    "Reviewer4_10_fixed_reference_graph_combined",
    width = 18,
    height = 8
  )

} else {

  cat(
    "\npatchwork is unavailable; individual figures were saved.\n"
  )
}

# ------------------------------------------------------------
# 19. Save model summary
# ------------------------------------------------------------

model_summary <- rbindlist(
  lapply(
    model_results,
    function(result) {
      result$model_result
    }
  )
)

model_summary[
  ,
  smooth_p_for_reporting := fifelse(
    smooth_p_value == 0,
    "<2e-16",
    format(
      smooth_p_value,
      scientific = TRUE,
      digits = 3
    )
  )
]

model_summary[
  ,
  incremental_p_FDR := p.adjust(
    incremental_p_value,
    method = "BH"
  )
]

fwrite(
  model_summary,
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_fixed_reference_graph_model_summary.csv"
  )
)

saveRDS(
  lapply(
    model_results,
    function(result) {

      list(
        final_REML_model =
          result$final_model,
        full_ML_model =
          result$full_ml_model,
        covariate_only_ML_model =
          result$reduced_ml_model
      )
    }
  ),
  file.path(
    OUTPUT_DIR,
    "Reviewer4_10_fixed_reference_graph_models.rds"
  )
)

cat("\n============================================================\n")
cat("Fixed-reference graph model summary\n")
cat("============================================================\n")

print(model_summary)

cat("\nOutput directory:\n")
cat(OUTPUT_DIR, "\n")
cat("\nCompleted successfully.\n")
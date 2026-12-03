# CMC_MINIMAL_MEDICATION_V4
# Drug variables may be retained as input metadata, but not as covariates here.
# CMC_RETAIN_MEASUREMENTS_ADJUST_MEDS_V1
# R410_LAYOUT_ORDER_V2
source(file.path(Sys.getenv("CGM_CODE_ROOT", unset = getwd()), "R", "common", "response410_panel_layout.R"))
# OUTCOME_KEY_COLUMN_FIX_V1: key is a constructor argument, not an outcome column.
# Used by manuscript/response entries: Fig04EFG, Sup06ABC, Response04_10
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Sup06ABC__Response04_10B__05_2D_GAM_models.R
# 원본: Code_availability/R/reviewer_4_10B_models.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

#!/usr/bin/env Rscript

# ============================================================
# Reviewer 4-10B: Model 1–3 comparison on fixed DDRTree
#
# Columns: Matsuda | DI | IGI
# Rows:
#   Model 1: DDR coordinates only
#   Model 2: + Age, Sex, BMI
#   Model 3: + glucose-lowering medications
#
# Uses the same complete-case, non-insulin-treated OGTT
# participants for all nine models.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(mgcv)
  library(patchwork)
  library(scales)
})

# -------------------- Input and output --------------------

REFERENCE_FILE <- paste0(
  "./results_ref_query_pipeline_v2/",
  "ddrtree_TIR_ablation/coordinates/",
  "DDRTree_canonical_coordinates_7671.csv"
)

MAPPING_FILE <- paste0(
  "./",
  "CMC_patient_TOTAL_FINAL_mapped_obs.csv"
)

INTEGRATED_FILE <- paste0(
  "./results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "reviewer_4_10_integrated_CMC_data.csv"
)

OUTPUT_DIR <- paste0(
  "./results_ref_query_pipeline_v2/",
  "reviewer_4_10_secretion_sensitivity/",
  "fixed_reference_snap_graph/",
  "model_1_to_3_comparison"
)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

for (path in c(REFERENCE_FILE, MAPPING_FILE, INTEGRATED_FILE)) {
  if (!file.exists(path)) stop("Input file not found: ", path)
}

ref <- fread(REFERENCE_FILE)
mapping <- fread(MAPPING_FILE)
clinical <- fread(INTEGRATED_FILE)

required_ref <- c("DDR_dim1", "DDR_dim2")
required_mapping <- c(
  "id", "snap_dim1", "snap_dim2",
  "mapped_clinical_cluster"
)
required_clinical <- c(
  "merge_id", "IGI", "DI", "Matsuda",
  "Age", "Sex", "BMI",
  "Metformin", "Dppiv", "SU", "SGLT2i", "TZD",
  "Insulin_Code_yes"
)

check_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop(label, " is missing: ", paste(missing, collapse = ", "))
  }
}

check_columns(ref, required_ref, "REF file")
check_columns(mapping, required_mapping, "Mapping file")
check_columns(clinical, required_clinical, "Clinical file")

# -------------------- Reference and mapped coordinates --------------------

reference_geometry <- data.table(
  x = suppressWarnings(as.numeric(ref$DDR_dim1)),
  y = suppressWarnings(as.numeric(ref$DDR_dim2))
)
reference_geometry <- reference_geometry[
  is.finite(x) & is.finite(y)
]

mapping[, merge_id := trimws(as.character(id))]
clinical[, merge_id := trimws(as.character(merge_id))]

if (anyDuplicated(mapping$merge_id)) {
  stop("Duplicate merge_id in mapping file.")
}
if (anyDuplicated(clinical$merge_id)) {
  stop("Duplicate merge_id in clinical file.")
}

mapping[
  mapped_clinical_cluster == "EHH",
  mapped_clinical_cluster := "EHHR"
]

mapped <- mapping[, .(
  merge_id,
  snap_dim1 = suppressWarnings(as.numeric(snap_dim1)),
  snap_dim2 = suppressWarnings(as.numeric(snap_dim2)),
  phenotype = mapped_clinical_cluster
)]

clinical_selected <- clinical[, ..required_clinical]

dat <- merge(
  mapped,
  clinical_selected,
  by = "merge_id",
  all.x = TRUE,
  sort = FALSE
)

numeric_cols <- c(
  "snap_dim1", "snap_dim2",
  "IGI", "DI", "Matsuda",
  "Age", "BMI",
  "Metformin", "Dppiv", "SU", "SGLT2i", "TZD",
  "Insulin_Code_yes"
)

for (col in numeric_cols) {
  dat[, (col) := suppressWarnings(as.numeric(get(col)))]
}

dat[, Sex := factor(Sex)]

full_cmc <- dat[
  is.finite(snap_dim1) &
  is.finite(snap_dim2) &
  !is.na(phenotype)
]

# -------------------- Identical analysis population --------------------
# Model 1도 Model 3과 동일한 complete-case 참가자로 적합해
# 모델 간 차이가 표본 차이에서 발생하지 않게 합니다.

analysis_cols <- c(
  "snap_dim1", "snap_dim2",
  "IGI", "DI", "Matsuda",
  "Age", "Sex", "BMI"
)

analysis <- dat[
  complete.cases(dat[, ..analysis_cols]) &
  is.finite(IGI) & IGI > 0 &
  is.finite(DI) & DI > 0 &
  is.finite(Matsuda) & Matsuda > 0
]

if (nrow(analysis) < 50) {
  stop("Too few complete OGTT participants: n=", nrow(analysis))
}

analysis[, log_IGI := log(IGI)]
analysis[, log_DI := log(DI)]
analysis[, log_Matsuda := log(Matsuda)]

cat("Complete OGTT analysis n:", nrow(analysis), "\n")
cat("Mapped CMC positions n:", nrow(full_cmc), "\n")
cat("REF background positions n:", nrow(reference_geometry), "\n")

# -------------------- Model definitions --------------------

model_terms <- list("Age, sex, BMI adjusted" = "te(snap_dim1, snap_dim2, k = c(6, 6)) + Age + Sex + BMI")

# 요청하신 순서: Matsuda -> DI -> IGI
outcomes <- data.table(
  outcome_id = c("IGI", "DI", "Matsuda"),
  response = c("log_IGI", "log_DI", "log_Matsuda"),
  title = c(
    "Insulinogenic index",
    "Disposition index",
    "Matsuda index"
  )
)

# -------------------- Prediction covariates --------------------
# Model 2/3의 표면은 고정된 공변량 조건에서 예측합니다.
# 기존 4-10B 방식에 맞춰 연령/BMI는 중앙값,
# 성별은 최빈값, 약물 지표는 분석군의 평균으로 설정합니다.

prediction_data <- copy(full_cmc)

most_common_sex <- names(
  sort(table(analysis$Sex), decreasing = TRUE)
)[1]

prediction_data[, Age := median(analysis$Age)]
prediction_data[, BMI := median(analysis$BMI)]
prediction_data[
  ,
  Sex := factor(
    most_common_sex,
    levels = levels(analysis$Sex)
  )
]

med_cols <- c("Metformin", "Dppiv", "SU", "SGLT2i", "TZD", "Insulin_Code_yes")
for (col in med_cols) {
  prediction_data[, (col) := mean(analysis[[col]])]
}

prediction_data[
  ,
  in_analysis := merge_id %in% analysis$merge_id
]

# -------------------- Fit demographic models --------------------

predictions <- list()
model_summary <- list()
fitted_models <- list()

for (model_name in names(model_terms)) {
  for (i in seq_len(nrow(outcomes))) {

    outcome_key <- outcomes$outcome_id[i]
    response_col <- outcomes$response[i]

    formula_text <- paste(
      response_col,
      "~",
      model_terms[[model_name]]
    )

    fit <- mgcv::gam(
      formula = as.formula(formula_text),
      data = analysis,
      method = "REML"
    )

    p <- predict(
      fit,
      newdata = prediction_data,
      type = "link",
      se.fit = TRUE
    )

    result <- copy(
      prediction_data[, .(
        merge_id, snap_dim1, snap_dim2,
        phenotype, in_analysis
      )]
    )

    result[, model := model_name]
    result[, outcome := outcome_key]
    result[, predicted_log := as.numeric(p$fit)]
    result[, prediction_se_log := as.numeric(p$se.fit)]
    result[, predicted_value := exp(predicted_log)]
    result[
      ,
      lower_95 := exp(
        predicted_log - 1.96 * prediction_se_log
      )
    ]
    result[
      ,
      upper_95 := exp(
        predicted_log + 1.96 * prediction_se_log
      )
    ]

    storage_key <- paste(model_name, outcome_key, sep = "__")
    predictions[[storage_key]] <- result
    fitted_models[[storage_key]] <- fit

    s <- summary(fit)
    model_summary[[storage_key]] <- data.table(
      model = model_name,
      outcome = outcome_key,
      n = nobs(fit),
      adjusted_R2 = s$r.sq,
      deviance_explained = s$dev.expl,
      AIC = AIC(fit)
    )

    cat(
      "Fitted:", model_name, "/", outcome_key,
      "; n =", nobs(fit), "\n"
    )
  }
}

pred_all <- rbindlist(predictions, use.names = TRUE)
summary_all <- rbindlist(model_summary, use.names = TRUE)

fwrite(
  pred_all,
  file.path(OUTPUT_DIR, "Figure_4-10B_model_1_to_3_predictions.csv")
)
fwrite(
  summary_all,
  file.path(OUTPUT_DIR, "Figure_4-10B_model_1_to_3_model_summary.csv")
)

print(summary_all)

# -------------------- Common colors within each outcome --------------------
# IGI의 세 모델끼리 같은 color limits,
# DI의 세 모델끼리 같은 limits,
# Matsuda의 세 모델끼리 같은 limits를 씁니다.

color_limits <- lapply(
  outcomes$outcome_id,
  function(key) {
    quantile(
      pred_all[outcome == key, predicted_value],
      probs = c(0.05, 0.95),
      na.rm = TRUE,
      names = FALSE
    )
  }
)
names(color_limits) <- outcomes$outcome_id

make_panel <- function(model_name, outcome_key, column_title) {

  panel_data <- pred_all[
    model == model_name & outcome == outcome_key
  ]

  ggplot() +
    geom_point(
      data = reference_geometry,
      aes(x = x, y = y),
      color = "grey82",
      size = 0.35,
      alpha = 0.45
    ) +
    geom_point(
      data = panel_data,
      aes(
        x = snap_dim1,
        y = snap_dim2,
        fill = predicted_value
      ),
      shape = 21,
      color = NA,
      size = 2.2,
      alpha = 0.95
    ) +
    geom_point(
      data = panel_data[in_analysis == TRUE],
      aes(
        x = snap_dim1,
        y = snap_dim2,
        fill = predicted_value
      ),
      shape = 21,
      color = "black",
      size = 2.7,
      stroke = 0.45
    ) +
    scale_fill_viridis_c(
      option = "C",
      limits = color_limits[[outcome_key]],
      oob = scales::squish,
      name = paste("Predicted", outcome_key)
    ) +
    coord_equal() +
    labs(
      title = column_title,
      x = "Reference DDR dimension 1",
      y = "Reference DDR dimension 2"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 11
      ),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 8),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7)
    )
}

# 행은 모델, 열은 Matsuda -> DI -> IGI
# Change whole rows together, preserving response/title/colour mappings.
outcomes <- outcomes[match(c("Matsuda", "DI", "IGI"), outcome_id)]
stopifnot(identical(as.character(outcomes$outcome_id), c("Matsuda", "DI", "IGI")))
row_figures <- list()

for (model_name in names(model_terms)) {

  panels <- vector("list", nrow(outcomes))

  for (i in seq_len(nrow(outcomes))) {
    panels[[i]] <- make_panel(
      model_name = model_name,
      outcome_key = outcomes$outcome_id[i],
      column_title = outcomes$title[i]
    )
  }

  row_figures[[model_name]] <- wrap_plots(
    panels,
    ncol = 3
  ) +
    plot_annotation(title = model_name)
}

combined <- wrap_plots(
  row_figures,
  ncol = 1
) +
  plot_annotation(
    title = paste(
      "Matsuda index, disposition index, and IGI",
      "across the fixed reference DDRTree"
    ),
    subtitle = paste0(
      "Same non-insulin-treated OGTT population in all models (n=",
      nrow(analysis), "); predictions displayed at mapped CMC positions"
    ),
    caption = paste(
      "Light gray: reference cohort;",
      "colored points: mapped CMC participants;",
      "black outlines: common OGTT analysis population.",
      "Color limits are shared across models within each outcome."
    )
  )

print(combined)

stem <- file.path(
  OUTPUT_DIR,
  "Response_Figure_4-10B_demographic_adjusted"
)

cgm_ggsave(
  paste0(stem, ".pdf"),
  plot = combined,
  width = 18,
  height = 7,
  units = "in",
  device = cairo_pdf,
  limitsize = FALSE
)

cgm_ggsave(
  paste0(stem, ".png"),
  plot = combined,
  width = 18,
  height = 7,
  units = "in",
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)

cgm_ggsave(
  paste0(stem, ".tiff"),
  plot = combined,
  width = 18,
  height = 7,
  units = "in",
  dpi = 300,
  compression = "lzw",
  bg = "white",
  limitsize = FALSE
)

cat("Saved figure:", stem, "\n")
cat("Saved predictions and model summary:", OUTPUT_DIR, "\n")
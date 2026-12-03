# Used by manuscript/response entries: Response06_03
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response06_03__drug_naive_sensitivity.R
# 원본: Code_availability/R/reviewer_6_3_drug_naive_sensitivity.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# Reviewer 6-3
# Drug-naive sensitivity analysis in the mapped CMC cohort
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
  "reviewer_6_3_drug_naive_sensitivity"
)

table_directory <- file.path(
  output_directory,
  "tables"
)

figure_directory <- file.path(
  output_directory,
  "figures"
)

dir.create(
  table_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 2. Helper functions
# ============================================================

find_column <- function(
    data,
    candidates,
    description,
    required = TRUE
) {
  available <- names(data)

  exact_match <- candidates[
    candidates %in% available
  ]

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
    return(
      available[matched_index[1]]
    )
  }

  if (required) {
    stop(
      paste0(
        "Could not identify ",
        description,
        ".\nAvailable columns:\n",
        paste(available, collapse = "\n")
      )
    )
  }

  NA_character_
}


clean_numeric <- function(x) {
  suppressWarnings(
    as.numeric(
      gsub(
        ",",
        "",
        as.character(x)
      )
    )
  )
}


clean_binary <- function(x) {
  if (is.logical(x)) {
    return(as.integer(x))
  }

  if (is.numeric(x) || is.integer(x)) {
    z <- suppressWarnings(
      as.numeric(x)
    )

    result <- rep(
      NA_integer_,
      length(z)
    )

    result[
      !is.na(z) & z <= 0
    ] <- 0L

    result[
      !is.na(z) & z > 0
    ] <- 1L

    return(result)
  }

  z <- tolower(
    trimws(
      as.character(x)
    )
  )

  result <- rep(
    NA_integer_,
    length(z)
  )

  result[
    z %in% c(
      "0",
      "no",
      "n",
      "false",
      "none",
      "not used",
      "non-user",
      "nonuser"
    )
  ] <- 0L

  result[
    z %in% c(
      "1",
      "yes",
      "y",
      "true",
      "used",
      "user"
    )
  ] <- 1L

  numeric_z <- suppressWarnings(
    as.numeric(z)
  )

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
  z <- toupper(
    trimws(
      as.character(x)
    )
  )

  z[z == "EHH"] <- "EHHR"

  z[
    !z %in% c(
      "SE",
      "EHHR",
      "MH",
      "HHV",
      "HLV"
    )
  ] <- NA_character_

  factor(
    z,
    levels = c(
      "SE",
      "EHHR",
      "MH",
      "HHV",
      "HLV"
    )
  )
}


save_figure <- function(
    plot_object,
    file_stem,
    width,
    height
) {
  pdf_file <- file.path(
    figure_directory,
    paste0(file_stem, ".pdf")
  )

  png_file <- file.path(
    figure_directory,
    paste0(file_stem, ".png")
  )

  tiff_file <- file.path(
    figure_directory,
    paste0(file_stem, ".tiff")
  )

  cgm_ggsave(
    filename = pdf_file,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf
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

  cat("Saved:", pdf_file, "\n")
  cat("Saved:", png_file, "\n")
  cat("Saved:", tiff_file, "\n")
}

# ============================================================
# 3. Read data
# ============================================================

if (!file.exists(input_file)) {
  stop(
    "Input file does not exist:\n",
    input_file
  )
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
  "mapped clinical phenotype"
)

pseudotime_column <- find_column(
  data,
  c(
    "mapped_Pseudotime",
    "Pseudotime",
    "pseudotime"
  ),
  "mapped pseudotime"
)

snap_dim1_column <- find_column(
  data,
  c(
    "snap_dim1",
    "DDR1",
    "DDR_dim1"
  ),
  "fixed-reference dimension 1"
)

snap_dim2_column <- find_column(
  data,
  c(
    "snap_dim2",
    "DDR2",
    "DDR_dim2"
  ),
  "fixed-reference dimension 2"
)

medication_source_columns <- list(
  Metformin = find_column(
    data,
    c(
      "Metformin",
      "metformin"
    ),
    "metformin"
  ),

  DPP4i = find_column(
    data,
    c(
      "Dppiv",
      "DPP4i",
      "DPPIV",
      "DPP_4i"
    ),
    "DPP-4 inhibitor"
  ),

  SU = find_column(
    data,
    c(
      "SU",
      "Sulfonylurea"
    ),
    "sulfonylurea"
  ),

  SGLT2i = find_column(
    data,
    c(
      "SGLT2i",
      "SGLT2",
      "SGLT_2i"
    ),
    "SGLT2 inhibitor"
  ),

  TZD = find_column(
    data,
    c(
      "TZD",
      "Thiazolidinedione"
    ),
    "TZD"
  ),

  Insulin = find_column(
    data,
    c(
      "Insulin_Code_yes",
      "Insulin",
      "insulin_user",
      "insulin_use"
    ),
    "insulin use"
  )
)

cat("\nSelected columns:\n")
cat("Phenotype:", phenotype_column, "\n")
cat("Pseudotime:", pseudotime_column, "\n")
cat("Dimension 1:", snap_dim1_column, "\n")
cat("Dimension 2:", snap_dim2_column, "\n")
print(medication_source_columns)

# ============================================================
# 5. Prepare analysis data
# ============================================================

analysis <- data.table(
  clinical_phenotype = normalize_phenotype(
    data[[phenotype_column]]
  ),

  mapped_pseudotime = clean_numeric(
    data[[pseudotime_column]]
  ),

  snap_dim1 = clean_numeric(
    data[[snap_dim1_column]]
  ),

  snap_dim2 = clean_numeric(
    data[[snap_dim2_column]]
  ),

  Metformin = clean_binary(
    data[[medication_source_columns$Metformin]]
  ),

  DPP4i = clean_binary(
    data[[medication_source_columns$DPP4i]]
  ),

  SU = clean_binary(
    data[[medication_source_columns$SU]]
  ),

  SGLT2i = clean_binary(
    data[[medication_source_columns$SGLT2i]]
  ),

  TZD = clean_binary(
    data[[medication_source_columns$TZD]]
  ),

  Insulin = clean_binary(
    data[[medication_source_columns$Insulin]]
  )
)

medication_columns <- c(
  "Metformin",
  "DPP4i",
  "SU",
  "SGLT2i",
  "TZD",
  "Insulin"
)

analysis[
  ,
  complete_medication_data :=
    rowSums(
      is.na(.SD)
    ) == 0,
  .SDcols = medication_columns
]

analysis[
  ,
  medication_count :=
    rowSums(
      .SD,
      na.rm = FALSE
    ),
  .SDcols = medication_columns
]

analysis[
  ,
  drug_naive :=
    complete_medication_data &
    medication_count == 0
]

analysis[
  ,
  medication_exposed :=
    complete_medication_data &
    medication_count > 0
]

n_complete_medication <- analysis[
  complete_medication_data == TRUE,
  .N
]

n_drug_naive <- analysis[
  drug_naive == TRUE,
  .N
]

n_medication_exposed <- analysis[
  medication_exposed == TRUE,
  .N
]

cat("\n")
cat("============================================================\n")
cat("Medication sensitivity population\n")
cat("============================================================\n")

cat(
  "Complete medication data:",
  n_complete_medication,
  "/",
  nrow(analysis),
  "\n"
)

cat(
  "Drug-naive:",
  n_drug_naive,
  "\n"
)

cat(
  "Medication-exposed:",
  n_medication_exposed,
  "\n"
)

if (n_drug_naive == 0) {
  stop("No drug-naive participants were identified.")
}

# ============================================================
# 6. Normalize pseudotime using the complete mapped CMC cohort
# ============================================================

pseudotime_minimum <- min(
  analysis$mapped_pseudotime,
  na.rm = TRUE
)

pseudotime_maximum <- max(
  analysis$mapped_pseudotime,
  na.rm = TRUE
)

analysis[
  ,
  normalized_pseudotime :=
    (
      mapped_pseudotime -
        pseudotime_minimum
    ) /
    (
      pseudotime_maximum -
        pseudotime_minimum
    )
]

# ============================================================
# 7. Phenotype distribution
# ============================================================

phenotype_summary <- analysis[
  complete_medication_data == TRUE &
    !is.na(clinical_phenotype),
  .(
    n = as.integer(.N)
  ),
  by = .(
    medication_group = fifelse(
      drug_naive,
      "Drug-naive",
      "Medication-exposed"
    ),
    clinical_phenotype
  )
]

phenotype_summary[
  ,
  total := as.integer(sum(n)),
  by = medication_group
]

phenotype_summary[
  ,
  percent := as.numeric(
    100 * n / total
  )
]

cat("\n")
cat("============================================================\n")
cat("Phenotype distribution by medication group\n")
cat("============================================================\n")
print(phenotype_summary)

fwrite(
  phenotype_summary,
  file.path(
    table_directory,
    "Reviewer6_3_phenotype_distribution_by_medication_group.csv"
  )
)

phenotype_contingency <- table(
  factor(
    fifelse(
      analysis$drug_naive,
      "Drug-naive",
      "Medication-exposed"
    ),
    levels = c(
      "Drug-naive",
      "Medication-exposed"
    )
  ),
  factor(
    analysis$clinical_phenotype,
    levels = c(
      "SE",
      "EHHR",
      "MH",
      "HHV",
      "HLV"
    )
  )
)

phenotype_contingency <- phenotype_contingency[
  rowSums(phenotype_contingency) > 0,
  colSums(phenotype_contingency) > 0,
  drop = FALSE
]

set.seed(20260916)

phenotype_distribution_test <- chisq.test(
  phenotype_contingency,
  simulate.p.value = TRUE,
  B = 100000
)

cat("\nPhenotype distribution contingency table:\n")
print(phenotype_contingency)

cat("\nPhenotype distribution test:\n")
print(phenotype_distribution_test)

phenotype_test_table <- data.table(
  test = "Chi-square test with Monte Carlo P value",
  statistic = as.numeric(
    phenotype_distribution_test$statistic
  ),
  p_value = as.numeric(
    phenotype_distribution_test$p.value
  )
)

fwrite(
  phenotype_test_table,
  file.path(
    table_directory,
    "Reviewer6_3_phenotype_distribution_test.csv"
  )
)

# ============================================================
# 8. Pseudotime coverage
# ============================================================

pseudotime_summary <- analysis[
  !is.na(normalized_pseudotime) &
    complete_medication_data == TRUE,
  .(
    n = as.integer(.N),

    minimum = as.numeric(
      min(
        normalized_pseudotime,
        na.rm = TRUE
      )
    ),

    q25 = as.numeric(
      quantile(
        normalized_pseudotime,
        0.25,
        na.rm = TRUE,
        names = FALSE
      )
    ),

    median = as.numeric(
      median(
        normalized_pseudotime,
        na.rm = TRUE
      )
    ),

    q75 = as.numeric(
      quantile(
        normalized_pseudotime,
        0.75,
        na.rm = TRUE,
        names = FALSE
      )
    ),

    maximum = as.numeric(
      max(
        normalized_pseudotime,
        na.rm = TRUE
      )
    )
  ),
  by = .(
    medication_group = fifelse(
      drug_naive,
      "Drug-naive",
      "Medication-exposed"
    )
  )
]

drug_naive_phenotype_pseudotime <- analysis[
  drug_naive == TRUE &
    !is.na(clinical_phenotype) &
    !is.na(normalized_pseudotime),
  .(
    n = as.integer(.N),

    minimum = as.numeric(
      min(
        normalized_pseudotime,
        na.rm = TRUE
      )
    ),

    q25 = as.numeric(
      quantile(
        normalized_pseudotime,
        0.25,
        na.rm = TRUE,
        names = FALSE
      )
    ),

    median = as.numeric(
      median(
        normalized_pseudotime,
        na.rm = TRUE
      )
    ),

    q75 = as.numeric(
      quantile(
        normalized_pseudotime,
        0.75,
        na.rm = TRUE,
        names = FALSE
      )
    ),

    maximum = as.numeric(
      max(
        normalized_pseudotime,
        na.rm = TRUE
      )
    )
  ),
  by = clinical_phenotype
]

cat("\n")
cat("============================================================\n")
cat("Normalized pseudotime coverage\n")
cat("============================================================\n")
print(pseudotime_summary)

cat("\nDrug-naive pseudotime by phenotype:\n")
print(drug_naive_phenotype_pseudotime)

fwrite(
  pseudotime_summary,
  file.path(
    table_directory,
    "Reviewer6_3_pseudotime_summary_by_medication_group.csv"
  )
)

fwrite(
  drug_naive_phenotype_pseudotime,
  file.path(
    table_directory,
    "Reviewer6_3_drug_naive_pseudotime_by_phenotype.csv"
  )
)

# Pseudotime range coverage
all_pseudotime_range <- (
  max(
    analysis$normalized_pseudotime,
    na.rm = TRUE
  ) -
    min(
      analysis$normalized_pseudotime,
      na.rm = TRUE
    )
)

drug_naive_pseudotime_range <- analysis[
  drug_naive == TRUE,
  max(
    normalized_pseudotime,
    na.rm = TRUE
  ) -
    min(
      normalized_pseudotime,
      na.rm = TRUE
    )
]

pseudotime_range_coverage_percent <- (
  100 *
    drug_naive_pseudotime_range /
    all_pseudotime_range
)

coverage_summary <- data.table(
  n_complete_CMC = as.integer(
    n_complete_medication
  ),

  n_drug_naive = as.integer(
    n_drug_naive
  ),

  complete_CMC_minimum_pseudotime =
    as.numeric(
      min(
        analysis$normalized_pseudotime,
        na.rm = TRUE
      )
    ),

  complete_CMC_maximum_pseudotime =
    as.numeric(
      max(
        analysis$normalized_pseudotime,
        na.rm = TRUE
      )
    ),

  drug_naive_minimum_pseudotime =
    as.numeric(
      analysis[
        drug_naive == TRUE,
        min(
          normalized_pseudotime,
          na.rm = TRUE
        )
      ]
    ),

  drug_naive_maximum_pseudotime =
    as.numeric(
      analysis[
        drug_naive == TRUE,
        max(
          normalized_pseudotime,
          na.rm = TRUE
        )
      ]
    ),

  pseudotime_range_coverage_percent =
    as.numeric(
      pseudotime_range_coverage_percent
    )
)

cat("\nPseudotime range coverage:\n")
print(coverage_summary)

fwrite(
  coverage_summary,
  file.path(
    table_directory,
    "Reviewer6_3_drug_naive_pseudotime_coverage.csv"
  )
)

# ============================================================
# 9. Pseudotime decile coverage
# ============================================================

analysis[
  ,
  pseudotime_decile := cut(
    normalized_pseudotime,
    breaks = seq(
      0,
      1,
      length.out = 11
    ),
    include.lowest = TRUE,
    labels = paste0(
      "D",
      1:10
    )
  )
]

decile_summary <- analysis[
  !is.na(pseudotime_decile) &
    complete_medication_data == TRUE,
  .(
    all_CMC_n = as.integer(.N),
    drug_naive_n = as.integer(
      sum(drug_naive)
    ),
    drug_naive_percent = as.numeric(
      100 * mean(drug_naive)
    )
  ),
  by = pseudotime_decile
]

cat("\n")
cat("============================================================\n")
cat("Drug-naive representation across pseudotime deciles\n")
cat("============================================================\n")
print(decile_summary)

fwrite(
  decile_summary,
  file.path(
    table_directory,
    "Reviewer6_3_drug_naive_by_pseudotime_decile.csv"
  )
)

# ============================================================
# 10. Core CGM metric summaries among drug-naive participants
# ============================================================

metric_candidates <- list(
  TITR = c("TITR"),
  TIR = c("TIR", "a70_to_180"),
  TAR = c("TAR", "above_180"),
  HBGI = c("HBGI", "hbgi"),
  TBR = c("TBR", "below_70"),
  LBGI = c("LBGI", "lbgi"),
  CV = c("CV", "cv_glu"),
  MAGE = c("MAGE", "mage")
)

metric_columns <- lapply(
  names(metric_candidates),
  function(metric_name) {
    find_column(
      data,
      metric_candidates[[metric_name]],
      metric_name,
      required = FALSE
    )
  }
)

names(metric_columns) <- names(
  metric_candidates
)

metric_columns <- metric_columns[
  !is.na(unlist(metric_columns))
]

drug_naive_metric_data <- data.table(
  clinical_phenotype =
    normalize_phenotype(
      data[[phenotype_column]]
    )
)

for (metric_name in names(metric_columns)) {
  source_column <- metric_columns[[metric_name]]

  drug_naive_metric_data[
    ,
    (metric_name) :=
      clean_numeric(
        data[[source_column]]
      )
  ]
}

drug_naive_metric_data[
  ,
  drug_naive := analysis$drug_naive
]

drug_naive_metric_summary <- rbindlist(
  lapply(
    names(metric_columns),
    function(metric_name) {
      drug_naive_metric_data[
        drug_naive == TRUE &
          !is.na(clinical_phenotype) &
          !is.na(get(metric_name)),
        .(
          n = as.integer(.N),

          median = as.numeric(
            median(
              get(metric_name),
              na.rm = TRUE
            )
          ),

          q25 = as.numeric(
            quantile(
              get(metric_name),
              0.25,
              na.rm = TRUE,
              names = FALSE
            )
          ),

          q75 = as.numeric(
            quantile(
              get(metric_name),
              0.75,
              na.rm = TRUE,
              names = FALSE
            )
          )
        ),
        by = clinical_phenotype
      ][
        ,
        metric := metric_name
      ]
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

setcolorder(
  drug_naive_metric_summary,
  c(
    "metric",
    "clinical_phenotype",
    "n",
    "median",
    "q25",
    "q75"
  )
)

cat("\n")
cat("============================================================\n")
cat("CGM metric profiles among drug-naive participants\n")
cat("============================================================\n")
print(drug_naive_metric_summary)

fwrite(
  drug_naive_metric_summary,
  file.path(
    table_directory,
    "Reviewer6_3_drug_naive_CGM_profiles.csv"
  )
)

# ============================================================
# 11. Figures
# ============================================================

phenotype_colors <- CGM_PHENOTYPE

# ------------------------------------------------------------
# Figure A: Drug-naive participants in fixed reference space
# ------------------------------------------------------------

figure_reference_space <- ggplot() +
  geom_point(
    data = analysis[
      !is.na(snap_dim1) &
        !is.na(snap_dim2)
    ],
    aes(
      x = snap_dim1,
      y = snap_dim2
    ),
    color = "grey82",
    size = 1.4,
    alpha = 0.65
  ) +
  geom_point(
    data = analysis[
      drug_naive == TRUE &
        !is.na(snap_dim1) &
        !is.na(snap_dim2) &
        !is.na(clinical_phenotype)
    ],
    aes(
      x = snap_dim1,
      y = snap_dim2,
      fill = clinical_phenotype
    ),
    shape = 21,
    color = "black",
    stroke = 0.35,
    size = 2.4,
    alpha = 0.9
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  coord_equal() +
  labs(
    title = paste0(
      "Drug-naive CMC participants in the fixed ",
      "reference DDRTree space"
    ),
    subtitle = paste0(
      "Light gray: complete mapped CMC cohort (n=",
      nrow(analysis),
      "); colored: drug-naive participants (n=",
      n_drug_naive,
      ")"
    ),
    x = "Reference DDR dimension 1",
    y = "Reference DDR dimension 2",
    fill = "Clinical phenotype"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 15
    ),
    legend.position = "right"
  )

print(figure_reference_space)

save_figure(
  figure_reference_space,
  "Reviewer6_3_drug_naive_fixed_reference_space",
  width = 9,
  height = 6.5
)

# ------------------------------------------------------------
# Figure B: Phenotype composition
# ------------------------------------------------------------

figure_phenotype_distribution <- ggplot(
  phenotype_summary,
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
    ~ medication_group,
    nrow = 1
  ) +
  scale_fill_manual(
    values = phenotype_colors,
    drop = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.17)
    )
  ) +
  labs(
    title = "Clinical phenotype distribution by medication exposure",
    subtitle = paste0(
      "Monte Carlo chi-square P ",
      ifelse(
        phenotype_distribution_test$p.value < 0.001,
        "<0.001",
        sprintf(
          "=%.3f",
          phenotype_distribution_test$p.value
        )
      )
    ),
    x = NULL,
    y = "Participants within medication group (%)"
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
      size = 15
    )
  )

print(figure_phenotype_distribution)

save_figure(
  figure_phenotype_distribution,
  "Reviewer6_3_phenotype_distribution_by_medication_group",
  width = 10,
  height = 5.8
)

# ------------------------------------------------------------
# Figure C: Pseudotime distribution
# ------------------------------------------------------------

pseudotime_plot_data <- analysis[
  complete_medication_data == TRUE &
    !is.na(normalized_pseudotime)
]

pseudotime_plot_data[
  ,
  medication_group := factor(
    fifelse(
      drug_naive,
      "Drug-naive",
      "Medication-exposed"
    ),
    levels = c(
      "Drug-naive",
      "Medication-exposed"
    )
  )
]

figure_pseudotime <- ggplot(
  pseudotime_plot_data,
  aes(
    x = normalized_pseudotime,
    color = medication_group,
    fill = medication_group
  )
) +
  geom_density(
    alpha = 0.25,
    linewidth = 1
  ) +
  scale_color_manual(
    values = c(
      "Drug-naive" = "#0072B2",
      "Medication-exposed" = "#D55E00"
    )
  ) +
  scale_fill_manual(
    values = c(
      "Drug-naive" = "#56B4E9",
      "Medication-exposed" = "#E69F00"
    )
  ) +
  labs(
    title = "Mapped pseudotime distribution by medication exposure",
    subtitle = paste0(
      "Drug-naive pseudotime range coverage: ",
      sprintf(
        "%.1f%%",
        pseudotime_range_coverage_percent
      )
    ),
    x = "Normalized mapped pseudotime",
    y = "Density",
    color = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 15
    ),
    legend.position = "top"
  )

print(figure_pseudotime)

save_figure(
  figure_pseudotime,
  "Reviewer6_3_pseudotime_by_medication_group",
  width = 8,
  height = 5.5
)

# ------------------------------------------------------------
# Figure D: Drug-naive representation across pseudotime deciles
# ------------------------------------------------------------

figure_decile_coverage <- ggplot(
  decile_summary,
  aes(
    x = pseudotime_decile,
    y = drug_naive_percent,
    group = 1
  )
) +
  geom_col(
    fill = "#0072B2",
    color = "black",
    width = 0.72
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.1f%%\n(%d/%d)",
        drug_naive_percent,
        drug_naive_n,
        all_CMC_n
      )
    ),
    vjust = -0.2,
    size = 3
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.18)
    )
  ) +
  labs(
    title = "Drug-naive representation across mapped pseudotime",
    subtitle = "Deciles were defined using the complete mapped CMC cohort",
    x = "Normalized pseudotime decile",
    y = "Drug-naive participants (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 15
    )
  )

print(figure_decile_coverage)

save_figure(
  figure_decile_coverage,
  "Reviewer6_3_drug_naive_pseudotime_deciles",
  width = 8.5,
  height = 5.5
)

# ============================================================
# 12. Save participant-level analysis data
# ============================================================

fwrite(
  analysis,
  file.path(
    table_directory,
    "Reviewer6_3_participant_level_drug_naive_analysis.csv"
  )
)

# ============================================================
# 13. Final summary
# ============================================================

cat("\n")
cat("============================================================\n")
cat("Reviewer 6-3 analysis completed successfully\n")
cat("============================================================\n")

cat("\nKey values:\n")
cat("Complete mapped CMC cohort:", nrow(analysis), "\n")
cat("Drug-naive participants:", n_drug_naive, "\n")

cat(
  "Drug-naive pseudotime range coverage:",
  sprintf(
    "%.1f%%",
    pseudotime_range_coverage_percent
  ),
  "\n"
)

cat("\nOutput directory:\n")
cat(output_directory, "\n")

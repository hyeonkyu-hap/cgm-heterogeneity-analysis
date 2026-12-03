# Used by manuscript/response entries: Response04_04
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_04__02_alternative_metrics_order.R
# 원본: Code_availability/R/reviewer_4_3_newmetrics_ordercells_fixed.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

#!/usr/bin/env Rscript

options(
  stringsAsFactors = FALSE,
  warn = 1
)

suppressPackageStartupMessages({
  library(monocle)
  library(igraph)
  library(data.table)
})

cat("R:", as.character(getRversion()), "\n")
cat("monocle:", as.character(packageVersion("monocle")), "\n")
cat("igraph:", as.character(packageVersion("igraph")), "\n")

# ============================================================
# 1. File paths
# ============================================================

project_dir <- paste0(
  "/CGM_PROJECT/",
  "results_ref_query_pipeline_v2"
)

analysis_dir <- file.path(
  project_dir,
  "reviewer_4_3_newmetrics"
)

model_path <- file.path(
  analysis_dir,
  "models",
  "new_8metrics_DDRTree_2D_before_orderCells.rds"
)

phenotype_path <- file.path(
  project_dir,
  "ddrtree_inputs",
  "revision_4_7_8",
  "tables",
  "alternative_embedding_coordinates_common_7671.csv"
)

raw_metric_path <- file.path(
  analysis_dir,
  "tables",
  "new_8metrics_raw_values_7671.csv"
)

output_dir <- file.path(
  analysis_dir,
  "ordering"
)

figure_dir <- file.path(
  output_dir,
  "figures"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

required_files <- c(
  model_path,
  phenotype_path
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    "Required files are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

# ============================================================
# 2. ID cleaning function
# ============================================================

clean_id <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.0+$", "", x)
}

# ============================================================
# 3. Monocle 2 and igraph graph.dfs compatibility patch
# ============================================================

graph_dfs_compat <- function(
  graph,
  root,
  neimode = c("out", "in", "all", "total"),
  unreachable = TRUE,
  order = TRUE,
  order.out = TRUE,
  father = FALSE,
  dist = FALSE,
  in.callback = NULL,
  out.callback = NULL,
  extra = NULL,
  rho = parent.frame(),
  ...
) {
  neimode <- match.arg(neimode)

  dfs_result <- igraph::dfs(
    graph = graph,
    root = root,
    mode = neimode,
    unreachable = unreachable,
    order = order,
    order.out = order.out,
    parent = father,
    dist = dist,
    in.callback = in.callback,
    out.callback = out.callback,
    extra = extra,
    rho = rho
  )

  if (
    isTRUE(father) &&
    !is.null(dfs_result$parent)
  ) {
    dfs_result$father <- dfs_result$parent
  }

  dfs_result
}

replace_locked_binding <- function(
  target_environment,
  binding_name,
  replacement_function
) {
  if (!exists(
    binding_name,
    envir = target_environment,
    inherits = FALSE
  )) {
    return(FALSE)
  }

  binding_was_locked <- bindingIsLocked(
    binding_name,
    target_environment
  )

  if (binding_was_locked) {
    unlockBinding(
      binding_name,
      target_environment
    )
  }

  assign(
    binding_name,
    replacement_function,
    envir = target_environment
  )

  if (binding_was_locked) {
    lockBinding(
      binding_name,
      target_environment
    )
  }

  TRUE
}

monocle_namespace <- asNamespace("monocle")
monocle_imports <- parent.env(monocle_namespace)

graph_dfs_patched <- replace_locked_binding(
  target_environment = monocle_imports,
  binding_name = "graph.dfs",
  replacement_function = graph_dfs_compat
)

cat(
  "graph.dfs patch applied:",
  graph_dfs_patched,
  "\n"
)

if (!graph_dfs_patched) {
  stop(
    "The graph.dfs binding used by Monocle could not be patched."
  )
}

# ============================================================
# 4. Safely replace nei() with .nei() in project2MST
#
# The previous recursive expression replacement was removed.
# Here the function body is converted to text, only nei( is
# replaced, and then the body is parsed again.
# ============================================================

original_project2MST <- get(
  "project2MST",
  envir = monocle_namespace
)

patched_project2MST <- original_project2MST

project2mst_body_text <- paste(
  deparse(
    body(original_project2MST),
    width.cutoff = 500L
  ),
  collapse = "\n"
)

number_of_nei_calls_before <- lengths(
  gregexpr(
    "(^|[^[:alnum:]_.])nei[[:space:]]*\\(",
    project2mst_body_text,
    perl = TRUE
  )
)

project2mst_body_text <- gsub(
  "(^|[^[:alnum:]_.])nei[[:space:]]*\\(",
  "\\1.nei(",
  project2mst_body_text,
  perl = TRUE
)

patched_project2MST_body <- parse(
  text = project2mst_body_text,
  keep.source = FALSE
)[[1L]]

body(patched_project2MST) <-
  patched_project2MST_body

environment(patched_project2MST) <-
  environment(original_project2MST)

remaining_old_nei <- grepl(
  "(^|[^[:alnum:]_.])nei[[:space:]]*\\(",
  paste(
    deparse(
      body(patched_project2MST),
      width.cutoff = 500L
    ),
    collapse = "\n"
  ),
  perl = TRUE
)

new_nei_present <- grepl(
  "\\.nei[[:space:]]*\\(",
  paste(
    deparse(
      body(patched_project2MST),
      width.cutoff = 500L
    ),
    collapse = "\n"
  ),
  perl = TRUE
)

if (remaining_old_nei) {
  stop(
    "An old nei() call remains in the patched project2MST function."
  )
}

if (!new_nei_present) {
  stop(
    "The .nei() call was not found after patching project2MST."
  )
}

project2mst_binding_was_locked <- bindingIsLocked(
  "project2MST",
  monocle_namespace
)

if (project2mst_binding_was_locked) {
  unlockBinding(
    "project2MST",
    monocle_namespace
  )
}

assign(
  "project2MST",
  patched_project2MST,
  envir = monocle_namespace
)

if (project2mst_binding_was_locked) {
  lockBinding(
    "project2MST",
    monocle_namespace
  )
}

cat("project2MST nei patch applied: TRUE\n")

# ============================================================
# 5. Load alternative-metric DDRTree model
# ============================================================

cds <- readRDS(model_path)

model_ids <- rownames(
  pData(cds)
)

if (is.null(model_ids)) {
  stop(
    "The CellDataSet does not contain observation IDs."
  )
}

model_ids <- as.character(model_ids)
model_id_key <- clean_id(model_ids)

if (anyDuplicated(model_id_key)) {
  stop(
    "Duplicated IDs were detected in the DDRTree model."
  )
}

cat(
  "Model observations:",
  length(model_ids),
  "\n"
)

cat(
  "Reduced dimensions:",
  nrow(reducedDimS(cds)),
  "\n"
)

# ============================================================
# 6. Load original clinical phenotype labels
# ============================================================

phenotype_data <- fread(
  phenotype_path,
  data.table = FALSE
)

id_candidates <- c(
  "id",
  "ID",
  "id_key",
  "original_id"
)

phenotype_candidates <- c(
  "clinical_cluster",
  "clinical_phenotype",
  "phenotype",
  "Phenotype",
  "cluster",
  "Cluster"
)

available_id_columns <- id_candidates[
  id_candidates %in% colnames(phenotype_data)
]

available_phenotype_columns <- phenotype_candidates[
  phenotype_candidates %in% colnames(phenotype_data)
]

if (length(available_id_columns) == 0L) {
  stop(
    "No ID column was found in the phenotype file.\n",
    "Available columns: ",
    paste(colnames(phenotype_data), collapse = ", ")
  )
}

if (length(available_phenotype_columns) == 0L) {
  stop(
    "No phenotype column was found in the phenotype file.\n",
    "Available columns: ",
    paste(colnames(phenotype_data), collapse = ", ")
  )
}

phenotype_id_column <- available_id_columns[1L]
phenotype_label_column <-
  available_phenotype_columns[1L]

cat(
  "Phenotype ID column:",
  phenotype_id_column,
  "\n"
)

cat(
  "Phenotype label column:",
  phenotype_label_column,
  "\n"
)

phenotype_data$id_key <- clean_id(
  phenotype_data[[phenotype_id_column]]
)

phenotype_data$clinical_phenotype <- as.character(
  phenotype_data[[phenotype_label_column]]
)

phenotype_data$clinical_phenotype[
  phenotype_data$clinical_phenotype == "EHH"
] <- "EHHR"

phenotype_data <- phenotype_data[
  !duplicated(phenotype_data$id_key),
  c(
    "id_key",
    "clinical_phenotype"
  ),
  drop = FALSE
]

phenotype_match <- match(
  model_id_key,
  phenotype_data$id_key
)

pData(cds)$id_key <- model_id_key

pData(cds)$clinical_phenotype <-
  phenotype_data$clinical_phenotype[
    phenotype_match
  ]

cat(
  "Matched phenotype labels:",
  sum(!is.na(pData(cds)$clinical_phenotype)),
  "\n"
)

cat(
  "Unmatched phenotype labels:",
  sum(is.na(pData(cds)$clinical_phenotype)),
  "\n"
)

# ============================================================
# 7. Run initial orderCells
# ============================================================

cat("\nRunning initial orderCells()...\n")

cds_initial <- monocle::orderCells(cds)

cat("Initial orderCells() completed.\n")

saveRDS(
  cds_initial,
  file.path(
    output_dir,
    "new_8metrics_DDRTree_ordered_initial.rds"
  )
)

initial_metadata <- pData(cds_initial)

initial_state <- as.character(
  initial_metadata$State
)

clinical_phenotype <- as.character(
  initial_metadata$clinical_phenotype
)

cat("\nInitial State counts:\n")
print(
  table(
    initial_state,
    useNA = "ifany"
  )
)

cat("\nInitial State by clinical phenotype:\n")
print(
  table(
    State = initial_state,
    Phenotype = clinical_phenotype,
    useNA = "ifany"
  )
)

# ============================================================
# 8. Select root State using SE participants
# ============================================================

se_rows <- !is.na(clinical_phenotype) &
  clinical_phenotype == "SE"

if (!any(se_rows)) {
  stop(
    "No SE participants were found. Root State cannot be selected."
  )
}

se_state_counts <- sort(
  table(initial_state[se_rows]),
  decreasing = TRUE
)

root_state <- as.numeric(
  names(se_state_counts)[1L]
)

cat(
  "\nSelected root State:",
  root_state,
  "\n"
)

cat(
  "Number of SE participants in root State:",
  as.integer(se_state_counts[1L]),
  "\n"
)

root_selection_table <- data.frame(
  State = names(se_state_counts),
  n_SE = as.integer(se_state_counts),
  selected_as_root =
    names(se_state_counts) == as.character(root_state),
  stringsAsFactors = FALSE
)

fwrite(
  root_selection_table,
  file.path(
    output_dir,
    "new_8metrics_root_State_selection.csv"
  )
)

# ============================================================
# 9. Run root-aligned orderCells
# ============================================================

cat("\nRunning root-aligned orderCells()...\n")

cds_ordered <- monocle::orderCells(
  cds_initial,
  root_state = root_state
)

cat("Root-aligned orderCells() completed.\n")

saveRDS(
  cds_ordered,
  file.path(
    output_dir,
    "new_8metrics_DDRTree_ordered_SE_root.rds"
  )
)

# ============================================================
# 10. Extract patient-level results
# ============================================================

ordered_metadata <- pData(cds_ordered)
ordered_coordinates <- reducedDimS(cds_ordered)

if (nrow(ordered_coordinates) < 2L) {
  stop(
    "The ordered DDRTree model has fewer than two dimensions."
  )
}

ordered_results <- data.frame(
  id = rownames(ordered_metadata),
  id_key = clean_id(
    rownames(ordered_metadata)
  ),
  DDR_dim1 = as.numeric(
    ordered_coordinates[1L, ]
  ),
  DDR_dim2 = as.numeric(
    ordered_coordinates[2L, ]
  ),
  Pseudotime = as.numeric(
    ordered_metadata$Pseudotime
  ),
  State = as.character(
    ordered_metadata$State
  ),
  clinical_phenotype = as.character(
    ordered_metadata$clinical_phenotype
  ),
  stringsAsFactors = FALSE
)

if (nrow(ordered_results) != length(model_ids)) {
  stop(
    "The number of ordered results differs from the model size."
  )
}

if (anyDuplicated(ordered_results$id_key)) {
  stop(
    "Duplicated patient IDs were detected in ordered results."
  )
}

fwrite(
  ordered_results,
  file.path(
    output_dir,
    "new_8metrics_DDRTree_ordered_patient_results_7671.csv"
  )
)

# ============================================================
# 11. State and phenotype summaries
# ============================================================

state_counts <- as.data.frame(
  table(
    State = ordered_results$State
  ),
  stringsAsFactors = FALSE
)

colnames(state_counts)[2L] <- "n"

fwrite(
  state_counts,
  file.path(
    output_dir,
    "new_8metrics_State_counts.csv"
  )
)

state_by_phenotype_counts <- as.data.frame(
  table(
    State = ordered_results$State,
    Phenotype = ordered_results$clinical_phenotype
  ),
  stringsAsFactors = FALSE
)

colnames(state_by_phenotype_counts)[3L] <- "n"

fwrite(
  state_by_phenotype_counts,
  file.path(
    output_dir,
    "new_8metrics_State_by_phenotype_counts.csv"
  )
)

state_by_phenotype_percent <- prop.table(
  table(
    State = ordered_results$State,
    Phenotype = ordered_results$clinical_phenotype
  ),
  margin = 1L
) * 100

state_by_phenotype_percent <- as.data.frame(
  state_by_phenotype_percent,
  stringsAsFactors = FALSE
)

colnames(state_by_phenotype_percent)[3L] <-
  "percent_within_State"

fwrite(
  state_by_phenotype_percent,
  file.path(
    output_dir,
    "new_8metrics_State_by_phenotype_row_percent.csv"
  )
)

ordered_results_dt <- as.data.table(
  ordered_results
)

state_pseudotime_summary <- ordered_results_dt[
  !is.na(Pseudotime),
  .(
    n = .N,
    pseudotime_min = min(Pseudotime),
    pseudotime_q25 = quantile(Pseudotime, 0.25),
    pseudotime_median = median(Pseudotime),
    pseudotime_mean = mean(Pseudotime),
    pseudotime_q75 = quantile(Pseudotime, 0.75),
    pseudotime_max = max(Pseudotime)
  ),
  by = State
]

fwrite(
  state_pseudotime_summary,
  file.path(
    output_dir,
    "new_8metrics_State_pseudotime_summary.csv"
  )
)

phenotype_pseudotime_summary <- ordered_results_dt[
  !is.na(Pseudotime) &
    !is.na(clinical_phenotype),
  .(
    n = .N,
    pseudotime_min = min(Pseudotime),
    pseudotime_q25 = quantile(Pseudotime, 0.25),
    pseudotime_median = median(Pseudotime),
    pseudotime_mean = mean(Pseudotime),
    pseudotime_q75 = quantile(Pseudotime, 0.75),
    pseudotime_max = max(Pseudotime)
  ),
  by = clinical_phenotype
]

fwrite(
  phenotype_pseudotime_summary,
  file.path(
    output_dir,
    "new_8metrics_phenotype_pseudotime_summary.csv"
  )
)

# ============================================================
# 12. Raw metric summaries by State
# ============================================================

alternative_metrics <- c(
  "a70_to_180",
  "GRADE",
  "SD",
  "LBGI",
  "hypo_index",
  "GRADE_eugly",
  "CV",
  "GVP"
)

if (file.exists(raw_metric_path)) {
  raw_metrics <- fread(
    raw_metric_path,
    data.table = FALSE
  )

  raw_id_candidates <- c(
    "id",
    "ID",
    "id_key",
    "original_id"
  )

  available_raw_id_columns <- raw_id_candidates[
    raw_id_candidates %in% colnames(raw_metrics)
  ]

  if (length(available_raw_id_columns) > 0L) {
    raw_id_column <- available_raw_id_columns[1L]

    raw_metrics$id_key <- clean_id(
      raw_metrics[[raw_id_column]]
    )

    raw_metrics <- raw_metrics[
      !duplicated(raw_metrics$id_key),
      ,
      drop = FALSE
    ]

    patient_metric_data <- merge(
      ordered_results[
        ,
        c(
          "id_key",
          "State",
          "Pseudotime",
          "clinical_phenotype"
        ),
        drop = FALSE
      ],
      raw_metrics,
      by = "id_key",
      all.x = TRUE,
      sort = FALSE
    )

    fwrite(
      patient_metric_data,
      file.path(
        output_dir,
        "new_8metrics_State_raw_metric_patient_data.csv"
      )
    )

    available_metrics <- alternative_metrics[
      alternative_metrics %in%
        colnames(patient_metric_data)
    ]

    if (length(available_metrics) > 0L) {
      metric_long <- melt(
        as.data.table(patient_metric_data),
        id.vars = c(
          "id_key",
          "State",
          "Pseudotime",
          "clinical_phenotype"
        ),
        measure.vars = available_metrics,
        variable.name = "metric",
        value.name = "raw_value"
      )

      metric_long[, raw_value := as.numeric(raw_value)]

      state_metric_summary <- metric_long[
        !is.na(raw_value),
        .(
          n = .N,
          minimum = min(raw_value),
          q25 = quantile(raw_value, 0.25),
          median = median(raw_value),
          mean = mean(raw_value),
          q75 = quantile(raw_value, 0.75),
          maximum = max(raw_value),
          sd = sd(raw_value)
        ),
        by = .(
          State,
          metric
        )
      ]

      fwrite(
        state_metric_summary,
        file.path(
          output_dir,
          "new_8metrics_State_raw_metric_summary.csv"
        )
      )

      phenotype_metric_summary <- metric_long[
        !is.na(raw_value) &
          !is.na(clinical_phenotype),
        .(
          n = .N,
          minimum = min(raw_value),
          q25 = quantile(raw_value, 0.25),
          median = median(raw_value),
          mean = mean(raw_value),
          q75 = quantile(raw_value, 0.75),
          maximum = max(raw_value),
          sd = sd(raw_value)
        ),
        by = .(
          clinical_phenotype,
          metric
        )
      ]

      fwrite(
        phenotype_metric_summary,
        file.path(
          output_dir,
          "new_8metrics_phenotype_raw_metric_summary.csv"
        )
      )
    }
  } else {
    warning(
      "Raw metric table was found, but no ID column was identified."
    )
  }
} else {
  warning(
    "Raw metric file was not found: ",
    raw_metric_path
  )
}

# ============================================================
# 13. Plot settings
# ============================================================

phenotype_levels <- c(
  "SE",
  "EHHR",
  "MH",
  "HHV",
  "HLV"
)

phenotype_colors <- CGM_PHENOTYPE

ordered_results$clinical_phenotype <- factor(
  ordered_results$clinical_phenotype,
  levels = phenotype_levels
)

plot_ordering_summary <- function() {
  old_par <- par(
    mfrow = c(1L, 3L),
    mar = c(4.5, 4.5, 3.5, 1.2),
    oma = c(0, 0, 2.5, 0)
  )

  on.exit(
    par(old_par),
    add = TRUE
  )

  pseudotime_values <- ordered_results$Pseudotime

  pseudotime_min <- min(
    pseudotime_values,
    na.rm = TRUE
  )

  pseudotime_max <- max(
    pseudotime_values,
    na.rm = TRUE
  )

  if (pseudotime_max > pseudotime_min) {
    pseudotime_scaled <- (
      pseudotime_values - pseudotime_min
    ) / (
      pseudotime_max - pseudotime_min
    )
  } else {
    pseudotime_scaled <- rep(
      0,
      length(pseudotime_values)
    )
  }

  pseudotime_palette <- hcl.colors(
    100L,
    palette = "Viridis"
  )

  pseudotime_color_index <- floor(
    pseudotime_scaled * 99
  ) + 1L

  pseudotime_color_index <- pmax(
    1L,
    pmin(
      100L,
      pseudotime_color_index
    )
  )

  cgm_base_plot(
    ordered_results$DDR_dim1,
    ordered_results$DDR_dim2,
    pch = 16,
    cex = 0.35,
    col = pseudotime_palette[
      pseudotime_color_index
    ],
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = "Root-aligned pseudotime"
  )

  state_factor <- factor(
    ordered_results$State
  )

  state_colors <- hcl.colors(
    nlevels(state_factor),
    palette = "Dark 3"
  )

  cgm_base_plot(
    ordered_results$DDR_dim1,
    ordered_results$DDR_dim2,
    pch = 16,
    cex = 0.35,
    col = state_colors[
      as.integer(state_factor)
    ],
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = paste0(
      "Monocle State (n=",
      nlevels(state_factor),
      ")"
    )
  )

  cgm_base_legend(
    "bottomleft",
    legend = levels(state_factor),
    col = state_colors,
    pch = 16,
    cex = 0.65,
    bty = "n",
    title = "State"
  )

  patient_phenotypes <- as.character(
    ordered_results$clinical_phenotype
  )

  patient_colors <- phenotype_colors[
    patient_phenotypes
  ]

  patient_colors[
    is.na(patient_colors)
  ] <- "#BDBDBD"

  cgm_base_plot(
    ordered_results$DDR_dim1,
    ordered_results$DDR_dim2,
    pch = 16,
    cex = 0.35,
    col = patient_colors,
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = "Original clinical phenotypes"
  )

  cgm_base_legend(
    "bottomleft",
    legend = phenotype_levels,
    col = phenotype_colors[
      phenotype_levels
    ],
    pch = 16,
    cex = 0.65,
    bty = "n"
  )

  cgm_base_mtext(
    "Alternative 8-metric DDRTree ordering",
    outer = TRUE,
    font = 2,
    cex = 1.3
  )
}

# ============================================================
# 14. Save figures
# ============================================================

cgm_pdf(
  file = file.path(
    figure_dir,
    "new_8metrics_DDRTree_ordered_summary.pdf"
  ),
  width = 15,
  height = 5
)

plot_ordering_summary()
dev.off()

cgm_png(
  filename = file.path(
    figure_dir,
    "new_8metrics_DDRTree_ordered_summary.png"
  ),
  width = 4500,
  height = 1500,
  res = 300
)

plot_ordering_summary()
dev.off()

cgm_tiff(
  filename = file.path(
    figure_dir,
    "new_8metrics_DDRTree_ordered_summary.tiff"
  ),
  width = 15,
  height = 5,
  units = "in",
  res = 600,
  compression = "lzw"
)

plot_ordering_summary()
dev.off()

# Display on an interactive R device, if available
if (interactive()) {
  plot_ordering_summary()
}

# ============================================================
# 15. Final validation
# ============================================================

validation_summary <- data.frame(
  n_rows = nrow(ordered_results),
  n_unique_ids = length(
    unique(ordered_results$id_key)
  ),
  n_states = length(
    unique(ordered_results$State)
  ),
  root_state = root_state,
  missing_pseudotime = sum(
    is.na(ordered_results$Pseudotime)
  ),
  missing_state = sum(
    is.na(ordered_results$State)
  ),
  missing_phenotype = sum(
    is.na(ordered_results$clinical_phenotype)
  ),
  pseudotime_min = min(
    ordered_results$Pseudotime,
    na.rm = TRUE
  ),
  pseudotime_max = max(
    ordered_results$Pseudotime,
    na.rm = TRUE
  ),
  stringsAsFactors = FALSE
)

fwrite(
  validation_summary,
  file.path(
    output_dir,
    "new_8metrics_ordering_validation_summary.csv"
  )
)

cat("\nValidation summary:\n")
print(validation_summary)

cat("\nState pseudotime summary:\n")
print(state_pseudotime_summary)

cat("\nPhenotype pseudotime summary:\n")
print(phenotype_pseudotime_summary)

cat("\nSaved output directory:\n")
cat(output_dir, "\n")

cat("\nCompleted successfully.\n")
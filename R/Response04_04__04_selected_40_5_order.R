# Used by manuscript/response entries: Response04_04
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_04__04_selected_40_5_order.R
# 원본: Code_availability/R/reviewer_4_3_newmetrics_order_40_5.R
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
# 1. Paths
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
  "parameter_grid",
  "models",
  "ncenter_040_gamma_5.rds"
)

phenotype_path <- file.path(
  project_dir,
  "ddrtree_inputs",
  "revision_4_7_8",
  "tables",
  "alternative_embedding_coordinates_common_7671.csv"
)

output_dir <- file.path(
  analysis_dir,
  "selected_ncenter40_gamma5"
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

if (!file.exists(model_path)) {
  stop(
    "Selected DDRTree model not found: ",
    model_path
  )
}

if (!file.exists(phenotype_path)) {
  stop(
    "Phenotype file not found: ",
    phenotype_path
  )
}

# ============================================================
# 2. Utility functions
# ============================================================

clean_id <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.0+$", "", x)
}

find_first_column <- function(
  column_names,
  candidates,
  description
) {
  detected <- candidates[
    candidates %in% column_names
  ]

  if (length(detected) == 0L) {
    stop(
      "Could not identify ",
      description,
      ". Available columns: ",
      paste(column_names, collapse = ", ")
    )
  }

  detected[1L]
}

# ============================================================
# 3. igraph graph.dfs compatibility patch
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

  was_locked <- bindingIsLocked(
    binding_name,
    target_environment
  )

  if (was_locked) {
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

  if (was_locked) {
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
    "Could not patch graph.dfs used by Monocle."
  )
}

# ============================================================
# 4. Safe project2MST nei() compatibility patch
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

body(patched_project2MST) <- patched_project2MST_body

environment(patched_project2MST) <-
  environment(original_project2MST)

patched_body_text <- paste(
  deparse(
    body(patched_project2MST),
    width.cutoff = 500L
  ),
  collapse = "\n"
)

if (
  grepl(
    "(^|[^[:alnum:]_.])nei[[:space:]]*\\(",
    patched_body_text,
    perl = TRUE
  )
) {
  stop(
    "An old nei() call remains in project2MST."
  )
}

if (
  !grepl(
    "\\.nei[[:space:]]*\\(",
    patched_body_text,
    perl = TRUE
  )
) {
  stop(
    "The .nei() replacement was not found."
  )
}

project2mst_was_locked <- bindingIsLocked(
  "project2MST",
  monocle_namespace
)

if (project2mst_was_locked) {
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

if (project2mst_was_locked) {
  lockBinding(
    "project2MST",
    monocle_namespace
  )
}

cat("project2MST nei patch applied: TRUE\n")

# ============================================================
# 5. Load selected 40/5 model
# ============================================================

cds <- readRDS(
  model_path
)

model_ids <- as.character(
  rownames(pData(cds))
)

model_id_key <- clean_id(
  model_ids
)

if (anyDuplicated(model_id_key)) {
  stop(
    "Duplicated model IDs were detected."
  )
}

cat(
  "Selected model:",
  model_path,
  "\n"
)

cat(
  "Observations:",
  length(model_ids),
  "\n"
)

cat(
  "Features:",
  nrow(exprs(cds)),
  "\n"
)

cat(
  "Reduced dimensions:",
  nrow(reducedDimS(cds)),
  "\n"
)

# ============================================================
# 6. Load original clinical phenotypes
# ============================================================

phenotype_data <- fread(
  phenotype_path,
  data.table = FALSE
)

phenotype_id_column <- find_first_column(
  colnames(phenotype_data),
  c(
    "id_key",
    "id",
    "ID",
    "original_id"
  ),
  "phenotype ID column"
)

phenotype_label_column <- find_first_column(
  colnames(phenotype_data),
  c(
    "clinical_cluster",
    "clinical_phenotype",
    "phenotype",
    "Phenotype",
    "cluster",
    "Cluster"
  ),
  "clinical phenotype column"
)

phenotype_data$id_key <- clean_id(
  phenotype_data[[phenotype_id_column]]
)

phenotype_data$clinical_phenotype <-
  as.character(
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
# 7. Initial orderCells
# ============================================================

cat("\nRunning initial orderCells()...\n")

cds_initial <- monocle::orderCells(
  cds
)

cat("Initial orderCells() completed.\n")

saveRDS(
  cds_initial,
  file.path(
    output_dir,
    "alternative_40_5_ordered_initial.rds"
  )
)

initial_metadata <- pData(
  cds_initial
)

initial_state <- as.character(
  initial_metadata$State
)

initial_phenotype <- as.character(
  initial_metadata$clinical_phenotype
)

cat("\nInitial State counts:\n")

print(
  table(
    initial_state,
    useNA = "ifany"
  )
)

cat("\nInitial State by phenotype:\n")

print(
  table(
    State = initial_state,
    Phenotype = initial_phenotype,
    useNA = "ifany"
  )
)

# ============================================================
# 8. Select root State using SE
# ============================================================

se_rows <- !is.na(initial_phenotype) &
  initial_phenotype == "SE"

if (!any(se_rows)) {
  stop(
    "No SE participants were available for root selection."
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
  "SE participants in selected root State:",
  as.integer(se_state_counts[1L]),
  "\n"
)

root_selection <- data.frame(
  State = names(se_state_counts),
  n_SE = as.integer(se_state_counts),
  selected_root =
    names(se_state_counts) ==
      as.character(root_state),
  stringsAsFactors = FALSE
)

fwrite(
  root_selection,
  file.path(
    output_dir,
    "alternative_40_5_root_State_selection.csv"
  )
)

# ============================================================
# 9. Root-aligned orderCells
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
    "alternative_40_5_ordered_SE_root.rds"
  )
)

# ============================================================
# 10. Extract coordinates and ordering results
# ============================================================

ordered_metadata <- pData(
  cds_ordered
)

ordered_coordinates <- reducedDimS(
  cds_ordered
)

patient_results <- data.frame(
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

fwrite(
  patient_results,
  file.path(
    output_dir,
    "alternative_40_5_ordered_patient_results_7671.csv"
  )
)

# ============================================================
# 11. Topology summary
# ============================================================

principal_tree <- minSpanningTree(
  cds_ordered
)

principal_degrees <- igraph::degree(
  principal_tree,
  mode = "all"
)

number_of_nodes <- igraph::vcount(
  principal_tree
)

number_of_edges <- igraph::ecount(
  principal_tree
)

number_of_tips <- sum(
  principal_degrees == 1L
)

number_of_branch_points <- sum(
  principal_degrees >= 3L
)

maximum_degree <- max(
  principal_degrees
)

topology_summary <- data.frame(
  model = "Alternative 8 metrics, ncenter=40, gamma=5",
  n_observations = nrow(patient_results),
  n_principal_nodes = number_of_nodes,
  n_tree_edges = number_of_edges,
  n_tips = number_of_tips,
  n_branch_points = number_of_branch_points,
  maximum_degree = maximum_degree,
  n_states = length(
    unique(patient_results$State)
  ),
  root_state = root_state,
  pseudotime_min = min(
    patient_results$Pseudotime,
    na.rm = TRUE
  ),
  pseudotime_max = max(
    patient_results$Pseudotime,
    na.rm = TRUE
  ),
  stringsAsFactors = FALSE
)

fwrite(
  topology_summary,
  file.path(
    output_dir,
    "alternative_40_5_topology_summary.csv"
  )
)

cat("\nTopology summary:\n")
print(topology_summary)

# ============================================================
# 12. State summaries
# ============================================================

patient_results_dt <- as.data.table(
  patient_results
)

state_summary <- patient_results_dt[
  ,
  .(
    n = .N,
    pseudotime_min = min(
      Pseudotime,
      na.rm = TRUE
    ),
    pseudotime_q25 = quantile(
      Pseudotime,
      0.25,
      na.rm = TRUE
    ),
    pseudotime_median = median(
      Pseudotime,
      na.rm = TRUE
    ),
    pseudotime_mean = mean(
      Pseudotime,
      na.rm = TRUE
    ),
    pseudotime_q75 = quantile(
      Pseudotime,
      0.75,
      na.rm = TRUE
    ),
    pseudotime_max = max(
      Pseudotime,
      na.rm = TRUE
    )
  ),
  by = State
]

fwrite(
  state_summary,
  file.path(
    output_dir,
    "alternative_40_5_State_pseudotime_summary.csv"
  )
)

state_phenotype_counts <- as.data.frame(
  table(
    State = patient_results$State,
    Phenotype =
      patient_results$clinical_phenotype
  ),
  stringsAsFactors = FALSE
)

colnames(
  state_phenotype_counts
)[3L] <- "n"

fwrite(
  state_phenotype_counts,
  file.path(
    output_dir,
    "alternative_40_5_State_by_phenotype_counts.csv"
  )
)

state_phenotype_percent <- prop.table(
  table(
    State = patient_results$State,
    Phenotype =
      patient_results$clinical_phenotype
  ),
  margin = 1L
) * 100

state_phenotype_percent <- as.data.frame(
  state_phenotype_percent,
  stringsAsFactors = FALSE
)

colnames(
  state_phenotype_percent
)[3L] <- "percent_within_State"

fwrite(
  state_phenotype_percent,
  file.path(
    output_dir,
    "alternative_40_5_State_by_phenotype_percent.csv"
  )
)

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

plot_summary <- function() {
  old_par <- par(
    mfrow = c(1L, 3L),
    mar = c(4.5, 4.5, 3.7, 1),
    oma = c(0, 0, 2.5, 0)
  )

  on.exit(
    par(old_par),
    add = TRUE
  )

  pseudotime <- patient_results$Pseudotime

  pseudotime_scaled <- (
    pseudotime -
      min(pseudotime, na.rm = TRUE)
  ) / (
    max(pseudotime, na.rm = TRUE) -
      min(pseudotime, na.rm = TRUE)
  )

  pseudotime_palette <- hcl.colors(
    256L,
    palette = "Viridis"
  )

  pseudotime_index <- floor(
    pseudotime_scaled * 255
  ) + 1L

  pseudotime_index <- pmax(
    1L,
    pmin(
      256L,
      pseudotime_index
    )
  )

  cgm_base_plot(
    patient_results$DDR_dim1,
    patient_results$DDR_dim2,
    pch = 16,
    cex = 0.3,
    col = pseudotime_palette[
      pseudotime_index
    ],
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = "Pseudotime"
  )

  state_factor <- factor(
    patient_results$State
  )

  state_colors <- hcl.colors(
    nlevels(state_factor),
    palette = "Dark 3"
  )

  cgm_base_plot(
    patient_results$DDR_dim1,
    patient_results$DDR_dim2,
    pch = 16,
    cex = 0.3,
    col = state_colors[
      as.integer(state_factor)
    ],
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = paste0(
      "State (n=",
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

  phenotype_values <- as.character(
    patient_results$clinical_phenotype
  )

  phenotype_point_colors <- phenotype_colors[
    phenotype_values
  ]

  phenotype_point_colors[
    is.na(phenotype_point_colors)
  ] <- "#BDBDBD"

  cgm_base_plot(
    patient_results$DDR_dim1,
    patient_results$DDR_dim2,
    pch = 16,
    cex = 0.3,
    col = phenotype_point_colors,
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
    "Alternative 8-metric DDRTree: ncenter=40, gamma=5",
    outer = TRUE,
    font = 2,
    cex = 1.3
  )
}

# ============================================================
# 14. Save plots
# ============================================================

cgm_pdf(
  file.path(
    figure_dir,
    "alternative_40_5_ordering_summary.pdf"
  ),
  width = 15,
  height = 5
)

plot_summary()
dev.off()

cgm_png(
  file.path(
    figure_dir,
    "alternative_40_5_ordering_summary.png"
  ),
  width = 4500,
  height = 1500,
  res = 300
)

plot_summary()
dev.off()

cgm_tiff(
  file.path(
    figure_dir,
    "alternative_40_5_ordering_summary.tiff"
  ),
  width = 15,
  height = 5,
  units = "in",
  res = 600,
  compression = "lzw"
)

plot_summary()
dev.off()

# ============================================================
# 15. Validation
# ============================================================

validation_summary <- data.frame(
  n_rows = nrow(patient_results),
  n_unique_ids = length(
    unique(patient_results$id_key)
  ),
  missing_pseudotime = sum(
    is.na(patient_results$Pseudotime)
  ),
  missing_state = sum(
    is.na(patient_results$State)
  ),
  missing_phenotype = sum(
    is.na(patient_results$clinical_phenotype)
  ),
  n_states = length(
    unique(patient_results$State)
  ),
  n_tips = number_of_tips,
  n_branch_points = number_of_branch_points,
  root_state = root_state,
  stringsAsFactors = FALSE
)

fwrite(
  validation_summary,
  file.path(
    output_dir,
    "alternative_40_5_validation_summary.csv"
  )
)

cat("\nValidation summary:\n")
print(validation_summary)

cat("\nState summary:\n")
print(state_summary)

cat("\nSaved output directory:\n")
cat(output_dir, "\n")

cat("\nCompleted successfully.\n")

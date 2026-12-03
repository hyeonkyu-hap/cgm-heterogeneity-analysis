# Used by manuscript/response entries: Response04_03
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# 편집 위치: Response04_03__04_ILR_order.R
# 원본: Code_availability/R/ddrtree_ILR_step3_ordercells.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# ============================================================
# TIR-ablation sensitivity analysis: Step 3
#
# Compare:
#   Canonical 8-feature DDRTree
#   vs
#   7-feature DDRTree without TIR
#
# Analyses:
# - Root-aligned orderCells()
# - Pseudotime concordance
# - State contingency
# - Principal-tree topology
# - Validation figures
# ============================================================


# ============================================================
# 01) Libraries
# ============================================================

suppressPackageStartupMessages({
  library(monocle)
  library(igraph)
  library(data.table)
})

cat("R:", as.character(getRversion()), "\n")
cat("monocle:", as.character(packageVersion("monocle")), "\n")
cat("igraph:", as.character(packageVersion("igraph")), "\n")


# ============================================================
# 02) Paths
# ============================================================

PROJECT_DIR <- "/CGM_PROJECT/results_ref_query_pipeline_v2"

ANALYSIS_DIR <- file.path(
  PROJECT_DIR,
  "reviewer_4_3_compositional_sensitivity",
    "ILR_7feature_DDRTree"
)

MODEL_PATH <- file.path(
  ANALYSIS_DIR,
  "models",
  "DDRTree_2D_7features_ILR_seed1234.rds"
)

CANONICAL_PATH <- file.path(
  PROJECT_DIR,
  "ddrtree_inputs",
  "ddrtree_output.csv"
)

OUTPUT_DIR <- file.path(
  ANALYSIS_DIR,
  "step3_ordering"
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

if (!file.exists(MODEL_PATH)) {
  stop(
    paste(
      "ILR model not found:",
      MODEL_PATH
    )
  )
}

if (!file.exists(CANONICAL_PATH)) {
  stop(
    paste(
      "Canonical output not found:",
      CANONICAL_PATH
    )
  )
}


# ============================================================
# 03) Helpers
# ============================================================

normalize_id <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.0+$", "", x)
}

normalize_01 <- function(x) {
  x <- as.numeric(x)

  minimum <- min(
    x,
    na.rm = TRUE
  )

  maximum <- max(
    x,
    na.rm = TRUE
  )

  if (
    !is.finite(minimum) ||
    !is.finite(maximum) ||
    maximum == minimum
  ) {
    return(
      rep(
        NA_real_,
        length(x)
      )
    )
  }

  (x - minimum) / (maximum - minimum)
}

replace_binding <- function(
  environment,
  binding_name,
  replacement
) {
  if (
    !exists(
      binding_name,
      envir = environment,
      inherits = FALSE
    )
  ) {
    return(FALSE)
  }

  was_locked <- bindingIsLocked(
    binding_name,
    environment
  )

  if (was_locked) {
    unlockBinding(
      binding_name,
      environment
    )
  }

  assign(
    binding_name,
    replacement,
    envir = environment
  )

  if (was_locked) {
    lockBinding(
      binding_name,
      environment
    )
  }

  TRUE
}

replace_symbol <- function(
  expression,
  old_symbol,
  new_symbol
) {
  if (is.symbol(expression)) {
    if (
      identical(
        as.character(expression),
        old_symbol
      )
    ) {
      return(
        as.name(new_symbol)
      )
    }

    return(expression)
  }

  if (is.call(expression)) {
    return(
      as.call(
        lapply(
          as.list(expression),
          replace_symbol,
          old_symbol = old_symbol,
          new_symbol = new_symbol
        )
      )
    )
  }

  if (is.pairlist(expression)) {
    return(
      as.pairlist(
        lapply(
          as.list(expression),
          replace_symbol,
          old_symbol = old_symbol,
          new_symbol = new_symbol
        )
      )
    )
  }

  expression
}


# ============================================================
# 04) Monocle 2 / igraph compatibility patch
# ============================================================

graph_dfs_compat <- function(
  graph,
  root,
  neimode = c(
    "out",
    "in",
    "all",
    "total"
  ),
  unreachable = TRUE,
  order = TRUE,
  order.out = FALSE,
  father = FALSE,
  dist = FALSE,
  in.callback = NULL,
  out.callback = NULL,
  extra = NULL,
  rho = parent.frame(),
  ...
) {
  neimode <- match.arg(
    neimode
  )

  if (neimode == "total") {
    neimode <- "all"
  }

  result <- igraph::dfs(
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

  if (father) {
    result$father <- result$parent
  }

  result
}

igraph_namespace <- asNamespace(
  "igraph"
)

monocle_namespace <- asNamespace(
  "monocle"
)

monocle_imports <- parent.env(
  monocle_namespace
)

replace_binding(
  igraph_namespace,
  "graph.dfs",
  graph_dfs_compat
)

patched_graph_dfs <- replace_binding(
  monocle_imports,
  "graph.dfs",
  graph_dfs_compat
)

original_project2MST <- get(
  "project2MST",
  envir = monocle_namespace,
  inherits = FALSE
)

patched_project2MST <- original_project2MST

body(patched_project2MST) <- replace_symbol(
  body(original_project2MST),
  old_symbol = "nei",
  new_symbol = ".nei"
)

environment(
  patched_project2MST
) <- monocle_namespace

patched_project2MST_status <- replace_binding(
  monocle_namespace,
  "project2MST",
  patched_project2MST
)

if (
  !patched_graph_dfs ||
  !patched_project2MST_status
) {
  stop(
    "Monocle compatibility patch failed."
  )
}

cat(
  "\nMonocle compatibility patch completed.\n"
)


# ============================================================
# 05) Load canonical 8-feature result
# ============================================================

canonical <- fread(
  CANONICAL_PATH
)

required_canonical_columns <- c(
  "id",
  "DDR_dim1",
  "DDR_dim2",
  "Pseudotime",
  "State"
)

missing_canonical_columns <- setdiff(
  required_canonical_columns,
  colnames(canonical)
)

if (
  length(
    missing_canonical_columns
  ) > 0
) {
  stop(
    paste(
      "Canonical output missing columns:",
      paste(
        missing_canonical_columns,
        collapse = ", "
      )
    )
  )
}

canonical[
  ,
  id := normalize_id(id)
]

canonical_ids <- canonical$id

root_anchor_ids <- canonical[
  State == 2,
  id
]

cat(
  "\nCanonical observations:",
  nrow(canonical),
  "\n"
)

cat(
  "Canonical States:",
  uniqueN(canonical$State),
  "\n"
)

cat(
  "Canonical root anchors:",
  length(root_anchor_ids),
  "\n"
)


# ============================================================
# 06) Load 7-feature model
# ============================================================

cds_7 <- readRDS(
  MODEL_PATH
)

model_pd <- pData(
  cds_7
)

if (
  "id"
  %in%
  colnames(model_pd)
) {
  model_ids <- normalize_id(
    model_pd$id
  )
} else {
  model_ids <- normalize_id(
    colnames(
      reducedDimS(cds_7)
    )
  )
}

if (
  length(model_ids)
  != ncol(reducedDimS(cds_7))
) {
  stop(
    "Model IDs do not match DDRTree coordinates."
  )
}

if (
  anyDuplicated(model_ids) > 0
) {
  stop(
    "Duplicated IDs detected in the 7-feature model."
  )
}

cat(
  "\n7-feature model observations:",
  length(model_ids),
  "\n"
)

cat(
  "Canonical IDs matched:",
  sum(
    model_ids
    %in%
    canonical_ids
  ),
  "\n"
)


# ============================================================
# 07) Initial orderCells() for State generation
# ============================================================

cat(
  "\nRunning initial orderCells()...\n"
)

cds_7 <- orderCells(
  cds_7
)

initial_state <- pData(
  cds_7
)$State

root_overlap <- data.table(
  State = initial_state,
  root_anchor = (
    model_ids
    %in%
    root_anchor_ids
  )
)[
  ,
  .(
    state_n = .N,
    root_anchor_n = sum(
      root_anchor
    ),
    root_anchor_fraction_within_state = mean(
      root_anchor
    )
  ),
  by = State
]

total_matched_root_anchors <- sum(
  model_ids
  %in%
  root_anchor_ids
)

root_overlap[
  ,
  root_anchor_recovery :=
    root_anchor_n /
    total_matched_root_anchors
]

setorder(
  root_overlap,
  -root_anchor_n,
  -root_anchor_fraction_within_state
)

cat(
  "\nRoot-anchor overlap by 7-feature State:\n"
)

print(
  root_overlap
)

selected_root_state <- root_overlap$State[1]

cat(
  "\nSelected 7-feature root State:",
  selected_root_state,
  "\n"
)


# ============================================================
# 08) Root-aligned orderCells()
# ============================================================

cat(
  "\nRunning root-aligned orderCells()...\n"
)

cds_7 <- orderCells(
  cds_7,
  root_state = selected_root_state
)

final_pd <- pData(
  cds_7
)

coordinates_7 <- t(
  reducedDimS(
    cds_7
  )
)

ordering_7_all <- data.table(
  id = model_ids,
  DDR_dim1_7feature =
    coordinates_7[, 1],
  DDR_dim2_7feature =
    coordinates_7[, 2],
  Pseudotime_7feature =
    final_pd$Pseudotime,
  State_7feature =
    final_pd$State,
  original_root_anchor = (
    model_ids
    %in%
    root_anchor_ids
  )
)

ordering_7 <- ordering_7_all[
  id %in% canonical_ids
]

comparison <- merge(
  canonical[
    ,
    .(
      id,
      DDR_dim1_8feature =
        DDR_dim1,
      DDR_dim2_8feature =
        DDR_dim2,
      Pseudotime_8feature =
        Pseudotime,
      State_8feature =
        State
    )
  ],
  ordering_7,
  by = "id",
  all = FALSE,
  sort = FALSE
)

comparison[
  ,
  canonical_order :=
    match(
      id,
      canonical_ids
    )
]

setorder(
  comparison,
  canonical_order
)

comparison[
  ,
  canonical_order := NULL
]

if (
  nrow(comparison)
  != 7671
) {
  stop(
    paste(
      "Expected 7671 matched observations but obtained",
      nrow(comparison)
    )
  )
}


# ============================================================
# 09) Pseudotime comparison
# ============================================================

comparison[
  ,
  Pseudotime_8feature_norm :=
    normalize_01(
      Pseudotime_8feature
    )
]

comparison[
  ,
  Pseudotime_7feature_norm :=
    normalize_01(
      Pseudotime_7feature
    )
]

pseudotime_spearman <- cor(
  comparison$Pseudotime_8feature_norm,
  comparison$Pseudotime_7feature_norm,
  method = "spearman",
  use = "complete.obs"
)

pseudotime_pearson <- cor(
  comparison$Pseudotime_8feature_norm,
  comparison$Pseudotime_7feature_norm,
  method = "pearson",
  use = "complete.obs"
)

pseudotime_mae <- mean(
  abs(
    comparison$Pseudotime_8feature_norm
    - comparison$Pseudotime_7feature_norm
  ),
  na.rm = TRUE
)

pseudotime_rmse <- sqrt(
  mean(
    (
      comparison$Pseudotime_8feature_norm
      - comparison$Pseudotime_7feature_norm
    ) ^ 2,
    na.rm = TRUE
  )
)

cat(
  "\nPseudotime comparison:\n"
)

cat(
  "Spearman:",
  pseudotime_spearman,
  "\n"
)

cat(
  "Pearson:",
  pseudotime_pearson,
  "\n"
)

cat(
  "Normalized MAE:",
  pseudotime_mae,
  "\n"
)

cat(
  "Normalized RMSE:",
  pseudotime_rmse,
  "\n"
)


# ============================================================
# 10) State contingency
# ============================================================

state_count <- table(
  comparison$State_8feature,
  comparison$State_7feature
)

state_percent <- prop.table(
  state_count,
  margin = 1
) * 100

cat(
  "\nState counts:\n"
)

print(
  state_count
)

cat(
  "\nWithin-canonical-State percentages:\n"
)

print(
  round(
    state_percent,
    2
  )
)


# ============================================================
# 11) Principal-tree topology
# ============================================================

extract_tree_topology <- function(
  cds_object,
  model_name
) {
  auxiliary_data <- cds_object@auxOrderingData[["DDRTree"]]

  graph_candidates <- list(
    dp_mst = auxiliary_data$dp_mst,
    min_spanning_tree = minSpanningTree(
      cds_object
    )
  )

  selected_graph <- NULL
  selected_graph_name <- NA_character_

  for (
    graph_name
    in names(graph_candidates)
  ) {
    candidate_graph <- graph_candidates[[graph_name]]

    if (
      inherits(
        candidate_graph,
        "igraph"
      )
    ) {
      selected_graph <- candidate_graph
      selected_graph_name <- graph_name
      break
    }
  }

  if (is.null(selected_graph)) {
    return(
      data.table(
        model = model_name,
        graph_source = NA_character_,
        n_nodes = NA_integer_,
        n_edges = NA_integer_,
        n_tips = NA_integer_,
        n_branch_points = NA_integer_,
        maximum_degree = NA_integer_
      )
    )
  }

  graph_degree <- degree(
    selected_graph,
    mode = "all"
  )

  data.table(
    model = model_name,
    graph_source = selected_graph_name,
    n_nodes = vcount(
      selected_graph
    ),
    n_edges = ecount(
      selected_graph
    ),
    n_tips = sum(
      graph_degree == 1
    ),
    n_branch_points = sum(
      graph_degree > 2
    ),
    maximum_degree = max(
      graph_degree
    )
  )
}

topology_7 <- extract_tree_topology(
  cds_7,
  "7-feature without TIR"
)

topology_8 <- data.table(
  model = "Canonical 8-feature",
  graph_source = "Canonical output",
  n_nodes = NA_integer_,
  n_edges = NA_integer_,
  n_tips = NA_integer_,
  n_branch_points = NA_integer_,
  maximum_degree = NA_integer_
)

topology_summary <- rbindlist(
  list(
    topology_8,
    topology_7
  ),
  use.names = TRUE,
  fill = TRUE
)

cat(
  "\nTree topology:\n"
)

print(
  topology_summary
)


# ============================================================
# 12) Numerical summary
# ============================================================

ordering_summary <- data.table(
  comparison = "Canonical 8 vs 7 without TIR",
  n_observations = nrow(
    comparison
  ),
  canonical_n_states = uniqueN(
    comparison$State_8feature
  ),
  seven_feature_n_states = uniqueN(
    comparison$State_7feature
  ),
  pseudotime_spearman =
    pseudotime_spearman,
  pseudotime_pearson =
    pseudotime_pearson,
  normalized_pseudotime_mae =
    pseudotime_mae,
  normalized_pseudotime_rmse =
    pseudotime_rmse,
  selected_root_state =
    selected_root_state,
  matched_root_anchors =
    total_matched_root_anchors,
  selected_state_root_anchor_n =
    root_overlap$root_anchor_n[1],
  selected_state_root_anchor_recovery =
    root_overlap$root_anchor_recovery[1],
  missing_pseudotime =
    sum(
      is.na(
        comparison$Pseudotime_7feature
      )
    ),
  missing_state =
    sum(
      is.na(
        comparison$State_7feature
      )
    )
)

cat(
  "\nOrdering summary:\n"
)

print(
  ordering_summary
)


# ============================================================
# 13) Save numerical results
# ============================================================

ORDERED_MODEL_PATH <- file.path(
  OUTPUT_DIR,
  "DDRTree_7features_ILR_ordered_7671.rds"
)

COMPARISON_PATH <- file.path(
  OUTPUT_DIR,
  "DDRTree_canonical_vs_ILR_ordering_comparison_7671.csv"
)

SUMMARY_PATH <- file.path(
  OUTPUT_DIR,
  "DDRTree_canonical_vs_ILR_ordering_summary.csv"
)

ROOT_OVERLAP_PATH <- file.path(
  OUTPUT_DIR,
  "DDRTree_ILR_root_overlap.csv"
)

STATE_COUNT_PATH <- file.path(
  OUTPUT_DIR,
  "DDRTree_canonical_vs_ILR_State_counts.csv"
)

STATE_PERCENT_PATH <- file.path(
  OUTPUT_DIR,
  "DDRTree_canonical_vs_ILR_State_percent.csv"
)

TOPOLOGY_PATH <- file.path(
  OUTPUT_DIR,
  "DDRTree_canonical_vs_ILR_topology_summary.csv"
)

saveRDS(
  cds_7,
  ORDERED_MODEL_PATH
)

fwrite(
  comparison,
  COMPARISON_PATH
)

fwrite(
  ordering_summary,
  SUMMARY_PATH
)

fwrite(
  root_overlap,
  ROOT_OVERLAP_PATH
)

fwrite(
  as.data.table(
    as.table(
      state_count
    )
  ),
  STATE_COUNT_PATH
)

fwrite(
  as.data.table(
    as.table(
      state_percent
    )
  ),
  STATE_PERCENT_PATH
)

fwrite(
  topology_summary,
  TOPOLOGY_PATH
)


# ============================================================
# 14) Color preparation
# ============================================================

pseudotime_palette <- hcl.colors(
  256,
  palette = "Viridis"
)

get_colors <- function(
  normalized_pseudotime
) {
  color_index <- floor(
    normalized_pseudotime
    * 255
  ) + 1

  color_index <- pmax(
    1,
    pmin(
      256,
      color_index
    )
  )

  pseudotime_palette[
    color_index
  ]
}

canonical_colors <- get_colors(
  comparison$Pseudotime_8feature_norm
)

seven_feature_colors <- get_colors(
  comparison$Pseudotime_7feature_norm
)


# ============================================================
# 15) Validation figure function
# ============================================================

draw_validation_figure <- function() {
  layout(
    matrix(
      c(
        1,
        2,
        3
      ),
      nrow = 1
    )
  )

  par(
    mar = c(
      4.5,
      4.5,
      3.5,
      1
    )
  )

  cgm_base_plot(
    comparison$DDR_dim1_8feature,
    comparison$DDR_dim2_8feature,
    col = canonical_colors,
    pch = 16,
    cex = 0.32,
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = "Canonical 8-feature"
  )

  cgm_base_plot(
    comparison$DDR_dim1_7feature,
    comparison$DDR_dim2_7feature,
    col = seven_feature_colors,
    pch = 16,
    cex = 0.32,
    xlab = "DDR dimension 1",
    ylab = "DDR dimension 2",
    main = "7-feature without TIR"
  )

  smoothScatter(
    comparison$Pseudotime_8feature_norm,
    comparison$Pseudotime_7feature_norm,
    nbin = 150,
    colramp = colorRampPalette(
      hcl.colors(
        256,
        "Viridis"
      )
    ),
    xlab = "Canonical 8-feature pseudotime",
    ylab = "ILR pseudotime",
    main = paste0(
      "Pseudotime concordance\n",
      "Spearman rho=",
      round(
        pseudotime_spearman,
        3
      )
    )
  )

  abline(
    a = 0,
    b = 1,
    lty = 2,
    lwd = 1
  )
}


# ============================================================
# 16) Save PDF
# ============================================================

PDF_PATH <- file.path(
  FIGURE_DIR,
  "DDRTree_ILR_ordering_comparison.pdf"
)

cgm_pdf(
  PDF_PATH,
  width = 15,
  height = 5,
  useDingbats = FALSE
)

draw_validation_figure()

dev.off()


# ============================================================
# 17) Save PNG
# ============================================================

PNG_PATH <- file.path(
  FIGURE_DIR,
  "DDRTree_ILR_ordering_comparison.png"
)

cgm_png(
  PNG_PATH,
  width = 4500,
  height = 1500,
  res = 300
)

draw_validation_figure()

dev.off()


# ============================================================
# 18) Save 600-dpi TIFF
# ============================================================

TIFF_PATH <- file.path(
  FIGURE_DIR,
  "DDRTree_ILR_ordering_comparison.tiff"
)

cgm_tiff(
  TIFF_PATH,
  width = 9000,
  height = 3000,
  res = 600,
  compression = "lzw"
)

draw_validation_figure()

dev.off()


# ============================================================
# 19) Final status
# ============================================================

cat("\n============================================\n")
cat("TIR-ablation Step 3 completed successfully.\n")
cat("============================================\n")

cat("\nOrdered model:\n")
cat(ORDERED_MODEL_PATH, "\n")

cat("\nComparison table:\n")
cat(COMPARISON_PATH, "\n")

cat("\nOrdering summary:\n")
cat(SUMMARY_PATH, "\n")

cat("\nPDF:\n")
cat(PDF_PATH, "\n")

cat("\nPNG:\n")
cat(PNG_PATH, "\n")

cat("\nTIFF:\n")
cat(TIFF_PATH, "\n")

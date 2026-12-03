# ============================================================
# Continue DDRTree 1D–4D analysis from saved models
#
# No model refitting:
# - 1D, 3D, 4D models have already been saved.
# - Exact canonical 2D is taken from ddrtree_output.csv.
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
# 01) Paths
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript order_dimensions.R CANONICAL_CSV MODEL_DIR OUTPUT_DIR")
}
CANONICAL_PATH <- args[[1]]
MODEL_DIR <- args[[2]]
OUTPUT_DIR <- args[[3]]
MODEL_PATHS <- c(
  "1" = file.path(
    MODEL_DIR,
    "DDRTree_1D_refit_original_matrix_7676.rds"
  ),
  "3" = file.path(
    MODEL_DIR,
    "DDRTree_3D_refit_original_matrix_7676.rds"
  ),
  "4" = file.path(
    MODEL_DIR,
    "DDRTree_4D_refit_original_matrix_7676.rds"
  )
)

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

missing_files <- c(
  CANONICAL_PATH,
  MODEL_PATHS
)[
  !file.exists(
    c(
      CANONICAL_PATH,
      MODEL_PATHS
    )
  )
]

if (length(missing_files) > 0) {
  stop(
    paste(
      "Missing files:",
      paste(
        missing_files,
        collapse = "\n"
      )
    )
  )
}


# ============================================================
# 02) Helpers
# ============================================================

normalize_id <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.0+$", "", x)
}

get_model_ids <- function(cds_object) {
  pd <- pData(cds_object)

  if ("id" %in% colnames(pd)) {
    return(normalize_id(pd$id))
  }

  return(
    normalize_id(
      colnames(
        reducedDimS(cds_object)
      )
    )
  )
}

replace_binding <- function(env, name, value) {
  if (!exists(name, envir = env, inherits = FALSE)) {
    return(FALSE)
  }

  locked <- bindingIsLocked(name, env)

  if (locked) {
    unlockBinding(name, env)
  }

  assign(name, value, envir = env)

  if (locked) {
    lockBinding(name, env)
  }

  TRUE
}

replace_symbol <- function(x, old, new) {
  if (is.symbol(x)) {
    if (identical(as.character(x), old)) {
      return(as.name(new))
    }

    return(x)
  }

  if (is.call(x)) {
    return(
      as.call(
        lapply(
          as.list(x),
          replace_symbol,
          old = old,
          new = new
        )
      )
    )
  }

  if (is.pairlist(x)) {
    return(
      as.pairlist(
        lapply(
          as.list(x),
          replace_symbol,
          old = old,
          new = new
        )
      )
    )
  }

  x
}


# ============================================================
# 03) Monocle 2 / igraph compatibility patch
# ============================================================

graph_dfs_compat <- function(
  graph,
  root,
  neimode = c("out", "in", "all", "total"),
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
  neimode <- match.arg(neimode)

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

igraph_ns <- asNamespace("igraph")
monocle_ns <- asNamespace("monocle")
monocle_imports <- parent.env(monocle_ns)

replace_binding(
  igraph_ns,
  "graph.dfs",
  graph_dfs_compat
)

patched_dfs <- replace_binding(
  monocle_imports,
  "graph.dfs",
  graph_dfs_compat
)

original_project2MST <- get(
  "project2MST",
  envir = monocle_ns,
  inherits = FALSE
)

patched_project2MST <- original_project2MST

body(patched_project2MST) <- replace_symbol(
  body(original_project2MST),
  old = "nei",
  new = ".nei"
)

environment(patched_project2MST) <- monocle_ns

patched_mst <- replace_binding(
  monocle_ns,
  "project2MST",
  patched_project2MST
)

if (!patched_dfs || !patched_mst) {
  stop("Monocle compatibility patch failed.")
}

cat("Monocle compatibility patch completed.\n")


# ============================================================
# 04) Canonical 2D information
# ============================================================

canonical <- fread(CANONICAL_PATH)

canonical[, id := normalize_id(id)]

canonical_ids <- canonical$id

root_anchor_ids <- canonical[
  State == 2,
  id
]

cat(
  "Canonical IDs:",
  uniqueN(canonical_ids),
  "\n"
)

cat(
  "Canonical root anchors:",
  length(root_anchor_ids),
  "\n"
)

ordering_2d <- canonical[
  ,
  .(
    id,
    dimension = 2L,
    DDR_dim1,
    DDR_dim2,
    Pseudotime,
    State,
    original_root_anchor = id %in% root_anchor_ids
  )
]


# ============================================================
# 05) Load saved models
# ============================================================

cds_1d <- readRDS(MODEL_PATHS[["1"]])
cds_3d <- readRDS(MODEL_PATHS[["3"]])
cds_4d <- readRDS(MODEL_PATHS[["4"]])

cat(
  "1D model:",
  ncol(reducedDimS(cds_1d)),
  "observations\n"
)

cat(
  "3D model:",
  ncol(reducedDimS(cds_3d)),
  "observations\n"
)

cat(
  "4D model:",
  ncol(reducedDimS(cds_4d)),
  "observations\n"
)


# ============================================================
# 06) Process 1D
# ============================================================

ids_1d <- get_model_ids(cds_1d)

coordinate_1d <- as.numeric(
  reducedDimS(cds_1d)[1, ]
)

root_mask_1d <- ids_1d %in% root_anchor_ids

root_mean <- mean(
  coordinate_1d[root_mask_1d],
  na.rm = TRUE
)

nonroot_mean <- mean(
  coordinate_1d[!root_mask_1d],
  na.rm = TRUE
)

if (root_mean <= nonroot_mean) {
  oriented_1d <- coordinate_1d
  orientation_1d <- "unchanged"
} else {
  oriented_1d <- -coordinate_1d
  orientation_1d <- "reversed"
}

pseudotime_1d <- oriented_1d - min(
  oriented_1d,
  na.rm = TRUE
)

ordering_1d_all <- data.table(
  id = ids_1d,
  dimension = 1L,
  DDR_dim1 = coordinate_1d,
  Pseudotime = pseudotime_1d,
  State = 1L,
  original_root_anchor = root_mask_1d,
  orientation = orientation_1d
)

ordering_1d <- ordering_1d_all[
  id %in% canonical_ids
]

ordering_1d[, canonical_order := match(id, canonical_ids)]
setorder(ordering_1d, canonical_order)
ordering_1d[, canonical_order := NULL]

cat(
  "1D final observations:",
  nrow(ordering_1d),
  "\n"
)


# ============================================================
# 07) Process branched dimensions
# ============================================================

process_branched_dimension <- function(
  cds_object,
  dimension,
  canonical_ids,
  root_anchor_ids
) {
  model_ids <- get_model_ids(cds_object)

  cat(
    "\nInitial orderCells for",
    dimension,
    "D...\n"
  )

  cds_object <- orderCells(cds_object)

  initial_state <- pData(cds_object)$State

  overlap <- data.table(
    State = initial_state,
    root_anchor = model_ids %in% root_anchor_ids
  )[
    ,
    .(
      state_n = .N,
      root_anchor_n = sum(root_anchor),
      root_anchor_fraction = mean(root_anchor)
    ),
    by = State
  ]

  setorder(
    overlap,
    -root_anchor_n,
    -root_anchor_fraction
  )

  print(overlap)

  selected_root_state <- overlap$State[1]

  cat(
    "Selected root State:",
    selected_root_state,
    "\n"
  )

  cds_object <- orderCells(
    cds_object,
    root_state = selected_root_state
  )

  coordinates <- t(
    reducedDimS(cds_object)
  )

  final_pd <- pData(cds_object)

  ordering_all <- data.table(
    id = model_ids,
    dimension = as.integer(dimension),
    Pseudotime = final_pd$Pseudotime,
    State = final_pd$State,
    selected_root_state = selected_root_state,
    original_root_anchor = model_ids %in% root_anchor_ids
  )

  for (j in seq_len(dimension)) {
    column_name <- paste0("DDR_dim", j)
    ordering_all[, (column_name) := coordinates[, j]]
  }

  ordering <- ordering_all[
    id %in% canonical_ids
  ]

  ordering[, canonical_order := match(id, canonical_ids)]
  setorder(ordering, canonical_order)
  ordering[, canonical_order := NULL]

  list(
    cds = cds_object,
    ordering = ordering,
    overlap = overlap
  )
}


# ============================================================
# 08) Order 3D
# ============================================================

result_3d <- process_branched_dimension(
  cds_object = cds_3d,
  dimension = 3,
  canonical_ids = canonical_ids,
  root_anchor_ids = root_anchor_ids
)

ordering_3d <- result_3d$ordering


# ============================================================
# 09) Order 4D
# ============================================================

result_4d <- process_branched_dimension(
  cds_object = cds_4d,
  dimension = 4,
  canonical_ids = canonical_ids,
  root_anchor_ids = root_anchor_ids
)

ordering_4d <- result_4d$ordering


# ============================================================
# 10) Save individual results
# ============================================================

fwrite(
  ordering_1d,
  file.path(
    OUTPUT_DIR,
    "DDRTree_1D_canonical_7671.csv"
  )
)

fwrite(
  ordering_2d,
  file.path(
    OUTPUT_DIR,
    "DDRTree_2D_canonical_exact_7671.csv"
  )
)

fwrite(
  ordering_3d,
  file.path(
    OUTPUT_DIR,
    "DDRTree_3D_canonical_7671.csv"
  )
)

fwrite(
  ordering_4d,
  file.path(
    OUTPUT_DIR,
    "DDRTree_4D_canonical_7671.csv"
  )
)

fwrite(
  result_3d$overlap,
  file.path(
    OUTPUT_DIR,
    "DDRTree_3D_root_overlap.csv"
  )
)

fwrite(
  result_4d$overlap,
  file.path(
    OUTPUT_DIR,
    "DDRTree_4D_root_overlap.csv"
  )
)

saveRDS(
  result_3d$cds,
  file.path(
    OUTPUT_DIR,
    "DDRTree_3D_ordered_7676.rds"
  )
)

saveRDS(
  result_4d$cds,
  file.path(
    OUTPUT_DIR,
    "DDRTree_4D_ordered_7676.rds"
  )
)


# ============================================================
# 11) Combine all dimensions
# ============================================================

all_orderings <- rbindlist(
  list(
    ordering_1d,
    ordering_2d,
    ordering_3d,
    ordering_4d
  ),
  use.names = TRUE,
  fill = TRUE
)

combined_path <- file.path(
  OUTPUT_DIR,
  "DDRTree_1D_to_4D_canonical_7671.csv"
)

fwrite(
  all_orderings,
  combined_path
)


# ============================================================
# 12) Validation summary
# ============================================================

validation_summary <- all_orderings[
  ,
  .(
    n_rows = .N,
    n_unique_ids = uniqueN(id),
    n_states = uniqueN(State),
    missing_pseudotime = sum(is.na(Pseudotime)),
    missing_state = sum(is.na(State)),
    pseudotime_min = min(Pseudotime, na.rm = TRUE),
    pseudotime_max = max(Pseudotime, na.rm = TRUE)
  ),
  by = dimension
]

setorder(
  validation_summary,
  dimension
)

print(validation_summary)

fwrite(
  validation_summary,
  file.path(
    OUTPUT_DIR,
    "validation_summary.csv"
  )
)


# ============================================================
# 13) Pseudotime correlation
# ============================================================

pseudotime_wide <- dcast(
  all_orderings[
    ,
    .(
      id,
      dimension,
      Pseudotime
    )
  ],
  id ~ dimension,
  value.var = "Pseudotime"
)

dimension_columns <- c(
  "1",
  "2",
  "3",
  "4"
)

pseudotime_correlation <- cor(
  pseudotime_wide[
    ,
    ..dimension_columns
  ],
  method = "spearman",
  use = "pairwise.complete.obs"
)

cat("\nPseudotime Spearman correlation:\n")

print(
  round(
    pseudotime_correlation,
    4
  )
)

fwrite(
  data.table(
    dimension = rownames(
      pseudotime_correlation
    ),
    pseudotime_correlation
  ),
  file.path(
    OUTPUT_DIR,
    "pseudotime_spearman.csv"
  )
)


# ============================================================
# 14) Final status
# ============================================================

cat("\n============================================\n")
cat("Saved-model ordering completed successfully.\n")
cat("============================================\n")

cat("\nCombined output:\n")
cat(combined_path, "\n")

cat("\nOutput directory:\n")
cat(OUTPUT_DIR, "\n")

# ============================================================
# Refit DDRTree 1D, 3D and 4D from the recovered original CDS
#
# 2D:
#   Use the recovered exact original model without refitting.
#
# 1D, 3D, 4D:
#   Refit using the exact processed 7,676-observation matrix
#   stored inside the recovered original CDS.
#
# Final comparison:
#   Restrict every dimension to the canonical 7,671 IDs.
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

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript refit_dimensions.R ORIGINAL_CDS CANONICAL_CSV OUTPUT_DIR")
}
ORIGINAL_MODEL_PATH <- args[[1]]
CANONICAL_PATH <- args[[2]]
OUTPUT_DIR <- args[[3]]
MODEL_DIR <- file.path(
  OUTPUT_DIR,
  "models"
)

ORDERING_DIR <- file.path(
  OUTPUT_DIR,
  "orderings"
)

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  MODEL_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  ORDERING_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(ORIGINAL_MODEL_PATH)) {
  stop(
    paste(
      "Original model not found:",
      ORIGINAL_MODEL_PATH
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
# 03) General settings
# ============================================================

REFIT_DIMENSIONS <- c(
  1,
  3,
  4
)

RANDOM_SEED <- 1234

NCENTER <- 80

PARAM_GAMMA <- 10

ORIGINAL_ROOT_STATE <- 2


# ============================================================
# 04) Helper functions
# ============================================================

normalize_id <- function(x) {

  x <- trimws(
    as.character(x)
  )

  sub(
    pattern = "\\.0+$",
    replacement = "",
    x = x
  )
}


replace_namespace_binding <- function(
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


replace_symbol_recursive <- function(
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
          replace_symbol_recursive,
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
          replace_symbol_recursive,
          old_symbol = old_symbol,
          new_symbol = new_symbol
        )
      )
    )
  }

  expression
}


# ============================================================
# 05) Monocle 2 / igraph compatibility patch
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

patched_dfs_igraph <- replace_namespace_binding(
  igraph_namespace,
  "graph.dfs",
  graph_dfs_compat
)

patched_dfs_monocle <- replace_namespace_binding(
  monocle_namespace,
  "graph.dfs",
  graph_dfs_compat
)

patched_dfs_imports <- replace_namespace_binding(
  monocle_imports,
  "graph.dfs",
  graph_dfs_compat
)

if (
  !patched_dfs_monocle
  && !patched_dfs_imports
) {
  stop(
    "Could not patch graph.dfs for Monocle."
  )
}


original_project2MST <- get(
  "project2MST",
  envir = monocle_namespace,
  inherits = FALSE
)

patched_project2MST <- original_project2MST

body(patched_project2MST) <- replace_symbol_recursive(
  body(original_project2MST),
  old_symbol = "nei",
  new_symbol = ".nei"
)

environment(
  patched_project2MST
) <- monocle_namespace

patched_project2MST_success <- replace_namespace_binding(
  monocle_namespace,
  "project2MST",
  patched_project2MST
)

if (!patched_project2MST_success) {
  stop(
    "Could not patch monocle:::project2MST()."
  )
}

cat("\nCompatibility patches completed.\n")


# ============================================================
# 06) Load the recovered exact original CDS
# ============================================================

cds_original <- readRDS(
  ORIGINAL_MODEL_PATH
)

original_expression <- exprs(
  cds_original
)

original_pd <- phenoData(
  cds_original
)

original_fd <- featureData(
  cds_original
)

original_coordinates <- reducedDimS(
  cds_original
)

cat(
  "\nOriginal model observations:",
  ncol(original_expression),
  "\n"
)

cat(
  "Original input features:",
  nrow(original_expression),
  "\n"
)

cat(
  "Original reduced dimensions:",
  nrow(original_coordinates),
  "\n"
)

if (
  ncol(original_expression) != 7676
) {
  warning(
    paste(
      "Expected 7676 observations but found",
      ncol(original_expression)
    )
  )
}

if (
  nrow(original_expression) != 8
) {
  stop(
    paste(
      "Expected 8 input features but found",
      nrow(original_expression)
    )
  )
}


# ============================================================
# 07) Load canonical 7,671-subject result
# ============================================================

canonical <- fread(
  CANONICAL_PATH
)

canonical[
  ,
  id_key := normalize_id(id)
]

canonical_ids <- unique(
  canonical$id_key
)

root_anchor_ids <- unique(
  canonical[
    State == ORIGINAL_ROOT_STATE,
    id_key
  ]
)

cat(
  "\nCanonical observations:",
  nrow(canonical),
  "\n"
)

cat(
  "Canonical unique IDs:",
  length(canonical_ids),
  "\n"
)

cat(
  "Canonical root anchors:",
  length(root_anchor_ids),
  "\n"
)


# ============================================================
# 08) Determine model IDs
# ============================================================

original_phenotype_data <- pData(
  cds_original
)

if (
  "id"
  %in%
  colnames(original_phenotype_data)
) {

  original_model_ids <- normalize_id(
    original_phenotype_data$id
  )

} else {

  original_model_ids <- normalize_id(
    colnames(original_expression)
  )
}

if (
  length(original_model_ids)
  != ncol(original_expression)
) {
  stop(
    "Model IDs do not match expression matrix columns."
  )
}

if (
  anyDuplicated(original_model_ids) > 0
) {
  stop(
    "Duplicated model IDs detected."
  )
}

cat(
  "Original model unique IDs:",
  length(
    unique(original_model_ids)
  ),
  "\n"
)

cat(
  "Model IDs retained for comparison:",
  sum(
    original_model_ids
    %in%
    canonical_ids
  ),
  "\n"
)


# ============================================================
# 09) Save exact canonical 2D result
#
# Do not refit the 2D model.
# ============================================================

canonical_2d <- canonical[
  ,
  .(
    id = id_key,
    dimension = 2L,
    DDR_dim1,
    DDR_dim2,
    Pseudotime,
    State,
    original_root_anchor = (
      id_key %in%
      root_anchor_ids
    )
  )
]

CANONICAL_2D_OUTPUT <- file.path(
  ORDERING_DIR,
  "DDRTree_2D_canonical_7671.csv"
)

fwrite(
  canonical_2d,
  CANONICAL_2D_OUTPUT
)

EXACT_2D_MODEL_OUTPUT <- file.path(
  MODEL_DIR,
  "DDRTree_2D_exact_original_7676.rds"
)

saveRDS(
  cds_original,
  EXACT_2D_MODEL_OUTPUT
)

cat("\nSaved exact original 2D model:\n")
cat(EXACT_2D_MODEL_OUTPUT, "\n")

cat("\nSaved canonical 2D ordering:\n")
cat(CANONICAL_2D_OUTPUT, "\n")


# ============================================================
# 10) Construct a clean CDS from the exact stored matrix
# ============================================================

create_clean_cds <- function() {

  newCellDataSet(
    as.matrix(
      original_expression
    ),
    phenoData = original_pd,
    featureData = original_fd,
    expressionFamily = uninormal()
  )
}


# ============================================================
# 11) Refit 1D, 3D and 4D
# ============================================================

refit_models <- list()
refit_summaries <- list()

for (dimension in REFIT_DIMENSIONS) {

  cat("\n")
  cat("============================================\n")
  cat("Refitting DDRTree", dimension, "D\n")
  cat("============================================\n")

  current_cds <- create_clean_cds()

  set.seed(
    RANDOM_SEED
  )

  start_time <- Sys.time()

  current_cds <- reduceDimension(
    current_cds,
    max_components = dimension,
    method = "DDRTree",
    norm_method = "none",
    pseudo_expr = 0,
    auto_param_selection = FALSE,
    scaling = FALSE,
    ncenter = NCENTER,
    param.gamma = PARAM_GAMMA,
    verbose = TRUE
  )

  elapsed_seconds <- as.numeric(
    difftime(
      Sys.time(),
      start_time,
      units = "secs"
    )
  )

  current_coordinates <- reducedDimS(
    current_cds
  )

  if (
    nrow(current_coordinates)
    != dimension
  ) {
    stop(
      paste(
        "Expected",
        dimension,
        "dimensions but detected",
        nrow(current_coordinates)
      )
    )
  }

  model_output_path <- file.path(
    MODEL_DIR,
    paste0(
      "DDRTree_",
      dimension,
      "D_refit_original_matrix_7676.rds"
    )
  )

  saveRDS(
    current_cds,
    model_output_path
  )

  refit_models[[
    as.character(dimension)
  ]] <- current_cds

  refit_summaries[[
    as.character(dimension)
  ]] <- data.table(
    dimension = dimension,
    model_observations =
      ncol(current_coordinates),
    ncenter = NCENTER,
    gamma = PARAM_GAMMA,
    random_seed = RANDOM_SEED,
    elapsed_seconds = elapsed_seconds,
    model_path = model_output_path
  )

  cat(
    "Completed in",
    round(
      elapsed_seconds,
      2
    ),
    "seconds.\n"
  )

  cat(
    "Saved:",
    model_output_path,
    "\n"
  )
}


# ============================================================

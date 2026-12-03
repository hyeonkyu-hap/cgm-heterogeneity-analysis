#!/usr/bin/env Rscript
# Recovered independent CMC fit associated with the accepted archived outputs.
# Input is log1p-transformed exactly once in Python; independent within-CMC scaling.
suppressPackageStartupMessages({library(monocle);library(data.table);library(igraph);library(Biobase)})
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

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !file.exists(args[[1]])) {
  stop("Usage: Rscript fit_independent_cmc.R INPUT_CSV OUTPUT_DIR")
}
base <- args[[2]]
dir.create(base, recursive = TRUE, showWarnings = FALSE)
x <- fread(args[[1]],colClasses=list(character="id"))
features <- c("70_to_180","TITR","above_180","hbgi","below_70","lbgi","cv_glu","mage")
stopifnot(!anyDuplicated(x$id),all(is.finite(as.matrix(x[,..features]))))
xm <- t(scale(as.matrix(x[,..features])))
rownames(xm)<-features;colnames(xm)<-x$id
pheno<-data.frame(id=x$id,row.names=x$id)
feature_data<-data.frame(gene_short_name=features,row.names=features)
cds <- newCellDataSet(xm,phenoData=new("AnnotatedDataFrame",data=pheno),featureData=new("AnnotatedDataFrame",data=feature_data),expressionFamily=uninormal())
set.seed(1234)
cds<-reduceDimension(cds,max_components=2,method="DDRTree",norm_method="none",pseudo_expr=0,auto_param_selection=FALSE,scaling=FALSE,ncenter=min(80,nrow(x)-1),param.gamma=10)
cds<-orderCells(cds)
# Outcome-independent orientation: root State with highest median TIR.
st<-data.table(id=rownames(pData(cds)),State=as.character(pData(cds)$State))
st<-merge(st,x[,.(id,TIR=get("70_to_180"))],by="id",sort=FALSE)
root_summary<-st[,.(median_TIR=median(TIR),n=.N),by=State]
setorder(root_summary,-median_TIR,-n,State)
cds<-orderCells(cds,root_state=as.numeric(root_summary$State[1]))
xy<-t(reducedDimS(cds));md<-pData(cds)
out<-data.table(id=rownames(md),DDR_dim1=xy[,1],DDR_dim2=xy[,2],Pseudotime=as.numeric(md$Pseudotime),State=as.character(md$State))
fwrite(out,file.path(base,"CMC_independent_DDRTree_coordinates_robust_root.csv"))
fwrite(root_summary,file.path(base,"CMC_independent_root_selection.csv"))
saveRDS(cds,file.path(base,"CMC_independent_current_model.rds"))

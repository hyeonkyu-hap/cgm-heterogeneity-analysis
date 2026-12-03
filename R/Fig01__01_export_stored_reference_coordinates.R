# 편집 위치: Fig01__01_export_stored_reference_coordinates.R
# 원본: Code_availability/R/export_reference_coordinates.R
# 분석식/검정/모수는 원본 유지. 실행은 Workbench/RevisionPipeline을 권장합니다.
# /CGM_PROJECT는 pipeline이 해당 실행의 작업 폴더로 치환합니다.

# Export stored coordinates only; no reduceDimension/orderCells calls.
suppressPackageStartupMessages(library(Biobase))
infile <- Sys.getenv('CGM_MODEL_RDS')
outfile <- Sys.getenv('CGM_MODEL_TABLE')
if (!nzchar(infile) || !nzchar(outfile)) stop('Set CGM_MODEL_RDS and CGM_MODEL_TABLE.')
if (!file.exists(infile)) stop('Model RDS not found.')
if (file.exists(outfile)) stop('Output exists; choose a new filename.')
cds <- readRDS(infile)
pd <- pData(cds)
key <- if ('id' %in% names(pd)) as.character(pd$id) else rownames(pd)
if (anyNA(key) || any(!nzchar(key)) || anyDuplicated(key)) stop('Invalid model IDs.')
if (!all(c('State','Pseudotime') %in% names(pd))) stop('Stored State/Pseudotime unavailable.')
xy <- slot(cds, 'reducedDimS')
if (ncol(xy) != nrow(pd) || nrow(xy) < 2) stop('Coordinate dimensions do not match metadata.')
if (!is.null(colnames(xy)) && !identical(colnames(xy), rownames(pd))) {
  if (!setequal(colnames(xy), rownames(pd))) stop('Coordinate IDs and metadata row names disagree.')
  xy <- xy[, match(rownames(pd), colnames(xy)), drop=FALSE]
}
out <- data.frame(id=key,DDR_dim1=xy[1,],DDR_dim2=xy[2,],Pseudotime=pd$Pseudotime,State=pd$State)
if (nrow(out) != 7676) stop('Expected the stored 7676-record reference model.')
write.csv(out,outfile,row.names=FALSE)
cat('Stored reference coordinates exported:',nrow(out),'records\n')

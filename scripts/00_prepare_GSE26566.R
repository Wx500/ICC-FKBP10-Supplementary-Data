

suppressPackageStartupMessages(library(GEOquery))
dest <- 'data/raw/GSE26566';dir.create(dest,recursive=TRUE,showWarnings=FALSE)
if (!file.exists(file.path(dest,'GSE26566_eset.rds'))) {
  records <- getGEO('GSE26566',GSEMatrix=TRUE,getGPL=FALSE,destdir=dest)
  selected <- which(vapply(records,Biobase::annotation,character(1))=='GPL6104')
  stopifnot(length(selected)==1)
  saveRDS(records[[selected]],file.path(dest,'GSE26566_eset.rds'))
}
if (!file.exists(file.path(dest,'GPL6104_annotation.rds'))) {
  platform <- getGEO('GPL6104',AnnotGPL=TRUE,destdir=dest)
  saveRDS(Table(platform),file.path(dest,'GPL6104_annotation.rds'))
}

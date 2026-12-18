source('scripts/00_setup.R')
suppressPackageStartupMessages({library(monocle3); library(data.table)})
output <- file.path(Sys.getenv('ICCA_REVISION_DIR','submission/20261214_revision'),'source_data')
dir.create(output,recursive=TRUE,showWarnings=FALSE)
cds <- readRDS('result/08_CAF_pseudotime/08_monocle3_CAF_continuum.rds')
meta <- as.data.table(as.data.frame(SummarizedExperiment::colData(cds)),keep.rownames='barcode')
coordinates <- SingleCellExperiment::reducedDim(cds,'UMAP')
reference <- monocle3::pseudotime(cds)
root_donors <- sort(unique(meta[condition=='Adjacent' & caf_state=='vCAF',donor_id]))
results <- rbindlist(lapply(root_donors,function(donor) {
  candidate <- meta[condition=='Adjacent' & caf_state=='vCAF' & donor_id==donor,barcode]
  xy <- coordinates[candidate,,drop=FALSE]
  root <- candidate[which.min(rowSums(sweep(xy,2,colMeans(xy))^2))]
  times <- monocle3::pseudotime(order_cells(cds,root_cells=root))
  data.table(donor_root=donor,barcode=meta$barcode,caf_state=meta$caf_state,root=root,
             original=reference[meta$barcode],alternative=times[meta$barcode])
}))
results <- results[is.finite(original)&is.finite(alternative)]
summary <- results[,.(root=first(root),cells=.N,rho=cor(original,alternative,method='spearman'),
  mCAF_median=median(alternative[caf_state=='mCAF']),vCAF_median=median(alternative[caf_state=='vCAF'])),by=donor_root]
fwrite(summary,file.path(output,'monocle3_alternative_roots.tsv'),sep='\t')
fwrite(results,file.path(output,'monocle3_alternative_roots_cells.tsv'),sep='\t')
print(summary)

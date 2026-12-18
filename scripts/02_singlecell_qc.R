



source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(Matrix);library(Seurat)})
out <- 'result/02_singlecell_qc'; fig <- 'figure/02_singlecell_qc'
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)


files <- list.files('data/raw/GSE138709/counts',pattern='csv.gz$',full.names=TRUE)
summaries <- list(); all_metadata <- list()
for (f in files) {
  sid <- sub('_UMI.csv.gz$','',sub('^GSM[0-9]+_','',basename(f)))
  checkpoint <- file.path(out,paste0(sid,'_counts.rds'))
  if (file.exists(checkpoint)) {
    counts <- readRDS(checkpoint)
  } else {
    message('Reading ',sid)
    dat <- fread(f,check.names=FALSE,nThread=4)
    genes <- as.character(dat[[1]]); dense <- as.matrix(dat[,-1,with=FALSE]);storage.mode(dense)<-'double'
    counts <- as(dense,'dgCMatrix');rownames(counts)<-genes;rm(dat,dense);gc()
    if(anyDuplicated(genes)) {
      gene_levels <- unique(genes)
      map <- sparseMatrix(i=match(genes,gene_levels),j=seq_along(genes),x=1,
                          dims=c(length(gene_levels),length(genes)))
      counts <- map %*% counts;rownames(counts)<-gene_levels
    }
    saveRDS(counts,checkpoint,compress=FALSE)
  }

  donor <- paste0('ICC',sub('^ICC_([0-9]+).*','\\1',sid))
  condition <- ifelse(grepl('Adjacent',sid),'Adjacent','Tumor')
  lib <- Matrix::colSums(counts); nf <- Matrix::colSums(counts>0)
  mt <- Matrix::colSums(counts[grepl('^MT-',rownames(counts)),,drop=FALSE])/pmax(lib,1)*100
  md <- data.table(cell=colnames(counts),sample_id=sid,donor_id=donor,condition=condition,
                   nCount_RNA=lib,nFeature_RNA=nf,percent_mt=mt)

  summaries[[sid]] <- data.table(sample_id=sid,donor_id=donor,condition=condition,n_cells=ncol(counts),
    n_genes=nrow(counts),median_UMI=median(lib),median_genes=median(nf),median_mt=median(mt),
    p95_mt=quantile(mt,.95),candidate_200_7500_mt20=sum(nf>=200 & nf<=7500 & mt<=20 & lib>0),
    candidate_300_7000_mt15=sum(nf>=300 & nf<=7000 & mt<=15 & lib>0))
  fwrite(md,file.path(out,paste0(sid,'_qc_metrics.tsv')),sep='\t')
  all_metadata[[sid]]<-md
  rm(counts);gc()
}
summary_table<-rbindlist(summaries);md<-rbindlist(all_metadata)
fwrite(summary_table,file.path(out,'qc_summary.tsv'),sep='\t');fwrite(md,file.path(out,'all_qc_metrics.tsv'),sep='\t')
print(summary_table)


p<-ggplot(md[sample(.N,min(.N,18000))],aes(nCount_RNA,nFeature_RNA,color=percent_mt))+
  ggrastr::geom_point_rast(size=.22,alpha=.6,raster.dpi=300)+
  scale_x_log10()+scale_color_viridis_c(option='magma',end=.9)+
  facet_wrap(~sample_id,scales='free',ncol=4)+
  labs(x='UMIs per cell',y='Genes per cell',color='MT (%)',title='Per-library quality assessment')
ggsave(file.path(fig,'02_qc_scatter.pdf'),p,width=180,height=105,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'02_qc_scatter.png'),p,width=180,height=105,units='mm',device=ragg::agg_png,dpi=300)
p<-ggplot(md,aes(percent_mt,color=sample_id))+geom_density(linewidth=.55)+
  coord_cartesian(xlim=c(0,40))+labs(x='Mitochondrial counts (%)',y='Density',color='Library')
ggsave(file.path(fig,'02_qc_mt_distribution.pdf'),p,width=125,height=78,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'02_qc_mt_distribution.png'),p,width=125,height=78,units='mm',device=ragg::agg_png,dpi=300)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

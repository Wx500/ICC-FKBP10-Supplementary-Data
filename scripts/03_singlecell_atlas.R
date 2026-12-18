



source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(harmony);library(data.table);library(Matrix);library(UCell)})
out<-'result/03_singlecell_atlas';fig<-'figure/03_singlecell_atlas'
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)


min_features<-200;max_features<-7500;max_mt<-20
qc<-fread('result/02_singlecell_qc/all_qc_metrics.tsv')
qc[,keep:=nFeature_RNA>=min_features & nFeature_RNA<=max_features & percent_mt<=max_mt & nCount_RNA>0]
fwrite(qc[,.(n_before=.N,n_after=sum(keep),retained_fraction=mean(keep)),by=.(sample_id,donor_id,condition)],
       file.path(out,'qc_locked_retention.tsv'),sep='\t')
fwrite(data.table(min_features,max_features,max_mt,decision='Reviewed per-library metric distributions; authorized formal workflow'),
       file.path(out,'qc_locked_parameters.tsv'),sep='\t')

if(file.exists(file.path(out,'03_atlas_clustered.rds'))) {
  seu<-readRDS(file.path(out,'03_atlas_clustered.rds'))
} else {
  objs<-list()
  for(sid in unique(qc$sample_id)) {
    m<-readRDS(file.path('result/02_singlecell_qc',paste0(sid,'_counts.rds')))
    md<-as.data.frame(qc[sample_id==sid & keep==TRUE]);rownames(md)<-md$cell
    m<-m[,md$cell,drop=FALSE]
    objs[[sid]]<-CreateSeuratObject(m,project='GSE138709',meta.data=md,min.cells=3,min.features=0)
    rm(m);gc()
  }
  seu<-merge(objs[[1]],y=objs[-1],merge.data=FALSE);rm(objs);gc()
  seu<-JoinLayers(seu);seu<-NormalizeData(seu,verbose=FALSE)
  seu<-FindVariableFeatures(seu,nfeatures=2500,verbose=FALSE)
  seu<-ScaleData(seu,features=VariableFeatures(seu),verbose=FALSE)
  seu<-RunPCA(seu,npcs=35,verbose=FALSE)
  seu<-RunHarmony(seu,group.by.vars='sample_id',dims.use=1:30,verbose=TRUE)
  seu<-FindNeighbors(seu,reduction='harmony',dims=1:25,verbose=FALSE)
  seu<-FindClusters(seu,resolution=.5,verbose=FALSE,random.seed=20261113)
  seu<-RunUMAP(seu,reduction='harmony',dims=1:25,n.threads=4,seed.use=20261113,verbose=FALSE)
  seu<-RunTSNE(seu,reduction='harmony',dims=1:25,check_duplicates=FALSE,seed.use=20261113,verbose=FALSE)
  saveRDS(seu,file.path(out,'03_atlas_clustered.rds'),compress=FALSE)
}


if(!any(grepl('_UCell$',colnames(seu[[]]))))
  seu<-AddModuleScore_UCell(seu,features=AUTHOR_MARKERS,ncores=1)
score_cols<-paste0(names(AUTHOR_MARKERS),'_UCell')
meta<-as.data.table(seu[[]],keep.rownames='cell')
scores<-meta[,lapply(.SD,mean),by=seurat_clusters,.SDcols=score_cols]
mat<-as.matrix(scores[,-1,with=FALSE]);scores[,suggested_celltype:=names(AUTHOR_MARKERS)[max.col(mat,ties.method='first')]]
fwrite(scores,file.path(out,'cluster_author_marker_scores.tsv'),sep='\t')
fwrite(meta[,.(n_cells=.N),by=.(seurat_clusters,sample_id,donor_id,condition)],file.path(out,'cluster_sample_composition.tsv'),sep='\t')
if(!file.exists(file.path(out,'cluster_markers.tsv'))) {
  mk<-FindAllMarkers(seu,only.pos=TRUE,min.pct=.2,logfc.threshold=.35,max.cells.per.ident=500,random.seed=20261113,verbose=FALSE)
  fwrite(mk,file.path(out,'cluster_markers.tsv'),sep='\t')
} else mk<-fread(file.path(out,'cluster_markers.tsv'))
top<-as.data.table(mk)[order(cluster,-avg_log2FC),head(.SD,15),by=cluster]
fwrite(top,file.path(out,'cluster_top15_markers.tsv'),sep='\t')
saveRDS(seu,file.path(out,'03_atlas_scored.rds'),compress=FALSE)


p<-DimPlot(seu,reduction='umap',label=TRUE,repel=TRUE,pt.size=.15,raster=TRUE)+NoLegend()+labs(title='GSE138709: unsupervised clusters')
ggsave(file.path(fig,'03_umap_clusters.pdf'),p,width=110,height=93,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'03_umap_clusters.png'),p,width=110,height=93,units='mm',device=ragg::agg_png,dpi=300)
p<-DotPlot(seu,features=unique(unlist(AUTHOR_MARKERS)),cols=c('#E6EBEF','#C35465'),dot.scale=3.5)+RotatedAxis()+
  labs(x=NULL,y='Cluster',title='Marker genes from the original study')+theme(axis.text.x=element_text(size=6))
ggsave(file.path(fig,'03_original_marker_dotplot_clusters.pdf'),p,width=190,height=115,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'03_original_marker_dotplot_clusters.png'),p,width=190,height=115,units='mm',device=ragg::agg_png,dpi=300)
print(scores);print(table(seu$seurat_clusters));writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

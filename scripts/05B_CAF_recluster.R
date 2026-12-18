
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(data.table);library(UCell);library(harmony)})
out<-'result/05_CAF_states';fig<-'figure/05_CAF_states';dir.create(fig,recursive=TRUE,showWarnings=FALSE)
atlas<-readRDS('result/03_singlecell_atlas/03_atlas_annotated.rds')
atlas$enrichment<-'Unselected'
base<-subset(atlas,subset=celltype=='Fibroblasts');base$dataset<-'GSE138709';rm(atlas);gc()
sorted<-readRDS(file.path(out,'05_sorted_clustered.rds'))

lineage_clusters<-c('1','4','5','7','10','11','13')
sorted<-subset(sorted,subset=seurat_clusters%in%lineage_clusters);sorted$dataset<-'GSE142784'
caf<-merge(base,sorted);rm(base,sorted);gc();caf<-JoinLayers(caf)
caf<-NormalizeData(caf,verbose=FALSE);caf<-FindVariableFeatures(caf,nfeatures=2000,verbose=FALSE)
caf<-ScaleData(caf,features=VariableFeatures(caf),verbose=FALSE);caf<-RunPCA(caf,npcs=25,verbose=FALSE)
caf<-RunHarmony(caf,group.by.vars='sample_id',dims.use=1:20,verbose=FALSE)
caf<-FindNeighbors(caf,reduction='harmony',dims=1:20,verbose=FALSE);caf<-FindClusters(caf,resolution=.6,verbose=FALSE,random.seed=20261113)
caf<-RunUMAP(caf,reduction='harmony',dims=1:20,seed.use=20261113,verbose=FALSE)
caf<-RunTSNE(caf,reduction='harmony',dims=1:20,seed.use=20261113,check_duplicates=FALSE,verbose=FALSE)
caf<-AddModuleScore_UCell(caf,features=AUTHOR_CAF_MARKERS,ncores=1)
saveRDS(caf,file.path(out,'05_CAF_reclustered.rds'),compress=FALSE)
md<-as.data.table(caf[[]],keep.rownames='cell')
scores<-md[,lapply(.SD,mean),by=seurat_clusters,.SDcols=paste0(names(AUTHOR_CAF_MARKERS),'_UCell')]
fwrite(scores,file.path(out,'CAF_cluster_author_scores.tsv'),sep='\t')
mk<-FindAllMarkers(caf,only.pos=TRUE,min.pct=.2,logfc.threshold=.3,max.cells.per.ident=500,verbose=FALSE)
fwrite(as.data.table(mk),file.path(out,'CAF_cluster_markers.tsv'),sep='\t')
fwrite(md[,.(n_cells=.N),by=.(seurat_clusters,sample_id,donor_id,condition,dataset)],file.path(out,'CAF_cluster_composition.tsv'),sep='\t')
print(scores);print(table(caf$seurat_clusters))

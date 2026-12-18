

source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(UCell);library(harmony)})
out<-'result/05_CAF_states';dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'05_sorted_clustered.rds'))) quit(save='no',status=0)
objs<-list();qc_list<-list()
for(f in list.files('data/raw/GSE142784/counts',pattern='csv.gz$',full.names=TRUE)) {
 sid<-sub('.csv.gz$','',sub('^GSM[0-9]+_','',basename(f)))
 counts_path<-file.path(out,paste0(sid,'_counts.rds'))
 if(file.exists(counts_path)) m<-readRDS(counts_path) else {
  d<-fread(f,nThread=3,check.names=FALSE);genes<-d[[1]];z<-as.matrix(d[,-1,with=FALSE]);storage.mode(z)<-'double'
  m<-as(z,'dgCMatrix');rownames(m)<-genes;rm(d,z);gc();saveRDS(m,counts_path,compress=FALSE)
 }
 nUMI<-colSums(m);nf<-colSums(m>0);mt<-colSums(m[grepl('^MT-',rownames(m)),,drop=FALSE])/pmax(nUMI,1)*100
 md<-data.frame(sample_id=sid,donor_id=paste0('ICC',sub('ICC([0-9]+)S','\\1',sid)),condition='Tumor',
                enrichment='Fibroblast-enriched',nCount_RNA=nUMI,nFeature_RNA=nf,percent_mt=mt,row.names=colnames(m))
 keep<-nf>=200&nf<=7500&mt<=20&nUMI>0
 qc_list[[sid]]<-data.table(sample_id=sid,n_before=ncol(m),n_after=sum(keep),median_genes=median(nf),median_mt=median(mt))
 objs[[sid]]<-CreateSeuratObject(m[,keep,drop=FALSE],meta.data=md[keep,,drop=FALSE],min.cells=3,project='GSE142784')
 rm(m);gc()
}
fwrite(rbindlist(qc_list),file.path(out,'sorted_library_QC.tsv'),sep='\t')
seu<-merge(objs[[1]],y=objs[-1]);rm(objs);gc();seu<-JoinLayers(seu)
seu<-NormalizeData(seu,verbose=FALSE);seu<-FindVariableFeatures(seu,nfeatures=2000,verbose=FALSE)
seu<-ScaleData(seu,features=VariableFeatures(seu),verbose=FALSE);seu<-RunPCA(seu,npcs=30,verbose=FALSE)
seu<-RunHarmony(seu,group.by.vars='sample_id',dims.use=1:25,verbose=FALSE)
seu<-FindNeighbors(seu,reduction='harmony',dims=1:25,verbose=FALSE);seu<-FindClusters(seu,resolution=.5,verbose=FALSE)
seu<-RunUMAP(seu,reduction='harmony',dims=1:25,seed.use=20261113,verbose=FALSE)
seu<-AddModuleScore_UCell(seu,features=AUTHOR_MARKERS,ncores=1)
seu<-AddModuleScore_UCell(seu,features=AUTHOR_CAF_MARKERS,ncores=1)
saveRDS(seu,file.path(out,'05_sorted_clustered.rds'),compress=FALSE)
md<-as.data.table(seu[[]],keep.rownames='cell')
scores<-md[,lapply(.SD,mean),by=seurat_clusters,.SDcols=grep('_UCell$',names(md),value=TRUE)]
fwrite(scores,file.path(out,'sorted_cluster_marker_scores.tsv'),sep='\t')
mk<-FindAllMarkers(seu,only.pos=TRUE,min.pct=.2,logfc.threshold=.35,max.cells.per.ident=400,verbose=FALSE)
fwrite(as.data.table(mk),file.path(out,'sorted_cluster_markers.tsv'),sep='\t')
print(scores)

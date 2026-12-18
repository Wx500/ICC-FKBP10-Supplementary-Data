

source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(harmony);library(ggrepel)})
out<-'result/04_singlecell_validation';fig<-'figure/04_singlecell_validation'
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
inventory<-fread('data/metadata/GSE125449_iCCA_sample_inventory.tsv')
if(file.exists(file.path(out,'04_GSE125449_iCCA_author_annotated.rds'))) {
 seu<-readRDS(file.path(out,'04_GSE125449_iCCA_author_annotated.rds'))
} else {
objs<-list()
for(b in 1:2) {
 prefix<-paste0('data/raw/GSE125449/GSE125449_Set',b,'_')
 m<-ReadMtx(mtx=paste0(prefix,'matrix.mtx.gz'),cells=paste0(prefix,'barcodes.tsv.gz'),features=paste0(prefix,'genes.tsv.gz'),feature.column=2)
 md<-fread(paste0(prefix,'samples.txt.gz'),check.names=FALSE)
 md<-md[Sample%in%inventory$sample_id];keep<-intersect(md[['Cell Barcode']],colnames(m));md<-md[match(keep,md[['Cell Barcode']])]
 m<-m[,keep,drop=FALSE];meta<-data.frame(sample_id=md$Sample,author_celltype=md$Type,row.names=keep)
 meta$sample_id<-sub('^.*LCP','C',meta$sample_id);meta$donor_id<-meta$sample_id;meta$condition<-'Tumor'
 map<-c('CAF'='Fibroblasts','TEC'='Endothelial','TAM'='Macrophages','T cell'='T cells','B cell'='B cells',
        'Malignant cell'='Tumor epithelial','HPC-like'='Other','unclassified'='Other')
 meta$celltype<-unname(map[meta$author_celltype]);meta$celltype[is.na(meta$celltype)]<-'Other'
 objs[[b]]<-CreateSeuratObject(m,meta.data=meta,project='GSE125449',min.cells=3)
}
seu<-merge(objs[[1]],y=objs[-1]);rm(objs,m);gc();seu<-JoinLayers(seu)
seu<-NormalizeData(seu,verbose=FALSE);seu<-FindVariableFeatures(seu,nfeatures=2000,verbose=FALSE)
seu<-ScaleData(seu,features=VariableFeatures(seu),verbose=FALSE);seu<-RunPCA(seu,npcs=25,verbose=FALSE)
seu<-RunHarmony(seu,group.by.vars='sample_id',dims.use=1:20,verbose=FALSE)
seu<-RunUMAP(seu,reduction='harmony',dims=1:20,seed.use=20261113,verbose=FALSE)
Idents(seu)<-seu$celltype
saveRDS(seu,file.path(out,'04_GSE125449_iCCA_author_annotated.rds'),compress=FALSE)
}


p<-DimPlot(seu,group.by='celltype',cols=PAL,label=TRUE,label.size=2.6,repel=TRUE,pt.size=.45,raster=FALSE)+PAPER_THEME+NoLegend()+labs(title='Independent iCCA atlas')
ggsave(file.path(fig,'04_validation_umap.pdf'),p,width=113,height=96,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'04_validation_umap.png'),p,width=113,height=96,units='mm',device=ragg::agg_png,dpi=300)
p<-FeaturePlot(seu,features='FKBP10',cols=c('#E2E6EB','#AA3455'),pt.size=.45,order=TRUE,raster=FALSE)+PAPER_THEME+labs(title='FKBP10')
ggsave(file.path(fig,'04_validation_FKBP10_feature.pdf'),p,width=105,height=92,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'04_validation_FKBP10_feature.png'),p,width=105,height=92,units='mm',device=ragg::agg_png,dpi=300)
p<-DotPlot(seu,features=unique(c('FKBP10','PLOD2','SERPINH1','P4HB','COLGALT1','SOX9',unlist(AUTHOR_MARKERS))),cols=c('#E5EAF0','#B34460'),dot.scale=4)+PAPER_THEME+RotatedAxis()+labs(x=NULL,y=NULL)
ggsave(file.path(fig,'04_validation_marker_dotplot.pdf'),p,width=185,height=78,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'04_validation_marker_dotplot.png'),p,width=185,height=78,units='mm',device=ragg::agg_png,dpi=300)


meta<-as.data.table(seu[[]],keep.rownames='cell');tab<-meta[,.(n_cells=.N),by=.(sample_id,celltype)];tab[,fraction:=n_cells/sum(n_cells),by=sample_id]
fwrite(tab,file.path(out,'validation_cell_proportions.tsv'),sep='\t');fwrite(meta,file.path(out,'validation_cell_metadata.tsv'),sep='\t')
p<-ggplot(tab,aes(sample_id,fraction,fill=celltype))+geom_col(width=.85)+scale_fill_manual(values=PAL)+
 scale_y_continuous(labels=scales::percent_format())+labs(x=NULL,y='Cell proportion',fill=NULL)+theme(axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(fig,'04_validation_cell_proportions.pdf'),p,width=135,height=85,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'04_validation_cell_proportions.png'),p,width=135,height=85,units='mm',device=ragg::agg_png,dpi=300)
vals<-FetchData(seu,vars='FKBP10');meta[,FKBP10:=vals$FKBP10]
summ<-meta[,.(n_cells=.N,mean_expression=mean(FKBP10),detection_rate=mean(FKBP10>0)),by=.(sample_id,celltype)]
fwrite(summ,file.path(out,'validation_donor_celltype_FKBP10.tsv'),sep='\t')
p<-ggplot(summ,aes(celltype,sample_id,color=mean_expression,size=detection_rate))+
 geom_point()+scale_color_gradient(low='#DBE4EF',high='#A83C5C')+scale_size_area(max_size=5)+
 labs(x=NULL,y=NULL,color='Mean expression',size='Detection rate')+theme(axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(fig,'04_validation_donor_expression_bubble.pdf'),p,width=130,height=92,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'04_validation_donor_expression_bubble.png'),p,width=130,height=92,units='mm',device=ragg::agg_png,dpi=300)
print(summ[celltype=='Fibroblasts']);writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

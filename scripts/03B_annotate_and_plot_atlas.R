
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(data.table);library(Matrix);library(ComplexHeatmap);library(circlize)})
out<-'result/03_singlecell_atlas';fig<-'figure/03_singlecell_atlas'
seu<-readRDS(file.path(out,'03_atlas_scored.rds'))


map<-c('0'='T cells','1'='Tumor epithelial','2'='T cells','3'='Tumor epithelial',
 '4'='Macrophages','5'='Tumor epithelial','6'='Tumor epithelial','7'='Macrophages',
 '8'='Endothelial','9'='B cells','10'='Dendritic','11'='T cells','12'='Hepatocytes',
 '13'='Fibroblasts','14'='B cells','15'='Dendritic','16'='Cholangiocytes',
 '17'='Tumor epithelial','18'='Hepatocytes')
seu$celltype<-unname(map[as.character(seu$seurat_clusters)])
dat<-LayerData(seu,assay='RNA',layer='data')

nk_signal<-Matrix::colSums(dat[intersect(c('FGFBP2','KLRF1','GNLY'),rownames(dat)),,drop=FALSE])
nk<-seu$celltype=='T cells' & seu[['NK cells_UCell']][,1]>seu[['T cells_UCell']][,1] & nk_signal>0
seu$celltype[nk]<-'NK cells'

seu$celltype[as.character(seu$seurat_clusters)=='1' & seu$condition=='Adjacent']<-'Cholangiocytes'
seu$celltype<-factor(seu$celltype,levels=names(PAL)[names(PAL)%in%unique(seu$celltype)])
Idents(seu)<-seu$celltype
fwrite(data.table(cluster=names(map),celltype=map),file.path(out,'reviewed_cluster_annotation.tsv'),sep='\t')
md<-as.data.table(seu[[]],keep.rownames='cell');md[,FKBP10:=as.numeric(dat['FKBP10',cell])]
fwrite(md,file.path(out,'03_cell_metadata_annotated.tsv'),sep='\t')
if(!file.exists(file.path(out,'03_atlas_annotated.rds'))) saveRDS(seu,file.path(out,'03_atlas_annotated.rds'),compress=FALSE)


for(red in c('umap','tsne')) {
 p<-DimPlot(seu,reduction=red,group.by='celltype',cols=PAL,label=TRUE,label.size=2.5,repel=TRUE,
            pt.size=.12,raster=FALSE)+PAPER_THEME+NoLegend()+labs(title=paste('iCCA cellular atlas:',toupper(red)))
 ggsave(file.path(fig,paste0('03_',red,'_author_celltypes.pdf')),p,width=120,height=100,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('03_',red,'_author_celltypes.png')),p,width=120,height=100,units='mm',device=ragg::agg_png,dpi=300)
}
p<-DimPlot(seu,group.by='condition',cols=GROUP_PAL,pt.size=.12,raster=FALSE)+PAPER_THEME+labs(title='Tissue origin')
ggsave(file.path(fig,'03_umap_tissue_origin.pdf'),p,width=125,height=95,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'03_umap_tissue_origin.png'),p,width=125,height=95,units='mm',device=ragg::agg_png,dpi=300)
for(g in c('FKBP10','PLOD2','SERPINH1','SOX9')) {
 p<-FeaturePlot(seu,features=g,cols=c('#E3E7ED','#AA3657'),order=TRUE,pt.size=.12,raster=FALSE)+PAPER_THEME+labs(title=g)
 ggsave(file.path(fig,paste0('03_',g,'_feature.pdf')),p,width=105,height=92,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('03_',g,'_feature.png')),p,width=105,height=92,units='mm',device=ragg::agg_png,dpi=300)
}


features<-intersect(unique(c(unlist(AUTHOR_MARKERS),'FKBP10','PLOD2','SERPINH1','COLGALT1')),rownames(seu))
p<-DotPlot(seu,features=features,cols=c('#E4EAF0','#B34460'),dot.scale=4)+PAPER_THEME+RotatedAxis()+labs(x=NULL,y=NULL,title='Original-study markers and candidate genes')
ggsave(file.path(fig,'03_original_marker_dotplot_annotated.pdf'),p,width=190,height=85,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'03_original_marker_dotplot_annotated.png'),p,width=190,height=85,units='mm',device=ragg::agg_png,dpi=300)
avg<-AverageExpression(seu,features=features,group.by='celltype',assays='RNA',layer='data',verbose=FALSE)$RNA
hm<-t(scale(t(log1p(avg))))
fwrite(as.data.table(hm,keep.rownames='gene'),file.path(out,'03_marker_heatmap_source.tsv'),sep='\t')
ht<-Heatmap(hm,name='Z-score',col=colorRamp2(c(-2,0,2),c('#5783AD','#FAFAF7','#C96966')),
 cluster_columns=FALSE,row_names_gp=grid::gpar(fontsize=7,fontfamily=FONT),
 column_names_gp=grid::gpar(fontsize=7,fontfamily=FONT),column_names_rot=45)
cairo_pdf(file.path(fig,'03_marker_expression_heatmap.pdf'),width=5.8,height=6.5,family=FONT);draw(ht);dev.off()
ragg::agg_png(file.path(fig,'03_marker_expression_heatmap.png'),width=5.8,height=6.5,units='in',res=300);draw(ht);dev.off()


prop<-md[,.(n_cells=.N),by=.(sample_id,donor_id,condition,celltype)];prop[,fraction:=n_cells/sum(n_cells),by=sample_id]
fwrite(prop,file.path(out,'03_cell_proportions.tsv'),sep='\t')
p<-ggplot(prop,aes(sample_id,fraction,fill=celltype))+geom_col(width=.83)+scale_fill_manual(values=PAL)+
 scale_y_continuous(labels=scales::percent_format())+labs(x=NULL,y='Cell proportion',fill=NULL)+
 theme(axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(fig,'03_cell_proportions_by_library.pdf'),p,width=155,height=90,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'03_cell_proportions_by_library.png'),p,width=155,height=90,units='mm',device=ragg::agg_png,dpi=300)
summ<-md[,.(n_cells=.N,mean_expression=mean(FKBP10),detection_rate=mean(FKBP10>0)),by=.(donor_id,condition,celltype)]
fwrite(summ,file.path(out,'03_donor_celltype_FKBP10.tsv'),sep='\t')
p<-ggplot(summ,aes(celltype,paste(donor_id,condition),size=detection_rate,color=mean_expression))+
 geom_point()+scale_color_gradient(low='#DFE6EF',high='#AD3757')+scale_size_area(max_size=5)+
 labs(x=NULL,y=NULL,color='Mean expression',size='Detection rate')+theme(axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(fig,'03_FKBP10_donor_celltype_bubble.pdf'),p,width=140,height=100,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'03_FKBP10_donor_celltype_bubble.png'),p,width=140,height=100,units='mm',device=ragg::agg_png,dpi=300)
print(table(seu$celltype));print(summ[celltype=='Fibroblasts'])


source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(data.table);library(Matrix);library(ggrepel);library(ComplexHeatmap);library(circlize)})
out<-'result/05_CAF_states';fig<-'figure/05_CAF_states'
caf<-readRDS(file.path(out,'05_CAF_reclustered.rds'))


caf<-subset(caf,subset=!seurat_clusters%in%c('7','10'))
state_map<-c('0'='vCAF','1'='vCAF','2'='mCAF','3'='Lipid-associated','4'='eCAF','5'='iCAF','6'='apCAF','8'='vCAF','9'='mCAF')
caf$caf_state<-factor(unname(state_map[as.character(caf$seurat_clusters)]),levels=c('vCAF','mCAF','iCAF','apCAF','eCAF','Lipid-associated'))
Idents(caf)<-caf$caf_state

fwrite(data.table(cluster=names(state_map),caf_state=state_map),file.path(out,'reviewed_CAF_annotation.tsv'),sep='\t')
saveRDS(caf,file.path(out,'05_CAF_annotated.rds'),compress=FALSE)
md<-as.data.table(caf[[]],keep.rownames='cell');x<-LayerData(caf,assay='RNA',layer='data')
md[,FKBP10:=as.numeric(x['FKBP10',cell])];fwrite(md,file.path(out,'CAF_annotated_cell_metadata.tsv'),sep='\t')


for(red in c('umap','tsne')) {
 p<-DimPlot(caf,reduction=red,group.by='caf_state',cols=CAF_PAL,label=TRUE,label.size=2.5,repel=TRUE,pt.size=.22,raster=FALSE)+
    PAPER_THEME+NoLegend()+labs(title=paste('CAF states:',toupper(red)))
 ggsave(file.path(fig,paste0('05_CAF_',red,'.pdf')),p,width=115,height=98,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('05_CAF_',red,'.png')),p,width=115,height=98,units='mm',device=ragg::agg_png,dpi=300)
}
for(g in intersect(c('FKBP10','PLOD2','SERPINH1','POSTN','FBLN1','MCAM'),rownames(caf))) {
 p<-FeaturePlot(caf,features=g,cols=c('#E1E6EC','#AD3659'),pt.size=.22,order=TRUE,raster=FALSE)+PAPER_THEME+labs(title=g)
 ggsave(file.path(fig,paste0('05_CAF_',g,'_feature.pdf')),p,width=105,height=92,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('05_CAF_',g,'_feature.png')),p,width=105,height=92,units='mm',device=ragg::agg_png,dpi=300)
}
features<-intersect(unique(c('ACTA2','COL1A2','PDGFRB',unlist(AUTHOR_CAF_MARKERS),'APOE','FKBP10','PLOD2','SERPINH1')),rownames(caf))
p<-DotPlot(caf,features=features,cols=c('#E4EAF0','#B24360'),dot.scale=4)+PAPER_THEME+RotatedAxis()+labs(x=NULL,y=NULL,title='CAF markers from the original study')
ggsave(file.path(fig,'05_CAF_original_marker_dotplot.pdf'),p,width=190,height=78,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'05_CAF_original_marker_dotplot.png'),p,width=190,height=78,units='mm',device=ragg::agg_png,dpi=300)


avg<-AverageExpression(caf,features=features,group.by='caf_state',assays='RNA',layer='data',verbose=FALSE)$RNA
hm<-t(scale(t(log1p(avg))));fwrite(as.data.table(hm,keep.rownames='gene'),file.path(out,'CAF_marker_heatmap_source.tsv'),sep='\t')
ht<-Heatmap(hm,name='Z-score',col=colorRamp2(c(-2,0,2),c('#5484B1','#FAFAF7','#CA6965')),
 cluster_columns=FALSE,row_names_gp=grid::gpar(fontsize=7,fontfamily=FONT),column_names_gp=grid::gpar(fontsize=7,fontfamily=FONT),column_names_rot=45)
cairo_pdf(file.path(fig,'05_CAF_marker_heatmap.pdf'),width=5.7,height=6.0,family=FONT);draw(ht);dev.off()
ragg::agg_png(file.path(fig,'05_CAF_marker_heatmap.png'),width=5.7,height=6,units='in',res=300);draw(ht);dev.off()
summ<-md[,.(n_cells=.N,mean_expression=mean(FKBP10),detection_rate=mean(FKBP10>0)),by=.(sample_id,dataset,caf_state)]
fwrite(summ,file.path(out,'CAF_FKBP10_state_summary.tsv'),sep='\t')
p<-ggplot(summ,aes(caf_state,sample_id,color=mean_expression,size=detection_rate))+geom_point()+
 scale_color_gradient(low='#DFE7F0',high='#AB3859')+scale_size_area(max_size=5)+
 labs(x=NULL,y=NULL,color='Mean FKBP10',size='Detection rate')+theme(axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(fig,'05_CAF_FKBP10_by_patient_bubble.pdf'),p,width=125,height=100,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'05_CAF_FKBP10_by_patient_bubble.png'),p,width=125,height=100,units='mm',device=ragg::agg_png,dpi=300)


de<-FindMarkers(caf,ident.1='mCAF',ident.2='vCAF',min.pct=.1,logfc.threshold=0,max.cells.per.ident=700,verbose=FALSE)
de<-as.data.table(de,keep.rownames='gene');de[,direction:=fifelse(p_val_adj<.05&avg_log2FC>.5,'mCAF',fifelse(p_val_adj<.05&avg_log2FC< -.5,'vCAF','NS'))]
de[,neglogFDR:=-log10(pmax(p_val_adj,1e-100))];fwrite(de,file.path(out,'mCAF_vs_vCAF_markers.tsv'),sep='\t')
labels<-unique(c(intersect(c('FKBP10','PLOD2','SERPINH1','POSTN','COL1A1','COL1A2','MCAM','RGS5','MYH11'),de$gene),de[order(p_val_adj),head(gene,5)]))
p<-ggplot(de,aes(avg_log2FC,neglogFDR,color=direction))+ggrastr::geom_point_rast(size=.45,alpha=.55,raster.dpi=300)+
 geom_vline(xintercept=c(-.5,.5),linetype=2,color='#B5BBC2',linewidth=.3)+
 geom_label_repel(data=de[gene%in%labels],aes(label=gene),size=2.2,color='#333B45',fill='white',label.size=0,show.legend=FALSE,
                  max.overlaps=30,box.padding=.45,seed=20261113)+
 scale_color_manual(values=c(mCAF='#CC6A63',vCAF='#5489B6',NS='#CCD2D8'))+
 labs(x=expression(log[2]~fold~change),y=expression(-log[10]~adjusted~P),color=NULL,title='Matrix versus vascular CAF markers')
ggsave(file.path(fig,'05_mCAF_vs_vCAF_volcano.pdf'),p,width=120,height=103,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'05_mCAF_vs_vCAF_volcano.png'),p,width=120,height=103,units='mm',device=ragg::agg_png,dpi=300)
print(table(caf$caf_state));print(summ)



source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(CellChat);library(data.table);library(Matrix);library(ComplexHeatmap)})
out<-'result/07_cellchat';fig<-'figure/07_cellchat';dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
future::plan('sequential')


if(file.exists(file.path(out,'07_CellChat_tumor.rds'))) cc<-readRDS(file.path(out,'07_CellChat_tumor.rds')) else {
 seu<-readRDS('result/03_singlecell_atlas/03_atlas_annotated.rds')
 md<-as.data.table(seu[[]],keep.rownames='cell');md<-md[condition=='Tumor']
 md<-md[,if(.N>=10).SD else NULL,by=celltype]
 set.seed(20261113);md<-md[,if(.N>600).SD[sample(.N,600)] else .SD,by=celltype]
 selected<-md$cell;expr<-LayerData(seu,assay='RNA',layer='data')[,selected,drop=FALSE]
 meta<-as.data.frame(md[,.(cell,celltype,sample_id,donor_id)]);rownames(meta)<-meta$cell;meta$celltype<-droplevels(factor(meta$celltype))
 fwrite(as.data.table(meta),file.path(out,'CellChat_input_cells.tsv'),sep='\t');rm(seu,md);gc()
 cc<-createCellChat(object=expr,meta=meta,group.by='celltype');cc@DB<-CellChatDB.human
 cc<-subsetData(cc);cc<-identifyOverExpressedGenes(cc);cc<-identifyOverExpressedInteractions(cc)
 cc<-computeCommunProb(cc,type='truncatedMean',trim=.1,population.size=FALSE,raw.use=TRUE,nboot=100,seed.use=20261113)
 cc<-filterCommunication(cc,min.cells=10);cc<-computeCommunProbPathway(cc);cc<-aggregateNet(cc)
 cc<-netAnalysis_computeCentrality(cc,slot.name='netP')
 saveRDS(cc,file.path(out,'07_CellChat_tumor.rds'))
}
lr<-subsetCommunication(cc);fwrite(as.data.table(lr),file.path(out,'CellChat_ligand_receptor.tsv'),sep='\t')
fwrite(data.table(pathway=cc@netP$pathways),file.path(out,'CellChat_significant_pathways.tsv'),sep='\t')
sizes<-as.numeric(table(cc@idents));names(sizes)<-levels(cc@idents);cols<-PAL[levels(cc@idents)]
fwrite(data.table(celltype=names(sizes),n_cells=sizes),file.path(out,'CellChat_group_sizes.tsv'),sep='\t')


for(metric in c('count','weight')) {
 net<-cc@net[[metric]]
 cairo_pdf(file.path(fig,paste0('07_global_',metric,'_circle.pdf')),width=5.3,height=5.0,family=FONT)
 par(mar=c(1,1,2,1),family=FONT,cex=.7)
 netVisual_circle(net,vertex.weight=sizes,weight.scale=TRUE,label.edge=FALSE,color.use=cols,
                  vertex.label.cex=.8,title.name=ifelse(metric=='count','Interaction number','Interaction strength'))
 dev.off()
 ragg::agg_png(file.path(fig,paste0('07_global_',metric,'_circle.png')),width=5.3,height=5,units='in',res=300)
 par(mar=c(1,1,2,1),family=FONT,cex=.7)
 netVisual_circle(net,vertex.weight=sizes,weight.scale=TRUE,label.edge=FALSE,color.use=cols,
                  vertex.label.cex=.8,title.name=ifelse(metric=='count','Interaction number','Interaction strength'))
 dev.off()
 fwrite(as.data.table(net,keep.rownames='source'),file.path(out,paste0('global_',metric,'_source.tsv')),sep='\t')
}


net<-matrix(0,nrow=nrow(cc@net$weight),ncol=ncol(cc@net$weight),dimnames=dimnames(cc@net$weight))
if('Fibroblasts'%in%rownames(net)) {
 net['Fibroblasts',]<-cc@net$weight['Fibroblasts',]
 cairo_pdf(file.path(fig,'07_CAF_outgoing_circle.pdf'),width=5.3,height=5,family=FONT);par(mar=c(1,1,2,1),family=FONT,cex=.7)
 netVisual_circle(net,vertex.weight=sizes,weight.scale=TRUE,label.edge=FALSE,color.use=cols,vertex.label.cex=.8,title.name='Fibroblast outgoing signals');dev.off()
 ragg::agg_png(file.path(fig,'07_CAF_outgoing_circle.png'),width=5.3,height=5,units='in',res=300);par(mar=c(1,1,2,1),family=FONT,cex=.7)
 netVisual_circle(net,vertex.weight=sizes,weight.scale=TRUE,label.edge=FALSE,color.use=cols,vertex.label.cex=.8,title.name='Fibroblast outgoing signals');dev.off()
}
for(path in intersect(c('COLLAGEN','FN1','LAMININ','TGFb','THBS'),cc@netP$pathways)) {
 cairo_pdf(file.path(fig,paste0('07_',path,'_circle.pdf')),width=5.3,height=5,family=FONT);par(family=FONT,cex=.7,mar=c(1,1,2,1))
 netVisual_aggregate(cc,signaling=path,layout='circle',color.use=cols,vertex.label.cex=.8);dev.off()
 ragg::agg_png(file.path(fig,paste0('07_',path,'_circle.png')),width=5.3,height=5,units='in',res=300);par(family=FONT,cex=.7,mar=c(1,1,2,1))
 netVisual_aggregate(cc,signaling=path,layout='circle',color.use=cols,vertex.label.cex=.8);dev.off()
}
if('COLLAGEN'%in%cc@netP$pathways) {
 cairo_pdf(file.path(fig,'07_COLLAGEN_chord.pdf'),width=5.8,height=5.3,family=FONT);par(family=FONT,cex=.7)
 netVisual_aggregate(cc,signaling='COLLAGEN',layout='chord',color.use=cols,lab.cex=.65);dev.off()
 ragg::agg_png(file.path(fig,'07_COLLAGEN_chord.png'),width=5.8,height=5.3,units='in',res=300);par(family=FONT,cex=.7)
 netVisual_aggregate(cc,signaling='COLLAGEN',layout='chord',color.use=cols,lab.cex=.65);dev.off()
}


paths<-intersect(c('COLLAGEN','FN1','LAMININ'),cc@netP$pathways)
if(length(paths)&&'Fibroblasts'%in%levels(cc@idents)) {
 p<-netVisual_bubble(cc,sources.use='Fibroblasts',targets.use=intersect(c('Tumor epithelial','Endothelial','Macrophages','Dendritic'),levels(cc@idents)),
    signaling=paths,remove.isolate=TRUE,angle.x=40,font.size=8)+PAPER_THEME
 ggsave(file.path(fig,'07_CAF_ECM_ligand_receptor_bubble.pdf'),p,width=165,height=165,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,'07_CAF_ECM_ligand_receptor_bubble.png'),p,width=165,height=165,units='mm',device=ragg::agg_png,dpi=300)
}
print(head(lr[order(lr$prob,decreasing=TRUE),],15));writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

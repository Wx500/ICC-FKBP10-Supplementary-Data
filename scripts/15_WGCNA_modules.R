

source('scripts/00_setup.R')
suppressPackageStartupMessages({library(WGCNA);library(data.table);library(ComplexHeatmap);library(circlize);library(ggrepel);library(igraph);library(ggraph)})
set.seed(20261114);allowWGCNAThreads(nThreads=4)
out<-'result/15_WGCNA';fig<-'figure/15_WGCNA';dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
inp<-readRDS('result/14_extension_inputs/14_extension_inputs.rds')
mad_scores<-apply(inp$train_expr,1,mad);selected<-names(sort(mad_scores[mad_scores>0],decreasing=TRUE))[1:5000]
if(!'FKBP10'%in%selected)selected<-unique(c(selected,'FKBP10'))
dat<-t(inp$train_expr[selected,,drop=FALSE]);qc<-goodSamplesGenes(dat,verbose=2);dat<-dat[qc$goodSamples,qc$goodGenes,drop=FALSE]
fwrite(data.table(sample_id=rownames(dat)),file.path(out,'WGCNA_samples.tsv'),sep='\t');fwrite(data.table(gene=colnames(dat),MAD=mad_scores[colnames(dat)]),file.path(out,'WGCNA_genes.tsv'),sep='\t')
if(file.exists(file.path(out,'15_network.rds')))net<-readRDS(file.path(out,'15_network.rds')) else {
 powers<-c(1:10,seq(12,30,2));sft<-pickSoftThreshold(dat,powerVector=powers,networkType='signed',corFnc='bicor',corOptions=list(maxPOutliers=.05),verbose=2)
 fits<-as.data.table(sft$fitIndices);fwrite(fits,file.path(out,'soft_threshold_fit.tsv'),sep='\t')
 eligible<-fits[abs(SFT.R.sq)>=.8&slope<0&mean.k.>=1,Power];power<-if(length(eligible))min(eligible)else 12
 writeLines(paste('Power',power,'selection: first R2>=0.8 with negative slope and mean connectivity>=1; fallback signed power=12'),file.path(out,'network_parameters.txt'))
 net<-blockwiseModules(dat,power=power,networkType='signed',TOMType='signed',corType='bicor',maxPOutliers=.05,
 maxBlockSize=6000,minModuleSize=30,deepSplit=2,mergeCutHeight=.25,pamRespectsDendro=FALSE,
 numericLabels=FALSE,saveTOMs=TRUE,saveTOMFileBase=file.path(out,'15_signed_TOM'),randomSeed=20261114,verbose=3,nThreads=4)
 saveRDS(net,file.path(out,'15_network.rds'))
}
colors<-net$colors;names(colors)<-colnames(dat);target_module<-unname(colors['FKBP10']);writeLines(target_module,file.path(out,'FKBP10_module.txt'))
MEs<-orderMEs(net$MEs);fwrite(as.data.table(MEs,keep.rownames='sample_id'),file.path(out,'module_eigengenes.tsv'),sep='\t')
fwrite(data.table(gene=names(colors),module=colors),file.path(out,'gene_modules.tsv'),sep='\t')


fits<-fread(file.path(out,'soft_threshold_fit.tsv'))
p<-ggplot(fits,aes(Power,-sign(slope)*SFT.R.sq))+geom_line(color='#7594B4',linewidth=.5)+geom_point(color='#B44964',size=1.7)+
 geom_text_repel(aes(label=Power),size=2.3,seed=20261114)+geom_hline(yintercept=.8,linetype=2,color='#A5ACB4',linewidth=.3)+
 labs(x='Soft-threshold power',y='Signed scale-free topology fit',title='Signed WGCNA network')+PAPER_THEME
ggsave(file.path(fig,'15_soft_threshold.pdf'),p,width=110,height=90,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'15_soft_threshold.png'),p,width=110,height=90,units='mm',device=ragg::agg_png,dpi=300,bg='white')
cairo_pdf(file.path(fig,'15_gene_dendrogram_modules.pdf'),width=7,height=3.3,family=FONT);par(cex=.7,family=FONT)
plotDendroAndColors(net$dendrograms[[1]],colors[net$blockGenes[[1]]],'Modules',dendroLabels=FALSE,hang=.03,addGuide=TRUE,guideHang=.05,main='Tumor-only gene co-expression modules');dev.off()
ragg::agg_png(file.path(fig,'15_gene_dendrogram_modules.png'),width=7,height=3.3,units='in',res=300);par(cex=.7,family=FONT)
plotDendroAndColors(net$dendrograms[[1]],colors[net$blockGenes[[1]]],'Modules',dendroLabels=FALSE,hang=.03,addGuide=TRUE,guideHang=.05,main='Tumor-only gene co-expression modules');dev.off()


cl<-inp$train_cl[match(rownames(MEs),sample_id)]
traits<-data.frame(Fibroblast=cl$CAF_proxy,Collagen=colMeans(inp$train_ranks[inp$collagen,rownames(MEs),drop=FALSE]),Male=cl$male,Vascular=cl$vascular)
cm<-stats::cor(MEs,traits,use='pairwise.complete.obs',method='spearman')
fwrite(as.data.table(cm,keep.rownames='module'),file.path(out,'module_trait_correlations.tsv'),sep='\t')
ht<-Heatmap(cm,name='rho',col=colorRamp2(c(-1,0,1),c('#4C81B1','#FAFAF6','#C96765')),cluster_rows=TRUE,cluster_columns=FALSE,
 row_names_gp=grid::gpar(fontfamily=FONT,fontsize=7),column_names_gp=grid::gpar(fontfamily=FONT,fontsize=8),column_names_rot=40,
 cell_fun=function(j,i,x,y,w,h,fill)grid::grid.text(sprintf('%.2f',cm[i,j]),x,y,gp=grid::gpar(fontsize=7,fontfamily=FONT)))
cairo_pdf(file.path(fig,'15_module_trait_heatmap.pdf'),width=5.2,height=max(4,nrow(cm)*.18),family=FONT);draw(ht);dev.off()
ragg::agg_png(file.path(fig,'15_module_trait_heatmap.png'),width=5.2,height=max(4,nrow(cm)*.18),units='in',res=300);draw(ht);dev.off()

if(target_module!='grey') {
 genes<-names(colors)[colors==target_module];me<-MEs[[paste0('ME',target_module)]]
 membership<-as.numeric(WGCNA::bicor(dat[,genes,drop=FALSE],me,maxPOutliers=.05))
 gs<-as.numeric(stats::cor(dat[,genes,drop=FALSE],traits$Collagen,method='spearman'))
 hubs<-data.table(gene=genes,kME=membership,Collagen_rho=gs);setorder(hubs,-kME)
 fwrite(hubs,file.path(out,'FKBP10_module_hubs.tsv'),sep='\t')
 p<-ggplot(hubs,aes(kME,Collagen_rho))+geom_point(size=.7,alpha=.6,color='#628CAD')+
  geom_point(data=hubs[gene=='FKBP10'],color='#B83F62',size=2)+
  geom_text_repel(data=hubs[gene%in%c('FKBP10','PLOD2','SERPINH1','COL1A1','COL1A2','POSTN')],aes(label=gene),size=2.5,seed=20261114)+
  labs(x='Module membership (kME)',y='Association with collagen program',title=paste('FKBP10 module:',target_module))+PAPER_THEME
 ggsave(file.path(fig,'15_FKBP10_module_membership.pdf'),p,width=118,height=95,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,'15_FKBP10_module_membership.png'),p,width=118,height=95,units='mm',device=ragg::agg_png,dpi=300,bg='white')

 top<-unique(c(head(hubs$gene,29),'FKBP10'));cx<-WGCNA::bicor(dat[,top,drop=FALSE],maxPOutliers=.05)
 edges<-as.data.table(as.table(cx));setnames(edges,c('from','to','weight'));edges<-edges[as.character(from)<as.character(to)&weight>.4][order(-weight)][1:min(.N,60)]
 nodes<-data.table(name=top,target=ifelse(top=='FKBP10','FKBP10','Other'))
 fwrite(edges,file.path(out,'hub_network_edges.tsv'),sep='\t');fwrite(nodes,file.path(out,'hub_network_nodes.tsv'),sep='\t')
 gr<-graph_from_data_frame(edges,directed=FALSE,vertices=nodes);set.seed(20261114)
 p<-ggraph(gr,layout='fr')+geom_edge_link(aes(width=weight),color='#B8C8D5',alpha=.6,show.legend=FALSE)+
  geom_node_point(aes(color=target),size=2.5)+geom_node_text(aes(label=name),repel=TRUE,size=2.5,family=FONT)+
  scale_color_manual(values=c(FKBP10='#B83F62',Other='#638FB3'))+scale_edge_width(range=c(.2,1.1))+
  theme_void(base_size=8,base_family=FONT)+theme(legend.position='none',plot.margin=margin(12,16,12,16))+labs(title='FKBP10-module hub co-expression')
 ggsave(file.path(fig,'15_FKBP10_hub_network.pdf'),p,width=145,height=120,units='mm',device=cairo_pdf,bg='white')
 ggsave(file.path(fig,'15_FKBP10_hub_network.png'),p,width=145,height=120,units='mm',device=ragg::agg_png,dpi=300,bg='white')
}


if(!file.exists(file.path(out,'15_module_preservation.rds'))) {
 external_dat<-t(inp$test_expr[colnames(dat),,drop=FALSE]);external_qc<-goodSamplesGenes(external_dat,verbose=2)
 kept<-colnames(dat)[external_qc$goodGenes]
 fwrite(data.table(gene=colnames(dat),retained_for_preservation=external_qc$goodGenes),file.path(out,'preservation_gene_eligibility.tsv'),sep='\t')
 multi<-list(EMTAB=list(data=dat[,kept,drop=FALSE]),GSE107943=list(data=external_dat[external_qc$goodSamples,kept,drop=FALSE]))
 pres<-modulePreservation(multi,multiColor=list(EMTAB=colors[kept]),referenceNetworks=1,nPermutations=100,
  networkType='signed',corFnc='bicor',corOptions='use="p", maxPOutliers=0.05',randomSeed=20261114,
  maxModuleSize=500,maxGoldModuleSize=500,savePermutedStatistics=FALSE,verbose=2)
 saveRDS(pres,file.path(out,'15_module_preservation.rds'))
}else pres<-readRDS(file.path(out,'15_module_preservation.rds'))
z<-as.data.table(pres$preservation$Z[[1]][[2]],keep.rownames='module');fwrite(z,file.path(out,'external_module_preservation.tsv'),sep='\t')
p<-ggplot(z[!module%in%c('grey','gold')],aes(moduleSize,Zsummary.pres,color=module==target_module))+
 geom_hline(yintercept=c(2,10),linetype=2,color='#ADB4BD',linewidth=.3)+geom_point(size=2)+
 geom_text_repel(aes(label=module),size=2.4,seed=20261114)+scale_color_manual(values=c('FALSE'='#7091AF','TRUE'='#BB4765'))+
 labs(x='Module size',y='External preservation Z-summary',title='Module preservation: independent RNA-seq')+PAPER_THEME+theme(legend.position='none')
ggsave(file.path(fig,'15_external_module_preservation.pdf'),p,width=125,height=100,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'15_external_module_preservation.png'),p,width=125,height=100,units='mm',device=ragg::agg_png,dpi=300,bg='white')
print(list(target_module=target_module,module_sizes=table(colors)));print(z[module==target_module])
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

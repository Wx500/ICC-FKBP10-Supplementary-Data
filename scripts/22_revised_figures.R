
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(ggrepel);library(ggrastr);library(CellChat)})
root <- Sys.getenv('ICCA_REVISION_DIR','submission/20261214_revision')
fig <- file.path(root,'figures','main')
supp <- file.path(root,'figures','supplement')
data <- file.path(root,'source_data')
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
sty <- theme_classic(base_size=9,base_family='Arial') +
  theme(plot.title=element_text(size=9,face='bold'),axis.text=element_text(size=8),
        legend.text=element_text(size=8),legend.title=element_text(size=8))
atlas <- fread('result/12_plot_source_data/atlas_embedding_expression_source.tsv')
caf <- fread('result/12_plot_source_data/CAF_embedding_expression_source.tsv')
for (panel in c('2a','2b','3a')) {
  df <- if(panel=='3a') copy(caf) else copy(atlas)
  df[, group:=if(panel=='3a') caf_state else celltype]
  df[, x:=if(panel=='2b') tSNE_1 else UMAP_1]
  df[, y:=if(panel=='2b') tSNE_2 else UMAP_2]
  labels <- df[,.(x=median(x),y=median(y)),by=group]
  p <- ggplot(df,aes(x,y,color=group))+
    geom_point_rast(size=.32,alpha=.75,raster.dpi=600)+
    geom_text_repel(data=labels,aes(label=group),size=3,family='Arial',color='#262C35',
      seed=723,max.overlaps=Inf,point.padding=.35,box.padding=.5,show.legend=FALSE)+
    scale_color_manual(values=if(panel=='3a') CAF_PAL else PAL)+
    coord_equal(clip='off')+scale_x_continuous(expand=expansion(mult=.14))+
    scale_y_continuous(expand=expansion(mult=.12))+
    labs(x=if(panel=='2b') 'tSNE 1' else 'UMAP 1',y=if(panel=='2b') 'tSNE 2' else 'UMAP 2')+
    sty+theme(legend.position='none')
  stem <- c('2a'='fig2a_umap_author_celltypes','2b'='fig2b_tsne_author_celltypes','3a'='fig3a_CAF_umap')[[panel]]
  ggsave(file.path(fig,paste0(stem,'.pdf')),p,width=145,height=112,units='mm',device=cairo_pdf,bg='white')
  ggsave(file.path(fig,paste0(stem,'.png')),p,width=145,height=112,units='mm',device=ragg::agg_png,dpi=600,bg='white')
}
for (panel in c('2c','3b')) {
  src <- if(panel=='2c') 'atlas_marker_dotplot_source.tsv' else 'CAF_marker_dotplot_source.tsv'
  markers <- fread(file.path('result/12_plot_source_data',src))
  markers[,features.plot:=factor(features.plot,levels=unique(features.plot))]
  markers[,id:=factor(id,levels=unique(id))]
  p <- ggplot(markers,aes(features.plot,id,size=pct.exp,color=avg.exp.scaled))+
    geom_point()+scale_size_area(max_size=4.4,limits=c(0,100),breaks=c(25,50,75,100))+
    scale_color_gradient2(low='#426E99',mid='#F1F0F1',high='#A3405A',midpoint=0)+
    labs(x=NULL,y=NULL,size='Detected (%)',color='Scaled expression')+sty+
    theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,face='italic'),
          legend.position='bottom',legend.box='horizontal')
  stem <- if(panel=='2c') 'fig2c_original_marker_dotplot_annotated' else 'fig3b_CAF_original_marker_dotplot'
  ggsave(file.path(fig,paste0(stem,'.pdf')),p,width=185,height=if(panel=='2c') 100 else 84,units='mm',device=cairo_pdf,bg='white')
  ggsave(file.path(fig,paste0(stem,'.png')),p,width=185,height=if(panel=='2c') 100 else 84,units='mm',device=ragg::agg_png,dpi=600,bg='white')
}
diff <- fread('result/06_CAF_functional_programs/patient_paired_mCAF_vs_vCAF_DEG.tsv')
labels <- c('FKBP10','PLOD2','SERPINH1','COL1A1','POSTN','MCAM','RGS5','MYH11')
p <- ggplot(diff,aes(log2FC,neglogFDR,color=direction))+
  geom_point_rast(size=.6,alpha=.6,raster.dpi=600)+geom_hline(yintercept=-log10(.05),linetype=2,color='#7C8389')+
  geom_text_repel(data=diff[gene%in%labels],aes(label=gene),seed=25,color='#2C3036',fontface='italic',
                  family='Arial',size=3,max.overlaps=Inf,box.padding=.45,show.legend=FALSE)+
  scale_color_manual(values=c(mCAF='#B34D54',vCAF='#48769D',NS='#BEC6CD'))+
  labs(x=expression(log[2]~fold~change),y=expression(-log[10]~FDR),color=NULL)+sty
ggsave(file.path(fig,'fig3e_patient_paired_CAF_volcano.pdf'),p,width=150,height=108,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'fig3e_patient_paired_CAF_volcano.png'),p,width=150,height=108,units='mm',device=ragg::agg_png,dpi=600,bg='white')

deltas <- fread(file.path(data,'donor_paired_differences.tsv'))
deltas[,gene:=factor(gene,levels=labels[1:5])]
p <- ggplot(deltas,aes(gene,donor_id,fill=delta_logCPM))+
  geom_tile(color='white',linewidth=.65)+
  geom_text(aes(label=sprintf('%+.2f',delta_logCPM)),size=3,family='Arial')+
  scale_fill_gradient2(low='#6795BD',mid='white',high='#CF766F',midpoint=0)+
  labs(x=NULL,y='Donor',fill='mCAF minus vCAF\n(log2 CPM)')+sty+
  theme(axis.text.x=element_text(face='italic'),axis.ticks=element_blank())
ggsave(file.path(fig,'fig3f_donor_paired_differences.pdf'),p,width=142,height=72,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'fig3f_donor_paired_differences.png'),p,width=142,height=72,units='mm',device=ragg::agg_png,dpi=600,bg='white')

loo <- fread(file.path(data,'leave_one_donor_out.tsv'))
loo[, gene:=factor(gene,levels=rev(labels[1:5]))]
loo[, refit:=factor(excluded_donor,levels=c('None','ICC18','ICC23','ICC24','ICC32'),
                    labels=c('All donors','Exclude ICC18','Exclude ICC23','Exclude ICC24','Exclude ICC32'))]
p <- ggplot(loo,aes(logFC,gene,color=refit,shape=refit))+
  geom_vline(xintercept=0,color='#98A1A9',linetype=2)+
  geom_point(position=position_dodge(width=.66),size=2.5,na.rm=TRUE)+
  scale_color_manual(values=c('#262F3B','#6D8CA5','#53968D','#BB4053','#9274A3'))+
  labs(x=expression(Paired~log[2]~fold~change~'(mCAF vs vCAF)'),y=NULL,color=NULL,shape=NULL)+sty+
  theme(axis.text.y=element_text(face='italic'),legend.position='bottom',legend.box='vertical')+
  guides(color=guide_legend(nrow=2))
ggsave(file.path(fig,'fig3h_leave_one_donor_out.pdf'),p,width=148,height=112,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'fig3h_leave_one_donor_out.png'),p,width=148,height=112,units='mm',device=ragg::agg_png,dpi=600,bg='white')

mk <- fread('result/05_CAF_states/CAF_marker_heatmap_source.tsv')
heat <- melt(mk,id.vars='gene',variable.name='state',value.name='z')
heat[,gene:=factor(gene,levels=rev(mk$gene))]
p <- ggplot(heat,aes(state,gene,fill=z))+geom_tile()+
  scale_fill_gradient2(low='#4C7EA6',mid='#FAFAF6',high='#AD4D5B')+
  labs(x=NULL,y=NULL,fill='Row Z score')+sty+
  theme(axis.text.x=element_text(angle=30,hjust=1),axis.text.y=element_text(face='italic'),axis.ticks=element_blank())
ggsave(file.path(fig,'fig3g_CAF_marker_heatmap.pdf'),p,width=137,height=180,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'fig3g_CAF_marker_heatmap.png'),p,width=137,height=180,units='mm',device=ragg::agg_png,dpi=600,bg='white')

coverage <- fread(file.path(data,'CAF_state_source_counts.tsv'))
coverage <- coverage[caf_state%in%c('mCAF','vCAF')]
p <- ggplot(coverage,aes(caf_state,reorder(sample_id,N),size=N,color=dataset))+
  geom_point()+geom_text(aes(label=N),size=2.85,family='Arial',nudge_x=.21,color='#2E343B')+
  scale_size_area(max_size=6,guide='none')+scale_color_manual(values=c(GSE138709='#5481AC',GSE142784='#B65B61'))+
  labs(x=NULL,y=NULL,color='Source')+sty+theme(legend.position='bottom')+
  scale_x_discrete(expand=expansion(add=c(.4,.6)))
ggsave(file.path(supp,'figS12a_CAF_state_library_coverage.pdf'),p,width=132,height=112,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(supp,'figS12a_CAF_state_library_coverage.png'),p,width=132,height=112,units='mm',device=ragg::agg_png,dpi=600,bg='white')

scores <- fread(file.path(data,'marker_exclusion_paired.tsv'))
scores[,signature:=factor(signature,levels=c('Collagen_UCell','Collagen_minus_markers_UCell','ERfolding_UCell','ERfolding_minus_markers_UCell'),
  labels=c('Collagen','Collagen\nmarkers removed','ER folding','ER folding\nmarkers removed'))]
p <- ggplot(scores,aes(signature,delta_score,color=donor_id,group=donor_id))+
  geom_hline(yintercept=0,linetype=2,color='#8D949C')+geom_line(linewidth=.4)+geom_point(size=2.4)+
  scale_color_manual(values=c('#496F9F','#53968D','#B64D58','#8770A8'))+
  labs(x=NULL,y='mCAF minus vCAF UCell score',color='Donor')+sty+theme(legend.position='bottom')
ggsave(file.path(supp,'figS12b_marker_excluded_signature_scores.pdf'),p,width=148,height=100,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(supp,'figS12b_marker_excluded_signature_scores.png'),p,width=148,height=100,units='mm',device=ragg::agg_png,dpi=600,bg='white')

traits <- melt(fread('result/15_WGCNA/module_trait_correlations.tsv'),id.vars='module',
               variable.name='trait',value.name='rho')
p <- ggplot(traits,aes(trait,module,fill=rho))+geom_tile(color='white')+
  geom_text(aes(label=sprintf('%.2f',rho)),family='Arial',size=2.8)+
  scale_fill_gradient2(low='#5C89B1',mid='#FAFAF6',high='#CB7976',limits=c(-1,1))+
  labs(x=NULL,y=NULL,fill=expression(Spearman~rho))+sty+
  theme(axis.text.x=element_text(angle=25,hjust=1),axis.ticks=element_blank())
ggsave(file.path(fig,'fig5b_module_trait_heatmap.pdf'),p,width=145,height=118,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'fig5b_module_trait_heatmap.png'),p,width=145,height=118,units='mm',device=ragg::agg_png,dpi=600,bg='white')

go <- fread('result/15B_module_projection/GO_dotplot_source.tsv')
p <- ggplot(go,aes(ratio,reorder(term,ratio),size=Count,color=-log10(p.adjust)))+
  geom_point()+scale_size_area(max_size=5)+scale_color_gradient(low='#527D9F',high='#B34258')+
  labs(x='Gene ratio',y=NULL,color=expression(-log[10]~FDR),size='Genes')+sty
ggsave(file.path(fig,'fig5d_module_GO_dotplot.pdf'),p,width=163,height=111,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'fig5d_module_GO_dotplot.png'),p,width=163,height=111,units='mm',device=ragg::agg_png,dpi=600,bg='white')

cc <- readRDS('result/07_cellchat/07_CellChat_tumor.rds')
sizes <- table(cc@idents)
cols <- PAL[names(sizes)]
outgoing <- cc@net$weight
outgoing[rownames(outgoing)!='Fibroblasts',] <- 0
for (panel in c('6a','6b','6c')) {
  stem <- c('6a'='fig6a_global_count_circle','6b'='fig6b_CAF_outgoing_circle','6c'='fig6c_COLLAGEN_chord')[[panel]]
  for (format in c('pdf','png')) {
    filename <- file.path(fig,paste0(stem,'.',format))
    if(format=='pdf') cairo_pdf(filename,width=6.65,height=6.15,family='Arial',pointsize=10)
    else ragg::agg_png(filename,width=6.65,height=6.15,units='in',res=600,pointsize=10,background='white')
    par(family='Arial',mar=c(1.4,1.4,1.5,1.4),cex=1)
    if(panel=='6c') {
      CellChat::netVisual_aggregate(cc,signaling='COLLAGEN',layout='chord',color.use=cols,lab.cex=.9)
    } else {
      CellChat::netVisual_circle(if(panel=='6a') cc@net$count else outgoing,vertex.weight=as.numeric(sizes),
        weight.scale=TRUE,label.edge=FALSE,color.use=cols,vertex.label.cex=.9,margin=.27)
    }
    dev.off()
  }
}
lr <- fread('result/07_cellchat/CAF_ECM_final_bubble_source.tsv')
top <- lr[,.(max_prob=max(prob)),by=interaction_name_2][order(max_prob),interaction_name_2]
lr[,interaction:=factor(interaction_name_2,levels=top)]
lr[, target:=factor(target,levels=c('Tumor epithelial','Endothelial','Macrophages','Dendritic'))]
p <- ggplot(lr,aes(target,interaction,color=prob,size=p_label))+geom_point()+
  scale_color_gradientn(colors=c('#537FA7','#79AE9F','#E1BC55','#BD5264'))+
  scale_size_manual(values=c(2.1,3.2))+
  labs(x='Receiver cell type',y=NULL,color='Inferred\nprobability',size='Permutation P')+
  sty+theme(axis.text.x=element_text(angle=20,hjust=1),axis.text.y=element_text(size=8))
ggsave(file.path(fig,'fig6d_CAF_ECM_ligand_receptor_bubble.pdf'),p,width=175,height=157,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'fig6d_CAF_ECM_ligand_receptor_bubble.png'),p,width=175,height=157,units='mm',device=ragg::agg_png,dpi=600,bg='white')

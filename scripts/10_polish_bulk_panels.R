
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(ggrepel)})
out<-'result/01_bulk_expression_enrichment';fig<-'figure/01_bulk_expression_enrichment'
for(dataset in c('GSE107943','GSE26566')) {
 tab<-fread(file.path(out,paste0(dataset,ifelse(dataset=='GSE107943','_paired_DEG.tsv','_DEG.tsv'))))
 tab[,neglogFDR:=-log10(pmax(FDR,1e-300))]
 labels<-unique(c(intersect(c('FKBP10','PLOD2','SERPINH1','P4HB','COLGALT1','SOX9'),tab$gene),tab[direction!='NS'][order(FDR),head(gene,6)]))
 p<-ggplot(tab,aes(log2FC,neglogFDR,color=direction))+
  ggrastr::geom_point_rast(size=.38,alpha=.6,raster.dpi=300)+
  geom_vline(xintercept=c(-1,1),linetype=2,color='#A5A9AF',linewidth=.3)+
  geom_hline(yintercept=-log10(.05),linetype=2,color='#A5A9AF',linewidth=.3)+
  geom_label_repel(data=tab[gene%in%labels],aes(label=gene),color='#303B4A',fill='white',
     label.size=.15,size=2.4,max.overlaps=Inf,box.padding=.5,point.padding=.2,
     min.segment.length=0,segment.color='#626B78',seed=20261113,show.legend=FALSE)+
  scale_color_manual(values=c(Down='#4B83B5',NS='#C7CDD4',Up='#D46D65'))+
  labs(x=expression(log[2]~fold~change),y=expression(-log[10]~FDR),color=NULL,
       title=ifelse(dataset=='GSE107943','iCCA: paired RNA-seq','CCA: independent microarray'),
       subtitle=sprintf('Up: %s    Down: %s',sum(tab$direction=='Up'),sum(tab$direction=='Down')))+PAPER_THEME
 ggsave(file.path(fig,paste0('01_',dataset,'_volcano.pdf')),p,width=118,height=105,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('01_',dataset,'_volcano.png')),p,width=118,height=105,units='mm',device=ragg::agg_png,dpi=300)
}
for(ont in c('GO_BP','KEGG')) {
 tab<-fread(file.path(out,paste0(ont,'.tsv')))[order(p.adjust)][seq_len(min(.N,12))]
 tab[,ratio:=vapply(strsplit(GeneRatio,'/'),function(x)as.numeric(x[1])/as.numeric(x[2]),numeric(1))]
 tab[,term:=vapply(Description,function(s)paste(strwrap(s,width=42),collapse='\n'),character(1))]
 tab[,term:=factor(term,levels=rev(unique(term)))];tab[,significance:=-log10(p.adjust)]
 p<-ggplot(tab,aes(ratio,term,size=Count,color=significance))+geom_point(alpha=.95)+
  scale_size_continuous(range=c(2,5))+scale_color_gradient(low='#668DB8',high='#C45F70')+
  scale_x_continuous(expand=expansion(mult=c(.08,.15)))+
  labs(x='Gene ratio',y=NULL,size='Genes',color=expression(-log[10]~FDR),
       title=ifelse(ont=='GO_BP','GO biological processes','KEGG pathways'))+PAPER_THEME+
  theme(axis.text.y=element_text(size=7.5),legend.key.height=grid::unit(4,'mm'))
 ggsave(file.path(fig,paste0('01_',ifelse(ont=='GO_BP','GO_BP','KEGG'),'_dotplot.pdf')),p,width=157,height=145,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('01_',ifelse(ont=='GO_BP','GO_BP','KEGG'),'_dotplot.png')),p,width=157,height=145,units='mm',device=ragg::agg_png,dpi=300)
 fwrite(tab,file.path(out,paste0(ont,'_final_dotplot_source.tsv')),sep='\t')
}

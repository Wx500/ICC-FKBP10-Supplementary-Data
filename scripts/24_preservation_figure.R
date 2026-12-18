source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(ggrepel)})
root <- Sys.getenv('ICCA_REVISION_DIR','submission/20261214_revision')
stats <- fread(file.path(root,'source_data','preservation_500.tsv'))
stats <- stats[!module%in%c('grey','gold')]
stats[,target:=module=='brown']
p <- ggplot(stats,aes(moduleSize,Zsummary.pres,color=target))+
  geom_hline(yintercept=c(2,10),color='#9AA6AE',linewidth=.45,linetype=2)+
  geom_point(size=2.7)+
  geom_text_repel(aes(label=module),seed=122,color='#29313A',family='Arial',
    size=3,box.padding=.45,max.overlaps=Inf)+
  scale_color_manual(values=c('TRUE'='#A83F53','FALSE'='#5A82A5'))+
  scale_x_continuous(expand=expansion(mult=.12))+
  labs(x='Genes evaluated per module',y='External preservation Z-summary',
       subtitle='GSE107943 iCCA tumors, 500 permutations')+
  theme_classic(base_size=9,base_family='Arial')+theme(legend.position='none')
f <- file.path(root,'figures','main','fig5c_external_module_preservation')
ggsave(paste0(f,'.pdf'),p,width=145,height=106,units='mm',device=cairo_pdf,bg='white')
ggsave(paste0(f,'.png'),p,width=145,height=106,units='mm',device=ragg::agg_png,dpi=600,bg='white')

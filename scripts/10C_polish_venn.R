source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(ggVennDiagram)})
out<-'result/01_bulk_expression_enrichment';fig<-'figure/01_bulk_expression_enrichment'
d1<-fread(file.path(out,'GSE107943_paired_DEG.tsv'));d2<-fread(file.path(out,'GSE26566_DEG.tsv'));candidate<-fread(file.path(out,'candidate_gene_set.tsv'))$gene
sets<-list('iCCA RNA-seq'=d1[direction=='Up',gene],'CCA microarray'=d2[direction=='Up',gene],'ER / collagen'=candidate)
p<-ggVennDiagram(sets,label_alpha=0,label='count',label_size=2.8,set_size=2.8,edge_size=.45)+
 scale_fill_gradient(low='#F1F5F9',high='#647EA8')+
 scale_x_continuous(expand=expansion(mult=.15))+scale_y_continuous(expand=expansion(mult=.12))+
 coord_fixed(clip='off')+theme_void(base_size=8,base_family=FONT)+
 theme(legend.position='none',plot.margin=margin(14,20,14,20))
ggsave(file.path(fig,'01_upregulated_ER_collagen_venn.pdf'),p,width=125,height=105,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'01_upregulated_ER_collagen_venn.png'),p,width=125,height=105,units='mm',device=ragg::agg_png,dpi=300,bg='white')

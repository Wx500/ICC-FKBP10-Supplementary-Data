

source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(UCell);library(data.table);library(clusterProfiler);library(org.Hs.eg.db);library(ComplexHeatmap);library(circlize)})
out<-'result/15B_module_projection';fig<-'figure/15B_module_projection';dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
modules<-fread('result/15_WGCNA/gene_modules.tsv');target<-readLines('result/15_WGCNA/FKBP10_module.txt')
stopifnot(target!='grey');genes<-modules[module==target,gene]
ids<-bitr(modules$gene,fromType='SYMBOL',toType='ENTREZID',OrgDb=org.Hs.eg.db)
go<-enrichGO(unique(ids$ENTREZID[ids$SYMBOL%in%genes]),universe=unique(ids$ENTREZID),OrgDb=org.Hs.eg.db,
 ont='BP',pAdjustMethod='BH',pvalueCutoff=.05,qvalueCutoff=.2,readable=TRUE)
saveRDS(go,file.path(out,'FKBP10_module_GO.rds'));gt<-as.data.table(as.data.frame(go));fwrite(gt,file.path(out,'FKBP10_module_GO.tsv'),sep='\t')
if(nrow(gt)) {
 d<-gt[order(p.adjust)][1:min(.N,10)];d[,ratio:=vapply(strsplit(GeneRatio,'/'),function(x)as.numeric(x[1])/as.numeric(x[2]),numeric(1))]
 d[,term:=vapply(Description,function(x)paste(strwrap(x,width=39),collapse='\n'),character(1))];d[,term:=factor(term,levels=rev(term))]
 p<-ggplot(d,aes(ratio,term,size=Count,color=-log10(p.adjust)))+geom_point()+scale_size_continuous(range=c(2,5))+
  scale_color_gradient(low='#658DB4',high='#C45F72')+scale_x_continuous(expand=expansion(mult=c(.08,.16)))+
  labs(x='Gene ratio',y=NULL,size='Genes',color=expression(-log[10]~FDR),title='FKBP10-module biological processes')+PAPER_THEME
 ggsave(file.path(fig,'15B_module_GO_dotplot.pdf'),p,width=155,height=128,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,'15B_module_GO_dotplot.png'),p,width=155,height=128,units='mm',device=ragg::agg_png,dpi=300,bg='white')
 fwrite(d,file.path(out,'GO_dotplot_source.tsv'),sep='\t')
}


s<-readRDS('result/04_singlecell_validation/04_GSE125449_iCCA_author_annotated.rds')
signature<-setdiff(intersect(genes,rownames(s)),'FKBP10')
fwrite(data.table(gene=signature),file.path(out,'independent_projection_genes_excluding_FKBP10.tsv'),sep='\t')
if(file.exists(file.path(out,'15B_validation_module_scored.rds')))s<-readRDS(file.path(out,'15B_validation_module_scored.rds'))else{
 s<-AddModuleScore_UCell(s,features=list(FKBP10module=signature),ncores=1,BPPARAM=BiocParallel::SerialParam())
 saveRDS(s,file.path(out,'15B_validation_module_scored.rds'))
}
md<-as.data.table(s[[]]);md[,cell:=colnames(s)];em<-Embeddings(s,'umap');md[,`:=`(UMAP_1=em[,1],UMAP_2=em[,2])]
fwrite(md,file.path(out,'independent_module_embedding_source.tsv'),sep='\t')
summ<-md[,.(n_cells=.N,mean_module=mean(FKBP10module_UCell)),by=.(sample_id,celltype)]
fwrite(summ,file.path(out,'independent_donor_celltype_module_scores.tsv'),sep='\t')
p<-ggplot(md[order(FKBP10module_UCell)],aes(UMAP_1,UMAP_2,color=FKBP10module_UCell))+geom_point(size=.35)+
 scale_color_gradientn(colors=c('#E4EAF0','#589C9D','#B33E61'))+coord_equal()+PAPER_THEME+
 labs(title='Independent atlas: FKBP10-module program',color='UCell score')
ggsave(file.path(fig,'15B_independent_module_UMAP.pdf'),p,width=128,height=100,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'15B_independent_module_UMAP.png'),p,width=128,height=100,units='mm',device=ragg::agg_png,dpi=300,bg='white')
p<-ggplot(summ,aes(celltype,sample_id,color=mean_module,size=n_cells))+geom_point()+scale_color_gradient(low='#DCE7ED',high='#B33E61')+
 scale_size_area(max_size=5)+labs(x=NULL,y=NULL,color='Mean module\nUCell score',size='Cells',title='Module localization by independent donor')+
 PAPER_THEME+theme(axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(fig,'15B_independent_donor_module_bubble.pdf'),p,width=145,height=103,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'15B_independent_donor_module_bubble.png'),p,width=145,height=103,units='mm',device=ragg::agg_png,dpi=300,bg='white')
print(md[,.(n=.N,mean_score=mean(FKBP10module_UCell)),by=celltype][order(-mean_score)])
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

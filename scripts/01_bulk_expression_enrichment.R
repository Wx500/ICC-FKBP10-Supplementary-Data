

source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma);library(ggrepel);
 library(clusterProfiler);library(org.Hs.eg.db);library(enrichplot);library(ggVennDiagram);library(ComplexHeatmap);library(circlize)})
out<-'result/01_bulk_expression_enrichment';fig<-'figure/01_bulk_expression_enrichment'
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)


if(file.exists(file.path(out,'GSE107943_paired_DEG.tsv')) && file.exists(file.path(out,'GSE26566_DEG.tsv'))) {
 d1<-fread(file.path(out,'GSE107943_paired_DEG.tsv'));d2<-fread(file.path(out,'GSE26566_DEG.tsv'))
 logcpm<-readRDS(file.path(out,'GSE107943_bulk.rds'))$log_expression
 md<-fread(file.path(out,'GSE107943_paired_sample_metadata.tsv'));md$condition<-factor(md$condition,levels=c('Adjacent','Tumor'))
 paired_cols<-md$sample
} else {


dat<-fread('data/raw/GSE107943/GSE107943_rawread.txt.gz',check.names=FALSE)
sample_cols<-grep('^[0-9]+[NT]$',names(dat),value=TRUE)
dat<-dat[!is.na(Genesymbol)&Genesymbol!=''&Genesymbol!='-']
missing_rows<-dat[!complete.cases(dat[,.SD,.SDcols=sample_cols]),.(Ensenble,Genesymbol)]
fwrite(missing_rows,file.path(out,'excluded_incomplete_count_rows.tsv'),sep='\t')
dat<-dat[complete.cases(dat[,.SD,.SDcols=sample_cols])]
agg<-dat[,lapply(.SD,sum),by=Genesymbol,.SDcols=sample_cols]
counts<-as.matrix(agg[,-1,with=FALSE]);rownames(counts)<-agg$Genesymbol
patients<-sub('[NT]$','',sample_cols);paired_ids<-intersect(patients[grepl('N$',sample_cols)],patients[grepl('T$',sample_cols)])
paired_cols<-sample_cols[patients%in%paired_ids]
md<-data.frame(sample=paired_cols,patient=factor(sub('[NT]$','',paired_cols)),
 condition=factor(ifelse(grepl('T$',paired_cols),'Tumor','Adjacent'),levels=c('Adjacent','Tumor')))
rownames(md)<-md$sample
y<-DGEList(counts[,paired_cols]);design<-model.matrix(~patient+condition,md)
y<-y[filterByExpr(y,design),,keep.lib.sizes=FALSE];y<-calcNormFactors(y)
y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE)
ql<-glmQLFTest(fit,coef='conditionTumor');d1<-as.data.table(topTags(ql,n=Inf)$table,keep.rownames='gene')
setnames(d1,'logFC','log2FC');d1[,dataset:='GSE107943'];d1[,direction:=fifelse(FDR<.05 & log2FC>1,'Up',fifelse(FDR<.05 & log2FC< -1,'Down','NS'))]
fwrite(d1,file.path(out,'GSE107943_paired_DEG.tsv'),sep='\t');fwrite(as.data.table(md),file.path(out,'GSE107943_paired_sample_metadata.tsv'),sep='\t')
logcpm<-cpm(calcNormFactors(DGEList(counts)),log=TRUE,prior.count=1)
saveRDS(list(log_expression=logcpm,counts=counts,annotation=dat[,.(Chr,Ensenble,Genesymbol,Start,Stop)]),file.path(out,'GSE107943_bulk.rds'))


eset<-readRDS('data/raw/GSE26566/GSE26566_eset.rds');annot<-as.data.table(readRDS('data/raw/GSE26566/GPL6104_annotation.rds'))
mat<-Biobase::exprs(eset);pdat<-Biobase::pData(eset)
symbols<-annot[['Gene symbol']][match(rownames(mat),annot$ID)]
valid<-!is.na(symbols)&symbols!=''&!grepl('///|;',symbols)
mat<-mat[valid,,drop=FALSE];symbols<-symbols[valid]
if(quantile(mat,.99,na.rm=TRUE)>50) mat<-log2(pmax(mat,0)+1)
tmp<-as.data.table(mat);tmp[,gene:=symbols]
tmp<-tmp[,lapply(.SD,median,na.rm=TRUE),by=gene];gene_expr<-as.matrix(tmp[,-1,with=FALSE]);rownames(gene_expr)<-tmp$gene
tissue<-pdat[['tissue:ch1']];use<-tissue%in%c('Surrounding liver','Cholangiocarcinoma')
grp<-factor(ifelse(tissue[use]=='Cholangiocarcinoma','Tumor','Adjacent'),levels=c('Adjacent','Tumor'))
des<-model.matrix(~grp);f<-eBayes(lmFit(gene_expr[,use],des),trend=TRUE)
d2<-as.data.table(topTable(f,coef=2,number=Inf,sort.by='P'),keep.rownames='gene')
setnames(d2,c('logFC','adj.P.Val'),c('log2FC','FDR'));d2[,dataset:='GSE26566']
d2[,direction:=fifelse(FDR<.05 & log2FC>1,'Up',fifelse(FDR<.05 & log2FC< -1,'Down','NS'))]
fwrite(d2,file.path(out,'GSE26566_DEG.tsv'),sep='\t');saveRDS(list(log_expression=gene_expr,metadata=pdat),file.path(out,'GSE26566_bulk.rds'))
}


for(tab in list(d1,d2)) {
 dataset<-tab$dataset[1];tab[,neglogFDR:=-log10(pmax(FDR,1e-300))]
 labels<-unique(c(intersect(c('FKBP10','PLOD2','SERPINH1','P4HB','COLGALT1','SOX9'),tab$gene),
                  tab[direction!='NS'][order(FDR),head(gene,8)]))
 p<-ggplot(tab,aes(log2FC,neglogFDR,color=direction))+
  ggrastr::geom_point_rast(size=.6,alpha=.65,raster.dpi=300)+
  geom_vline(xintercept=c(-1,1),linetype=2,color='#A5A9AF',linewidth=.3)+
  geom_hline(yintercept=-log10(.05),linetype=2,color='#A5A9AF',linewidth=.3)+
  geom_text_repel(data=tab[gene%in%labels],aes(label=gene),size=2.3,max.overlaps=20,box.padding=.35,seed=20261113)+
  scale_color_manual(values=c(Down='#4B83B5',NS='#C7CDD4',Up='#D46D65'))+
  labs(x=expression(log[2]~fold~change),y=expression(-log[10]~FDR),color=NULL,
       title=paste0(dataset,': tumor versus adjacent'),subtitle=paste(table(factor(tab$direction,levels=c('Up','Down','NS'))),collapse=' / '))
 ggsave(file.path(fig,paste0('01_',dataset,'_volcano.pdf')),p,width=110,height=98,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('01_',dataset,'_volcano.png')),p,width=110,height=98,units='mm',device=ragg::agg_png,dpi=300)
 fwrite(tab,file.path(out,paste0(dataset,'_volcano_source.tsv')),sep='\t')
}


gmt<-lapply(c('data/metadata/Reactome_collagen.gmt','data/metadata/GOBP_ER_folding.gmt'),function(f) strsplit(readLines(f,warn=FALSE)[1],'\t')[[1]][-c(1,2)])
candidate<-unique(c(unlist(gmt),'FKBP10'))
fwrite(data.table(gene=candidate,definition='MSigDB Reactome collagen + GO ER folding; FKBP10 literature-supported addition'),file.path(out,'candidate_gene_set.tsv'),sep='\t')
sets<-list('iCCA RNA-seq'=d1[direction=='Up',gene],'CCA microarray'=d2[direction=='Up',gene],'ER / collagen'=candidate)
p<-ggVennDiagram(sets,label_alpha=0,label='count',label_size=3)+
 scale_fill_gradient(low='#F1F5F9',high='#647EA8')+theme_void(base_family=FONT)+theme(legend.position='none')
ggsave(file.path(fig,'01_upregulated_ER_collagen_venn.pdf'),p,width=120,height=100,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'01_upregulated_ER_collagen_venn.png'),p,width=120,height=100,units='mm',device=ragg::agg_png,dpi=300)
core<-Reduce(intersect,sets);fwrite(data.table(gene=core),file.path(out,'consensus_ER_collagen_genes.tsv'),sep='\t')
shared_up<-intersect(sets[[1]],sets[[2]]);shared_down<-intersect(d1[direction=='Down',gene],d2[direction=='Down',gene])
fwrite(data.table(gene=shared_up,direction='Up'),file.path(out,'shared_upregulated_genes.tsv'),sep='\t')


universe<-intersect(d1$gene,d2$gene)
idmap<-bitr(unique(c(universe,shared_up)),fromType='SYMBOL',toType='ENTREZID',OrgDb=org.Hs.eg.db)
genes<-unique(idmap$ENTREZID[idmap$SYMBOL%in%shared_up]);bg<-unique(idmap$ENTREZID[idmap$SYMBOL%in%universe])
go<-enrichGO(gene=genes,universe=bg,OrgDb=org.Hs.eg.db,ont='BP',pAdjustMethod='BH',pvalueCutoff=.05,qvalueCutoff=.2,readable=TRUE)
saveRDS(go,file.path(out,'GO_BP.rds'));fwrite(as.data.table(as.data.frame(go)),file.path(out,'GO_BP.tsv'),sep='\t')
if(nrow(as.data.frame(go))>0) {
 p<-dotplot(go,showCategory=15,font.size=8)+scale_color_gradient(low='#C55768',high='#668BB7')+labs(title='GO biological processes')
 ggsave(file.path(fig,'01_GO_BP_dotplot.pdf'),p,width=130,height=112,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,'01_GO_BP_dotplot.png'),p,width=130,height=112,units='mm',device=ragg::agg_png,dpi=300)
 sim<-pairwise_termsim(go)
 p<-emapplot(sim,showCategory=min(18,nrow(as.data.frame(go))),layout='kk')
 ggsave(file.path(fig,'01_GO_enrichment_network.pdf'),p,width=145,height=125,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,'01_GO_enrichment_network.png'),p,width=145,height=125,units='mm',device=ragg::agg_png,dpi=300)
}
kegg<-tryCatch(enrichKEGG(gene=genes,universe=bg,organism='hsa',pAdjustMethod='BH',pvalueCutoff=.05,qvalueCutoff=.2),error=function(e){message('KEGG: ',conditionMessage(e));NULL})
if(!is.null(kegg)) {
 kegg<-setReadable(kegg,OrgDb=org.Hs.eg.db,keyType='ENTREZID');saveRDS(kegg,file.path(out,'KEGG.rds'));fwrite(as.data.table(as.data.frame(kegg)),file.path(out,'KEGG.tsv'),sep='\t')
 if(nrow(as.data.frame(kegg))>0) {
  p<-dotplot(kegg,showCategory=15,font.size=8)+scale_color_gradient(low='#C55768',high='#668BB7')+labs(title='KEGG pathways')
  ggsave(file.path(fig,'01_KEGG_dotplot.pdf'),p,width=135,height=110,units='mm',device=cairo_pdf)
  ggsave(file.path(fig,'01_KEGG_dotplot.png'),p,width=135,height=110,units='mm',device=ragg::agg_png,dpi=300)
 }
}


heatgenes<-unique(c(intersect(c('FKBP10','PLOD2','SERPINH1','P4HB','COLGALT1','SOX9'),rownames(logcpm)),core))
heatgenes<-intersect(heatgenes,rownames(logcpm));hm<-t(scale(t(logcpm[heatgenes,paired_cols,drop=FALSE])))
ha<-HeatmapAnnotation(Tissue=as.character(md$condition),col=list(Tissue=GROUP_PAL),show_annotation_name=TRUE,
 annotation_name_gp=grid::gpar(fontsize=8,fontfamily=FONT))
ht<-Heatmap(hm,name='Z-score',col=colorRamp2(c(-2,0,2),c('#4D80B3','#FAFAF7','#D26B64')),
 top_annotation=ha,show_column_names=FALSE,column_split=md$condition,cluster_columns=TRUE,
 row_names_gp=grid::gpar(fontsize=7,fontfamily=FONT),column_title_gp=grid::gpar(fontsize=8,fontfamily=FONT),
 heatmap_legend_param=list(title_gp=grid::gpar(fontsize=8),labels_gp=grid::gpar(fontsize=7)))
cairo_pdf(file.path(fig,'01_core_gene_expression_heatmap.pdf'),width=6.8,height=max(3,length(heatgenes)*.13),family=FONT);draw(ht);dev.off()
ragg::agg_png(file.path(fig,'01_core_gene_expression_heatmap.png'),width=6.8,height=max(3,length(heatgenes)*.13),units='in',res=300);draw(ht);dev.off()
fwrite(as.data.table(hm,keep.rownames='gene'),file.path(out,'core_gene_heatmap_source.tsv'),sep='\t')
print(d1[gene=='FKBP10']);print(d2[gene=='FKBP10']);cat('CONSENSUS',paste(core,collapse=', '),'\n')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

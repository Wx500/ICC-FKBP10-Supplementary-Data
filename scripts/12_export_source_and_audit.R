
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(data.table);library(Matrix);library(pdftools)})
out<-'result/12_plot_source_data';dir.create(out,recursive=TRUE,showWarnings=FALSE)
for(kind in c('atlas','validation','CAF')) {
 path<-switch(kind,atlas='result/03_singlecell_atlas/03_atlas_annotated.rds',validation='result/04_singlecell_validation/04_GSE125449_iCCA_author_annotated.rds',CAF='result/06_CAF_functional_programs/06_CAF_program_scores.rds')
 s<-readRDS(path);md<-as.data.table(s[[]]);md[,cell:=colnames(s)]
 em<-Embeddings(s,'umap');md[,`:=`(UMAP_1=em[,1],UMAP_2=em[,2])]
 if('tsne'%in%Reductions(s)){em<-Embeddings(s,'tsne');md[,`:=`(tSNE_1=em[,1],tSNE_2=em[,2])]}
 genes<-intersect(c('FKBP10','PLOD2','SERPINH1','SOX9','POSTN','MCAM','FBLN1'),rownames(s));x<-LayerData(s,assay='RNA',layer='data')[genes,,drop=FALSE]
 for(g in genes)md[,(g):=as.numeric(x[g,])]
 fwrite(md,file.path(out,paste0(kind,'_embedding_expression_source.tsv')),sep='\t')
 features<-intersect(unique(c(if(kind=='CAF')unlist(AUTHOR_CAF_MARKERS)else unlist(AUTHOR_MARKERS),'FKBP10','PLOD2','SERPINH1')),rownames(s))
 Idents(s)<-if(kind=='CAF')s$caf_state else s$celltype
 dots<-DotPlot(s,features=features,cols=c('#E4EAF0','#B24360'))$data
 fwrite(as.data.table(dots),file.path(out,paste0(kind,'_marker_dotplot_source.tsv')),sep='\t')
 rm(s,md,x);gc()
}
cds3<-readRDS('result/08_CAF_pseudotime/08_monocle3_CAF_continuum.rds')
genes<-intersect(c('FKBP10','PLOD2','SERPINH1','POSTN'),rownames(cds3))
d<-as.data.table(as.data.frame(SummarizedExperiment::colData(cds3)));d[,cell:=colnames(cds3)]
d[,pseudotime:=monocle3::pseudotime(cds3)[cell]];x<-SummarizedExperiment::assay(cds3,'counts')[genes,,drop=FALSE]
for(g in genes)d[,(paste0(g,'_counts')):=as.numeric(x[g,])]
fwrite(d,file.path(out,'monocle3_trend_cell_source.tsv'),sep='\t')
pg<-monocle3::principal_graph(cds3)$UMAP;nodes<-cds3@principal_graph_aux$UMAP$dp_mst
fwrite(data.table(node=colnames(nodes),UMAP_1=nodes[1,],UMAP_2=nodes[2,]),file.path(out,'monocle3_graph_nodes.tsv'),sep='\t')
fwrite(as.data.table(igraph::as_data_frame(pg,what='edges')),file.path(out,'monocle3_graph_edges.tsv'),sep='\t')
if(file.exists('result/08_CAF_pseudotime/08_monocle2_CAF.rds')) {
 cds2<-readRDS('result/08_CAF_pseudotime/08_monocle2_CAF.rds');d<-as.data.table(Biobase::pData(cds2));d[,cell:=colnames(cds2)]
 em<-monocle::reducedDimS(cds2);d[,`:=`(Component_1=em[1,],Component_2=em[2,])]
 fwrite(d,file.path(out,'monocle2_trajectory_cell_source.tsv'),sep='\t')
}
pk<-c('R','Seurat','SeuratObject','harmony','edgeR','limma','clusterProfiler','org.Hs.eg.db','UCell','CellChat','monocle','monocle3','MCPcounter','survival','ggplot2','ComplexHeatmap','igraph','dplyr','ragg','Cairo','DDRTree')
versions<-data.table(package=pk,version=vapply(pk,function(p)if(p=='R')as.character(getRversion())else as.character(packageVersion(p)),character(1)))
fwrite(versions,'environment/package_versions.tsv',sep='\t');writeLines(capture.output(sessionInfo()),'environment/sessionInfo_export.txt')
files<-list.files('figure',pattern='\\.pdf$',recursive=TRUE,full.names=TRUE)
audit<-rbindlist(lapply(files,function(f){
 info<-pdf_info(f);fonts<-pdf_fonts(f)
 data.table(file=f,pages=info$pages,bytes=file.info(f)$size,fonts=paste(unique(fonts$name),collapse=';'),has_text=nchar(paste(pdf_text(f),collapse=''))>0,png_exists=file.exists(sub('pdf$','png',f)))
}))
fwrite(audit,file.path(out,'PDF_export_audit.tsv'),sep='\t');print(versions);print(audit[,.(n_panels=.N,all_single_page=all(pages==1),all_png=all(png_exists),all_with_text=all(has_text))])

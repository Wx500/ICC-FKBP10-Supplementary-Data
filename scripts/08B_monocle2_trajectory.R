

source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(Biobase);library(monocle)})
options(error=function(){traceback(20);quit(status=1)})
out<-'result/08_CAF_pseudotime';fig<-'figure/08_CAF_pseudotime'
caf<-readRDS('result/05_CAF_states/05_CAF_annotated.rds')
caf<-subset(caf,subset=caf_state %in% c('vCAF','mCAF','iCAF','Lipid-associated'))
counts<-LayerData(caf,assay='RNA',layer='counts');metadata<-caf[[]]
gene_metadata<-data.frame(gene_short_name=rownames(counts),row.names=rownames(counts))


ns<-asNamespace('monocle');patched<-character()
for(nm in ls(ns,all.names=TRUE)) {
 fn<-get(nm,envir=ns)
 if(is.function(fn)&&grepl('\\bnei\\(',paste(deparse(body(fn)),collapse=' '))) {
  txt<-paste(deparse(fn),collapse='\n');txt<-gsub('\\bnei\\(','.nei(',txt)
  fn<-eval(parse(text=txt),envir=ns);assignInNamespace(nm,fn,ns='monocle');patched<-c(patched,nm)
 }
}

for(nm in ls(ns,all.names=TRUE)) {
 fn<-get(nm,envir=ns)
 if(is.function(fn)&&grepl('graph.dfs',paste(deparse(body(fn)),collapse=' '),fixed=TRUE)) {
  txt<-paste(deparse(fn),collapse='\n')
  for(pair in list(c('graph.dfs','igraph::dfs'),c('neimode =','mode ='),c('father =','parent ='),c('$father','$parent'))) txt<-gsub(pair[1],pair[2],txt,fixed=TRUE)
  fn<-eval(parse(text=txt),envir=ns);assignInNamespace(nm,fn,ns='monocle');patched<-c(patched,nm)
 }
}
writeLines(paste('igraph compatibility patch:',paste(patched,collapse=', ')),file.path(out,'monocle2_compatibility.txt'))

if(file.exists(file.path(out,'08_monocle2_CAF.rds'))) cds2<-readRDS(file.path(out,'08_monocle2_CAF.rds')) else {
 if(file.exists(file.path(out,'08_monocle2_reduced_checkpoint.rds'))) cds2<-readRDS(file.path(out,'08_monocle2_reduced_checkpoint.rds')) else {
 cds2<-newCellDataSet(as(counts,'sparseMatrix'),phenoData=AnnotatedDataFrame(metadata),featureData=AnnotatedDataFrame(gene_metadata),
                     lowerDetectionLimit=.5,expressionFamily=negbinomial.size())
 cds2<-estimateSizeFactors(cds2)
 ordering<-setdiff(VariableFeatures(caf),c('FKBP10',grep('^MT-|^RPL|^RPS',rownames(caf),value=TRUE)))
 fwrite(data.table(gene=ordering),file.path(out,'monocle2_ordering_genes.tsv'),sep='\t')
 cds2<-setOrderingFilter(cds2,ordering)
 cds2<-reduceDimension(cds2,max_components=2,reduction_method='DDRTree',norm_method='log',residualModelFormulaStr='~sample_id')
 saveRDS(cds2,file.path(out,'08_monocle2_reduced_checkpoint.rds'),compress=FALSE)
 }
 cds2<-orderCells(cds2)
 state_tab<-table(pData(cds2)$State[pData(cds2)$condition=='Adjacent' & pData(cds2)$caf_state=='vCAF'])
 root_state<-as.numeric(names(which.max(state_tab)))
 cds2<-orderCells(cds2,root_state=root_state)
 saveRDS(cds2,file.path(out,'08_monocle2_CAF.rds'),compress=FALSE)
}

select_compat<-function(.data,...,.dots=list()) {
 sel<-c(list(...),.dots)
 ix<-vapply(sel,function(z)if(is.numeric(z))as.integer(z)else match(as.character(z),colnames(.data)),integer(1))
 ans<-.data[,ix,drop=FALSE];nn<-names(sel);if(!is.null(nn)){keep<-nzchar(nn);names(ans)[keep]<-nn[keep]};ans
}
plotter<-monocle::plot_cell_trajectory
environment(plotter)<-list2env(list(select_=select_compat),parent=asNamespace('monocle'))
for(color in c('Pseudotime','State','caf_state','condition')) {
 p<-plotter(cds2,color_by=color,cell_size=.45,show_branch_points=TRUE)+PAPER_THEME+
   labs(title=paste('Monocle 2:',gsub('_',' ',color)))
 if(color=='caf_state')p<-p+scale_color_manual(values=CAF_PAL)
 if(color=='condition')p<-p+scale_color_manual(values=GROUP_PAL)
 ggsave(file.path(fig,paste0('08_monocle2_',color,'.pdf')),p,width=120,height=100,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('08_monocle2_',color,'.png')),p,width=120,height=100,units='mm',device=ragg::agg_png,dpi=300)
}
fwrite(as.data.table(pData(cds2),keep.rownames='cell'),file.path(out,'monocle2_cell_pseudotime.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo_monocle2.txt'))

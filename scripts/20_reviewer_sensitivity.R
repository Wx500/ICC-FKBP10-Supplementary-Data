
source('scripts/00_setup.R')
suppressPackageStartupMessages({
  library(data.table); library(edgeR); library(Seurat); library(UCell); library(survival)
})
out <- file.path(Sys.getenv('ICCA_REVISION_DIR','submission/20261214_revision'),'source_data')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
targets <- c('FKBP10','PLOD2','SERPINH1','COL1A1','POSTN')
pb <- readRDS('result/06_CAF_functional_programs/CAF_pseudobulk.rds')
samples <- as.data.table(pb$samples)
stopifnot(identical(samples$key,colnames(pb$counts)),nrow(samples)==8)
donors <- sort(unique(as.character(samples$donor_id)))
values <- melt(as.data.table(t(pb$logcpm[targets,,drop=FALSE]),keep.rownames='key'),
               id.vars='key',variable.name='gene',value.name='logCPM')
values <- merge(values,samples,by='key')
delta <- dcast(values,donor_id+gene~caf_state,value.var='logCPM')
delta[,delta_logCPM:=mCAF-vCAF]
fwrite(values,file.path(out,'donor_paired_logCPM.tsv'),sep='\t')
fwrite(delta,file.path(out,'donor_paired_differences.tsv'),sep='\t')


refit <- function(excluded) {
  keep <- samples$donor_id!=excluded | excluded=='None'
  selected <- data.frame(donor=factor(as.character(samples$donor_id[keep])),
                         state=factor(samples$caf_state[keep],levels=c('vCAF','mCAF')))
  design <- model.matrix(~donor+state,selected)
  y <- DGEList(pb$counts[,keep,drop=FALSE])
  y <- y[filterByExpr(y,design),,keep.lib.sizes=FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y,design,robust=TRUE)
  fit <- glmQLFit(y,design,robust=TRUE)
  table <- as.data.table(topTags(glmQLFTest(fit,coef='statemCAF'),n=Inf)$table,keep.rownames='gene')
  fwrite(table,file.path(out,paste0('pseudobulk_exclude_',excluded,'_all_genes.tsv')),sep='\t')
  table <- merge(data.table(gene=targets),table,by='gene',all.x=TRUE)
  table[, `:=`(excluded_donor=excluded,paired_donors=nlevels(selected$donor),genes_tested=nrow(y))]
  table
}
effects <- rbindlist(lapply(c('None',donors),refit))
original <- fread('result/06_CAF_functional_programs/patient_paired_mCAF_vs_vCAF_DEG.tsv')
stopifnot(max(abs(effects[excluded_donor=='None',logFC]-original[match(effects[excluded_donor=='None',gene],gene),log2FC]))<1e-10)
fwrite(effects,file.path(out,'leave_one_donor_out.tsv'),sep='\t')


caf <- readRDS('result/06_CAF_functional_programs/06_CAF_program_scores.rds')
meta <- as.data.table(caf[[]])
meta[,cell:=colnames(caf)]
count <- meta[,.N,by=.(dataset,sample_id,donor_id,condition,caf_state)]
fwrite(count,file.path(out,'CAF_state_source_counts.tsv'),sep='\t')
raw <- LayerData(caf,assay='RNA',layer='counts')
logrna <- LayerData(caf,assay='RNA',layer='data')
markers <- intersect(unique(unlist(AUTHOR_CAF_MARKERS[c('mCAF','vCAF')])),rownames(logrna))
gene_summary <- melt(cbind(meta[,.(cell,dataset,sample_id,donor_id,condition,caf_state)],
                          as.data.table(t(as.matrix(logrna[markers,meta$cell])))),
                     id.vars=c('cell','dataset','sample_id','donor_id','condition','caf_state'),
                     variable.name='gene',value.name='expression')
gene_summary <- gene_summary[,.(n_cells=.N,mean_log_expression=mean(expression),
                                detected_fraction=mean(expression>0)),
                             by=.(dataset,sample_id,donor_id,condition,caf_state,gene)]
fwrite(gene_summary,file.path(out,'CAF_markers_by_library_state.tsv'),sep='\t')
source_markers <- gene_summary[condition=='Tumor'&caf_state%in%c('mCAF','vCAF'),
  .(n_cells=sum(n_cells),mean_log_expression=weighted.mean(mean_log_expression,n_cells)),
  by=.(dataset,donor_id,gene,caf_state)]
source_pairs <- dcast(source_markers,dataset+donor_id+gene~caf_state,
                      value.var=c('n_cells','mean_log_expression'))
source_pairs <- source_pairs[n_cells_mCAF>=5 & n_cells_vCAF>=5]
source_pairs[,mCAF_minus_vCAF:=mean_log_expression_mCAF-mean_log_expression_vCAF]
fwrite(source_pairs,file.path(out,'CAF_marker_paired_by_source.tsv'),sep='\t')
genesets <- fread('result/06_CAF_functional_programs/fixed_module_genes.tsv')
exclusions <- unique(c('FKBP10','ACTA2','COL1A2','PDGFRB','APOE',unlist(AUTHOR_CAF_MARKERS)))
genesets[,retained:=!gene%in%exclusions]
fwrite(genesets,file.path(out,'marker_excluded_gene_sets.tsv'),sep='\t')
features <- split(genesets[retained==TRUE,gene],genesets[retained==TRUE,module])
names(features) <- paste0(names(features),'_minus_markers')
scores <- as.data.table(UCell::ScoreSignatures_UCell(raw,features=features,ncores=1,
                       BPPARAM=BiocParallel::SerialParam()),keep.rownames='cell')
meta <- merge(meta,scores,by='cell')
score_cols <- c('Collagen_UCell','ERfolding_UCell',grep('_minus_markers',names(scores),value=TRUE))
long <- melt(meta[caf_state%in%c('mCAF','vCAF') & condition=='Tumor'],
             id.vars=c('cell','donor_id','sample_id','dataset','caf_state'),
             measure.vars=score_cols,variable.name='signature',value.name='score')
source_scores <- long[,.(n_cells=.N,mean_score=mean(score)),by=.(dataset,sample_id,donor_id,caf_state,signature)]
fwrite(source_scores,file.path(out,'marker_exclusion_scores_by_library.tsv'),sep='\t')
paired <- long[donor_id%in%donors,.(n_cells=.N,mean_score=mean(score)),by=.(donor_id,caf_state,signature)]
paired <- dcast(paired,donor_id+signature~caf_state,value.var='mean_score')
paired[,delta_score:=mCAF-vCAF]
fwrite(paired,file.path(out,'marker_exclusion_paired.tsv'),sep='\t')


qc <- fread('result/05_CAF_states/sorted_library_QC.tsv')
setnames(qc,c('median_genes','median_mt'),c('median_genes_before','median_mt_before'))
sorted <- readRDS('result/05_CAF_states/05_sorted_clustered.rds')
after <- as.data.table(sorted[[]])[,.(median_genes_after=median(nFeature_RNA),
            median_mt_after=median(percent_mt),max_mt_after=max(percent_mt)),by=sample_id]
fwrite(merge(qc,after,by='sample_id'),file.path(out,'enriched_library_pre_post_QC.tsv'),sep='\t')


valid <- fread('result/04_singlecell_validation/validation_donor_celltype_FKBP10.tsv')
valid_fib <- valid[celltype=='Fibroblasts']
thresholds <- rbindlist(lapply(c(1,3,10,20),function(min_cells) {
  d <- valid_fib[n_cells>=min_cells]
  data.table(minimum_CAFs=min_cells,donors=nrow(d),CAFs=sum(d$n_cells),
             donors_detected=sum(d$detection_rate>0),donor_mean=mean(d$mean_expression),
             cell_weighted_mean=weighted.mean(d$mean_expression,d$n_cells),
             cell_weighted_detection=weighted.mean(d$detection_rate,d$n_cells))
}))
fwrite(thresholds,file.path(out,'independent_CAF_recovery_sensitivity.tsv'),sep='\t')


input <- readRDS('result/14_extension_inputs/14_extension_inputs.rds')
eig <- fread('result/15_WGCNA/module_eigengenes.tsv')
network <- merge(eig[,.(sample_id,MEbrown)],input$train_cl[,.(sample_id,CAF_proxy)],by='sample_id')
network[,FKBP10:=input$train_expr['FKBP10',sample_id]]
network[,Collagen:=colMeans(input$train_ranks[input$collagen,sample_id,drop=FALSE])]
network <- na.omit(network)
partial <- rbindlist(lapply(c('FKBP10','Collagen'),function(predictor) {
  proxy <- rank(network$CAF_proxy)
  me <- rank(network$MEbrown)
  x <- rank(network[[predictor]])
  data.table(predictor=predictor,n=nrow(network),spearman=cor(me,x),
             partial_spearman=cor(residuals(lm(me~proxy)),residuals(lm(x~proxy))))
}))
fwrite(partial,file.path(out,'fibroblast_proxy_partial_correlations.tsv'),sep='\t')


clinical <- rbindlist(list(input$train_cl,input$test_cl),fill=TRUE)
survival_checks <- clinical[,{
  linear <- coxph(Surv(OS_months,OS_event)~FKBP10_z,data=.SD)
  curved <- coxph(Surv(OS_months,OS_event)~splines::ns(FKBP10_z,df=2),data=.SD)
  data.table(n=.N,events=sum(OS_event),linear_p=summary(linear)$coefficients[1,5],
    nonlinearity_LR_p=pchisq(2*(as.numeric(logLik(curved))-as.numeric(logLik(linear))),1,lower.tail=FALSE),
    FKBP10_PH_p=cox.zph(linear)$table[1,'p'])
},by=dataset]
fwrite(survival_checks,file.path(out,'survival_nonlinearity_PH.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,'sensitivity_sessionInfo.txt'))

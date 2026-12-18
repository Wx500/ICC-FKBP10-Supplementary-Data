
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(Matrix);library(jsonlite)})
set.seed(20261114)
out<-'result/14_extension_inputs';dir.create(out,recursive=TRUE,showWarnings=FALSE)
train_expr<-readRDS('result/09_bulk_clinical/EMTAB_gene_expression.rds')
test_expr<-readRDS('result/01_bulk_expression_enrichment/GSE107943_bulk.rds')$log_expression
train_cl<-fread('result/09_bulk_clinical/E-MTAB-6389_clinical_expression.tsv')
test_cl<-fread('result/09_bulk_clinical/GSE107943_clinical_expression.tsv')
sdrf<-fread('data/metadata/E-MTAB-6389.sdrf.txt',check.names=FALSE)
tumor_ids<-unique(sdrf[grepl('G$',`Source Name`),`Source Name`]);tumor_ids<-intersect(tumor_ids,colnames(train_expr))
genes<-sort(intersect(rownames(train_expr),rownames(test_expr)))
genes<-genes[apply(train_expr[genes,tumor_ids,drop=FALSE],1,function(z)all(is.finite(z))) &
 apply(test_expr[genes,test_cl$sample_id,drop=FALSE],1,function(z)all(is.finite(z)))]
gmt<-strsplit(readLines('data/metadata/Reactome_collagen.gmt',warn=FALSE)[1],'\t')[[1]][-c(1,2)]
collagen<-setdiff(intersect(gmt,genes),'FKBP10')


train_ranks<-apply(train_expr[genes,tumor_ids,drop=FALSE],2,rank,ties.method='average')/(length(genes)+1)
test_ranks<-apply(test_expr[genes,test_cl$sample_id,drop=FALSE],2,rank,ties.method='average')/(length(genes)+1)
make_cl<-function(cl,ranks) {
 cl<-copy(cl);cl[,male:=as.integer(sex=='male')]
 cl[,vascular:=as.integer(as.character(vascular_invasion)%in%c('Y','1'))]
 cl[,FKBP10_rank:=as.numeric(ranks['FKBP10',sample_id])]
 cl[,Collagen_rank:=colMeans(ranks[collagen,sample_id,drop=FALSE])]
 cl
}
train_cl<-make_cl(train_cl,train_ranks);test_cl<-make_cl(test_cl,test_ranks)
stopifnot(nrow(train_cl)==75,nrow(test_cl)==30,all(complete.cases(train_cl[,.(male,vascular,FKBP10_rank,Collagen_rank)])))
fwrite(train_cl,file.path(out,'training_clinical_features.tsv'),sep='\t');fwrite(test_cl,file.path(out,'external_clinical_features.tsv'),sep='\t')
fwrite(data.table(gene=genes),file.path(out,'common_assay_gene_universe.tsv'),sep='\t')
fwrite(data.table(gene=collagen),file.path(out,'fixed_collagen_predictor_genes.tsv'),sep='\t')
saveRDS(list(train_expr=train_expr[genes,tumor_ids,drop=FALSE],test_expr=test_expr[genes,test_cl$sample_id,drop=FALSE],
 train_cl=train_cl,test_cl=test_cl,collagen=collagen,train_ranks=train_ranks,test_ranks=test_ranks),file.path(out,'14_extension_inputs.rds'))
contract<-list(date='2026-11-14',scope='WGCNA + exploratory low-dimensional OS prediction and external DCA',
 WGCNA=list(discovery='78 tumor-only E-MTAB-6389',validation='30 tumor-only GSE107943',genes='top 5000 tumor MAD; include target FKBP10 if variable',
 network='signed bicor; maxPOutliers=0.05; minModuleSize=30; deepSplit=2; mergeCutHeight=0.25',selection='module containing prespecified FKBP10; not selected by OS'),
 prediction=list(endpoint='OS',training_n=75,training_events=50,external_n=30,external_events=17,
 features=c('male','vascular','FKBP10_rank','Collagen_rank'),clinical_baseline=c('male','vascular'),
 molecular_definition='Fixed within-sample ranks over common assayed genes; no outcome-driven gene selection; official collagen set excludes FKBP10',
 models=c('Clinical Cox','Ridge Cox primary','Elastic-net Cox secondary, alpha=0.5'),lambda='lambda.1se; fivefold partial-likelihood CV',
 internal='Fivefold outer CV with inner fivefold lambda tuning; no external outcome tuning',
 evaluation=c('C-index','time-dependent ROC','36-month calibration','36-month survival DCA'),
 primary_horizon_months=36,secondary_horizons_months=c(12,60),DCA_thresholds='0.05-0.60; exploratory research thresholds, no treatment recommendation',
 leakage_control='No DEG/WGCNA-selected genes used in prognostic features; original external expression contrasts do not select OS features',
 reporting='Preserve all fixed model comparisons regardless of improvement; no clinical utility claim from a positive training curve alone'))
write_json(contract,'docs/extension_analysis_contract_20261114.json',pretty=TRUE,auto_unbox=TRUE)
print(list(common_genes=length(genes),collagen_genes=length(collagen),WGCNA_samples=length(tumor_ids)))

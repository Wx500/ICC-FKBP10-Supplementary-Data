
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(survival);library(jsonlite)})
out<-'result/11_analysis_summary';dir.create(out,recursive=TRUE,showWarnings=FALSE)
atlas<-fread('result/03_singlecell_atlas/03_cell_metadata_annotated.tsv',check.names=TRUE)
val<-fread('result/04_singlecell_validation/validation_cell_metadata.tsv',check.names=TRUE)
caf<-fread('result/05_CAF_states/CAF_annotated_cell_metadata.tsv',check.names=TRUE)
for(nm in c('atlas','val','caf')) {
 d<-get(nm);if('cell.1'%in%names(d)&&identical(d$cell,d$cell.1))d[,cell.1:=NULL]
 fwrite(d,file.path(out,paste0(nm,'_metadata_unique_columns.tsv')),sep='\t')
}
fwrite(atlas[,.(n_cells=.N,n_libraries=uniqueN(sample_id),n_donors=uniqueN(donor_id)),by=.(condition,celltype)],file.path(out,'atlas_celltype_counts.tsv'),sep='\t')
fwrite(caf[,.(n_cells=.N,n_donors=uniqueN(donor_id),FKBP10_mean=mean(FKBP10),FKBP10_detection=mean(FKBP10>0)),by=caf_state],file.path(out,'CAF_state_overall_summary.tsv'),sep='\t')
fwrite(atlas[,.(n_cells=.N,mean_expression=mean(FKBP10),detection_rate=mean(FKBP10>0)),by=.(condition,celltype)],file.path(out,'atlas_FKBP10_celltype_summary.tsv'),sep='\t')
paths<-list.files('result/09_bulk_clinical',pattern='_cox.rds$',full.names=TRUE)
ph<-rbindlist(lapply(paths,function(f){fit<-readRDS(f);ds<-ifelse(grepl('E-MTAB',basename(f)),'E-MTAB-6389','GSE107943');cl<-fread(file.path('result/09_bulk_clinical',paste0(ds,'_clinical_expression.tsv')));fit<-coxph(formula(fit),data=cl,x=TRUE,model=TRUE);z<-cox.zph(fit);d<-as.data.table(z$table,keep.rownames='term');d[,model_file:=basename(f)];d}))
fwrite(ph,file.path(out,'Cox_PH_diagnostics.tsv'),sep='\t')
kms<-rbindlist(lapply(c('GSE107943','E-MTAB-6389'),function(ds){
 cl<-fread(file.path('result/09_bulk_clinical',paste0(ds,'_clinical_expression.tsv')))
 sd<-survdiff(Surv(OS_months,OS_event)~expression_group,data=cl)
 data.table(dataset=ds,cutpoint=median(cl$FKBP10),method='Within-cohort median; log-rank',n=nrow(cl),p=pchisq(sd$chisq,length(sd$n)-1,lower.tail=FALSE))
}))
fwrite(kms,file.path(out,'exploratory_median_KM_logrank.tsv'),sep='\t')
info<-list(analysis_date=as.character(Sys.Date()),atlas_n=nrow(atlas),atlas_libraries=uniqueN(atlas$sample_id),
 atlas_tumor_donors=uniqueN(atlas[condition=='Tumor',donor_id]),validation_n=nrow(val),validation_donors=uniqueN(val$sample_id),
 CAF_n=nrow(caf),CAF_donors=uniqueN(caf$donor_id),CAF_state_counts=as.list(table(caf$caf_state)))
write_json(info,file.path(out,'analysis_numbers.json'),pretty=TRUE,auto_unbox=TRUE)
print(info);print(kms)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

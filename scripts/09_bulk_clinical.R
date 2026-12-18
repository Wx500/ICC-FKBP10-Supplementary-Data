

source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(survival);library(survminer);library(MCPcounter);library(ggrepel);library(ComplexHeatmap);library(circlize)})
out<-'result/09_bulk_clinical';fig<-'figure/09_bulk_clinical'
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)


g1<-readRDS('result/01_bulk_expression_enrichment/GSE107943_bulk.rds')$log_expression
c1<-fread('data/metadata/GSE107943_clinical.tsv',na.strings=c('NA',''))
c1<-c1[sample_id%in%colnames(g1)];c1[,dataset:='GSE107943']
c1[,OS_months:=as.numeric(OS_months)];c1[,OS_event:=as.numeric(OS_event)]


processed<-'data/raw/E-MTAB-6389/data_exp_icc.txt'
if(file.exists(file.path(out,'EMTAB_gene_expression.rds'))) {
 g2<-readRDS(file.path(out,'EMTAB_gene_expression.rds'))
} else {
 a<-fread('data/metadata/HTA2_exon_gene_mapping.tsv',check.names=FALSE)
 a<-a[gene_symbols!='---'&gene_symbols!=''&!grepl('[|;/]',gene_symbols)]
 a<-unique(a[,.(probe_name,gene_symbols)])
 header<-scan(processed,what=character(),sep='\t',nlines=1,quiet=TRUE)
 d<-fread(processed,skip=1,header=FALSE,col.names=c('probe_name',header),check.names=FALSE,nThread=4)
 d<-merge(d,a,by='probe_name',sort=FALSE)
 expr_cols<-grep('^ICC',names(d),value=TRUE)
 d<-d[,lapply(.SD,median,na.rm=TRUE),by=gene_symbols,.SDcols=expr_cols]
 g2<-as.matrix(d[,-1,with=FALSE]);rownames(g2)<-d$gene_symbols;rm(d,a);gc()
 saveRDS(g2,file.path(out,'EMTAB_gene_expression.rds'))
}
sdrf<-fread('data/metadata/E-MTAB-6389.sdrf.txt',check.names=FALSE,na.strings=c('NA',''))
c2<-sdrf[grepl('G$',`Source Name`),.(sample_id=`Source Name`,patient_id=`Characteristics[individual]`,
 OS_months=as.numeric(`Characteristics[overall survival]`),OS_event=as.numeric(`Characteristics[event death]`),
 sex=`Characteristics[sex]`,vascular_invasion=`Characteristics[vascular invasion]`)]
c2<-unique(c2[sample_id%in%colnames(g2)]);c2[,dataset:='E-MTAB-6389']


cohorts<-list(GSE107943=list(expr=g1,clinical=c1),`E-MTAB-6389`=list(expr=g2,clinical=c2))
all_models<-list();corr_list<-list();summary_list<-list()
for(ds in names(cohorts)) {
 ex<-cohorts[[ds]]$expr;cl<-copy(cohorts[[ds]]$clinical)
 cl<-cl[!is.na(OS_months)&OS_months>0&OS_event%in%c(0,1)]
 ex<-ex[,cl$sample_id,drop=FALSE]
 scores<-MCPcounter.estimate(ex,featuresType='HUGO_symbols')
 stopifnot('Fibroblasts'%in%rownames(scores))
 cl[,FKBP10:=as.numeric(ex['FKBP10',sample_id])]
 cl[,FKBP10_z:=as.numeric(scale(FKBP10))]
 cl[,CAF_proxy:=as.numeric(scores['Fibroblasts',sample_id])]
 cl[,CAF_z:=as.numeric(scale(CAF_proxy))]
 cl[,expression_group:=factor(ifelse(FKBP10>=median(FKBP10),'High','Low'),levels=c('Low','High'))]
 fwrite(cl,file.path(out,paste0(ds,'_clinical_expression.tsv')),sep='\t')
 fwrite(as.data.table(t(scores),keep.rownames='sample_id'),file.path(out,paste0(ds,'_MCPcounter_scores.tsv')),sep='\t')
 fits<-list(Unadjusted=coxph(Surv(OS_months,OS_event)~FKBP10_z,data=cl),
            `CAF-adjusted`=coxph(Surv(OS_months,OS_event)~FKBP10_z+CAF_z,data=cl))
 if(ds=='E-MTAB-6389') {
  mc<-cl[!is.na(sex)&!is.na(vascular_invasion)]
  mc[,sex:=factor(sex)];mc[,vascular_invasion:=factor(vascular_invasion)]
  fits[['Clinical-adjusted']]<-coxph(Surv(OS_months,OS_event)~FKBP10_z+sex+vascular_invasion,data=mc)
  fits[['Clinical + CAF']]<-coxph(Surv(OS_months,OS_event)~FKBP10_z+sex+vascular_invasion+CAF_z,data=mc)
 }
 for(nm in names(fits)) {
  fit<-fits[[nm]];sm<-summary(fit);ix<-match('FKBP10_z',rownames(sm$coefficients))
  all_models[[paste(ds,nm)]]<-data.table(dataset=ds,model=nm,n=fit$n,events=fit$nevent,
    HR=sm$conf.int[ix,'exp(coef)'],lower95=sm$conf.int[ix,'lower .95'],upper95=sm$conf.int[ix,'upper .95'],p=sm$coefficients[ix,'Pr(>|z|)'])
  saveRDS(fit,file.path(out,paste0(ds,'_',gsub('[^A-Za-z]+','_',nm),'_cox.rds')))
 }

 km<-survfit(Surv(OS_months,OS_event)~expression_group,data=cl)
 p<-ggsurvplot(km,data=cl,pval=TRUE,conf.int=FALSE,risk.table=FALSE,palette=c('#4C86B5','#CE6C65'),
              size=.65,xlab='Overall survival (months)',ylab='Survival probability',legend.title='FKBP10',
              legend.labs=c('Low','High'),ggtheme=PAPER_THEME)$plot+PAPER_THEME+labs(title=ds)
 ggsave(file.path(fig,paste0('09_',ds,'_KM.pdf')),p,width=105,height=88,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('09_',ds,'_KM.png')),p,width=105,height=88,units='mm',device=ragg::agg_png,dpi=300)

 co<-cor.test(cl$FKBP10,cl$CAF_proxy,method='spearman',exact=FALSE)
 p<-ggplot(cl,aes(CAF_proxy,FKBP10))+geom_point(size=1.3,color='#658BAE',alpha=.8)+
   geom_smooth(method='lm',se=TRUE,color='#C36268',linewidth=.55)+
   labs(x='Fibroblast abundance score',y='FKBP10 expression',title=ds,
        subtitle=sprintf('Spearman rho = %.2f',unname(co$estimate)))
 ggsave(file.path(fig,paste0('09_',ds,'_CAF_correlation.pdf')),p,width=95,height=83,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('09_',ds,'_CAF_correlation.png')),p,width=95,height=83,units='mm',device=ragg::agg_png,dpi=300)
 genes<-intersect(c('FKBP10','PLOD2','SERPINH1','P4HB','PPIB','COLGALT1','COL1A1','COL1A2','COL3A1','POSTN','FBLN1','MCAM','SOX9'),rownames(ex))
 cm<-cor(t(ex[genes,,drop=FALSE]),method='spearman',use='pairwise.complete.obs')
 fwrite(as.data.table(cm,keep.rownames='gene'),file.path(out,paste0(ds,'_core_gene_correlations.tsv')),sep='\t')
 ht<-Heatmap(cm,name='rho',col=colorRamp2(c(-1,0,1),c('#4D82B6','#F6F6F2','#CB6A65')),
  row_names_gp=grid::gpar(fontfamily=FONT,fontsize=7),column_names_gp=grid::gpar(fontfamily=FONT,fontsize=7),column_names_rot=45)
 cairo_pdf(file.path(fig,paste0('09_',ds,'_core_correlation_heatmap.pdf')),width=4.8,height=4.3,family=FONT);draw(ht);dev.off()
 ragg::agg_png(file.path(fig,paste0('09_',ds,'_core_correlation_heatmap.png')),width=4.8,height=4.3,units='in',res=300);draw(ht);dev.off()
 summary_list[[ds]]<-data.table(dataset=ds,n=nrow(cl),deaths=sum(cl$OS_event),median_followup_months=median(cl$OS_months))
}


res<-rbindlist(all_models);fwrite(res,file.path(out,'FKBP10_OS_models.tsv'),sep='\t');fwrite(rbindlist(summary_list),file.path(out,'cohort_survival_summary.tsv'),sep='\t')
res[,label:=paste(dataset,model,sep=' | ')];res[,label:=factor(label,levels=rev(label))]
p<-ggplot(res,aes(HR,label,color=dataset))+geom_vline(xintercept=1,linetype=2,color='#A5AAB2',linewidth=.4)+
 geom_errorbar(aes(xmin=lower95,xmax=upper95),orientation='y',width=.18,linewidth=.55)+geom_point(size=2)+
 scale_x_log10()+scale_color_manual(values=c('GSE107943'='#4B86B5','E-MTAB-6389'='#CC6D65'))+
 labs(x='Hazard ratio per SD of FKBP10 (95% CI)',y=NULL,color=NULL)+theme(legend.position='bottom')
ggsave(file.path(fig,'09_FKBP10_OS_forest.pdf'),p,width=155,height=88,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'09_FKBP10_OS_forest.png'),p,width=155,height=88,units='mm',device=ragg::agg_png,dpi=300)
print(res);writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

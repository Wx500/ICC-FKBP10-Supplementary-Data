


source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(survival);library(glmnet);library(timeROC);library(dcurves);library(ComplexHeatmap);library(circlize)})
set.seed(20261114)
out<-'result/16_survival_ML_DCA';fig<-'figure/16_survival_ML_DCA'
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
inp<-readRDS('result/14_extension_inputs/14_extension_inputs.rds');tr<-inp$train_cl;te<-inp$test_cl
features<-c('male','vascular','FKBP10_rank','Collagen_rank');horizons<-c(12,36,60)
model_cols<-c('Clinical Cox'='#73889E','Ridge Cox'='#BD536C','Elastic-net Cox'='#4C9B92')


folds<-function(event,k=5){z<-integer(length(event));for(e in unique(event)){ix<-which(event==e);z[ix]<-sample(rep(seq_len(k),length.out=length(ix)))};z}
fit_models<-function(d) {
 x<-as.matrix(d[,..features]);y<-Surv(d$OS_months,d$OS_event);foldid<-folds(d$OS_event)
 list('Clinical Cox'=coxph(y~male+vascular,data=d,ties='breslow',x=TRUE,y=TRUE,model=TRUE),
      'Ridge Cox'=cv.glmnet(x,y,family='cox',alpha=0,nfolds=5,foldid=foldid,penalty.factor=c(0,0,1,1),type.measure='deviance',standardize=TRUE),
      'Elastic-net Cox'=cv.glmnet(x,y,family='cox',alpha=.5,nfolds=5,foldid=foldid,penalty.factor=c(0,0,1,1),type.measure='deviance',standardize=TRUE))
}
get_lp<-function(fit,d){if(inherits(fit,'coxph'))as.numeric(predict(fit,newdata=d,type='lp',reference='zero'))else as.numeric(predict(fit,newx=as.matrix(d[,..features]),s='lambda.1se',type='link'))}

absolute_risk<-function(d,lp_train,lp_new,times) {
 evt<-sort(unique(d$OS_months[d$OS_event==1]));deaths<-vapply(evt,function(t)sum(d$OS_months==t&d$OS_event==1),numeric(1))
 denom<-vapply(evt,function(t)sum(exp(lp_train[d$OS_months>=t])),numeric(1));inc<-deaths/denom
 H0<-vapply(times,function(t)sum(inc[evt<=t]),numeric(1))
 ans<-outer(exp(lp_new),H0,function(r,h)1-exp(-r*h));colnames(ans)<-paste0('risk_',times);ans
}
if(file.exists(file.path(out,'16_models_predictions.rds'))) obj<-readRDS(file.path(out,'16_models_predictions.rds')) else {
 fits<-fit_models(tr);external<-list();apparent<-list();oof<-list();outer<-folds(tr$OS_event)
 fwrite(data.table(sample_id=tr$sample_id,outer_fold=outer,event=tr$OS_event),file.path(out,'outer_CV_assignments.tsv'),sep='\t')
 for(nm in names(fits)) {
  lptr<-get_lp(fits[[nm]],tr);lpte<-get_lp(fits[[nm]],te)
  external[[nm]]<-data.table(te[,.(sample_id,OS_months,OS_event)],model=nm,LP=lpte,absolute_risk(tr,lptr,lpte,horizons))
  apparent[[nm]]<-data.table(tr[,.(sample_id,OS_months,OS_event)],model=nm,LP=lptr,absolute_risk(tr,lptr,lptr,horizons))
 }
 for(k in 1:5) {
  message('Outer CV fold ',k);d<-tr[outer!=k];v<-tr[outer==k];ff<-fit_models(d)
  for(nm in names(ff)) {
   lp<-get_lp(ff[[nm]],v);oof[[paste(k,nm)]]<-data.table(v[,.(sample_id,OS_months,OS_event)],model=nm,LP=lp,outer_fold=k,
         absolute_risk(d,get_lp(ff[[nm]],d),lp,horizons))
  }
 }
 obj<-list(fits=fits,external=rbindlist(external),oof=rbindlist(oof),apparent=rbindlist(apparent),features=features,horizons=horizons)
 saveRDS(obj,file.path(out,'16_models_predictions.rds'))
}
fwrite(obj$external,file.path(out,'external_locked_predictions.tsv'),sep='\t');fwrite(obj$oof,file.path(out,'training_nested_OOF_predictions.tsv'),sep='\t')
fwrite(obj$apparent,file.path(out,'training_apparent_predictions.tsv'),sep='\t')


allsets<-list('Nested CV'=obj$oof,'External'=obj$external);performance<-list();rocs<-list();auc_table<-list();calibration<-list();dca_tables<-list()
for(ds in names(allsets)) {
 preds<-allsets[[ds]]
 for(nm in names(model_cols)) {
  d<-copy(preds[model==nm]);d<-d[order(sample_id)]

  cs<-concordance(Surv(OS_months,OS_event)~risk_36,data=d,reverse=TRUE)
  ci<-pmax(0,pmin(1,cs$concordance+c(-1,1)*1.96*sqrt(cs$var)))
  performance[[paste(ds,nm)]]<-data.table(cohort=ds,model=nm,n=nrow(d),events=sum(d$OS_event),C_index=cs$concordance,lower95=ci[1],upper95=ci[2])
  rr<-timeROC(T=d$OS_months,delta=d$OS_event,marker=d$risk_36,cause=1,weighting='marginal',times=horizons,iid=TRUE)
  saveRDS(rr,file.path(out,paste0(gsub(' ','_',ds),'_',gsub('[^A-Za-z]','_',nm),'_timeROC.rds')))
  for(j in seq_along(horizons)) {
   auc_table[[paste(ds,nm,j)]]<-data.table(cohort=ds,model=nm,month=horizons[j],AUC=rr$AUC[j],n_cases=rr$Stats[j,'Cases'],n_controls=rr$Stats[j,'survivor at t'])
   rocs[[paste(ds,nm,j)]]<-data.table(cohort=ds,model=nm,month=horizons[j],FPR=rr$FP[,j],TPR=rr$TP[,j])
  }

  ng<-if(ds=='External')3 else 5;d[,cal_group:=pmin(ng,ceiling(rank(risk_36,ties.method='first')/(.N/ng)))]
  cc<-d[,{
   sf<-survfit(Surv(OS_months,OS_event)~1,data=.SD);ss<-summary(sf,times=36,extend=TRUE)
   .(n=.N,predicted=mean(risk_36),observed=1-ss$surv[1],lower=1-ss$upper[1],upper=1-ss$lower[1],at_risk_36=sum(OS_months>=36))
  },by=cal_group]
  cc[,`:=`(cohort=ds,model=nm)];calibration[[paste(ds,nm)]]<-cc
 }

 dd<-dcast(preds,sample_id+OS_months+OS_event~model,value.var='risk_36')
 setnames(dd,c('Clinical Cox','Ridge Cox','Elastic-net Cox'),c('Clinical','Ridge','ElasticNet'))
 dc<-dcurves::dca(Surv(OS_months,OS_event)~Clinical+Ridge+ElasticNet,data=as.data.frame(dd),time=36,
  thresholds=seq(.05,.60,.01),label=list(Clinical='Clinical Cox',Ridge='Ridge Cox',ElasticNet='Elastic-net Cox'))
 dt<-as.data.table(dc$dca);dt[,cohort:=ds];dca_tables[[ds]]<-dt;saveRDS(dc,file.path(out,paste0(gsub(' ','_',ds),'_DCA.rds')))
}
perf<-rbindlist(performance);aucs<-rbindlist(auc_table);rocdata<-rbindlist(rocs);cal<-rbindlist(calibration);dcadata<-rbindlist(dca_tables)
fwrite(perf,file.path(out,'model_C_index.tsv'),sep='\t');fwrite(aucs,file.path(out,'time_dependent_AUC.tsv'),sep='\t')
fwrite(rocdata,file.path(out,'ROC_curve_source.tsv'),sep='\t');fwrite(cal,file.path(out,'calibration_36month_source.tsv'),sep='\t');fwrite(dcadata,file.path(out,'DCA_36month_source.tsv'),sep='\t')


for(ds in names(allsets)) {
 stem<-if(ds=='External')'external'else'nested_CV'
 rd<-rocdata[cohort==ds&month==36]
 labels<-aucs[cohort==ds&month==36,.(model,label=sprintf('%s (AUC %.2f)',model,AUC))]
 p<-ggplot(rd,aes(FPR,TPR,color=model))+geom_abline(slope=1,intercept=0,linetype=2,color='#B6BEC8',linewidth=.3)+
  geom_line(linewidth=.7)+scale_color_manual(values=model_cols,breaks=labels$model,labels=labels$label)+coord_equal()+
  labs(x='False positive rate',y='True positive rate',color=NULL,title=paste(ds,': 36-month OS'))+PAPER_THEME+theme(legend.position='bottom',legend.direction='vertical')
 ggsave(file.path(fig,paste0('16_',stem,'_ROC_36month.pdf')),p,width=112,height=110,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('16_',stem,'_ROC_36month.png')),p,width=112,height=110,units='mm',device=ragg::agg_png,dpi=300,bg='white')
 p<-ggplot(cal[cohort==ds],aes(predicted,observed,color=model))+geom_abline(slope=1,intercept=0,linetype=2,color='#B6BEC8',linewidth=.3)+
  geom_errorbar(aes(ymin=lower,ymax=upper),width=.015,linewidth=.4,alpha=.6)+geom_line(linewidth=.55)+geom_point(size=1.8)+
  scale_color_manual(values=model_cols)+coord_equal(xlim=c(0,1),ylim=c(0,1))+labs(x='Predicted 36-month mortality',y='Observed mortality (KM)',color=NULL,title=paste(ds,': calibration'))+
  PAPER_THEME+theme(legend.position='bottom')
 ggsave(file.path(fig,paste0('16_',stem,'_calibration_36month.pdf')),p,width=115,height=100,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('16_',stem,'_calibration_36month.png')),p,width=115,height=100,units='mm',device=ragg::agg_png,dpi=300,bg='white')
 dd<-dcadata[cohort==ds];dd[,curve:=as.character(label)]
 curvecols<-c(model_cols,'Treat All'='#9C958D','Treat None'='#B9C0C9','Treat all'='#9C958D','Treat none'='#B9C0C9','All'='#9C958D','None'='#B9C0C9')
 p<-ggplot(dd,aes(threshold,net_benefit,color=curve))+geom_line(linewidth=.65)+scale_color_manual(values=curvecols)+
  labs(x='Threshold probability',y='Net benefit',color=NULL,title=paste(ds,': 36-month decision curves'))+
  PAPER_THEME+theme(legend.position='bottom',legend.box='vertical')
 ggsave(file.path(fig,paste0('16_',stem,'_DCA_36month.pdf')),p,width=130,height=105,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('16_',stem,'_DCA_36month.png')),p,width=130,height=105,units='mm',device=ragg::agg_png,dpi=300,bg='white')
}
p<-ggplot(perf,aes(C_index,model,color=cohort))+geom_vline(xintercept=.5,linetype=2,color='#B8BEC6',linewidth=.3)+
 geom_errorbar(aes(xmin=lower95,xmax=upper95),orientation='y',width=.18,position=position_dodge(width=.4),linewidth=.5)+
 geom_point(position=position_dodge(width=.4),size=2)+scale_color_manual(values=c('Nested CV'='#628AB0',External='#C46470'))+
 labs(x='Concordance index (95% CI)',y=NULL,color=NULL)+PAPER_THEME+theme(legend.position='bottom')
ggsave(file.path(fig,'16_model_performance_forest.pdf'),p,width=140,height=82,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'16_model_performance_forest.png'),p,width=140,height=82,units='mm',device=ragg::agg_png,dpi=300,bg='white')


coefs<-list();lambda_info<-list()
for(nm in c('Ridge Cox','Elastic-net Cox')) {
 fit<-obj$fits[[nm]];coefs[[nm]]<-data.table(feature=features,model=nm,coefficient=as.numeric(coef(fit,s='lambda.1se')))
 lambda_info[[nm]]<-data.table(model=nm,lambda_min=fit$lambda.min,lambda_1se=fit$lambda.1se,nonzero_molecular=sum(abs(as.numeric(coef(fit,s='lambda.1se'))[3:4])>1e-6))
 dd<-data.table(log_lambda=log(fit$lambda),CV_deviance=fit$cvm,lower=fit$cvlo,upper=fit$cvup)
 fwrite(dd,file.path(out,paste0(gsub('[^A-Za-z]','_',nm),'_CV_source.tsv')),sep='\t')
 p<-ggplot(dd,aes(log_lambda,CV_deviance))+geom_ribbon(aes(ymin=lower,ymax=upper),fill='#DFE6EE',alpha=.65)+
  geom_line(color='#6489AE',linewidth=.6)+geom_point(color='#BD536C',size=.9)+geom_vline(xintercept=log(fit$lambda.1se),linetype=2,color='#969FA9',linewidth=.4)+
  labs(x=expression(log(lambda)),y='Cross-validated partial-likelihood deviance',title=nm)+PAPER_THEME
 stem<-gsub('[^A-Za-z]','_',nm)
 ggsave(file.path(fig,paste0('16_',stem,'_lambda_CV.pdf')),p,width=110,height=85,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('16_',stem,'_lambda_CV.png')),p,width=110,height=85,units='mm',device=ragg::agg_png,dpi=300,bg='white')
}
fwrite(rbindlist(coefs),file.path(out,'locked_model_coefficients.tsv'),sep='\t');fwrite(rbindlist(lambda_info),file.path(out,'model_lambda_parameters.tsv'),sep='\t')
print(perf);print(aucs);print(rbindlist(lambda_info))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

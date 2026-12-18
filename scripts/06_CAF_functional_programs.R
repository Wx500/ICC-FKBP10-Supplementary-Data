
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(UCell);library(data.table);library(Matrix);library(edgeR);library(ggrepel);library(ComplexHeatmap);library(circlize)})
out<-'result/06_CAF_functional_programs';fig<-'figure/06_CAF_functional_programs'
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
caf<-readRDS('result/05_CAF_states/05_CAF_annotated.rds')
gmt<-lapply(c('data/metadata/Reactome_collagen.gmt','data/metadata/GOBP_ER_folding.gmt'),function(f)strsplit(readLines(f)[1],'\t')[[1]][-c(1,2)])
names(gmt)<-c('Collagen','ERfolding');gmt<-lapply(gmt,function(g)setdiff(intersect(g,rownames(caf)),'FKBP10'))
fwrite(rbindlist(lapply(names(gmt),function(n)data.table(module=n,gene=gmt[[n]]))),file.path(out,'fixed_module_genes.tsv'),sep='\t')
if(file.exists(file.path(out,'06_CAF_program_scores.rds'))) caf<-readRDS(file.path(out,'06_CAF_program_scores.rds')) else {
 caf<-AddModuleScore_UCell(caf,features=gmt,ncores=1,BPPARAM=BiocParallel::SerialParam())
 saveRDS(caf,file.path(out,'06_CAF_program_scores.rds'))
}
x<-LayerData(caf,assay='RNA',layer='data');md<-as.data.table(caf[[]]);md[,cell:=colnames(caf)];md[,FKBP10:=as.numeric(x['FKBP10',colnames(caf)])]
scorecols<-c('Collagen_UCell','ERfolding_UCell');stopifnot(all(scorecols%in%names(md)))
for(sc in scorecols) {
 p<-FeaturePlot(caf,features=sc,cols=c('#E7EDF2','#B64160'),pt.size=.2,order=TRUE,raster=FALSE)+PAPER_THEME+
   labs(title=ifelse(sc=='Collagen_UCell','Collagen biosynthesis program','ER protein-folding program'))
 ggsave(file.path(fig,paste0('06_',sc,'_feature.pdf')),p,width=112,height=95,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('06_',sc,'_feature.png')),p,width=112,height=95,units='mm',device=ragg::agg_png,dpi=300,bg='white')
}
summ<-md[,.(n_cells=.N,FKBP10=mean(FKBP10),Collagen=mean(Collagen_UCell),ERfolding=mean(ERfolding_UCell)),by=.(donor_id,sample_id,dataset,condition,caf_state)]
fwrite(summ,file.path(out,'donor_library_state_module_summary.tsv'),sep='\t')

assoc<-md[,.SD[.N>=20],by=sample_id][,rbindlist(lapply(scorecols,function(sc) {
 xx<-residuals(lm(FKBP10~log1p(nCount_RNA)));yy<-residuals(lm(get(sc)~log1p(nCount_RNA)))
 data.table(module=sc,n_cells=.N,rho_depth_residual=cor(xx,yy,method='spearman'))
 })),by=.(sample_id,donor_id,dataset)]
fwrite(assoc,file.path(out,'within_library_depth_adjusted_associations.tsv'),sep='\t')
p<-ggplot(assoc,aes(module,sample_id,color=rho_depth_residual,size=n_cells))+geom_point()+
 scale_color_gradient2(low='#4D83B4',mid='#F2F2EE',high='#C56568',midpoint=0,limits=c(-1,1))+
 scale_size_area(max_size=6)+labs(x=NULL,y=NULL,color='Spearman rho',size='CAF cells',title='Within-library program associations')+PAPER_THEME
ggsave(file.path(fig,'06_FKBP10_module_association_bubble.pdf'),p,width=135,height=95,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'06_FKBP10_module_association_bubble.png'),p,width=135,height=95,units='mm',device=ragg::agg_png,dpi=300,bg='white')


sel<-md[condition=='Tumor'&caf_state%in%c('vCAF','mCAF')]
tab<-dcast(sel[,.(n=.N),by=.(donor_id,caf_state)],donor_id~caf_state,value.var='n',fill=0)
eligible<-tab[vCAF>=5&mCAF>=5,donor_id];sel<-sel[donor_id%in%eligible]
sel[,key:=paste(donor_id,caf_state,sep='__')]
cells<-sel$cell;counts<-LayerData(caf,assay='RNA',layer='counts')[,cells,drop=FALSE]
keys<-unique(sel$key);pb<-sapply(keys,function(k)Matrix::rowSums(counts[,sel$key==k,drop=FALSE]))
pm<-unique(sel[,.(key,donor_id,caf_state)]);pm<-pm[match(colnames(pb),key)]
pm[,donor_id:=factor(donor_id)];pm[,caf_state:=factor(caf_state,levels=c('vCAF','mCAF'))]
fwrite(pm,file.path(out,'paired_pseudobulk_samples.tsv'),sep='\t');fwrite(tab,file.path(out,'CAF_state_donor_cell_counts.tsv'),sep='\t')
y<-DGEList(pb);des<-model.matrix(~donor_id+caf_state,pm);y<-y[filterByExpr(y,des),,keep.lib.sizes=FALSE]
y<-calcNormFactors(y);y<-estimateDisp(y,des,robust=TRUE);fit<-glmQLFit(y,des,robust=TRUE)
de<-as.data.table(topTags(glmQLFTest(fit,coef='caf_statemCAF'),n=Inf)$table,keep.rownames='gene')
setnames(de,'logFC','log2FC');de[,direction:=fifelse(FDR<.05&log2FC>.5,'mCAF',fifelse(FDR<.05&log2FC< -.5,'vCAF','NS'))]
de[,neglogFDR:=-log10(pmax(FDR,1e-300))];fwrite(de,file.path(out,'patient_paired_mCAF_vs_vCAF_DEG.tsv'),sep='\t')
saveRDS(list(counts=pb,samples=pm,logcpm=cpm(y,log=TRUE,prior.count=1)),file.path(out,'CAF_pseudobulk.rds'))
labs<-intersect(c('FKBP10','PLOD2','SERPINH1','POSTN','COL1A1','COL1A2','MCAM','RGS5','MYH11','COL6A3'),de$gene)
p<-ggplot(de,aes(log2FC,neglogFDR,color=direction))+ggrastr::geom_point_rast(size=.4,alpha=.6)+
 geom_hline(yintercept=-log10(.05),linetype=2,color='#B2B8C0',linewidth=.3)+
 geom_label_repel(data=de[gene%in%labs],aes(label=gene),color='#354150',fill='white',size=2.3,label.size=.1,
 show.legend=FALSE,max.overlaps=Inf,seed=20261113)+
 scale_color_manual(values=c(mCAF=unname(CAF_PAL['mCAF']),vCAF=unname(CAF_PAL['vCAF']),NS='#C8CFD7'))+
 labs(x=expression(log[2]~fold~change),y=expression(-log[10]~FDR),color=NULL,title='Patient-paired CAF pseudobulk',subtitle=paste(length(eligible),'donors; mCAF versus vCAF'))+PAPER_THEME
ggsave(file.path(fig,'06_patient_paired_CAF_volcano.pdf'),p,width=120,height=105,units='mm',device=cairo_pdf)
ggsave(file.path(fig,'06_patient_paired_CAF_volcano.png'),p,width=120,height=105,units='mm',device=ragg::agg_png,dpi=300,bg='white')
print(de[gene%in%c('FKBP10','PLOD2','SERPINH1')]);print(assoc)
saveRDS(caf,file.path(out,'06_CAF_program_scores.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))

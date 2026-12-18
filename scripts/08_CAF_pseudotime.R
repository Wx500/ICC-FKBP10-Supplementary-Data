


source('scripts/00_setup.R')
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(Biobase);library(monocle3);library(ComplexHeatmap);library(circlize)})
out<-'result/08_CAF_pseudotime';fig<-'figure/08_CAF_pseudotime';dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
caf<-readRDS('result/05_CAF_states/05_CAF_annotated.rds')

caf<-subset(caf,subset=caf_state %in% c('vCAF','mCAF','iCAF','Lipid-associated'))
counts<-LayerData(caf,assay='RNA',layer='counts')
metadata<-caf[[]];gene_metadata<-data.frame(gene_short_name=rownames(counts),row.names=rownames(counts))
umap<-Embeddings(caf,'umap')
normal<-which(metadata$condition=='Adjacent' & metadata$caf_state=='vCAF');stopifnot(length(normal)>0)
centroid<-colMeans(umap[normal,,drop=FALSE]);root_cell<-rownames(umap)[normal[which.min(rowSums(sweep(umap[normal,,drop=FALSE],2,centroid)^2))]]
writeLines(root_cell,file.path(out,'root_cell_adjacent_reference.txt'))


if(file.exists(file.path(out,'08_monocle3_CAF_continuum.rds'))) cds3<-readRDS(file.path(out,'08_monocle3_CAF_continuum.rds')) else {
 cds3<-new_cell_data_set(counts,cell_metadata=metadata,gene_metadata=gene_metadata)
 cds3<-preprocess_cds(cds3,num_dim=20,norm_method='log',verbose=FALSE)
 SingleCellExperiment::reducedDims(cds3)$UMAP<-umap
 cds3<-cluster_cells(cds3,reduction_method='UMAP',random_seed=20261113)
 cds3<-learn_graph(cds3,use_partition=FALSE,close_loop=FALSE,learn_graph_control=list(ncenter=100,minimal_branch_len=10))
 cds3<-order_cells(cds3,root_cells=root_cell)
 saveRDS(cds3,file.path(out,'08_monocle3_CAF_continuum.rds'),compress=FALSE)
}
for(color in c('pseudotime','caf_state','condition')) {
 p<-plot_cells(cds3,color_cells_by=color,label_cell_groups=FALSE,label_leaves=FALSE,label_branch_points=FALSE,
               cell_size=.45,trajectory_graph_segment_size=.45)+PAPER_THEME+labs(title=paste('Monocle 3:',gsub('_',' ',color)))
 if(color=='caf_state')p<-p+scale_color_manual(values=CAF_PAL)
 if(color=='condition')p<-p+scale_color_manual(values=GROUP_PAL)
 ggsave(file.path(fig,paste0('08_monocle3_',color,'.pdf')),p,width=120,height=100,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('08_monocle3_',color,'.png')),p,width=120,height=100,units='mm',device=ragg::agg_png,dpi=300)
}
pt3<-monocle3::pseudotime(cds3)
ptmeta<-as.data.table(metadata,keep.rownames='cell');ptmeta[,pseudotime_monocle3:=pt3[cell]]
fwrite(ptmeta,file.path(out,'CAF_pseudotime_cell_metadata.tsv'),sep='\t')


for(g in intersect(c('FKBP10','PLOD2','SERPINH1','POSTN'),rownames(cds3))) {
 p<-plot_genes_in_pseudotime(cds3[g,],color_cells_by='caf_state',min_expr=.1,cell_size=.4)+PAPER_THEME+
     scale_color_manual(values=CAF_PAL)+labs(title=g)
 ggsave(file.path(fig,paste0('08_monocle3_',g,'_trend.pdf')),p,width=110,height=85,units='mm',device=cairo_pdf)
 ggsave(file.path(fig,paste0('08_monocle3_',g,'_trend.png')),p,width=110,height=85,units='mm',device=ragg::agg_png,dpi=300)
}
genes<-intersect(c('FKBP10','PLOD2','SERPINH1','P4HB','PPIB','COLGALT1','COL1A1','COL1A2','COL3A1','COL5A1','COL6A3',
 'POSTN','CTHRC1','FN1','DCN','LUM','FBLN1','C3','C7','IGF1','MCAM','RGS5','MYH11','CD74','HLA-DRA','KRT19','KRT8','APOE','GPX3'),rownames(caf))
expr<-LayerData(caf,assay='RNA',layer='data')[genes,,drop=FALSE]
valid<-is.finite(pt3);ord<-names(sort(pt3[valid]));bins<-cut(seq_along(ord),breaks=60,labels=FALSE)
binmat<-sapply(split(seq_along(ord),bins),function(ix)Matrix::rowMeans(expr[,ord[ix],drop=FALSE]))
z<-t(scale(t(binmat)));z[!is.finite(z)]<-0
fwrite(as.data.table(z,keep.rownames='gene'),file.path(out,'monocle3_pseudotime_heatmap_source.tsv'),sep='\t')
ht<-Heatmap(z,name='Z-score',col=colorRamp2(c(-2,0,2),c('#4D82B3','#FAFAF7','#CC6A64')),cluster_columns=FALSE,
 column_title='CAF continuum: increasing pseudotime',show_column_names=FALSE,
 row_names_gp=grid::gpar(fontsize=7,fontfamily=FONT),column_title_gp=grid::gpar(fontsize=8,fontfamily=FONT),
 top_annotation=HeatmapAnnotation(Pseudotime=seq(0,1,length.out=ncol(z)),col=list(Pseudotime=colorRamp2(c(0,1),c('#FCF6D5','#483C72'))),show_legend=FALSE))
cairo_pdf(file.path(fig,'08_monocle3_gene_dynamics_heatmap.pdf'),width=6.2,height=5.3,family=FONT);draw(ht);dev.off()
ragg::agg_png(file.path(fig,'08_monocle3_gene_dynamics_heatmap.png'),width=6.2,height=5.3,units='in',res=300);draw(ht);dev.off()


source('scripts/08B_monocle2_trajectory.R')

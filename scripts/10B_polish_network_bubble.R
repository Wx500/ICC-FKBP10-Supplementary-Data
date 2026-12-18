
source('scripts/00_setup.R')
suppressPackageStartupMessages({library(data.table);library(igraph);library(ggraph);library(ggrepel)})
out<-'result/01_bulk_expression_enrichment';fig<-'figure/01_bulk_expression_enrichment'
go<-fread(file.path(out,'GO_BP.tsv'))[order(p.adjust)][1:12]
gs<-strsplit(go$geneID,'/');edges<-rbindlist(lapply(seq_len(nrow(go)-1),function(i)rbindlist(lapply((i+1):nrow(go),function(j){
 sim<-length(intersect(gs[[i]],gs[[j]]))/length(union(gs[[i]],gs[[j]]));if(sim>=.15)data.table(from=go$ID[i],to=go$ID[j],similarity=sim)
}))))
nodes<-go[,.(name=ID,label=vapply(Description,function(s)paste(strwrap(s,width=27),collapse='\n'),character(1)),Count,significance=-log10(p.adjust))]
g<-graph_from_data_frame(edges,directed=FALSE,vertices=nodes)
set.seed(20261113)
p<-ggraph(g,layout='fr')+geom_edge_link(aes(width=similarity),color='#BCC8D5',alpha=.7,show.legend=FALSE)+
 geom_node_point(aes(size=Count,color=significance))+scale_size_continuous(range=c(3,7))+
 scale_color_gradient(low='#668AB4',high='#C25F70')+
 geom_node_text(aes(label=label),repel=TRUE,size=2.5,family=FONT,box.padding=.6,max.overlaps=Inf)+
 scale_edge_width(range=c(.25,1.3))+theme_void(base_size=8,base_family=FONT)+
 theme(legend.text=element_text(size=7),legend.title=element_text(size=8),plot.margin=margin(16,22,16,22),plot.background=element_rect(fill='white',color=NA))+
 labs(size='Genes',color=expression(-log[10]~FDR),title='GO term similarity network')
ggsave(file.path(fig,'01_GO_enrichment_network.pdf'),p,width=180,height=150,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(fig,'01_GO_enrichment_network.png'),p,width=180,height=150,units='mm',device=ragg::agg_png,dpi=300,bg='white')
fwrite(edges,file.path(out,'GO_network_edges.tsv'),sep='\t');fwrite(nodes,file.path(out,'GO_network_nodes.tsv'),sep='\t')

lr<-fread('result/07_cellchat/CellChat_ligand_receptor.tsv')
d<-lr[source=='Fibroblasts'&target%in%c('Tumor epithelial','Endothelial','Macrophages','Dendritic')&pathway_name%in%c('COLLAGEN','FN1','LAMININ')]
top<-d[,.(max_prob=max(prob)),by=interaction_name_2][order(-max_prob)][1:min(.N,20),interaction_name_2]
d<-d[interaction_name_2%in%top];d[,interaction:=factor(interaction_name_2,levels=rev(top))]
d[,target:=factor(target,levels=c('Tumor epithelial','Endothelial','Macrophages','Dendritic'))]
d[,p_label:=factor(ifelse(pval<.01,'<0.01','0.01–0.05'),levels=c('0.01–0.05','<0.01'))]
p<-ggplot(d,aes(target,interaction,color=prob,size=p_label))+geom_point()+
 scale_color_gradientn(colors=c('#527DA6','#76B7AD','#EDD578','#CE6E67'))+scale_size_manual(values=c(2,3))+
 labs(x='Receiver cell type',y=NULL,color='Communication\nprobability',size='Permutation P',title='Fibroblast ECM signals')+PAPER_THEME+
 theme(axis.text.x=element_text(angle=25,hjust=1),axis.text.y=element_text(size=7))
ggsave('figure/07_cellchat/07_CAF_ECM_ligand_receptor_bubble.pdf',p,width=153,height=133,units='mm',device=cairo_pdf,bg='white')
ggsave('figure/07_cellchat/07_CAF_ECM_ligand_receptor_bubble.png',p,width=153,height=133,units='mm',device=ragg::agg_png,dpi=300,bg='white')
fwrite(d,'result/07_cellchat/CAF_ECM_final_bubble_source.tsv',sep='\t')

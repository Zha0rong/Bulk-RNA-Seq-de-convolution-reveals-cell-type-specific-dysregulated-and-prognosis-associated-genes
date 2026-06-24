####LoadPackage####
library(tximport)
library(EBSeq)
library(fastICA)
library(JADE)
library(cluster)
library(factoextra)
library(parallelDist)
library(coop)
library(pheatmap)
library(lmtest)
#library(WGCNA)
library(SamSPECTRAL)
library(GDAtools)
library(ggplot2)
library(matrixStats)
library(PCAtools)
library(Rfast)
library(survival)
library(fgsea)
library(rjson)
library(kneedle)
library(ICARus)
library(SummarizedExperiment)
library(InstaPrism)
library(DESeq2)
mem.maxVSize(10e10)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)
pathwayclustering=function(p,resolution=0.5) {
  set.seed(42)
  network=p$layers[[1]]$data
  library(igraph)
  network=graph_from_data_frame(data.frame(from=network$V1,to=network$V2,weight=network$weight),directed=F)
  #network=simplify(network)
  network_clustering=cluster_leiden(network,resolution = resolution,objective_function = 'modularity')
  network_communities=communities(network_clustering)
  pathway_cluster=list()
  
  for (i in names(network_communities)) {
    for (j in network_communities[[i]])
      pathway_cluster[[paste0(i,j)]]=data.frame(pathway=j,cluster=i)
  }
  
  pathway_cluster=do.call(rbind,pathway_cluster)
  return(pathway_cluster)
}
pathway_level_network_plot=function(gsea_results,pathways,layout='star') {
  set.seed(42)
  
  p=emapplot(gsea.results,showCategory=pathways,node_label='category',color='NES',layout=layout)+scale_color_gradient2(low = '#003153',mid = 'white',high = '#8F4B28')
  
  for (i in 1:nrow(p$data)) {
    p$data$size[i]=-log10(gsea.results.df$p.adjust[gsea.results.df$ID==p$data$label[i]])
  }
  p$layers[[3]]$aes_params$bg.colour=NULL
  p$layers[[1]]$aes_params$bg.colour=NULL
  p$layers[[2]]$aes_params$bg.colour=NULL
  return(p)
}


pathway_gene_network_plot=function(gsea.results,pathways,dge,stats_name) {
  set.seed(42)
  
  stats=dge[,stats_name]
  names(stats)=dge$genes
  p2 <- cnetplot(gsea.results,foldChange = stats,
                 showCategory = pathways,
                 node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
  
  p2$layers[[3]]$aes_params$bg.colour=NULL
  p2$layers[[1]]$aes_params$bg.colour=NULL
  p2$layers[[2]]$aes_params$bg.colour=NULL
  p2$layers[[4]]$aes_params$bg.colour=NULL
  
  sig=dge$genes
  sig=c(sig,pathways)
  p2$data=p2$data[p2$data$label%in%sig,]
  for (i in 1:nrow(p2$data)) {
    
  }
  p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]
  return(p2)
}


####Cancer####
i='Cancer.Cells'

Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.filtered.by.celltype.rds'))
background=c()
for (comp in c(i)) {
  
  files=list.files('Results/Differential_Expression_filtered/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'))
  
  all.genes=c()
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression_filtered/',file),header = T)
    temp$log2FoldChange[temp$padj>0]=0
    all.genes=c(all.genes,temp$genes)
  }
  all.genes=unique(all.genes)
  background=all.genes
}
my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=max*(-1)
breaks=seq(from=min,
           to=(max),
           by=(max-min)/100)

colors=c('darkred', "darkblue")
names(colors)=c('1','2')

Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))

map=pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
             ,show_rownames = T,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue')))



hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^REACTOME_','',hs_immune_df$term)
hs_immune_df$term=gsub('^KEGG_','',hs_immune_df$term)
hs_immune_df$term=gsub('^HALLMARK_','',hs_immune_df$term)

hs_immune_df$term=gsub('_',' ',hs_immune_df$term)
Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*1
Macrophages_co_up_df=data.frame(Macrophages_co_up)




Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.25,]



p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up_df),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p,resolution = 0.5)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>2],]
p=emapplot(Macrophages_co_up,showCategory=clustering$pathway,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c(
  'CELL CYCLE CHECKPOINT SIGNALING',
  'MITOTIC SPINDLE ASSEMBLY',
  'MEIOTIC CELL CYCLE',
  'DNA RECOMBINATION',
  'CYTOKINESIS',
  'VASCULAR TRANSPORT',
  'RESPONSE TO INTERFERON GAMMA',
  'CELL CHEMOTAXIS',
  'POSITIVE REGULATION OF CELL CELL ADHESION',
  'ANIMAL ORGAN REGENERATION',
  'INTRINSIC APOPTOTIC SIGNALING PATHWAY',
  'EPIDERMIS DEVELOPMENT',
  'REGULATION OF WOUND HEALING'
)

for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_up_network.pdf',width = 10,height = 10)
p
dev.off()









Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*(-1)
Macrophages_co_up_df=data.frame(Macrophages_co_up)




Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]



p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up_df),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p,resolution = 0.5)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>2],]

p=emapplot(Macrophages_co_up,showCategory=clustering$pathway,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c('REGULATION OF VASCULATURE DEVELOPMENT',
           'REGULATION OF CELL SUBSTRATE ADHESION',
           'EXTRACELLULAR STRUCTURE ORGANIZATION',
           'MUSCLE ORGAN DEVELOPMENT',
           'REGULATION OF CELL CELL ADHESION',
           'RESPONSE TO OXYGEN LEVELS',
           'POSITIVE REGULATION OF CELL MIGRATION',
           'EPITHELIAL CELL PROLIFERATION',
           'GLAND DEVELOPMENT',
           'POSITIVE REGULATION OF CELL ADHESION',
           'MESENCHYME DEVELOPMENT',
           'EPITHELIAL CELL DIFFERENTIATION',
           'CELL SUBSTRATE ADHESION',
           'EXTRACELLULAR MATRIX ORGANIZATION',
           'TISSUE MORPHOGENESIS',
           'REGULATION OF CELL MIGRATION')

for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_up_network.pdf',width = 10,height = 10)
p
dev.off()







####Cancer_GSEA####
i='Fibroblasts'
Convoluted_logFC=list()
  
for (comp in c(i)) {
  
  files=list.files('Results/Differential_Expression_filtered/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'))
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression_filtered/',file),header = T)
    disease=gsub(paste0('.',comp,'.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'),'',file)
    temp$disease=disease
    Convoluted_logFC[[disease]]=temp
  }
  all.genes=unique(all.genes)
  background=all.genes
}
Convoluted_logFC=do.call(rbind,Convoluted_logFC)
Convoluted_logFC$score=Convoluted_logFC$log2FoldChange/Convoluted_logFC$lfcSE
library(reshape2)
Convoluted_logFC_matrix=dcast(Convoluted_logFC,genes~disease,value.var = 'log2FoldChange')
rownames(Convoluted_logFC_matrix)=Convoluted_logFC_matrix$genes
Convoluted_logFC_matrix$genes=NULL
Convoluted_logFC_matrix[is.na(Convoluted_logFC_matrix)]=0


my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=max*(-1)
breaks=seq(from=min,
           to=(max),
           by=(max-min)/100)

colors=c('darkred', "darkblue")
names(colors)=c('1','2')


map=pheatmap(Convoluted_logFC_matrix,cluster_rows = T
             ,show_rownames = F,breaks=breaks,color=my_colors)


stats=rowMeans(Convoluted_logFC_matrix)
names(stats)=rownames(Convoluted_logFC_matrix)
stats=stats[order(stats,decreasing = T)]


library(msigdbr)
library(clusterProfiler)
library(enrichplot)

hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^REACTOME_','',hs_immune_df$term)
hs_immune_df$term=gsub('^KEGG_','',hs_immune_df$term)

hs_immune_df$term=gsub('_',' ',hs_immune_df$term)
library(fgsea)
GSEA=GSEA(stats,TERM2GENE = data.frame(gs_name=hs_immune_df$term,
                                       symbol=hs_immune_df$gene),eps = 0,
          pvalueCutoff = 0.25,minGSSize = 50,maxGSSize = 300)
GSEA_df=data.frame(GSEA)





####Fibroblasts####
i='Fibroblasts'

Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.filtered.by.celltype.rds'))
Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))
background=c()
for (comp in c(i)) {
  
  files=list.files('Results/Differential_Expression_filtered/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'))
  
  all.genes=c()
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression_filtered/',file),header = T)
    all.genes=c(all.genes,temp$genes)
  }
  all.genes=unique(all.genes)
  background=all.genes
}
my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=max*(-1)
breaks=seq(from=min,
           to=(max),
           by=(max-min)/100)
colors=c('darkred', "darkblue")
names(colors)=c('1','2')


map=pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
             ,show_rownames = T,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue')))



hs_immune_df <- read.gmt('~/msigdb/c2.cp.reactome.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^REACTOME_','',hs_immune_df$term)
hs_immune_df$term=gsub('^KEGG_','',hs_immune_df$term)
hs_immune_df$term=gsub('^HALLMARK_','',hs_immune_df$term)

hs_immune_df$term=gsub('_',' ',hs_immune_df$term)
Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*(-1)
Macrophages_co_up_df=data.frame(Macrophages_co_up)




Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.25,]



p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up_df),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
#write.table(clustering,'Manuscript_Figure/New_Figure_4b_Cancer.Cells_co_up_network.tsv',quote=F,sep = '\t',row.names = F)
p=emapplot(Macrophages_co_up,showCategory=clustering$pathway,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c(
  'CHROMOSOME SEPARATION',
  'SPINDLE ASSEMBLY',
  'CELL CYCLE CHECKPOINT SIGNALING',
  'REGULATION OF CELL DIVISION',
  'DNA RECOMBINATION',
  'HOMOLOGOUS RECOMBINATION',
  'NEUTROPHIL MIGRATION',
  'NEGATIVE REGULATION OF VIRAL PROCESS'
)

for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_up_network.pdf',width = 10,height = 10)
p
dev.off()









Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*(-1)
Macrophages_co_up_df=data.frame(Macrophages_co_up)




Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.25,]



p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up_df),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
write.table(clustering,'Manuscript_Figure/New_Figure_4b_Cancer.Cells_co_down_network.tsv',quote=F,sep = '\t',row.names = F)
p=emapplot(Macrophages_co_up,showCategory=clustering$pathway,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c('REGULATION OF VASCULATURE DEVELOPMENT',
           'REGULATION OF CELL SUBSTRATE ADHESION',
           'EXTRACELLULAR STRUCTURE ORGANIZATION',
           'MUSCLE ORGAN DEVELOPMENT',
           'REGULATION OF CELL CELL ADHESION',
           'RESPONSE TO OXYGEN LEVELS',
           'POSITIVE REGULATION OF CELL MIGRATION',
           'EPITHELIAL CELL PROLIFERATION',
           'GLAND DEVELOPMENT',
           'POSITIVE REGULATION OF CELL ADHESION',
           'MESENCHYME DEVELOPMENT',
           'EPITHELIAL CELL DIFFERENTIATION',
           'CELL SUBSTRATE ADHESION',
           'EXTRACELLULAR MATRIX ORGANIZATION',
           'TISSUE MORPHOGENESIS',
           'REGULATION OF CELL MIGRATION')

for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_up_network.pdf',width = 10,height = 10)
p
dev.off()











####Macrophages####
i='Endothelial.Cells'

Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.filtered.by.celltype.rds'))
Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))
background=c()
for (comp in c(i)) {
  
  files=list.files('Results/Differential_Expression_filtered/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'))
  
  all.genes=c()
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression_filtered/',file),header = T)
    all.genes=c(all.genes,temp$genes)
  }
  all.genes=unique(all.genes)
  background=all.genes
}
my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=max*(-1)
breaks=seq(from=min,
           to=(max),
           by=(max-min)/100)
colors=c('darkred', "darkblue")
names(colors)=c('1','2')


map=pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
             ,show_rownames = T,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue')))



hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^REACTOME_','',hs_immune_df$term)
hs_immune_df$term=gsub('^KEGG_','',hs_immune_df$term)
hs_immune_df$term=gsub('^HALLMARK_','',hs_immune_df$term)

hs_immune_df$term=gsub('_',' ',hs_immune_df$term)
Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*(-1)
Macrophages_co_up_df=data.frame(Macrophages_co_up)
Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.25,]



p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up_df),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
#write.table(clustering,'Manuscript_Figure/New_Figure_4b_Cancer.Cells_co_up_network.tsv',quote=F,sep = '\t',row.names = F)
p=emapplot(Macrophages_co_up,showCategory=clustering$pathway,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c(
  'CHROMOSOME SEPARATION',
  'SPINDLE ASSEMBLY',
  'CELL CYCLE CHECKPOINT SIGNALING',
  'REGULATION OF CELL DIVISION',
  'DNA RECOMBINATION',
  'HOMOLOGOUS RECOMBINATION',
  'NEUTROPHIL MIGRATION',
  'NEGATIVE REGULATION OF VIRAL PROCESS'
)

for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_up_network.pdf',width = 10,height = 10)
p
dev.off()









Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*(-1)
Macrophages_co_up_df=data.frame(Macrophages_co_up)




Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.25,]



p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up_df),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
write.table(clustering,'Manuscript_Figure/New_Figure_4b_Cancer.Cells_co_down_network.tsv',quote=F,sep = '\t',row.names = F)
p=emapplot(Macrophages_co_up,showCategory=clustering$pathway,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c('REGULATION OF VASCULATURE DEVELOPMENT',
           'REGULATION OF CELL SUBSTRATE ADHESION',
           'EXTRACELLULAR STRUCTURE ORGANIZATION',
           'MUSCLE ORGAN DEVELOPMENT',
           'REGULATION OF CELL CELL ADHESION',
           'RESPONSE TO OXYGEN LEVELS',
           'POSITIVE REGULATION OF CELL MIGRATION',
           'EPITHELIAL CELL PROLIFERATION',
           'GLAND DEVELOPMENT',
           'POSITIVE REGULATION OF CELL ADHESION',
           'MESENCHYME DEVELOPMENT',
           'EPITHELIAL CELL DIFFERENTIATION',
           'CELL SUBSTRATE ADHESION',
           'EXTRACELLULAR MATRIX ORGANIZATION',
           'TISSUE MORPHOGENESIS',
           'REGULATION OF CELL MIGRATION')

for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_up_network.pdf',width = 10,height = 10)
p
dev.off()














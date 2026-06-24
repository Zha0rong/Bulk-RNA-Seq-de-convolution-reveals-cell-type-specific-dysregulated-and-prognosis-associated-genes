####LoadPackage####
library(tximport)
library(EBSeq)
library(fastICA)
library(reshape2)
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

####Figure 2####
Data=read.table('Results/Differential_Expression/LUAD.Convoluted.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T,row.names = 1,sep = '\t')
source('~/Partners HealthCare Dropbox/Zhaorong Li/Utilities/biDirection.function.R')

pdf('Manuscript_Figure/Figure_2a.Convoluted.Volcano.plot.pdf')
volcano.plot.function(Data,'log2FoldChange','padj','genes')
dev.off()

library(fgsea)
stats=(Data$log2FoldChange)/Data$lfcSE
names(stats)=Data$genes
stats=stats[order(stats,decreasing = T)]

hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('_',' ',hs_immune_df$term)

gsea.results=GSEA(stats,TERM2GENE = data.frame(gs_name=hs_immune_df$term,
                                               symbol=hs_immune_df$gene),eps = 0,
                  pvalueCutoff = 0.05,minGSSize = 50,maxGSSize = 300)

gsea.results <- pairwise_termsim(gsea.results,showCategory = nrow(gsea.results))
gsea.results.df=(gsea.results@result)
gsea.results.df=gsea.results.df[gsea.results.df$p.adjust<0.25,]
gsea.results.df=gsea.results.df[order(gsea.results.df$NES),]
pathways_clusters <- emapplot(gsea.results,showCategory=gsea.results.df$ID,node_label='category',color='NES',layout="nicely")+scale_color_gradient2(low = '#003153',mid = 'white',high = '#8F4B28')
pathways_clusters=pathwayclustering(pathways_clusters)
pdf('Manuscript_Figure/Figure_2b.pathway.network.pdf',width = 10,height = 10)
network=pathway_level_network_plot(gsea.results,
                                   pathways_clusters$pathway[pathways_clusters$cluster%in%c('77','5',
                                                                                            '4','82')],
                                   layout = 'nicely')
network
dev.off()

i='LUAD'
Normal_Coldata=readRDS(paste0('Results/NSCLC.BayesPrism/',i,'.Normal.coldata.full.rds'))
Normal_Coldata=Normal_Coldata[Normal_Coldata$patient%in%names(table(Normal_Coldata$patient)[table(Normal_Coldata$patient)==1]),]
Tumor_Coldata=readRDS(paste0('Results/NSCLC.BayesPrism/',i,'.coldata.full.rds'))
Tumor_Coldata=Tumor_Coldata[Tumor_Coldata$patient%in%names(table(Tumor_Coldata$patient)[table(Tumor_Coldata$patient)==1]),]

patients=(intersect(Normal_Coldata$patient,Tumor_Coldata$patient))
Tumor_Coldata=Tumor_Coldata[Tumor_Coldata$patient%in%patients,]
Normal_Coldata=Normal_Coldata[Normal_Coldata$patient%in%patients,]

Tumor_frac=read.table('Results/NSCLC.BayesPrism/LUAD.Cell.fraction.full.tsv',header = T,row.names = 1,sep = '\t')
#Tumor_frac=Tumor_frac[rownames(Tumor_Coldata),]

Normal_frac=read.table('Results/NSCLC.BayesPrism/LUAD.Normal.Cell.fraction.full.tsv',header = T,row.names = 1,sep = '\t')
#Normal_frac=Normal_frac[rownames(Normal_Coldata),]

data=data.frame(fraction=c(Tumor_frac[,'B.Cells'],Normal_frac[,'B.Cells'])*100,
                Condition=c(rep('Tumor',nrow(Tumor_frac)),rep('Normal',nrow(Normal_frac))))
data$Condition=factor(data$Condition,levels = c('Normal','Tumor'))
library(ggpubr)
group_color=c('#003153', '#8F4B28')
names(group_color)=c('Normal','Tumor')

p1=ggviolin(data,x='Condition',y='fraction',fill='Condition',add = 'boxplot')+stat_compare_means()+ylab('Cell type fraction')+scale_fill_manual(values = group_color)+ylim(c(0,100))

data=data.frame(fraction=c(Tumor_frac[,'Macrophages'],Normal_frac[,'Macrophages'])*100,
                Condition=c(rep('Tumor',nrow(Tumor_frac)),rep('Normal',nrow(Normal_frac))))
data$Condition=factor(data$Condition,levels = c('Normal','Tumor'))
library(ggpubr)
p2=ggviolin(data,x='Condition',y='fraction',fill='Condition',add = 'boxplot')+stat_compare_means()+ylab('Cell type fraction')+scale_fill_manual(values = group_color)+ylim(c(0,100))

data=data.frame(fraction=c(Tumor_frac[,'Fibroblasts'],Normal_frac[,'Fibroblasts'])*100,
                Condition=c(rep('Tumor',nrow(Tumor_frac)),rep('Normal',nrow(Normal_frac))))
data$Condition=factor(data$Condition,levels = c('Normal','Tumor'))
library(ggpubr)
p3=ggviolin(data,x='Condition',y='fraction',fill='Condition',add = 'boxplot')+stat_compare_means()+ylab('Cell type fraction')+scale_fill_manual(values = group_color)+ylim(c(0,100))

data=data.frame(fraction=c(Tumor_frac[,'Endothelial.Cells'],Normal_frac[,'Endothelial.Cells'])*100,
                Condition=c(rep('Tumor',nrow(Tumor_frac)),rep('Normal',nrow(Normal_frac))))
data$Condition=factor(data$Condition,levels = c('Normal','Tumor'))

library(ggpubr)
p4=ggviolin(data,x='Condition',y='fraction',fill='Condition',add = 'boxplot')+stat_compare_means()+ylab('Cell type fraction')+scale_fill_manual(values = group_color)+ylim(c(0,100))

data=data.frame(fraction=c(Tumor_frac[,'T.Cells'],Normal_frac[,'T.Cells'])*100,
                Condition=c(rep('Tumor',nrow(Tumor_frac)),rep('Normal',nrow(Normal_frac))))
data$Condition=factor(data$Condition,levels = c('Normal','Tumor'))
library(ggpubr)
p5=ggviolin(data,x='Condition',y='fraction',fill='Condition',add = 'boxplot')+stat_compare_means()+ylab('Cell type fraction')+scale_fill_manual(values = group_color)+ylim(c(0,100))


my_plots <- list(p3, p4, p1, p2)
pdf('Manuscript_Figure/Figure_2c.fraction.pdf')
# Arrange the list of plots in a 2x2 grid
grid.arrange(grobs = my_plots, ncol = 2, nrow = 2)
dev.off()

files=list.files('Results/Differential_Expression_filtered/',pattern =paste0('LUAD.*','.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'))
files=files[!grepl('Convoluted',files)]
all.genes=c()

for (file in files) {
  temp=read.table(paste0('Results/Differential_Expression_filtered/',file),header = T)
  temp=temp[abs(temp$log2FoldChange)>1&temp$padj<0.05,]
  all.genes=c(all.genes,temp$genes)
}
all.genes=unique(all.genes)



Convoluted_logFC_matrix=list()
for (file in files) {
  temp=read.table(paste0('Results/Differential_Expression_filtered/',file),header = T)
  temp=temp[temp$padj<0.05&abs(temp$log2FoldChange)>=1,]
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  
  temp=data.frame(genes=rownames(temp),foldchange=temp$log2FoldChange)
  temp=rbind(temp,
             data.frame(genes=all.genes[!all.genes%in%temp$genes],foldchange=rep(0,sum(!all.genes%in%temp$genes)))
  )
  rownames(temp)=temp$genes
  temp=temp[all.genes,]
  temp$genes=NULL
  colnames(temp)=disease
  Convoluted_logFC_matrix[[disease]]=temp
}
Convoluted_logFC_matrix=do.call(cbind,Convoluted_logFC_matrix)
fun=function(x) {all(x==0)}
genes=apply(Convoluted_logFC_matrix,1,fun)
Convoluted_logFC_matrix=Convoluted_logFC_matrix[!genes,]

library(ComplexHeatmap)

Convoluted_logFC_matrix=t(Convoluted_logFC_matrix)
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
co_down=list()
for (file in files) {
  temp=read.table(paste0('Results/Differential_Expression_filtered/',file),header = T)
  temp=temp[temp$padj<0.05&(temp$log2FoldChange)<=(-1),]
  temp=temp$genes
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  co_down[[disease]]=temp
}
co_down=Reduce(intersect,co_down)

co_up=list()
for (file in files) {
  temp=read.table(paste0('Results/Differential_Expression_filtered/',file),header = T)
  temp=temp[temp$padj<0.05&(temp$log2FoldChange)>=(1),]
  temp=temp$genes
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  co_up[[disease]]=temp
}
co_up=Reduce(intersect,co_up)

annotation_row=data.frame(genes=colnames(Convoluted_logFC_matrix))
annotation_row$group=ifelse(annotation_row$genes%in%co_up,
                            'Co-up',
                            'Others')
annotation_row$group=ifelse(annotation_row$genes%in%co_down,
                            'Co-down',
                            annotation_row$group)
rownames(annotation_row)=annotation_row$genes
annotation_row$genes=NULL
map=pheatmap::pheatmap(t(Convoluted_logFC_matrix),cluster_rows = T,show_colnames = T,color = my_colors,breaks = breaks)
source('~/Partners HealthCare Dropbox/Zhaorong Li/Utilities/useful.function.R')
pdf('Manuscript_Figure/New_Figure_2d_heatmap.pdf')
add.flag(map,c(co_up),0.5)
dev.off()







files=list.files('Results/Differential_Expression_filtered/',pattern =paste0('LUAD.*','.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds'))
all.genes=c()

for (file in files) {
  temp=readRDS(paste0('Results/Differential_Expression_filtered/',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.25,]
  all.genes=c(all.genes,temp$ID)
}
all.genes=unique(all.genes)



Convoluted_logFC_matrix=list()
for (file in files) {
  temp=readRDS(paste0('Results/Differential_Expression_filtered/',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.25,]
  
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  
  temp=data.frame(genes=(temp$ID),foldchange=temp$NES)
  temp=rbind(temp,
             data.frame(genes=all.genes[!all.genes%in%temp$genes],foldchange=rep(0,sum(!all.genes%in%temp$genes)))
  )
  rownames(temp)=temp$genes
  temp=temp[all.genes,]
  temp$genes=NULL
  colnames(temp)=disease
  Convoluted_logFC_matrix[[disease]]=temp
}
Convoluted_logFC_matrix=do.call(cbind,Convoluted_logFC_matrix)
fun=function(x) {all(x==0)}
genes=apply(Convoluted_logFC_matrix,1,fun)
Convoluted_logFC_matrix=Convoluted_logFC_matrix[!genes,]

library(ComplexHeatmap)


Convoluted_logFC_matrix=t(Convoluted_logFC_matrix)
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
co_down=list()
for (file in files) {
  temp=readRDS(paste0('Results/Differential_Expression_filtered/',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.25&temp$NES<0,]
  temp=temp$ID
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  co_down[[disease]]=temp
}
co_down=Reduce(intersect,co_down)

co_up=list()
for (file in files) {
  temp=readRDS(paste0('Results/Differential_Expression_filtered//',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.25&temp$NES>0,]
  temp=temp$ID
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  co_up[[disease]]=temp
}
co_up=Reduce(intersect,co_up)

fviz_nbclust(t(Convoluted_logFC_matrix),FUNcluster = hcut,method = 'silhouette',k.max = 50)

LUAD_pathway_clustering=cutree(hcut(t(Convoluted_logFC_matrix)),34)
LUAD_pathway_clustering=data.frame(cluster=LUAD_pathway_clustering,
                                   row.names = names(LUAD_pathway_clustering))
LUAD_pathway_clustering$cluster=factor(LUAD_pathway_clustering$cluster)




pdf('Manuscript_Figure/New_Figure_2g.GSEA.heatmap.pdf')

pheatmap::pheatmap((t(Convoluted_logFC_matrix)[rownames(LUAD_pathway_clustering)[order(LUAD_pathway_clustering$cluster,decreasing = T)],
                                               c('Convoluted','Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')]),
                   cluster_rows = F,cluster_cols = F,annotation_row = LUAD_pathway_clustering,
                   show_rownames = F,breaks = breaks,color = my_colors
)
dev.off()



write.table(LUAD_pathway_clustering,'Manuscript_Figure/New_figure_2g.GSEA.heatmap.clustering.tsv',quote = F,sep = '\t')


a=readRDS('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')

results=read.table('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
stats=results$log2FoldChange/results$lfcSE
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = co_down,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$padj<0.05&abs(results$log2FoldChange)>=0]
sig=c(sig,co_down)
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

results=list()
for (i in c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')) {
  temp_enrichment=readRDS(paste0('Results/Differential_Expression/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds'))
  temp_enrichment=data.frame(temp_enrichment)
  temp_enrichment=temp_enrichment[temp_enrichment$ID%in%co_up,]
  genes=c()
  for (j in 1:nrow(temp_enrichment)) {
    genes=c(genes,unlist(strsplit(temp_enrichment$core_enrichment[j],'/')))
  }
  results[[i]]=genes
}
print(names(results))
pdf('Manuscript_Figure/Figure_2h_co_up_upset_plot.pdf')
upset(fromList(results)[,names(results)],sets = names(results),keep.order = T,mainbar.y.max = 100,nsets = length(names(results)),)
dev.off()

results=list()
for (i in c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')) {
  temp_enrichment=readRDS(paste0('Results/Differential_Expression/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds'))
  temp_enrichment=data.frame(temp_enrichment)
  temp_enrichment=temp_enrichment[temp_enrichment$ID%in%co_down,]
  genes=c()
  for (j in 1:nrow(temp_enrichment)) {
    genes=c(genes,unlist(strsplit(temp_enrichment$core_enrichment[j],'/')))
  }
  results[[i]]=genes
}
print(names(results))

pdf('Manuscript_Figure/Figure_2i_co_down_upset_plot.pdf')
upset(fromList(results)[,names(results)],sets=names(results),keep.order = T,mainbar.y.max = 100,nsets = length(names(results)))
dev.off()





all.genes=c()
for (i in c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')) {
  temp_enrichment=readRDS(paste0('Results/Differential_Expression/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds'))
  temp_enrichment=data.frame(temp_enrichment)
  temp_enrichment=temp_enrichment[temp_enrichment$ID%in%co_down,]
  genes=c()
  for (j in 1:nrow(temp_enrichment)) {
    genes=c(genes,unlist(strsplit(temp_enrichment$core_enrichment[j],'/')))
  }
  all.genes=c(all.genes,genes)
}
all.genes=unique(all.genes)
results=list()

Convoluted_logFC_matrix=list()
for (i in c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')) {
  temp=read.table(paste0('Results/Differential_Expression/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'),header = T,sep = '\t',row.names = 1)
  temp=temp[temp$padj<0.05&(temp$log2FoldChange)<=(-1),]
  temp=data.frame(genes=rownames(temp),foldchange=temp$log2FoldChange)
  temp=temp[temp$genes%in%all.genes,]
  temp=rbind(temp,
             data.frame(genes=all.genes[!all.genes%in%temp$genes],foldchange=rep(0,sum(!all.genes%in%temp$genes)))
  )
  rownames(temp)=temp$genes
  temp=temp[all.genes,]
  temp$genes=NULL
  colnames(temp)=i
  Convoluted_logFC_matrix[[i]]=temp
}
Convoluted_logFC_matrix=do.call(cbind,Convoluted_logFC_matrix)

#Convoluted_logFC_matrix=t(Convoluted_logFC_matrix)
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
fun=function(x) {sum(x==0)>=1*length(x)}
genes=apply(Convoluted_logFC_matrix,1,fun)
Convoluted_logFC_matrix=Convoluted_logFC_matrix[!genes,]
pdf('Manuscript_Figure/Figure_2j_co_down_heatmap.pdf',height = 10)
pheatmap::pheatmap((Convoluted_logFC_matrix),breaks = breaks,color = my_colors,cluster_cols = F)
dev.off()








all.genes=c()
for (i in c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')) {
  temp_enrichment=readRDS(paste0('Results/Differential_Expression/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds'))
  temp_enrichment=data.frame(temp_enrichment)
  temp_enrichment=temp_enrichment[temp_enrichment$ID%in%co_up,]
  genes=c()
  for (j in 1:nrow(temp_enrichment)) {
    genes=c(genes,unlist(strsplit(temp_enrichment$core_enrichment[j],'/')))
  }
  all.genes=c(all.genes,genes)
}
all.genes=unique(all.genes)
results=list()

Convoluted_logFC_matrix=list()
for (i in c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')) {
  temp=read.table(paste0('Results/Differential_Expression/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'),header = T,sep = '\t',row.names = 1)
  temp=temp[temp$padj<0.05&(temp$log2FoldChange)>=1,]
  temp=data.frame(genes=rownames(temp),foldchange=temp$log2FoldChange)
  temp=temp[temp$genes%in%all.genes,]
  temp=rbind(temp,
             data.frame(genes=all.genes[!all.genes%in%temp$genes],foldchange=rep(0,sum(!all.genes%in%temp$genes)))
  )
  rownames(temp)=temp$genes
  temp=temp[all.genes,]
  temp$genes=NULL
  colnames(temp)=i
  Convoluted_logFC_matrix[[i]]=temp
}
Convoluted_logFC_matrix=do.call(cbind,Convoluted_logFC_matrix)

#Convoluted_logFC_matrix=t(Convoluted_logFC_matrix)
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
fun=function(x) {sum(x==0)>=1*length(x)}
genes=apply(Convoluted_logFC_matrix,1,fun)
Convoluted_logFC_matrix=Convoluted_logFC_matrix[!genes,]
pdf('Manuscript_Figure/Figure_2j_co_up_heatmap.pdf',height = 10)
pheatmap::pheatmap((Convoluted_logFC_matrix),breaks = breaks,color = my_colors,cluster_cols = F)
dev.off()



Data=readRDS('Results/Differential_Expression//LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[Data_df$p.adjust<0.05,]

p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p,resolution = 0.1)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>=10],]
for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Data)$p.adjust[data.frame(Data)$ID==p$data$label[i]])
}

p$data=p$data[p$data$label%in%clustering$pathway,]

freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c()

for (i in unique(clustering$cluster)) {
  temp=freq[freq$Var1%in%clustering$pathway[clustering$cluster==i],]
  temp$Var1=as.character(temp$Var1)
  labelled=c(labelled,unique(temp$Var1[which(nchar(temp$Var1)==min(nchar(temp$Var1)))]))
}


for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}
p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_2a.Cancer.Cells.pathways.network.pdf',width = 15,height = 15)
p
dev.off()
saveRDS(clustering,'Manuscript_Figure/Figure_2a.Cancer.Cells.pathways.network.rds')





Data=readRDS('Results/Differential_Expression//LUAD.Fibroblasts.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[Data_df$p.adjust<0.05,]

p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>4],]
for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Data)$p.adjust[data.frame(Data)$ID==p$data$label[i]])
}

p$data=p$data[p$data$label%in%clustering$pathway,]

freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c()

for (i in unique(clustering$cluster)) {
  temp=freq[freq$Var1%in%clustering$pathway[clustering$cluster==i],]
  temp$Var1=as.character(temp$Var1)
  labelled=c(labelled,unique(temp$Var1[which(nchar(temp$Var1)==min(nchar(temp$Var1)))]))
}


for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}
p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_2a.Fibroblasts.pathways.network.pdf',width = 15,height = 15)
p
dev.off()
saveRDS(clustering,'Manuscript_Figure/Figure_2a.Fibroblasts.pathways.network.rds')



Data=readRDS('Results/Differential_Expression//LUAD.Macrophages.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[Data_df$p.adjust<0.25,]

p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>4],]
for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Data)$p.adjust[data.frame(Data)$ID==p$data$label[i]])
}

p$data=p$data[p$data$label%in%clustering$pathway,]

freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c()

for (i in unique(clustering$cluster)) {
  temp=freq[freq$Var1%in%clustering$pathway[clustering$cluster==i],]
  temp$Var1=as.character(temp$Var1)
  labelled=c(labelled,unique(temp$Var1[which(nchar(temp$Var1)==min(nchar(temp$Var1)))]))
}


for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}
p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_2a.Macrophages.pathways.network.pdf',width = 15,height = 15)
p
dev.off()
saveRDS(clustering,'Manuscript_Figure/Figure_2a.Macrophages.pathways.network.rds')




Data=readRDS('Results/Differential_Expression//LUAD.Macrophages.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[Data_df$p.adjust<0.25,]
clustering=readRDS('Manuscript_Figure/Figure_2a.Macrophages.pathways.network.rds')
dge=read.table('Results/Differential_Expression//LUAD.Macrophages.Tumor.vs.Normal.Paired.full.shrunk.tsv',header=T,sep = '\t')
dge=dge[abs(dge$log2FoldChange)>1&dge$padj<0.05,]

pdf('Manuscript_Figure/Figure_2a.Macrophages.genes.network.pdf',width = 10,height = 10)
pathway_gene_network_plot(Data,pathways = clustering$pathway[grepl('CHEMOTAXIS',clustering$pathway)],dge = dge,stats_name = 'log2FoldChange')

dev.off()




Data=readRDS('Results/Differential_Expression//LUAD.Fibroblasts.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[Data_df$p.adjust<0.25,]
clustering=readRDS('Manuscript_Figure/Figure_2a.Fibroblasts.pathways.network.rds')
dge=read.table('Results/Differential_Expression//LUAD.Fibroblasts.Tumor.vs.Normal.Paired.full.shrunk.tsv',header=T,sep = '\t')
dge=dge[abs(dge$log2FoldChange)>1&dge$padj<0.05,]

pdf('Manuscript_Figure/Figure_2a.Fibroblasts.genes.network.pdf',width = 10,height = 10)
pathway_gene_network_plot(Data,pathways = clustering$pathway[grepl('CHEMOTAXIS',clustering$pathway)],dge = dge,stats_name = 'log2FoldChange')

dev.off()










Data=readRDS('Results/Differential_Expression//LUAD.Endothelial.Cells.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[Data_df$p.adjust<0.25,]

p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>4],]
for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Data)$p.adjust[data.frame(Data)$ID==p$data$label[i]])
}

p$data=p$data[p$data$label%in%clustering$pathway,]

freq=p$layers[[1]]$data
freq=data.frame(table(freq$V1))

labelled=c()

for (i in unique(clustering$cluster)) {
  temp=freq[freq$Var1%in%clustering$pathway[clustering$cluster==i],]
  temp$Var1=as.character(temp$Var1)
  labelled=c(labelled,unique(temp$Var1[which(nchar(temp$Var1)==min(nchar(temp$Var1)))]))
}


for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}
p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/Figure_2a.Macrophages.pathways.network.pdf',width = 15,height = 15)
p
dev.off()
saveRDS(clustering,'Manuscript_Figure/Figure_2a.Macrophages.pathways.network.rds')



####Figure 2 Cancer Cells GSEA####

gsea.results=readRDS('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.Canonical.Pathways.rds')

gsea.results <- pairwise_termsim(gsea.results,showCategory = nrow(gsea.results))
gsea.results.df=(gsea.results)
gsea.results.df=gsea.results.df[gsea.results.df$p.adjust<0.25,]
#gsea.results.df=gsea.results.df[grepl('^REGULATION',gsea.results.df$ID),]


p=emapplot(gsea.results,showCategory=(gsea.results.df$ID),node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p,resolution = 0.5)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>10],]
p=emapplot(gsea.results,showCategory=clustering$pathway,node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(gsea.results)$p.adjust[data.frame(gsea.results)$ID==p$data$label[i]])
}

labelled=c(
  'REGULATION OF MITOTIC CELL CYCLE PHASE TRANSITION',
  'REGULATION OF MUSCLE CONTRACTION',
  'REGULATION OF ION TRANSMEMBRANE TRANSPORT',
  'REGULATION OF CHEMOTAXIS'
  )


for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/New_Figure_2f_Cancer_Cells_Network.pdf',width = 10,height = 10)
p
dev.off()






####Figure 2 Macrophages GSEA####



Data=read.table('Results/Differential_Expression_filtered/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
source('~/Partners HealthCare Dropbox/Zhaorong Li/Utilities/biDirection.function.R')

library(fgsea)
stats=(Data$log2FoldChange)/Data$lfcSE
names(stats)=Data$genes
stats=stats[order(stats,decreasing = T)]

hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('_',' ',hs_immune_df$term)

gsea.results=readRDS('Results/Differential_Expression_filtered/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')

gsea.results <- pairwise_termsim(gsea.results,showCategory = nrow(gsea.results))
gsea.results.df=(gsea.results@result)
gsea.results.df=gsea.results.df[gsea.results.df$p.adjust<0.25,]

p=emapplot(gsea.results,showCategory=nrow(gsea.results.df),node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster)[table(clustering$cluster)>2]),]
clustering=clustering[clustering$cluster%in%c('4','5','13','15','26','29'),]

p=emapplot(gsea.results,showCategory=clustering$pathway,node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(gsea.results)$p.adjust[data.frame(gsea.results)$ID==p$data$label[i]])
}

labelled=c(
  'REGULATION OF PEPTIDASE ACTIVITY',
  'ACTIN FILAMENT ORGANIZATION',
  'EXTRINSIC APOPTOTIC SIGNALING PATHWAY',
  'REGULATION OF INFLAMMATORY RESPONSE',
  'LEUKOCYTE PROLIFERATION',
  'CELL CHEMOTAXIS'
)


for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/New_Figure_2g_Macrophages_Network.pdf',width = 10,height = 10)
p
dev.off()







####Figure 2 Fibroblasts GSEA####



Data=read.table('Results/Differential_Expression_filtered/LUAD.Fibroblasts.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
source('~/Partners HealthCare Dropbox/Zhaorong Li/Utilities/biDirection.function.R')

library(fgsea)
stats=(Data$log2FoldChange)/Data$lfcSE
names(stats)=Data$genes
stats=stats[order(stats,decreasing = T)]

hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('_',' ',hs_immune_df$term)

gsea.results=readRDS('Results/Differential_Expression_filtered/LUAD.Fibroblasts.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')

gsea.results <- pairwise_termsim(gsea.results,showCategory = nrow(gsea.results))
gsea.results.df=(gsea.results@result)
gsea.results.df=gsea.results.df[gsea.results.df$p.adjust<0.25,]
gsea.results.df=gsea.results.df[order(gsea.results.df$NES,decreasing = T),]

p=emapplot(gsea.results,showCategory=nrow(gsea.results.df),node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster)[table(clustering$cluster)>10]),]

p=emapplot(gsea.results,showCategory=clustering$pathway,node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")


for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(gsea.results)$p.adjust[data.frame(gsea.results)$ID==p$data$label[i]])
}

labelled=c(
  'CHEMOKINE PRODUCTION',
  'ACTIVATION OF IMMUNE RESPONSE',
  'COLLAGEN FIBRIL ORGANIZATION',
  'CELL CHEMOTAXIS',
  'REGULATION OF MAP KINASE ACTIVITY',
  'REGULATION OF METAL ION TRANSPORT',
  'REGULATION OF ACTIN FILAMENT ORGANIZATION',
  'LIPID CATABOLIC PROCESS'
)


for (i in 1:nrow(p$data)) {
  if (!p$data$label[i]%in%labelled) {
    p$data$label[i]=''
  }
}

p$layers[[3]]$aes_params$bg.colour=NULL
p$layers[[1]]$aes_params$bg.colour=NULL
p$layers[[2]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/New_Figure_2g_Fibroblasts_Network.pdf',width = 20,height = 20)
p
dev.off()

####FIgure 2 Chemotaxis heatmap####

cc=readRDS('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')
cc=data.frame(cc)
ccdge=read.table('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
ccdge=ccdge[ccdge$padj<0.05,]
#'LEUKOCYTE MIGRATION'
mg=readRDS('Results/Differential_Expression_filtered/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')
mg=data.frame(mg)
mgdge=read.table('Results/Differential_Expression_filtered/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
mgdge=mgdge[mgdge$padj<0.05,]
intersect(cc$ID[cc$NES>0],mg$ID[mg$NES<0])


intersect(ccdge$genes[ccdge$log2FoldChange>1],
          mgdge$genes[mgdge$log2FoldChange>1])



a=readRDS('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')

results=read.table('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
stats=results$log2FoldChange
names(stats)=results$genes
p2 <- cnetplot(a,foldChange = stats,
               showCategory = c("INTRINSIC APOPTOTIC SIGNALING PATHWAY IN RESPONSE TO DNA DAMAGE",
                                "APOPTOTIC MITOCHONDRIAL CHANGES"),
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$padj<0.05&abs(results$log2FoldChange)>=0]
sig=c(sig,c("INTRINSIC APOPTOTIC SIGNALING PATHWAY IN RESPONSE TO DNA DAMAGE",
            "APOPTOTIC MITOCHONDRIAL CHANGES"))
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]
pdf('Manuscript_Figure/New_figure_2h.Cancer.Cells.induce.of.Apoptosis.pdf')
p2
dev.off()



a=readRDS('Results/Differential_Expression_filtered/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')

results=read.table('Results/Differential_Expression_filtered/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
stats=results$log2FoldChange
names(stats)=results$genes
p2 <- cnetplot(a,foldChange = stats,
               showCategory = c("INTRINSIC APOPTOTIC SIGNALING PATHWAY IN RESPONSE TO DNA DAMAGE",
                                "APOPTOTIC MITOCHONDRIAL CHANGES"),
               node_label = 'all',layout = 'nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$padj<0.05&abs(results$log2FoldChange)>=0]
sig=c(sig,c("INTRINSIC APOPTOTIC SIGNALING PATHWAY IN RESPONSE TO DNA DAMAGE",
            "APOPTOTIC MITOCHONDRIAL CHANGES"))
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]
pdf('Manuscript_Figure/New_figure_2h.Macrophages.induce.of.Apoptosis.pdf')
p2
dev.off()








####Figure 2 Chemotaxis ####
cc=readRDS('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')
cc.df=(cc@result)
cc.df=cc.df[cc.df$p.adjust<0.05,]

ff=readRDS('Results/Differential_Expression_filtered/LUAD.Fibroblasts.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')
ff.df=(ff@result)
ff.df=ff.df[ff.df$p.adjust<0.05,]

mm=readRDS('Results/Differential_Expression_filtered/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')
mm.df=(mm@result)
mm.df=mm.df[mm.df$p.adjust<0.05,]

ee=readRDS('Results/Differential_Expression_filtered/LUAD.Endothelial.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.GSEA.Enrichment.GO.rds')
ee.df=(ee@result)
ee.df=ee.df[ee.df$p.adjust<0.05,]

results=read.table('Results/Differential_Expression_filtered/LUAD.Fibroblasts.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
stats=results$log2FoldChange
names(stats)=results$genes
p2 <- cnetplot(ff,foldChange = stats,
               showCategory = intersect(cc.df$ID[cc.df$NES<0],ff.df$ID[ff.df$NES>0]),
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$padj<0.05&abs(results$log2FoldChange)>1]
sig=c(sig,intersect(cc.df$ID[cc.df$NES<0],ff.df$ID[ff.df$NES>0]))
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

pdf('Manuscript_Figure/New_Figure_2f_Fibroblasts_collagen_activation.pdf',width = 10,height = 10)
p2
dev.off()






results=read.table('Results/Differential_Expression_filtered/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.filtered.by.celltype.tsv',header = T,row.names = 1,sep = '\t')
stats=results$log2FoldChange
names(stats)=results$genes
p2 <- cnetplot(cc,foldChange = stats,
               showCategory = intersect(cc.df$ID[cc.df$NES<0],ff.df$ID[ff.df$NES>0]),
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$padj<0.05&abs(results$log2FoldChange)>1]
sig=c(sig,intersect(cc.df$ID[cc.df$NES<0],ff.df$ID[ff.df$NES>0]))
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

pdf('Manuscript_Figure/New_Figure_2f_Cancer.Cells_collagen_inhibition.pdf',width = 10,height = 10)
p2
dev.off()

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
pathwayclustering=function(p) {
  set.seed(42)
  network=p$layers[[1]]$data
  library(igraph)
  network=graph_from_data_frame(data.frame(from=network$V1,to=network$V2,weight=network$weight),directed=F)
  network=simplify(network)
  network_clustering=cluster_leiden(network,resolution = 1.0,objective_function = 'modularity')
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
####Normal_Fraction####
normal_fraction=list()
for (i in c('BLCA','BRCA','CHOL','COAD','ESCA','HNSC','LUAD','LUSC','STAD','READ','LIHC')) {
  folder.names=i
  if (i %in%c('COAD','READ')) {
    folder.names='CRC'
  }
  if (i %in%c('LUAD','LUSC')) {
    folder.names='NSCLC'
  }
  temp=read.table(paste0('Results/',folder.names,'.BayesPrism/',i,'.Normal.Cell.fraction.full.tsv'),header = T,row.names = 1)
  temp=reshape::melt(as.matrix(temp))
  colnames(temp)=c('Sample','Celltype','Proportion')
  temp$Sample=as.character(temp$Sample)
  temp$Celltype=as.character(temp$Celltype)
  temp$Celltype[grepl('Endothelial.Cells',temp$Celltype)]='Endothelial.Cells'
  temp$Cancer_type=i
  normal_fraction[[i]]=temp
}
normal_fraction=do.call(rbind,normal_fraction)

order=c()
for (i in c('BLCA','BRCA','CHOL','COAD','ESCA','HNSC','LUAD','LUSC','STAD','READ','LIHC')) {
  temp_ct=normal_fraction[normal_fraction$Cancer_type==i,]
  temp_ct=temp_ct[temp_ct$Celltype=='Epithelial.Cells',]
  order=c(order,temp_ct$Sample[order(temp_ct$Proportion)])
}

normal_fraction$Sample=factor(normal_fraction$Sample,levels = order)
normal_fraction$Celltype=factor(normal_fraction$Celltype)
normal_fraction$Celltype=relevel(normal_fraction$Celltype,ref = 'Epithelial.Cells')
colors=readRDS('Single.Cell.Data/colors.v2.rds')

pdf(paste0('Manuscript_Figure/','Normal.Cell.fraction.full.pdf'))
plot(ggplot(normal_fraction,aes(x=Proportion,y=Sample,fill=Celltype))+
       scale_fill_manual(values = colors)+
       geom_bar(stat = 'identity',position = 'fill')+
       theme(axis.text.y = element_blank(),axis.line = element_line(),
             axis.ticks = element_blank(),legend.position = 'None',panel.grid = element_blank(),rect = element_blank()))
dev.off()

pdf(paste0('Manuscript_Figure/','Normal.Cell.fraction.full.ref.pdf'))
plot(ggplot(normal_fraction,aes(x=Proportion,y=Sample,fill=Celltype,color=Cancer_type))+
       scale_fill_manual(values = colors)+
       geom_bar(stat = 'identity',position = 'fill')+
       theme(axis.text.y = element_blank(),axis.line = element_line(),
             axis.ticks = element_blank()))
dev.off()

####Cancer_Fraction####
normal_fraction=list()
for (i in c('BLCA','BRCA','CHOL','COAD','ESCA','HNSC','LUAD','LUSC','STAD','READ','LIHC')) {
  folder.names=i
  if (i %in%c('COAD','READ')) {
    folder.names='CRC'
  }
  if (i %in%c('LUAD','LUSC')) {
    folder.names='NSCLC'
  }
  temp=read.table(paste0('Results/',folder.names,'.BayesPrism/',i,'.Cell.fraction.full.tsv'),header = T,row.names = 1)
  temp=reshape::melt(as.matrix(temp))
  colnames(temp)=c('Sample','Celltype','Proportion')
  temp$Sample=as.character(temp$Sample)
  temp$Celltype=as.character(temp$Celltype)
  temp$Celltype[grepl('Endothelial.Cells',temp$Celltype)]='Endothelial.Cells'
  temp$Cancer_type=i
  
  normal_fraction[[i]]=temp
}
normal_fraction=do.call(rbind,normal_fraction)

order=c()
for (i in c('BLCA','BRCA','CHOL','COAD','ESCA','HNSC','LUAD','LUSC','STAD','READ','LIHC')) {
  temp_ct=normal_fraction[normal_fraction$Cancer_type==i,]
  temp_ct=temp_ct[temp_ct$Celltype=='Cancer.Cells',]
  order=c(order,temp_ct$Sample[order(temp_ct$Proportion)])
}

normal_fraction$Sample=factor(normal_fraction$Sample,levels = order)


normal_fraction$Celltype=factor(normal_fraction$Celltype)
normal_fraction$Celltype=relevel(normal_fraction$Celltype,ref = 'Cancer.Cells')
colors=readRDS('Single.Cell.Data/colors.v2.rds')

pdf(paste0('Manuscript_Figure/','Tumor.Cell.fraction.full.pdf'))
plot(ggplot(normal_fraction,aes(x=Proportion,y=Sample,fill=Celltype))+
       scale_fill_manual(values = colors)+
       geom_bar(stat = 'identity',position = 'fill')+
       theme(axis.text.y = element_blank(),axis.line = element_line(),
             axis.ticks = element_blank(),legend.position = 'None',panel.grid = element_blank(),rect = element_blank()))
dev.off()

pdf(paste0('Manuscript_Figure/','Tumor.Cell.fraction.full.ref.pdf'))
plot(ggplot(normal_fraction,aes(x=Proportion,y=Sample,fill=Celltype,color=Cancer_type))+
       scale_fill_manual(values = colors)+
       geom_bar(stat = 'identity',position = 'fill')+
       theme(axis.text.y = element_blank(),axis.line = element_line(),
             axis.ticks = element_blank()))
dev.off()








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

data=data.frame(fraction=c(Tumor_frac[,'T.Cells'],Normal_frac[,'B.Cells'])*100,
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

files=list.files('Results/Differential_Expression/',pattern =paste0('LUAD.*','.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
#files=files[!grepl('Convoluted',files)]
all.genes=c()

for (file in files) {
  temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
  temp=temp[abs(temp$log2FoldChange)>1&temp$padj<0.05,]
  all.genes=c(all.genes,temp$genes)
}
all.genes=unique(all.genes)



Convoluted_logFC_matrix=list()
for (file in files) {
  temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
  temp=temp[temp$padj<0.05&abs(temp$log2FoldChange)>=1,]
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.shrunk.tsv'),'',file)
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
  temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
  temp=temp[temp$padj<0.05&(temp$log2FoldChange)<=(-1),]
  temp=temp$genes
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.shrunk.tsv'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  co_down[[disease]]=temp
}
co_down=Reduce(intersect,co_down)

co_up=list()
for (file in files) {
  temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
  temp=temp[temp$padj<0.05&(temp$log2FoldChange)>=(1),]
  temp=temp$genes
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.shrunk.tsv'),'',file)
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
pdf('Manuscript_Figure/Figure_2d.heatmap.pdf')
pheatmap(Convoluted_logFC_matrix[c("Convoluted",
                                   'Cancer.Cells',
                                   'Fibroblasts',
                                   'Macrophages',
                                   'Endothelial.Cells'),],cluster_rows = F,
         #annotation_col = annotation_row,
         show_colnames = F,
         color = my_colors,breaks = breaks)
dev.off()


hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('_',' ',hs_immune_df$term)

co_up_enrichment=enricher(co_up,pvalueCutoff = 0.25,universe = all.genes,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
co_up_enrichment=pairwise_termsim(co_up_enrichment,showCategory = nrow(co_up_enrichment))


co_down_enrichment=enricher(co_down,pvalueCutoff = 0.25,universe = all.genes,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
co_down_enrichment=pairwise_termsim(co_down_enrichment,showCategory = nrow(co_down_enrichment))

p2 <- cnetplot(co_up_enrichment,
               showCategory = co_up_enrichment@result$ID,
               node_label = 'all')#+scale_color_gradient2(low = 'blue',mid = 'white',high = 'red')

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/figure_2e.up_network.pdf')
p2
dev.off()


co_down_enrichment=enricher(co_down,pvalueCutoff = 0.25,universe = all.genes,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
co_down_enrichment=pairwise_termsim(co_down_enrichment,showCategory = nrow(co_down_enrichment))

p2 <- cnetplot(co_down_enrichment,
               showCategory = co_down_enrichment@result$ID[co_down_enrichment@result$p.adjust<0.05],
               node_label = 'all')#+scale_color_gradient2(low = 'blue',mid = 'white',high = 'red')

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/figure_2f.down_network.pdf')
p2
dev.off()







files=list.files('Results/Differential_Expression/',pattern =paste0('LUAD.*','.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds'))
all.genes=c()

for (file in files) {
  temp=readRDS(paste0('Results/Differential_Expression/',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.05,]
  all.genes=c(all.genes,temp$ID)
}
all.genes=unique(all.genes)



Convoluted_logFC_matrix=list()
for (file in files) {
  temp=readRDS(paste0('Results/Differential_Expression/',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.05,]
  
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds'),'',file)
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
  temp=readRDS(paste0('Results/Differential_Expression/',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.05&temp$NES<0,]
  temp=temp$ID
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  co_down[[disease]]=temp
}
co_down=Reduce(intersect,co_down)

co_up=list()
for (file in files) {
  temp=readRDS(paste0('Results/Differential_Expression/',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.05&temp$NES>0,]
  temp=temp$ID
  disease=gsub(paste0('.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  co_up[[disease]]=temp
}
co_up=Reduce(intersect,co_up)

fviz_nbclust(t(Convoluted_logFC_matrix),FUNcluster = hcut,method = 'silhouette',k.max = 50)

LUAD_pathway_clustering=cutree(hcut(t(Convoluted_logFC_matrix)),28)
LUAD_pathway_clustering=data.frame(cluster=LUAD_pathway_clustering,
                                   row.names = names(LUAD_pathway_clustering))
LUAD_pathway_clustering$cluster=factor(LUAD_pathway_clustering$cluster)
pdf('Manuscript_Figure/figure_2g.GSEA.heatmap.pdf')
pheatmap::pheatmap((t(Convoluted_logFC_matrix)[rownames(LUAD_pathway_clustering)[order(LUAD_pathway_clustering$cluster,decreasing = T)],
                                              c('Convoluted','Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')]),
         cluster_rows = F,cluster_cols = F,annotation_row = LUAD_pathway_clustering,
         show_rownames = F,breaks = breaks,color = my_colors
         )
dev.off()



write.table(LUAD_pathway_clustering,'Manuscript_Figure/figure_2g.GSEA.heatmap.clustering.tsv',quote = F,sep = '\t')


a=readRDS('Results/Differential_Expression/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.shrunk.GSEA.Enrichment.rds')

results=read.table('Results/Differential_Expression/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T,row.names = 1,sep = '\t')
stats=results$log2FoldChange
names(stats)=results$genes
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
clustering=pathwayclustering(p)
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


####Figure 3####


Overall=list()
for (comp in c('Fibroblasts','Macrophages','Endothelial.Cells','Cancer.Cells')) {
  
  files=list.files('Results/Differential_Expression/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
  all.genes=c()
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
    all.genes=c(all.genes,temp$genes)
  }
  all.genes=unique(all.genes)
  results=list()
  for (file in files) {
    cancer=gsub('.Fibroblasts.Tumor.vs.Normal.Paired.full.shrunk.tsv','',file)
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
    temp=data.frame(row.names = rownames(temp),fc=temp$log2FoldChange)
    temp$group=''
    temp=rbind(temp[rownames(temp)%in%all.genes,],
               data.frame(fc=rep(0,length(all.genes[!all.genes%in%rownames(temp)])),group=rep('',length(all.genes[!all.genes%in%rownames(temp)])),
                          row.names = all.genes[!all.genes%in%rownames(temp)]))
    colnames(temp)[1]=cancer
    temp$group=NULL
    colnames(temp)=cancer
    results[[cancer]]=temp
  }
  results=do.call(cbind,results)
  Overall[[comp]]=results
}
saveRDS(Overall,'Manuscript_Figure/Figure_4_GSEA.rds')

stats=rowMeans(Overall$Macrophages)
names(stats)=rownames(Overall$Macrophages)
stats=stats[order(stats,decreasing = T)]


hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('_',' ',hs_immune_df$term)

test=GSEA(stats,minGSSize = 50,maxGSSize = 300,pvalueCutoff = 0.25,TERM2GENE = hs_immune_df)
test=data.frame(test)

background=c()
co_up=list()
co_down=list()
for (comp in c('Cancer.Cells')) {
  
  files=list.files('Results/Differential_Expression/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
  
  all.genes=c()
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
    all.genes=c(all.genes,temp$genes)
  }
  all.genes=unique(all.genes)
  background=all.genes
  Convoluted_logFC_matrix=list()
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
    temp=temp[temp$padj<0.05&(temp$log2FoldChange)>=1,]
    co_up[[file]]=temp$genes
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
    temp=temp[temp$padj<0.05&(temp$log2FoldChange)<=(-1),]
    co_down[[file]]=temp$genes
  }
}
co_up=Reduce(intersect,co_up)
co_down=Reduce(intersect,co_down)



co_up=Reduce(intersect,co_up)
co_down=Reduce(intersect,co_down)





hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('_',' ',hs_immune_df$term)

co_up_enrichment=enricher(co_up,pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
co_up_enrichment=pairwise_termsim(co_up_enrichment,showCategory = nrow(co_up_enrichment))
co_up_enrichment=emapplot(co_up_enrichment,)

co_down_enrichment=enricher(co_down,pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
co_down_enrichment=pairwise_termsim(co_up_enrichment,showCategory = nrow(co_down_enrichment))

heatmap=list()
for (i in c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')) {
  
  Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.rds'))
  Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
  Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))
  background=c()
  for (comp in c(i)) {
    
    files=list.files('Results/Differential_Expression/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
    
    all.genes=c()
    
    for (file in files) {
      temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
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
  
  cluster
  
  pdf(paste0('Manuscript_Figure/Figure_3a_',i,'_heatmap.pdf'))
  pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
             ,show_rownames = F,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue')))
  dev.off()
}



enrichment=list()
for (i in c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')) {
  
  Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.rds'))
  Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
  Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))
  background=c()
  for (comp in c(i)) {
    
    files=list.files('Results/Differential_Expression/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
    
    all.genes=c()
    
    for (file in files) {
      temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
      all.genes=c(all.genes,temp$genes)
    }
    all.genes=unique(all.genes)
    background=all.genes
  }

  hs_immune_df <- read.gmt('~/msigdb/c2.cp.reactome.v7.5.1.symbols.gmt') 
  hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
  hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
  hs_immune_df$term=gsub('^REACTOME_','',hs_immune_df$term)
  print(i)
  hs_immune_df$term=gsub('_',' ',hs_immune_df$term)
  for (j in unique(as.character(Macrophages_clustering$cluster))) {
    Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)==j],pvalueCutoff = 0.05,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
    Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
    enrichment[[paste0(i,'.',j)]]=Macrophages_co_up
    print(j)
  }
}


i='Cancer.Cells'

Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.rds'))
Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))
background=c()
for (comp in c(i)) {
  
  files=list.files('Results/Differential_Expression/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
  
  all.genes=c()
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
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
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*1
Macrophages_co_up_df=data.frame(Macrophages_co_up)




Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]

gene_rank=list()

for (j in 1:nrow(Macrophages_co_up_df)) {
  genes=unlist(strsplit(Macrophages_co_up_df$geneID[j],'\\/'))
  for (gene in genes) {
    if (gene %in% names(gene_rank)) {
      gene_rank[[gene]]=gene_rank[[gene]]+1
    } else {
      gene_rank[[gene]]=1
    }
  }
}

gene_rank_res=unlist(gene_rank)
gene_rank_res=gene_rank_res[order(gene_rank_res,decreasing = T)]
cut=kneedle(seq(1,length(gene_rank_res)),gene_rank_res)[1]
cluster_1_label=names(gene_rank_res)[seq(1,cut)]


p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>=10],]
for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up_df)$p.adjust[data.frame(Macrophages_co_up_df)$ID==p$data$label[i]])
}

p$data=p$data[p$data$label%in%clustering$pathway,]
p$layers[[1]]$data=p$layers[[1]]$data[p$layers[[1]]$data$V1%in%clustering$pathway&
                                        p$layers[[1]]$data$V2%in%clustering$pathway  ,]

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




#stats=rowMeans(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],])
#p2 <- cnetplot(Macrophages_co_up,,foldChange = stats,
#                  showCategory = Macrophages_co_up_df$ID,
#                  node_label = 'all',layout = 'nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

##p2$layers[[3]]$aes_params$bg.colour=NULL
#p2$layers[[1]]$aes_params$bg.colour=NULL
#p2$layers[[2]]$aes_params$bg.colour=NULL
#p2$layers[[4]]$aes_params$bg.colour=NULL
#p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

#sig=dge$genes
#selected_pathways=c()
#p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
#clustering=pathwayclustering(p)
#selected_pathways=c('POSITIVE REGULATION OF LEUKOCYTE MIGRATION',
#                    'ENDODERM DEVELOPMENT',
#                    'REGULATION OF MORPHOGENESIS OF AN EPITHELIUM',
#                    'INTEGRIN MEDIATED SIGNALING PATHWAY',
#                    'NEUTROPHIL MIGRATION',
#                    'MITOTIC SPINDLE ASSEMBLY',
#                    'CELL CYCLE CHECKPOINT SIGNALING',
#                    'HOMOLOGOUS RECOMBINATION',
#                    'MITOTIC NUCLEAR DIVISION',
#                    'CELL ADHESION MEDIATED BY INTEGRIN')
#selected_genes=Macrophages_co_up_df$geneID[Macrophages_co_up_df$ID%in%selected_pathways]
#selected_genes=paste(selected_genes,collapse = '/')
#selected_genes=unlist(strsplit(selected_genes,'\\/'))
#selected_genes=selected_genes[selected_genes%in%names(stats)[stats>0]]
#sig=c(selected_genes,selected_pathways)

#p2$data=p2$data[p2$data$label%in%sig,]
#p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_up_cnet_network.pdf',width = 10,height = 10)
p
dev.off()




Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*1
Macrophages_co_up_df=data.frame(Macrophages_co_up)
Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]
#p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]
gene_rank=list()

for (j in 1:nrow(Macrophages_co_up_df)) {
  genes=unlist(strsplit(Macrophages_co_up_df$geneID[j],'\\/'))
  for (gene in genes) {
    if (gene %in% names(gene_rank)) {
      gene_rank[[gene]]=gene_rank[[gene]]+1
    } else {
      gene_rank[[gene]]=1
    }
  }
}

gene_rank_res=unlist(gene_rank)
gene_rank_res=gene_rank_res[order(gene_rank_res,decreasing = T)]
cut=kneedle(seq(1,length(gene_rank_res)),gene_rank_res)[1]
cluster_2_label=names(gene_rank_res)[seq(1,cut)]

#sig=dge$genes
#selected_pathways=c()
#p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
#clustering=pathwayclustering(p)
#clustering$size=0
#for (i in 1:nrow(clustering)) {
#  clustering$size[i]=Macrophages_co_up_df$Count[Macrophages_co_up_df$ID==clustering$pathway[i]]
#}

#selected_pathways=c(
#  'COLLAGEN FIBRIL ORGANIZATION',
#  'ACTIN FILAMENT BASED MOVEMENT',
#  'RESPONSE TO CHEMOKINE',
  #'TISSUE REMODELING',
  #'VASCULOGENESIS',
#  'MESENCHYME MORPHOGENESIS',
  #'MUSCLE CELL MIGRATION',
  #'POSITIVE REGULATION OF MAP KINASE ACTIVITY',
  #'REGULATION OF BMP SIGNALING PATHWAY',
#  'INTERLEUKIN 1 PRODUCTION',
  #'BLOOD VESSEL ENDOTHELIAL CELL MIGRATION',
#  'CELL SUBSTRATE JUNCTION ORGANIZATION'
  #'ACTIVATION OF IMMUNE RESPONSE'
  
#                    )
#for (i in unique(clustering$cluster)) {
#  
#  selected_pathways=c(selected_pathways,clustering$pathway[clustering$size==min(clustering$size[clustering$cluster==i])&clustering$cluster==i])
#}
#selected_genes=Macrophages_co_up_df$geneID[Macrophages_co_up_df$ID%in%selected_pathways]
#selected_genes=paste(selected_genes,collapse = '/')
#selected_genes=unlist(strsplit(selected_genes,'\\/'))
#selected_genes=selected_genes[selected_genes%in%names(stats)[stats<0]]
#sig=c(selected_genes,selected_pathways)
#stats=rowMeans(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],])
#p2 <- cnetplot(Macrophages_co_up,,foldChange = stats,
#               showCategory = Macrophages_co_up_df$ID,
#               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

#p2$layers[[3]]$aes_params$bg.colour=NULL
#p2$layers[[1]]$aes_params$bg.colour=NULL
#p2$layers[[2]]$aes_params$bg.colour=NULL
#p2$layers[[4]]$aes_params$bg.colour=NULL

#p2$data=p2$data[p2$data$label%in%sig,]
#p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

#pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_down_cnet_network.pdf',width = 10,height = 10)
#p2
#dev.off()



p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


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


pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_up_network.pdf',width = 10,height = 10)
p
dev.off()






Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*(-1)
p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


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


pdf('Manuscript_Figure/Figure_3b_Cancer.Cells_co_down_network.pdf',width = 10,height = 10)
p
dev.off()








i='Fibroblasts'

Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.rds'))
Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))
background=c()
for (comp in c(i)) {
  
  files=list.files('Results/Differential_Expression/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
  
  all.genes=c()
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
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
pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
         ,show_rownames = F,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue')))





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
Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]
stats=rowMeans(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],])
p2 <- cnetplot(Macrophages_co_up,,foldChange = stats,
               showCategory = Macrophages_co_up_df$ID,
               #showCategory = 'EPITHELIAL TO MESENCHYMAL TRANSITION',
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL
#p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

#sig=dge$genes
selected_pathways=c()
p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=Macrophages_co_up_df$Count[Macrophages_co_up_df$ID==clustering$pathway[i]]
}
selected_pathways=c(
  'REGULATION OF FAT CELL DIFFERENTIATION',
  'MUSCLE CELL MIGRATION',
  'SPROUTING ANGIOGENESIS',
  'VASCULAR TRANSPORT',
  'BRANCHING MORPHOGENESIS OF AN EPITHELIAL TUBE',
  'CELL MATRIX ADHESION',
  'ACUTE INFLAMMATORY RESPONSE',
  'CELL CHEMOTAXIS'
)
selected_genes=Macrophages_co_up_df$geneID[Macrophages_co_up_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)[stats<0]]
sig=c(selected_genes,selected_pathways)

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/Figure_3b_Fibroblasts_co_down_cnet_network.pdf',width = 10,height = 10)
p2
dev.off()




Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*1
Macrophages_co_up_df=data.frame(Macrophages_co_up)
Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]
p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=Macrophages_co_up_df$Count[Macrophages_co_up_df$ID==clustering$pathway[i]]
}

selected_pathways=c(
  'COLLAGEN FIBRIL ORGANIZATION',
  'MESENCHYME MORPHOGENESIS',
  'FORMATION OF PRIMARY GERM LAYER',
  'CANONICAL WNT SIGNALING PATHWAY',
  'CELL CHEMOTAXIS',
  'CELL ADHESION MEDIATED BY INTEGRIN',
  'CHEMOKINE PRODUCTION'
)
stats=rowMeans(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],])

selected_genes=Macrophages_co_up_df$geneID[Macrophages_co_up_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)[stats>0]]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Macrophages_co_up,,foldChange = stats,
               showCategory = Macrophages_co_up_df$ID,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/Figure_3b_Fibroblasts_co_up_cnet_network.pdf',width = 10,height = 10)
p2
dev.off()



p=emapplot(Macrophages_co_up,showCategory=nrow(Macrophages_co_up),node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
for (i in 1:nrow(p$data)) {
  p$data$size[i]=-log10(data.frame(Macrophages_co_up)$p.adjust[data.frame(Macrophages_co_up)$ID==p$data$label[i]])
}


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


pdf('Manuscript_Figure/Figure_3b_Fibroblasts_co_up_network.pdf',width = 10,height = 10)
p
dev.off()







i='Endothelial.Cells'

Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.rds'))
Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))
background=c()
for (comp in c(i)) {
  
  files=list.files('Results/Differential_Expression/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
  
  all.genes=c()
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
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
pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
         ,show_rownames = F,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue')))


Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*1
Macrophages_co_up_df=data.frame(Macrophages_co_up)
Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]
p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=Macrophages_co_up_df$Count[Macrophages_co_up_df$ID==clustering$pathway[i]]
}

selected_pathways=c(
  'EXTRACELLULAR MATRIX DISASSEMBLY',
  'REGULATION OF CELL MATRIX ADHESION',
  'CELL CHEMOTAXIS',
  'SPROUTING ANGIOGENESIS'
)
stats=rowMeans(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],])

selected_genes=Macrophages_co_up_df$geneID[Macrophages_co_up_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)[stats>0]]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Macrophages_co_up,,foldChange = stats,
               showCategory = Macrophages_co_up_df$ID,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/Figure_3b_Endothelial.Cells_co_up_cnet_network.pdf',width = 10,height = 10)
p2
dev.off()






Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*1
Macrophages_co_up_df=data.frame(Macrophages_co_up)
Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]
p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=Macrophages_co_up_df$Count[Macrophages_co_up_df$ID==clustering$pathway[i]]
}

selected_pathways=c(
  'COLLAGEN FIBRIL ORGANIZATION',
  'ENDOTHELIAL CELL PROLIFERATION',
  'ACTIVATION OF IMMUNE RESPONSE',
  'CONNECTIVE TISSUE DEVELOPMENT',
  'CELL CHEMOTAXIS',
  'POSITIVE REGULATION OF CELL MATRIX ADHESION',
  'NEGATIVE REGULATION OF IMMUNE RESPONSE',
  'STRESS FIBER ASSEMBLY'
)
stats=rowMeans(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],])

selected_genes=Macrophages_co_up_df$geneID[Macrophages_co_up_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)[stats<0]]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Macrophages_co_up,,foldChange = stats,
               showCategory = Macrophages_co_up_df$ID,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/Figure_3b_Endothelial.Cells_co_down_cnet_network.pdf',width = 10,height = 10)
p2
dev.off()













i='Macrophages'

Convoluted_logFC_matrix=readRDS(paste0('Results/LogFC.',i,'.rds'))
Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))
background=c()
for (comp in c(i)) {
  
  files=list.files('Results/Differential_Expression/',pattern =paste0('.',comp,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
  
  all.genes=c()
  
  for (file in files) {
    temp=read.table(paste0('Results/Differential_Expression/',file),header = T)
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
pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
         ,show_rownames = F,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue')))



Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*1
Macrophages_co_up_df=data.frame(Macrophages_co_up)
Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]
p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=Macrophages_co_up_df$Count[Macrophages_co_up_df$ID==clustering$pathway[i]]
}

selected_pathways=c(
  'MONONUCLEAR CELL MIGRATION',
  'EXTRACELLULAR MATRIX DISASSEMBLY',
  'MYELOID LEUKOCYTE ACTIVATION',
  'POSITIVE REGULATION OF ADAPTIVE IMMUNE RESPONSE',
  'RECEPTOR SIGNALING PATHWAY VIA STAT',
  'REGULATION OF VIRAL GENOME REPLICATION'
)
stats=rowMeans(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='1'],])

selected_genes=Macrophages_co_up_df$geneID[Macrophages_co_up_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)[stats>0]]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Macrophages_co_up,,foldChange = stats,
               showCategory = Macrophages_co_up_df$ID,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/Figure_3b_Macrophages_co_up_cnet_network.pdf',width = 10,height = 10)
p2
dev.off()






Macrophages_co_up=enricher(rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],pvalueCutoff = 0.25,universe = background,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
Macrophages_co_up=pairwise_termsim(Macrophages_co_up,showCategory = nrow(Macrophages_co_up))
Macrophages_co_up@result$score=Macrophages_co_up@result$FoldEnrichment*1
Macrophages_co_up_df=data.frame(Macrophages_co_up)
Macrophages_co_up_df=Macrophages_co_up_df[Macrophages_co_up_df$p.adjust<0.05,]
p=emapplot(Macrophages_co_up,showCategory=Macrophages_co_up_df$ID,node_label='category',color='score')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=Macrophages_co_up_df$Count[Macrophages_co_up_df$ID==clustering$pathway[i]]
}

selected_pathways=c(
  'MYELOID LEUKOCYTE MIGRATION',
  'REGULATION OF CYTOSOLIC CALCIUM ION CONCENTRATION',
  'STRIATED MUSCLE CONTRACTION',
  'POSITIVE REGULATION OF ION TRANSPORT',
  'POSITIVE REGULATION OF ACTIN FILAMENT BUNDLE ASSEMBLY'
)
stats=rowMeans(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[as.character(Macrophages_clustering$cluster)=='2'],])

selected_genes=Macrophages_co_up_df$geneID[Macrophages_co_up_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)[stats<0]]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Macrophages_co_up,,foldChange = stats,
               showCategory = Macrophages_co_up_df$ID,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/Figure_3b_Macrophages_co_down_cnet_network.pdf',width = 10,height = 10)
p2
dev.off()









i='Macrophages'

Convoluted_logFC_matrix=readRDS(paste0('Results/Pathways.',i,'.GSEA.pathways.REACTOME.rds'))
fun=function(x) {sum(x==0)>=0.5*length(x)}
genes=apply(Convoluted_logFC_matrix,1,fun)
Convoluted_logFC_matrix=Convoluted_logFC_matrix[!genes,]
#clustering=fviz_nbclust((Convoluted_logFC_matrix),FUNcluster = hcut,method = 'silhouette',k.max = 30)

Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),5)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=max*(-1)
breaks=seq(from=min,
           to=(max),
           by=(max-min)/100)
#colors=c('darkred', "darkblue")
#names(colors)=c('1','2')
write.table(Macrophages_clustering,'Manuscript_Figure/Figure_3c.Macrophages.REACTOME.tsv',quote = F,sep = '\t')
pdf('Manuscript_Figure/Figure_3c.Macrophages.REACTOME.pdf')
pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
         ,show_rownames = F,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors#,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue'))
         )
dev.off()
pathways=gmtPathways('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt')
stats_list=list()
for (i in colnames(Convoluted_logFC_matrix)) {
  temp=read.table(paste0('Results/Differential_Expression/',i,'.Macrophages.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
  stats=temp$log2FoldChange/temp$lfcSE
  names(stats)=temp$genes
  stats=stats[order(stats,decreasing = T)]
  stats_list[[i]]=stats
}





i='Endothelial.Cells'

Convoluted_logFC_matrix=readRDS(paste0('Results/Pathways.',i,'.GSEA.pathways.rds'))
fun=function(x) {sum(x==0)>=0.5*length(x)}
genes=apply(Convoluted_logFC_matrix,1,fun)
Convoluted_logFC_matrix=Convoluted_logFC_matrix[!genes,]
#clustering=fviz_nbclust((Convoluted_logFC_matrix),FUNcluster = hcut,method = 'silhouette',k.max = 30)

Macrophages_clustering=cutree(hcut(Convoluted_logFC_matrix),2)
Macrophages_clustering=data.frame(row.names=names(Macrophages_clustering),cluster=factor(Macrophages_clustering))

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
max=max(abs(as.numeric(as.matrix(Convoluted_logFC_matrix))))
min=max*(-1)
breaks=seq(from=min,
           to=(max),
           by=(max-min)/100)
#colors=c('darkred', "darkblue")
#names(colors)=c('1','2')
write.table(Macrophages_clustering,'Manuscript_Figure/Figure_3c.Endothelial.Cells.REACTOME.tsv',quote = F,sep = '\t')
pdf('Manuscript_Figure/Figure_3c.Endothelial.Cells.REACTOME.pdf')
pheatmap::pheatmap(Convoluted_logFC_matrix[rownames(Macrophages_clustering)[order(Macrophages_clustering$cluster)],],cluster_rows = F
         ,show_rownames = F,annotation_row = Macrophages_clustering,breaks=breaks,color=my_colors#,annotation_colors = list(cluster=c('1'='darkred','2'='darkblue'))
)
dev.off()
pathways=gmtPathways('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt')
stats_list=list()
for (i in colnames(Convoluted_logFC_matrix)) {
  temp=read.table(paste0('Results/Differential_Expression/',i,'.Macrophages.Tumor.vs.Normal.Paired.full.shrunk.tsv'))
  stats=temp$log2FoldChange/temp$lfcSE
  names(stats)=temp$genes
  stats=stats[order(stats,decreasing = T)]
  stats_list[[i]]=stats
}


####Figure 4####

disease='LUAD'

files=list.files('Results/Survival_Analysis/',pattern =paste0(disease))
files=files[grepl('_survival_analysis.tsv',files)]

files=gsub(paste0('_survival_analysis.tsv'),'',files)
files=gsub(paste0(disease,'.'),'',files)
background=c()
for (file in files) {
  dge=read.table(paste0('Results/Differential_Expression/',disease,'.',file,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'),
                 header = T)
  background=c(background,dge$genes)
  survival=read.table(paste0('Results/Survival_Analysis//',disease,'.',file,'_survival_analysis.tsv'),
                 header = T)
  background=c(background,survival$genes)
}
background=unique(background)

matrix=list()
for (file in files) {
  dge=read.table(paste0('Results/Differential_Expression/',disease,'.',file,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'),
                 header = T)
  survival=read.table(paste0('Results/Survival_Analysis//',disease,'.',file,'_survival_analysis.tsv'),
                      header = T)
  
  temp=intersect(
    dge$genes[dge$log2FoldChange>1&dge$padj<0.05],
                 survival$genes[survival$Hazard_ratio>1&survival$padj<0.05]
                 )
  up=survival[survival$genes%in%temp,]
  temp=intersect(dge$genes[dge$log2FoldChange<(-1)&dge$padj<0.05],
        survival$genes[survival$Hazard_ratio<1&survival$padj<0.05]
        )
  down=survival[survival$genes%in%temp,]
  temp=rbind(up,down)
  temp=data.frame(genes=temp$genes,HR=temp$Hazard_ratio,row.names = temp$genes)
  temp=rbind(temp,
             data.frame(genes=background[!background%in%temp$genes],
                        HR=rep(1,length(background[!background%in%temp$genes])),
                        row.names = background[!background%in%temp$genes]))
  temp=temp[background,]
  temp$genes=NULL
  colnames(temp)[1]=file
  matrix[[file]]=temp
}
matrix=do.call(cbind,matrix)
matrix=log2(matrix)
fun=function(x) {all(x==0)}
genes=apply(matrix,1,fun)
matrix=matrix[!genes,]
max=max(abs(as.numeric(as.matrix(matrix))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
pdf('Manuscript_Figure/Figure_4a.HR.heatmap.LUAD.pdf')
pheatmap(t(matrix),color = my_colors,breaks = breaks,show_colnames = F)
dev.off()


#Ref=readRDS('Results/Survival_Analysis/LUAD.Cancer.Cells_survival_analysis.GO.GSEA.enrichment.rds')
#Ref_df=data.frame(Ref)
celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)
Data=readRDS('Results/Survival_Analysis/LUAD.Macrophages_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>=2],]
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

dge=read.table('Results/Differential_Expression/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T)
#rownames(dge)=dge$genes
dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
survival=read.table('Results/Survival_Analysis//LUAD.Macrophages_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival=survival[survival$pvalue<0.05,]
survival$logHR=log2(survival$Hazard_ratio)
survival=rbind(survival[survival$Hazard_ratio>1&survival$genes%in%dge$genes[dge$log2FoldChange>1],],
               survival[survival$Hazard_ratio<1&survival$genes%in%dge$genes[dge$log2FoldChange<(-1)],])

##genes=intersect(rownames(dge),rownames(survival))
#dge=dge[genes,]
#survival=survival[genes,]
##dge$logHR=log2(survival$Hazard_ratio)
#dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
#pdf('Manuscript_Figure/Figure_4c.HR.Macrophages.network_up.pdf',width = 15,height = 15)
#pathway_gene_network_plot(Data,pathways = clustering$pathway[clustering$pathway%in%Data_df$ID[Data_df$NES>0]],
#                          dge = survival,stats_name = 'logHR')
#dev.off()

#pdf('Manuscript_Figure/Figure_4c.HR.Macrophages.network_down.pdf',width = 15,height = 15)
#pathway_gene_network_plot(Data,pathways = clustering$pathway[clustering$pathway%in%Data_df$ID[Data_df$NES<0]],
#                          dge = survival,stats_name = 'logHR')
#dev.off()
pdf('Manuscript_Figure/Figure_4c.HR.Macrophages.network.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,pathways = clustering$pathway,
                          dge = survival,stats_name = 'logHR')
dev.off()

#Ref=readRDS('Results/Survival_Analysis/LUAD.Cancer.Cells_survival_analysis.GO.GSEA.enrichment.rds')
#Ref_df=data.frame(Ref)
celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)
Data=readRDS('Results/Survival_Analysis/LUAD.Fibroblasts_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>=4],]

dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]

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

dge=read.table('Results/Differential_Expression/LUAD.Fibroblasts.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T)
#rownames(dge)=dge$genes
dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
survival=read.table('Results/Survival_Analysis//LUAD.Fibroblasts_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival=survival[survival$pvalue<0.05,]
survival$logHR=log2(survival$Hazard_ratio)
survival=survival[survival$genes%in%dge$genes,]
##genes=intersect(rownames(dge),rownames(survival))
#dge=dge[genes,]
#survival=survival[genes,]
##dge$logHR=log2(survival$Hazard_ratio)
#dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
pdf('Manuscript_Figure/Figure_4c.HR.Fibroblasts.network_up.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,pathways = clustering$pathway[clustering$pathway%in%Data_df$ID[Data_df$NES>0]],
                          dge = survival,stats_name = 'logHR')
dev.off()
pdf('Manuscript_Figure/Figure_4c.HR.Fibroblasts.network_down.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,pathways = clustering$pathway[clustering$pathway%in%Data_df$ID[Data_df$NES<0]],
                          dge = survival,stats_name = 'logHR')
dev.off()

pdf('Manuscript_Figure/Figure_4c.HR.Fibroblasts.network.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,pathways = clustering$pathway,
                          dge = survival,stats_name = 'logHR')

dev.off()






celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)

Data=readRDS('Results/Survival_Analysis/LUAD.Endothelial.Cells_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>=4],]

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

dge=read.table('Results/Differential_Expression/LUAD.Endothelial.Cells.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T)
#rownames(dge)=dge$genes
#dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
survival=read.table('Results/Survival_Analysis//LUAD.Endothelial.Cells_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival=survival[survival$padj<0.05,]
survival$logHR=log2(survival$Hazard_ratio)
##genes=intersect(rownames(dge),rownames(survival))
#dge=dge[genes,]
#survival=survival[genes,]
##dge$logHR=log2(survival$Hazard_ratio)
#dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
pdf('Manuscript_Figure/Figure_4c.HR.Endothelial.Cells.network.pdf',width = 20,height = 20)
pathway_gene_network_plot(Data,pathways = clustering$pathway,
                          dge = survival,stats_name = 'logHR')
dev.off()










Data=readRDS('Results/Survival_Analysis/LUAD.Cancer.Cells_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>=4],]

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

dge=read.table('Results/Differential_Expression/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T)
#rownames(dge)=dge$genes
#dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
survival=read.table('Results/Survival_Analysis//LUAD.Cancer.Cells_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival=survival[survival$padj<0.05,]
survival$logHR=log2(survival$Hazard_ratio)
##genes=intersect(rownames(dge),rownames(survival))
#dge=dge[genes,]
#survival=survival[genes,]
##dge$logHR=log2(survival$Hazard_ratio)
#dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
pdf('Manuscript_Figure/Figure_4c.HR.Cancer.Cells.network.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,pathways = clustering$pathway,
                          dge = survival,stats_name = 'logHR')
dev.off()









celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)
Data=readRDS('Results/Survival_Analysis/LUAD.Endothelial.Cells_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>=4],]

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

dge=read.table('Results/Differential_Expression/LUAD.Endothelial.Cells.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T)
#rownames(dge)=dge$genes
#dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
survival=read.table('Results/Survival_Analysis//LUAD.Endothelial.Cells_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival=survival[survival$padj<0.05,]
survival$logHR=log2(survival$Hazard_ratio)
##genes=intersect(rownames(dge),rownames(survival))
#dge=dge[genes,]
#survival=survival[genes,]
##dge$logHR=log2(survival$Hazard_ratio)
#dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
pdf('Manuscript_Figure/Figure_4c.HR.Endothelial.Cells.network.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,pathways = clustering$pathway,
                          dge = survival,stats_name = 'logHR')
dev.off()








celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)
Data=readRDS('Results/Survival_Analysis/LUAD.Macrophages_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%names(table(clustering$cluster))[table(clustering$cluster)>2],]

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

dge=read.table('Results/Differential_Expression/LUAD.Macrophages.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T)
#rownames(dge)=dge$genes
#dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
survival=read.table('Results/Survival_Analysis//LUAD.Macrophages_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival=survival[survival$pvalue<0.05,]
survival$logHR=log2(survival$Hazard_ratio)
##genes=intersect(rownames(dge),rownames(survival))
#dge=dge[genes,]
#survival=survival[genes,]
##dge$logHR=log2(survival$Hazard_ratio)
#dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
pdf('Manuscript_Figure/Figure_4c.HR.Macrophages.network.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,pathways = clustering$pathway,
                          dge = survival,stats_name = 'logHR')
dev.off()














celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)
Data=readRDS('Results/Survival_Analysis/LUAD.Fibroblasts_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering=clustering[clustering$cluster%in%c('2','4','5','9','14'),]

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

dge=read.table('Results/Differential_Expression/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T)
rownames(dge)=dge$genes
dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
survival=read.table('Results/Survival_Analysis//LUAD.Cancer.Cells_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival=survival[survival$pvalue<0.05,]
survival$logHR=log2(survival$Hazard_ratio)
genes=intersect(rownames(dge),rownames(survival))
dge=dge[genes,]
survival=survival[genes,]
#dge$logHR=log2(survival$Hazard_ratio)
dge=cbind(dge,survival)
dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]



pdf('Manuscript_Figure/Figure_4c.HR.Fibroblasts.network.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,pathways = clustering$pathway,
                          dge = survival,stats_name = 'logHR')
dev.off()










celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)
Data=readRDS('Results/Survival_Analysis/LUAD.Cancer.Cells_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)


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

dge=read.table('Results/Differential_Expression/LUAD.Cancer.Cells.Tumor.vs.Normal.Paired.full.shrunk.tsv',header = T)
#rownames(dge)=dge$genes
#dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
survival=read.table('Results/Survival_Analysis//LUAD.Cancer.Cells_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival=survival[survival$pvalue<0.05,]
survival$logHR=log2(survival$Hazard_ratio)
##genes=intersect(rownames(dge),rownames(survival))
#dge=dge[genes,]
#survival=survival[genes,]
##dge$logHR=log2(survival$Hazard_ratio)
#dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
pdf('Manuscript_Figure/Figure_4c.HR.Cancer.Cells.network.pdf',width = 15,height = 15)
pathway_gene_network_plot(Data,
                          pathways = clustering$pathway[clustering$cluster%in%c('5','9','24')],
                          dge = survival,stats_name = 'logHR')
dev.off()



####New_Figure_3####
results=list()


for (i in c('Cancer.Cells','Macrophages','Fibroblasts','Endothelial.Cells')) {
  
  dge=read.table(paste0('Results/Differential_Expression/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'),header = T)
  rownames(dge)=dge$genes
  dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
  survival=read.table('Results/Survival_Analysis//LUAD.Cancer.Cells_survival_analysis.tsv',header = T)
  rownames(survival)=survival$genes
  survival=survival[survival$padj<0.05,]
  survival$logHR=log2(survival$Hazard_ratio)
  genes=intersect(rownames(dge),rownames(survival))
  dge=dge[genes,]
  survival=survival[genes,]
  dge=cbind(dge,survival)
  dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
  dge$Celltype=i
  results[[i]]=dge
}

results=do.call(rbind,results)

lfc_heatmap=dcast(results,genes~Celltype,value.var = 'log2FoldChange')
rownames(lfc_heatmap)=lfc_heatmap$genes
lfc_heatmap$genes=NULL
lfc_heatmap[is.na(lfc_heatmap)]=0
lfc_heatmap=as.matrix(lfc_heatmap)


max=max(abs(as.numeric(as.matrix(lfc_heatmap))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
pdf('Manuscript_Figure/New_Figure_3a.lfcheatmap.pdf')
pheatmap((lfc_heatmap),color = my_colors,breaks = breaks,show_colnames = T,show_rownames = F)
dev.off()




lfc_heatmap=dcast(results,genes~Celltype,value.var = 'logHR')
rownames(lfc_heatmap)=lfc_heatmap$genes
lfc_heatmap$genes=NULL
lfc_heatmap[is.na(lfc_heatmap)]=0
lfc_heatmap=as.matrix(lfc_heatmap)


max=max(abs(as.numeric(as.matrix(lfc_heatmap))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
pdf('Manuscript_Figure/New_Figure_3a.hr.pdf')
pheatmap((lfc_heatmap),color = my_colors,breaks = breaks,show_colnames = T,show_rownames = F)
dev.off()


background=list()


for (i in c('Cancer.Cells','Macrophages','Fibroblasts','Endothelial.Cells')) {
  
  dge=read.table(paste0('Results/Differential_Expression/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'),header = T)
  survival=read.table('Results/Survival_Analysis//LUAD.Cancer.Cells_survival_analysis.tsv',header = T)
  
  background[[i]]=unique(c(dge$genes,survival$genes))
  rm(dge,survival,i)
}

Cancer.up=results[results$Celltype=='Endothelial.Cells',]
Cancer.up=Cancer.up[Cancer.up$logHR<0,]


hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('_',' ',hs_immune_df$term)

Cancer.up_ER=enricher(Cancer.up$genes,pvalueCutoff = 0.25,
                      pAdjustMethod = 'BH',universe = background$Endothelial.Cells,
                      minGSSize = 50,maxGSSize = 300,qvalueCutoff = 0.25,TERM2GENE = hs_immune_df)
Cancer.up_ER=pairwise_termsim(Cancer.up_ER)
Cancer.up_ER_df=data.frame(Cancer.up_ER)







celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.filtered.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}

overlap_genes=list()
for (i in celltype) {
  temp=read.table(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.filtered.tsv'),header = T)
  temp=temp[temp$pvalue<0.05,]
  temp=data.frame(temp)
  overlap_genes[[i]]=temp$genes
}

overlap_genes=Reduce(intersect,overlap_genes)
overlap=Reduce(intersect,overlap)
Data=readRDS('Results/Survival_Analysis/LUAD.Cancer.Cells_survival_analysis.filtered.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]
Data_df=Data_df[Data_df$p.adjust<0.25,]


p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=length(unlist(strsplit(Data_df$core_enrichment[Data_df$ID==clustering$pathway[i]],'\\/')))
}
selected_pathways=c(
  'KERATINOCYTE DIFFERENTIATION',
  'REGULATION OF CELL DIVISION',
  'POSITIVE REGULATION OF INNATE IMMUNE RESPONSE',
  'EXTRINSIC APOPTOTIC SIGNALING PATHWAY',
  'GASTRULATION',
  'CELLULAR RESPONSE TO INTERLEUKIN 1',
  'ANTIGEN PROCESSING AND PRESENTATION OF PEPTIDE ANTIGEN',
  'REGULATION OF RESPONSE TO OXIDATIVE STRESS'
)
survival=read.table('Results/Survival_Analysis//LUAD.Cancer.Cells_survival_analysis.filtered.tsv',header = T)
rownames(survival)=survival$genes
survival$logHR=log2(survival$Hazard_ratio)
survival=survival[survival$pvalue<0.05,]
survival=survival[!survival$genes%in%overlap_genes,]
stats=survival$logHR
names(stats)=survival$genes
selected_genes=Data_df$core_enrichment[Data_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Data,,foldChange = stats,
               showCategory = selected_pathways,
               node_label = 'all',layout = 'nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/New_Figure_3b.Cancer.Cells.GSEA_cnet.pdf',width = 10,height = 10)
p2
dev.off()









celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.filtered.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)
overlap_genes=list()
for (i in celltype) {
  temp=read.table(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.filtered.tsv'),header = T)
  temp=temp[temp$pvalue<0.05,]
  temp=data.frame(temp)
  overlap_genes[[i]]=temp$genes
}

overlap_genes=Reduce(intersect,overlap_genes)
Data=readRDS('Results/Survival_Analysis/LUAD.Fibroblasts_survival_analysis.filtered.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]
Data_df=Data_df[Data_df$p.adjust<0.25,]



p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=length(unlist(strsplit(Data_df$core_enrichment[Data_df$ID==clustering$pathway[i]],'\\/')))
}
selected_pathways=c(
  'REGULATION OF INNATE IMMUNE RESPONSE',
  'CELLULAR SENESCENCE',
  'EXTRINSIC APOPTOTIC SIGNALING PATHWAY',
  'SMOOTH MUSCLE CELL DIFFERENTIATION',
  'ACTIN FILAMENT BASED MOVEMENT',
  'REGULATION OF CELL SUBSTRATE ADHESION',
  'REGULATION OF CHEMOTAXIS',
  'ADAPTIVE IMMUNE RESPONSE',
  'RESPONSE TO INTERFERON GAMMA',
  'POSITIVE REGULATION OF INFLAMMATORY RESPONSE'
)
survival=read.table('Results/Survival_Analysis//LUAD.Fibroblasts_survival_analysis.filtered.tsv',header = T)
rownames(survival)=survival$genes
survival$logHR=log2(survival$Hazard_ratio)
survival=survival[!survival$genes%in%overlap_genes,]
survival=survival[survival$pvalue<0.05,]
stats=survival$logHR
names(stats)=survival$genes
selected_genes=Data_df$core_enrichment[Data_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Data,,foldChange = stats,
               showCategory = selected_pathways,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/New_Figure_3b.Fibroblasts.GSEA_cnet.pdf',width = 10,height = 10)
p2
dev.off()









celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.filtered.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap_genes=list()
for (i in celltype) {
  temp=read.table(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.filtered.tsv'),header = T)
  temp=temp[temp$pvalue<0.05,]
  temp=data.frame(temp)
  overlap_genes[[i]]=temp$genes
}

overlap_genes=Reduce(intersect,overlap_genes)
overlap=Reduce(intersect,overlap)
Data=readRDS('Results/Survival_Analysis/LUAD.Macrophages_survival_analysis.filtered.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]
Data_df=Data_df[Data_df$p.adjust<0.25,]



p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=length(unlist(strsplit(Data_df$core_enrichment[Data_df$ID==clustering$pathway[i]],'\\/')))
}
selected_pathways=c(
  'RESPONSE TO OXIDATIVE STRESS',
  'EXTRINSIC APOPTOTIC SIGNALING PATHWAY',
  'ACTIN FILAMENT POLYMERIZATION',
  'CELLULAR RESPONSE TO BIOTIC STIMULUS',
  'ANTIGEN PROCESSING AND PRESENTATION OF PEPTIDE ANTIGEN',
  'ADAPTIVE IMMUNE RESPONSE',
  'CELL CHEMOTAXIS'
)
survival=read.table('Results/Survival_Analysis//LUAD.Macrophages_survival_analysis.filtered.tsv',header = T)
rownames(survival)=survival$genes
survival$logHR=log2(survival$Hazard_ratio)
survival=survival[survival$pvalue<0.05,]
survival=survival[!survival$genes%in%overlap_genes,]

stats=survival$logHR
names(stats)=survival$genes
selected_genes=Data_df$core_enrichment[Data_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Data,,foldChange = stats,
               showCategory = selected_pathways,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/New_Figure_3b.Macrophages.GSEA_cnet.pdf',width = 10,height = 10)
p2
dev.off()









celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
overlap=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  overlap[[i]]=temp$ID
}
overlap=Reduce(intersect,overlap)
overlap_genes=list()
for (i in celltype) {
  temp=read.table(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.tsv'),header = T)
  temp=temp[temp$pvalue<0.05,]
  temp=data.frame(temp)
  overlap_genes[[i]]=temp$genes
}

overlap_genes=Reduce(intersect,overlap_genes)
Data=readRDS('Results/Survival_Analysis/LUAD.Endothelial.Cells_survival_analysis.GO.GSEA.enrichment.rds')
Data_df=data.frame(Data)
Data_df=Data_df[!Data_df$ID%in%overlap,]
Data_df=Data_df[Data_df$p.adjust<0.25,]



p=emapplot(Data,showCategory=(Data_df$ID),node_label='category',color='NES',layout='nicely')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p)
clustering$size=0
for (i in 1:nrow(clustering)) {
  clustering$size[i]=length(unlist(strsplit(Data_df$core_enrichment[Data_df$ID==clustering$pathway[i]],'\\/')))
}
selected_pathways=c(
'POSITIVE REGULATION OF APOPTOTIC SIGNALING PATHWAY',
'RESPONSE TO VIRUS',
'ENDODERM DEVELOPMENT',
'REGULATION OF LEUKOCYTE MEDIATED CYTOTOXICITY',
'ACTIN FILAMENT BASED MOVEMENT',
'POSITIVE REGULATION OF PHAGOCYTOSIS',
'KERATINOCYTE DIFFERENTIATION',
'ACTIN FILAMENT POLYMERIZATION'
)
survival=read.table('Results/Survival_Analysis//LUAD.Endothelial.Cells_survival_analysis.tsv',header = T)
rownames(survival)=survival$genes
survival$logHR=log2(survival$Hazard_ratio)
survival=survival[survival$pvalue<0.05,]
survival=survival[!survival$genes%in%overlap_genes,]
stats=survival$logHR
names(stats)=survival$genes
selected_genes=Data_df$core_enrichment[Data_df$ID%in%selected_pathways]
selected_genes=paste(selected_genes,collapse = '/')
selected_genes=unlist(strsplit(selected_genes,'\\/'))
selected_genes=selected_genes[selected_genes%in%names(stats)]
sig=c(selected_genes,selected_pathways)
p2 <- cnetplot(Data,,foldChange = stats,
               showCategory = Data_df$ID,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

p2$data=p2$data[p2$data$label%in%sig,]
p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V1%in%selected_pathways&p2$layers[[1]]$data$V2%in%selected_genes,]

pdf('Manuscript_Figure/New_Figure_3b.Endothelial.Cells.GSEA_cnet.pdf',width = 10,height = 10)
p2
dev.off()




celltype=c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')
Results=list()
for (i in celltype) {
  temp=readRDS(paste0('Results/Survival_Analysis/LUAD.',i,'_survival_analysis.filtered.GO.GSEA.enrichment.rds'))
  temp=data.frame(temp)
  temp$Celltype=i
  Results[[i]]=temp
  rm(i,temp)
}
Results=do.call(rbind,Results)
library(reshape2)
Results_matrix=dcast(Results,ID~Celltype,value.var = 'NES')
rownames(Results_matrix)=Results_matrix$ID
Results_matrix$ID=NULL

Results_matrix=as.matrix(Results_matrix)
Results_matrix[is.na(Results_matrix)]=0


fviz_nbclust((Results_matrix),FUNcluster = hcut,method = 'silhouette',k.max = 80)
clustering=hcut(Results_matrix,k = 29)
clustering_results=data.frame(cluster=clustering$cluster,pathways=names(clustering$cluster),row.names = names(clustering$cluster))
write.table(clustering_results,'Manuscript_Figure/New_figure_3c_GSEA_overall.tsv',quote = F,sep = '\t'
)

max=max(abs(as.numeric(Results_matrix)))
min=max*(-1)
my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
pdf('Manuscript_Figure/New_figure_3c_GSEA_overall.pdf')
pheatmap(Results_matrix[rownames(clustering_results)[order(clustering_results$cluster)],],
         show_rownames = F,cluster_rows = F,
         annotation_row = data.frame(row.names = rownames(clustering_results),
                                     cluster=factor(clustering_results$cluster)),breaks = breaks,color = my_colors)
dev.off()




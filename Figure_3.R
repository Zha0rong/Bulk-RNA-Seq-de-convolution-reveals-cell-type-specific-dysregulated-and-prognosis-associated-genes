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

####New_Figure_3####
results=list()

co_up=list()
co_down=list()
for (i in c('Cancer.Cells','Macrophages','Fibroblasts','Endothelial.Cells')) {
  
  #dge=read.table(paste0('Results/Differential_Expression_filtered/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'),header = T)
  #rownames(dge)=dge$genes
  #dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
  survival=read.table(paste0('Results/Survival_Analysis_filtered/LUAD.',i,'_survival_analysis.filtered.tsv'),header = T)
  rownames(survival)=survival$genes
  survival=survival[survival$padj<0.05,]
  survival$logHR=log2(survival$Hazard_ratio)
  #genes=intersect(rownames(dge),rownames(survival))
  #dge=dge[genes,]
  #survival=survival[genes,]
  #dge=cbind(dge,survival)
  #dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
  #dge$Celltype=i
  survival$Celltype=i
  co_up[[i]]=survival$genes[survival$Hazard_ratio>1]
  co_down[[i]]=survival$genes[survival$Hazard_ratio<1]
  
  results[[i]]=survival
}

results=do.call(rbind,results)
co_up=Reduce(intersect,co_up)
co_down=Reduce(intersect,co_down)

#lfc_heatmap=dcast(results,genes~Celltype,value.var = 'log2FoldChange')
#rownames(lfc_heatmap)=lfc_heatmap$genes
#lfc_heatmap$genes=NULL
#lfc_heatmap[is.na(lfc_heatmap)]=0
#lfc_heatmap=as.matrix(lfc_heatmap)



lfc_heatmap=dcast(results,genes~Celltype,value.var = 'logHR')
rownames(lfc_heatmap)=lfc_heatmap$genes
lfc_heatmap$genes=NULL
lfc_heatmap[is.na(lfc_heatmap)]=0
lfc_heatmap=as.matrix(lfc_heatmap)

library(reshape2)
max=max(abs(as.numeric(as.matrix(lfc_heatmap))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)
map=pheatmap::pheatmap((lfc_heatmap),color = my_colors,breaks = breaks,show_colnames = T,show_rownames = T)
source('~/Partners HealthCare Dropbox/Zhaorong Li/Utilities/useful.function.R')
pdf('Manuscript_Figure/New_Figure_3a.hr.pdf')
add.flag(map,c(co_up),1.0)

dev.off()


####Cox Figure####

root='LUAD.BayesPrism'
cancer='LUAD'
celltype='Cancer.Cells'
for (celltype in c('Cancer.Cells','Macrophages','Fibroblasts','Endothelial.Cells')) {
expression=paste0('Results/',root,'/',cancer,'.',celltype,'.expression.full.rds')
coldata=paste0('Results/',root,'/',cancer,'.','coldata.full.rds')
print(file.exists(expression))
expression=readRDS(expression)
coldata=readRDS(coldata)
expression=round(expression)
expression=expression[,colSums(expression)>=10000]
theta=read.table(paste0('Results/',root,'/',cancer,'.Cell.fraction.full.tsv'),header = T,row.names = 1,sep = '\t')

fun=function(x) {return(sum(x>10)>=0.25*length(x))}
genes=apply(expression,1,fun)
expression=expression[genes,]
usable=intersect(colnames(expression),rownames(theta)[theta[,celltype]>0.05])
#if (length(usable)>=50) {
  
  coldata=coldata[usable,]
  coldata$days_to_death=as.numeric(coldata$days_to_death)
  coldata$vital_status=ifelse(coldata$vital_status=='Dead',
                              1,
                              0)
  coldata=coldata[!(is.na(coldata$days_to_death)&is.na(coldata$days_to_last_follow_up)),]
  
  for (i in 1:nrow(coldata)) {
    if (is.na(coldata$days_to_death[i])) {
      if (!is.na(coldata$days_to_last_follow_up[i])) {
        coldata$days_to_death[i]=coldata$days_to_last_follow_up[i]
      }
    }
  }
  
  coldata=coldata[!is.na(coldata$days_to_death),]
  coldata$days_to_death=coldata$days_to_death/30
  coldata$time=coldata$days_to_death
  coldata$status = coldata$vital_status
  #coldata=coldata[coldata$time<120,]
  
  
  deseq_norm=DESeqDataSetFromMatrix(expression[,rownames(coldata)],colData = coldata,design = ~sample)
  deseq_norm <- estimateSizeFactors(deseq_norm)
  deseq_norm=counts(deseq_norm,normalized=T)
  
  expression=deseq_norm[,rownames(coldata)]
  library(corto)
  signature=ssgsea(expression,list(co_up=co_up),scale = T)
  coldata$signature_score=as.numeric(signature)
  coldata$signature_group=ifelse(coldata$signature_score>median(coldata$signature_score),
                                 'High',
                                 'Low')
  fit <- survfit(Surv(time, status) ~ signature_group, data = coldata)
  pdf(paste0('Manuscript_Figure/New_Figure_3b_',celltype,'_KM.pdf'))
  (ggsurvplot(
    fit, 
    data = coldata, 
    size = 1,                 # change line size
    palette = 
      c("darkred", "darkblue"),# custom color palettes
    conf.int = TRUE,          # Add confidence interval
    pval = TRUE,              # Add p-value
    risk.table = F,        # Add risk table
    risk.table.col = "strata",# Risk table color by groups
    legend.labs = 
      c("Low", "High"),    # Change legend labels
    risk.table.height = 0.25, # Useful to change when you have multiple groups
    ggtheme = theme(axis.line = element_line(colour = 'black'),
                    rect = element_blank(),
                    panel.grid = element_line(colour = 'grey',linetype = 'dashed'),panel.border = element_rect(fill = NA,colour = 'black'))      # Change ggplot2 theme
  ,xlim = c(0, 250)))
  dev.off()
#}

}

####Universal Enrichment####


hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)
hs_immune_df$term=gsub('_',' ',hs_immune_df$term)
all.genes=c()
for (i in c('Cancer.Cells','Macrophages','Fibroblasts','Endothelial.Cells')) {
  
  #dge=read.table(paste0('Results/Differential_Expression_filtered/LUAD.',i,'.Tumor.vs.Normal.Paired.full.shrunk.tsv'),header = T)
  #rownames(dge)=dge$genes
  #dge=dge[dge$padj<0.05&abs(dge$log2FoldChange)>1,]
  survival=read.table(paste0('Results/Survival_Analysis_filtered/LUAD.',i,'_survival_analysis.filtered.tsv'),header = T)
  rownames(survival)=survival$genes

  #genes=intersect(rownames(dge),rownames(survival))
  #dge=dge[genes,]
  #survival=survival[genes,]
  #dge=cbind(dge,survival)
  #dge=dge[sign(dge$log2FoldChange)==sign(dge$logHR),]
  #dge$Celltype=i
  all.genes=c(all.genes,survival$genes)
}
all.genes=unique(all.genes)


co_up_enrichment=enricher(co_up,pvalueCutoff = 0.05,universe = all.genes,minGSSize = 50,maxGSSize = 300,TERM2GENE = hs_immune_df)
co_up_enrichment=pairwise_termsim(co_up_enrichment,showCategory = nrow(co_up_enrichment))

stats=rowMeans(lfc_heatmap[co_up,])


p2 <- cnetplot(co_up_enrichment,
               showCategory = co_up_enrichment@result$ID,foldChange = stats,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = '#8F4B28')

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

pdf('Manuscript_Figure/New_Figure_3c_Univer_enrichment.pdf',width = 10,height = 10)
p2
dev.off()



####Heatmap####

files=list.files('Results/Survival_Analysis_filtered/',pattern = 'LUAD.*_survival_analysis.filtered.GO.GSEA.enrichment.rds')
All_GSEA=list()
for (file in files) {
  temp=readRDS(paste0('Results/Survival_Analysis_filtered//',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.25,]
  
  disease=gsub(paste0('_survival_analysis.filtered.GO.GSEA.enrichment.rds'),'',file)
  disease=gsub(paste0('LUAD.'),'',disease)
  temp$Celltype=disease
  All_GSEA[[file]]=temp
}
All_GSEA=do.call(rbind,All_GSEA)
All_GSEA_matrix=reshape2::dcast(All_GSEA,ID~Celltype,value.var = 'NES')
rownames(All_GSEA_matrix)=All_GSEA_matrix$ID
All_GSEA_matrix$ID=NULL
All_GSEA_matrix[is.na(All_GSEA_matrix)]=0



fviz_nbclust((All_GSEA_matrix),FUNcluster = hcut,method = 'silhouette',k.max = 50)

LUAD_pathway_clustering=cutree(hcut((All_GSEA_matrix)),35)
LUAD_pathway_clustering=data.frame(cluster=LUAD_pathway_clustering,
                                   row.names = names(LUAD_pathway_clustering))
LUAD_pathway_clustering$cluster=factor(LUAD_pathway_clustering$cluster)


max=max(abs(as.numeric(as.matrix(All_GSEA_matrix))))
min=(-1)*max
library(circlize)
library(scales)

my_colors <- colorRampPalette(c('#003153', "white", "#8F4B28"))(100) # 100 data colors
breaks=seq(min,max,(max-min)/100)




pdf('Manuscript_Figure/New_Figure_3d_GSEA.pheatmap.pdf')
pheatmap::pheatmap(((All_GSEA_matrix)[rownames(LUAD_pathway_clustering)[order(LUAD_pathway_clustering$cluster,decreasing = T)],
                                               c('Cancer.Cells','Fibroblasts','Endothelial.Cells','Macrophages')]),
                   cluster_rows = F,cluster_cols = T,annotation_row = LUAD_pathway_clustering,
                   show_rownames = F,breaks = breaks,color = my_colors
)
dev.off()

write.table(LUAD_pathway_clustering,
            'Manuscript_Figure/New_Figure_3d_GSEA.pheatmap.tsv',quote = F,sep = '\t')

####CancerCellNet####
files=list.files('Results/Survival_Analysis_filtered/',pattern = 'LUAD.*_survival_analysis.filtered.GO.GSEA.enrichment.rds')
files=files[!grepl('Cancer.Cells',files)]
co_up=c()
co_down=c()

for (file in files) {
  temp=readRDS(paste0('Results/Survival_Analysis_filtered//',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.25,]
  co_up[[file]]=temp$ID[temp$NES>0]
  co_down[[file]]=temp$ID[temp$NES<0]
  #co_up=c(co_up,temp$ID[temp$NES>0])
  #co_down=c(co_down,temp$ID[temp$NES<0])
  
}
co_up=Reduce(intersect,co_up)
co_down=Reduce(intersect,co_down)

test=readRDS('Results/Survival_Analysis_filtered/LUAD.Cancer.Cells_survival_analysis.filtered.GO.GSEA.enrichment.rds')
test_df=data.frame(test)
test_df=test_df[!test_df$ID%in%c(co_up,co_down),]
test_df=test_df[test_df$p.adjust<0.25,]

p=emapplot(test,showCategory=(test_df$ID),node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p,resolution = 1.0)




a=readRDS('Results/Survival_Analysis_filtered/LUAD.Cancer.Cells_survival_analysis.filtered.GO.GSEA.enrichment.rds')
options(ggrepel.max.overlaps=10e20)

results=read.table('Results/Survival_Analysis_filtered/LUAD.Cancer.Cells_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)#/(results$basemeans)*(-log10(results$padj))
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c('35','45')],
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,clustering$pathway[clustering$cluster%in%c('35','45')])
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

pdf("Manuscript_Figure/New_Figure_3e_Cancer_Network_up.pdf")
p2
dev.off()


a=readRDS('Results/Survival_Analysis_filtered/LUAD.Cancer.Cells_survival_analysis.filtered.GO.GSEA.enrichment.rds')
options(max.overlaps=10e20)

results=read.table('Results/Survival_Analysis_filtered/LUAD.Cancer.Cells_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)#/(results$basemeans)*(-log10(results$padj))
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c('24')],
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,clustering$pathway[clustering$cluster%in%c('24')])
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

pdf("Manuscript_Figure/New_Figure_3e_Cancer_Network_down.pdf")
p2
dev.off()







####FibroblastsNet####
files=list.files('Results/Survival_Analysis_filtered/',pattern = 'LUAD.*_survival_analysis.filtered.GO.GSEA.enrichment.rds')
files=files[!grepl('Fibroblasts',files)]
co_up=list()
co_down=list()

for (file in files) {
  temp=readRDS(paste0('Results/Survival_Analysis_filtered//',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.25,]
  co_up[[file]]=temp$ID[temp$NES>0]
  co_down[[file]]=temp$ID[temp$NES<0]
  
}
co_up=unlist(co_up)#Reduce(intersect,co_up)
co_down=unlist(co_down)#Reduce(intersect,co_down)

test=readRDS('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.GO.GSEA.enrichment.rds')
test_df=data.frame(test)
test_df=test_df[!test_df$ID%in%c(co_up,co_down),]


p=emapplot(test,showCategory=(test_df$ID),node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p,resolution = 1.0)




a=readRDS('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.GO.GSEA.enrichment.rds')

results=read.table('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c("1",'3','4')]
               ,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,
      clustering$pathway[clustering$cluster%in%c("1",'3','4')]
      )
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

options(max.overlaps=10e10)
pdf("Manuscript_Figure/New_Figure_3e_Fibroblasts_Network_down_1.pdf")
p2
dev.off()




a=readRDS('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.GO.GSEA.enrichment.rds')

results=read.table('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c("7")]
               ,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,
      clustering$pathway[clustering$cluster%in%c("7")]
)
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

options(max.overlaps=10e10)
pdf("Manuscript_Figure/New_Figure_3e_Fibroblasts_Network_down_2.pdf")
p2
dev.off()





a=readRDS('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.GO.GSEA.enrichment.rds')

results=read.table('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c("7")]
               ,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,
      clustering$pathway[clustering$cluster%in%c("7")]
)
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

options(max.overlaps=10e10)
pdf("Manuscript_Figure/New_Figure_3e_Fibroblasts_Network_down_2.pdf")
p2
dev.off()





a=readRDS('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.GO.GSEA.enrichment.rds')

results=read.table('Results/Survival_Analysis_filtered/LUAD.Fibroblasts_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c("5")]
               ,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,
      clustering$pathway[clustering$cluster%in%c("5")]
)
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

options(max.overlaps=10e10)
pdf("Manuscript_Figure/New_Figure_3e_Fibroblasts_Network_up_1.pdf")
p2
dev.off()




####MacrophagesNet####
files=list.files('Results/Survival_Analysis_filtered/',pattern = 'LUAD.*_survival_analysis.filtered.GO.GSEA.enrichment.rds')
files=files[!grepl('Macrophages',files)]
co_up=list()
co_down=list()

for (file in files) {
  temp=readRDS(paste0('Results/Survival_Analysis_filtered//',file))
  temp=data.frame(temp)
  temp=temp[temp$p.adjust<0.25,]
  co_up[[file]]=temp$ID[temp$NES>0]
  co_down[[file]]=temp$ID[temp$NES<0]
  
}
co_up=unlist(co_up)#Reduce(intersect,co_up)
co_down=unlist(co_down)#Reduce(intersect,co_down)

test=readRDS('Results/Survival_Analysis_filtered/LUAD.Macrophages_survival_analysis.filtered.GO.GSEA.enrichment.rds')
test_df=data.frame(test)
test_df=test_df[!test_df$ID%in%c(co_up,co_down),]


p=emapplot(test,showCategory=(test_df$ID),node_label='category',color='NES')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")
clustering=pathwayclustering(p,resolution = 1.0)





a=readRDS('Results/Survival_Analysis_filtered/LUAD.Macrophages_survival_analysis.filtered.GO.GSEA.enrichment.rds')

results=read.table('Results/Survival_Analysis_filtered/LUAD.Macrophages_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c('1')]
               ,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,
      clustering$pathway[clustering$cluster%in%c('1')]
)
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

options(max.overlaps=10e10)
pdf('Manuscript_Figure/New_Figure_3e_Macrophages_Network_up_1.pdf')
p2
dev.off()



a=readRDS('Results/Survival_Analysis_filtered/LUAD.Macrophages_survival_analysis.filtered.GO.GSEA.enrichment.rds')

results=read.table('Results/Survival_Analysis_filtered/LUAD.Macrophages_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c("6")]
               ,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,
      clustering$pathway[clustering$cluster%in%c("6")]
)
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

options(max.overlaps=10e10)
pdf('Manuscript_Figure/New_Figure_3e_Macrophages_Network_up_2.pdf')
p2
dev.off()






a=readRDS('Results/Survival_Analysis_filtered/LUAD.Macrophages_survival_analysis.filtered.GO.GSEA.enrichment.rds')

results=read.table('Results/Survival_Analysis_filtered/LUAD.Macrophages_survival_analysis.filtered.tsv',header = T,row.names = 1,sep = '\t')
stats=log2(results$Hazard_ratio)
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]
p2 <- cnetplot(a,foldChange = stats,
               showCategory = clustering$pathway[clustering$cluster%in%c("5")]
               ,
               node_label = 'all')+scale_color_gradient2(low = '#003153',mid = 'white',high = "#8F4B28")

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$pvalue<0.05]
sig=c(sig,
      clustering$pathway[clustering$cluster%in%c("5")]
)
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

options(max.overlaps=10e10)
pdf('Manuscript_Figure/New_Figure_3e_Macrophages_Network_down_1.pdf')
p2
dev.off()






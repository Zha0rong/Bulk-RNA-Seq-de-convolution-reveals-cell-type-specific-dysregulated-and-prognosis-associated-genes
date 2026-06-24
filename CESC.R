####Metadata####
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
library(WGCNA)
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
library(Seurat)
data=readRDS('Data/TCGA-CESC.rds')
counts=assays(data)$unstranded
rowdata=data.frame(rowData(data))
rowdata=data.frame(symbol=rowdata$gene_name,row.names = rownames(rowdata),genetype=rowdata$gene_type)

counts=cbind(rowdata,counts)
counts$genetype=NULL

counts=aggregate(.~symbol,counts,sum)

rownames(counts)=counts$symbol

counts$symbol=NULL

coldata=data.frame(colData(data))
coldata=coldata[coldata$sample_type=='Primary Tumor',]
#coldata=coldata[grepl('adenocarcinoma',coldata$primary_diagnosis,ignore.case = T),]

rowdata=data.frame(rowData(data))


bk.dat=t(as.matrix(counts))
bk.dat=bk.dat[rownames(coldata),]
fun=function(x) {
  return(sum(x!=0)/length(x)>=0.25)
}
genes=apply(bk.dat,2,fun)
bk.dat=bk.dat[,genes]
dir.create('Results/CESC.InstaPrism')
saveRDS(bk.dat,'Results/CESC.InstaPrism/Expression.rds')
saveRDS(coldata,'Results/CESC.InstaPrism/coldata.rds')
bk.dat=readRDS('Results/CESC.InstaPrism/Expression.rds')
coldata=readRDS('Results/CESC.InstaPrism/coldata.rds')



library(Seurat)
sc.data=readRDS(paste0('Single.Cell.Data/CESC/CESC.1.rds'))
sc.data=UpdateSeuratObject(sc.data)
sc.data=subset(sc.data,cells=rownames(sc.data@meta.data)[!sc.data@meta.data$Celltype%in%c('Mixture','Cycling Cells')])
sc.data$Celltype=as.character(sc.data$Celltype)
library(BayesPrism)

cell.type.labels=sc.data$Celltype
cell.state.labels=cell.type.labels

sc.dat.filtered.pc=t(as.matrix(sc.data@assays$RNA$counts))




fun=function(x) {
  return(sum(x!=0)/length(x)>0)
}

genes=c()

for (i in unique(sc.data$Celltype)) {
  temp=subset(sc.data,subset=Celltype==i)
  temp=t(as.matrix(temp@assays$RNA$counts))
  gene=apply(temp,2,fun)
  gene=names(gene)[gene]
  genes=c(genes,gene)
  rm(i,temp,gene)
}
genes=unique(genes)

sc.dat.filtered.pc=sc.dat.filtered.pc[,genes]

bk.dat=bk.dat[,colSums(bk.dat)>0]
sc.dat.filtered.pc=sc.dat.filtered.pc[rowSums(sc.dat.filtered.pc)>0,]
sc.dat.filtered.pc=sc.dat.filtered.pc[,colSums(sc.dat.filtered.pc)>0]

genes=intersect(colnames(bk.dat),colnames(sc.dat.filtered.pc))
print(length(genes))



refPhi_obj=refPrepare(t(sc.dat.filtered.pc)[genes,],cell.type.labels = cell.type.labels,cell.state.labels = cell.state.labels)

Prism_Results = InstaPrism(bulk_Expr = t(bk.dat[,genes]),refPhi_cs = refPhi_obj,n.core = 6,n.iter = 10000)



theta = t(Prism_Results@Post.ini.ct@theta)

saveRDS(Prism_Results,paste0('Results/CESC.InstaPrism/','/Prism.rds'))
write.table(theta,paste0('Results/CESC.InstaPrism/','/CESC.Cell.fraction.tsv'),
            quote = F,sep = '\t')
Z = get_Z_array(Prism_Results)
for (j in unique(cell.type.labels)[!unique(cell.type.labels)%in%c('Cycling Cells',
                                                                  'Mixture','Unknown')]) {
  Z.tumor = t(Z[,,j])
  saveRDS(Z.tumor,paste0('Results/CESC.InstaPrism/','/CESC.',gsub(' ','.',j),'.expression.rds'))
}


theta=read.table(paste0('Results/CESC.InstaPrism','/CESC.Cell.fraction.tsv'),header = T,row.names = 1,sep = '\t')
theta=reshape::melt(as.matrix(theta))
colnames(theta)=c('Sample','Celltype','Proportion')
theta$Sample=as.character(theta$Sample)
temp=theta[theta$Celltype=='Cancer.Cells',]
theta$Sample=factor(theta$Sample,levels = temp$Sample[order(temp$Proportion)])
theta$Celltype=relevel(theta$Celltype,ref = 'Cancer.Cells')
pdf('Results/CESC.InstaPrism/Fraction.pdf')
ggplot(theta,aes(x=Proportion,y=Sample,fill=Celltype))+geom_bar(stat = 'identity',position = 'fill')+theme(axis.text.y = element_blank())
dev.off()

theta=read.table(paste0('Results/CESC.InstaPrism','/CESC.Cell.fraction.tsv'),header = T,row.names = 1,sep = '\t')
theta=as.matrix(theta)
colnames(theta)[colMedians(theta)>0.05]

for (celltype in  c(#'Cancer.Cells',
                    'Fibroblasts','Macrophages','Endothelial.Cells')) {
  print(celltype)
  coldata=readRDS('Results/CESC.InstaPrism//coldata.rds')
  Normalized=readRDS(paste0('Results/CESC.InstaPrism//CESC.',celltype,'.expression.rds'))
  theta=read.table(paste0('Results/CESC.InstaPrism/','/CESC.Cell.fraction.tsv'),header = T,row.names = 1,sep = '\t')
  usable=rownames(theta)[theta[,celltype]>=ifelse(celltype%in%c('Cancer.Cells'),0.25,0.05)]
  Normalized=(as.matrix(round(Normalized)))
  #Normalized=Normalized[rowsums(Normalized)!=0,]
  Normalized=Normalized[,usable]
  library(DESeq2)
  Normalized=edgeR::cpm(Normalized)
  fun=function(x) {
    return(sum(x>=1)/length(x)>=0.25)
  }
  genes=apply(Normalized,1,fun)
  Normalized=Normalized[genes,]
  Normalized=log(Normalized+1)
  Matrix=t(standardise(t(Normalized),scale = T,center = T))
  rownames(Matrix)=rownames(Normalized)
  colnames(Matrix)=colnames(Normalized)
  Results=ICARus_complete(Matrix,measure = 'standard_deviation',
                          iteration = 100,
                          numberofcores = 8,
                          numbers_of_parameter_for_reproducibility_test = 10,
                          distance_measure = 'euclidean',
                          clustering_algorithm = 'Hierarchical',
                          quality.index.threshold = 0.75,tolerance = 1e-4,max.iteration = 1000)
  saveRDS(Results,paste0('Results/CESC.InstaPrism/CESC.',celltype,'.ICA_fast_filtered.rds'))
}





Results=readRDS('Results/CESC.InstaPrism/CESC.Macrophages.ICA_fast.rds')#ICARus::ICARus_ultrafast(Matrix,numberofcores = 8,numbers_of_parameter_for_reproducibility_test = 10,max.iteration = 10000,tolerance = 1e-10)

coldata=readRDS('Results/CESC.InstaPrism/coldata.rds')


Clustered.Affiliation.matrix=Results$Reproducible_Affiliation_Matrix
Clustered.Signature.matrix=Results$Reproducible_Signature_Matrix

if ("Reproducible_Affiliation_Matrix"%in%names(Results)) {
  Clustered.Affiliation.matrix=Results$Reproducible_Affiliation_Matrix
  Clustered.Signature.matrix=Results$Reproducible_Signature_Matrix
}

if ("Clustered.Affiliation.matrix"%in%names(Results)) {
  usable.signature=Results$Cluster.Quality$ClusterNumber[Results$Cluster.Quality$QualityIndex>0.9&Results$Cluster.Quality$SignatureNumber==100]
  usable.signature=paste0('signature.',usable.signature)
  Clustered.Affiliation.matrix=Results$Clustered.Affiliation.matrix[,usable.signature[usable.signature%in%colnames(Results$Clustered.Affiliation.matrix)]]
  Clustered.Signature.matrix=Results$Clustered.Signature.matrix[,usable.signature[usable.signature%in%colnames(Results$Clustered.Affiliation.matrix)]]
  
}


survival.analysis=cbind(coldata[rownames(Clustered.Affiliation.matrix),],(Clustered.Affiliation.matrix))

survival.analysis$days_to_death=as.numeric(survival.analysis$days_to_death)
survival.analysis=survival.analysis[!is.na(survival.analysis$vital_status),]

survival.analysis$vital_status=ifelse(survival.analysis$vital_status=='Dead',
                                      1,
                                      0)
for (i in 1:nrow(survival.analysis)) {
  if (is.na(survival.analysis$days_to_death[i])) {
    if (!is.na(survival.analysis$days_to_last_follow_up[i])) {
      survival.analysis$days_to_death[i]=survival.analysis$days_to_last_follow_up[i]
    }
  }
}

survival.analysis.results=data.frame(signatures=unique(colnames((Clustered.Affiliation.matrix))))
survival.analysis.results$Regressed.pvalue=-1
survival.analysis.results$Direct.pvalue=-1
survival.analysis.results$HR=1



for (i in 1:nrow(survival.analysis.results)) {
  temp=survival.analysis[,c(survival.analysis.results$signatures[i],'days_to_death','vital_status','race','age_at_diagnosis','gender','tissue_or_organ_of_origin','primary_diagnosis')]
  colnames(temp)[1]='Signature'
  temp$Signature=ifelse(temp$Signature>=quantile(temp$Signature,0.5),
                        'Upper',
                        'Lower')
  temp[temp=='not reported']=NA
  if (length(unique(temp$gender))==1) {
    full=(coxph(Surv(days_to_death/30, vital_status) ~ Signature+as.factor(race)+as.numeric(age_at_diagnosis)+as.factor(primary_diagnosis),data=temp))#+race+age_at_index,data=temp))
    reduced=(coxph(Surv(days_to_death/30, vital_status) ~ as.factor(race)+as.numeric(age_at_diagnosis)+as.factor(primary_diagnosis),data=temp))#race+age_at_index,data=temp))
    
  } else {
    full=(coxph(Surv(days_to_death/30, vital_status) ~ Signature+as.factor(race)+as.numeric(age_at_diagnosis)+as.factor(gender)+as.factor(primary_diagnosis),data=temp))#+race+age_at_index,data=temp))
    reduced=(coxph(Surv(days_to_death/30, vital_status) ~ as.factor(race)+as.numeric(age_at_diagnosis)+as.factor(gender)+as.factor(primary_diagnosis),data=temp))#race+age_at_index,data=temp))
    
  }
  survival.analysis.results$Regressed.pvalue[i]=anova(full,reduced)[[4]][2]
  full=(survdiff(Surv(days_to_death/30, vital_status) ~ Signature,data=temp))#+race+age_at_index,data=temp))
  #reduced=(survfit(Surv(days_to_death/365, vital_status) ~ 1,data=temp))#race+age_at_index,data=temp))
  #survival.analysis.results$Direct.pvalue[i]=anova(full,reduced)[[4]][2]
  survival.analysis.results$Direct.pvalue[i]=full$pvalue
  
  cox=coxph(Surv(days_to_death/30, vital_status) ~ Signature,data=temp)
  
  survival.analysis.results$Direct.pvalue[i]=full$pvalue
  survival.analysis.results$HR[i]=exp(cox$coefficients)
  
  
  rm(i,temp,full,reduced)
  
}
survival.analysis.results$regress.fdr=p.adjust(survival.analysis.results$Regressed.pvalue,method = 'BH')
survival.analysis.results$direct.fdr=p.adjust(survival.analysis.results$Direct.pvalue,method = 'BH')
temp=survival.analysis.results[survival.analysis.results$Regressed.pvalue<0.05&
                                 survival.analysis.results$Direct.pvalue<0.05,]







library(ggfortify)
for (i in 1:nrow(survival.analysis.results[survival.analysis.results$Regressed.pvalue<0.05&
                                           survival.analysis.results$Direct.pvalue<0.05,])) {
  sig=survival.analysis.results[survival.analysis.results$Regressed.pvalue<0.05&
                                  survival.analysis.results$Direct.pvalue<0.05,]$signatures[i]
  plot=survival.analysis[,c(sig,'days_to_death','vital_status','race')]
  colnames(plot)[1]='Signature'
  plot$Signature=ifelse(plot$Signature>median(plot$Signature),
                        'Upper',
                        'Lower')
  plot$Signature=factor( plot$Signature,levels=c('Upper','Lower'))
  pdf(paste0('Results/CESC.InstaPrism//CESC.',celltype,'.',sig,'.survival.plot.pdf'))
  plot(autoplot(survfit(Surv(days_to_death/30, vital_status) ~ Signature,data=plot)))
  dev.off()
  rm(sig,plot,i)
}




Geneset=gmtPathways('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt')
signature=Clustered.Signature.matrix[,'signature.1']*(1)
names(signature)=rownames(Clustered.Signature.matrix)
signature=signature[order(signature,decreasing = T)]

signature=fgseaMultilevel(Geneset,signature,minSize = 20,maxSize = 500,eps = 0)
signature=signature[signature$padj<0.05,]
signature$pathway=gsub('^REACTOME_','',signature$pathway)
signature$pathway=gsub('^GOBP_','',signature$pathway)
signature$pathway=gsub('^HALLMARK_','',signature$pathway)
signature$pathway=gsub('_',' ',signature$pathway)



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
####MetaData####
LUAD=readRDS('Data/TCGA-LUAD.rds')
LUAD.counts=assays(LUAD)$unstranded
rowdata=data.frame(rowData(LUAD))
rowdata=data.frame(symbol=rowdata$gene_name,row.names = rownames(rowdata),genetype=rowdata$gene_type)

LUAD.counts=cbind(rowdata,LUAD.counts)
LUAD.counts$genetype=NULL

LUAD.counts=aggregate(.~symbol,LUAD.counts,sum)

rownames(LUAD.counts)=LUAD.counts$symbol

LUAD.counts$symbol=NULL
coldata=data.frame(colData(LUAD))
coldata=coldata[coldata$sample_type=='Primary Tumor',]
#coldata=coldata[coldata$prior_treatment=='No',]
#coldata=coldata[coldata$prior_malignancy=='no',]
#coldata=coldata[coldata$synchronous_malignancy=='No',]

coldata$treatments_summary=''
for (i in 1:nrow(coldata)) {
  if (all(coldata$treatments[i][[1]]$treatment_or_therapy=='no')) {
    coldata$treatments_summary[i]='No Treatment'
  } else {
    coldata$treatments_summary[i]='In Treatment'
    
  }
}

saveRDS(as.matrix(LUAD.counts[,rownames(coldata)]),'Results/NSCLC.BayesPrism/LUAD.Counts.full.rds')
saveRDS(coldata,'Results/NSCLC.BayesPrism/LUAD.coldata.full.rds')








LUSC=readRDS('Data/TCGA-LUSC.rds')
LUSC.counts=assays(LUSC)$unstranded
rowdata=data.frame(rowData(LUSC))
rowdata=data.frame(symbol=rowdata$gene_name,row.names = rownames(rowdata),genetype=rowdata$gene_type)

LUSC.counts=cbind(rowdata,LUSC.counts)
LUSC.counts$genetype=NULL

LUSC.counts=aggregate(.~symbol,LUSC.counts,sum)

rownames(LUSC.counts)=LUSC.counts$symbol

LUSC.counts$symbol=NULL
coldata=data.frame(colData(LUSC))
coldata=coldata[coldata$sample_type=='Primary Tumor',]
#coldata=coldata[coldata$prior_treatment=='No',]
#coldata=coldata[coldata$prior_malignancy=='no',]
#coldata=coldata[coldata$synchronous_malignancy=='No',]

coldata$treatments_summary=''
for (i in 1:nrow(coldata)) {
  if (all(coldata$treatments[i][[1]]$treatment_or_therapy=='no')) {
    coldata$treatments_summary[i]='No Treatment'
  } else {
    coldata$treatments_summary[i]='In Treatment'
    
  }
}

saveRDS(as.matrix(LUSC.counts[,rownames(coldata)]),'Results/NSCLC.BayesPrism/LUSC.Counts.full.rds')
saveRDS(coldata,'Results/NSCLC.BayesPrism/LUSC.coldata.full.rds')

#LUAD.counts=readRDS('Results/NSCLC.BayesPrism/LUAD.Counts.full.rds')
#LUSC.counts=readRDS('Results/NSCLC.BayesPrism/LUSC.Counts.full.rds')

#NSCLC=cbind(LUSC.counts,LUAD.counts)
#LUAD.metadata=readRDS('Results/NSCLC.BayesPrism/LUAD.coldata.full.rds')
#LUAD.metadata$diagnosis='LUAD'
#LUSC.metadata=readRDS('Results/NSCLC.BayesPrism/LUSC.coldata.full.rds')
#LUSC.metadata$diagnosis='LUSC'

#NSCLC.metadata=rbind(LUSC.metadata[,intersect(colnames(LUSC.metadata),colnames(LUAD.metadata))],
#                     LUAD.metadata[,intersect(colnames(LUSC.metadata),colnames(LUAD.metadata))])
#saveRDS(NSCLC,'Results/NSCLC.BayesPrism/NSCLC.Counts.rds')
#saveRDS(NSCLC.metadata,'Results/NSCLC.BayesPrism/NSCLC.coldata.rds')
####LUAD Deconvoluted####
coldata=readRDS('Results/NSCLC.BayesPrism/LUAD.coldata.full.rds')
bk.data=readRDS('Results/NSCLC.BayesPrism/LUAD.Counts.full.rds')
bk.data=bk.data[,rownames(coldata)]
fun=function(x) {
  return(sum(x>=1)/length(x)>=0.1)
}


genes=apply(bk.data,1,fun)
bk.data=bk.data[genes,]

bk.data=t(bk.data)

library(Seurat)
sc.data=readRDS(paste0('Single.Cell.Data/NSCLC/NSCLC.filtered.reference.rds'))
sc.data=UpdateSeuratObject(sc.data)
sc.data=subset(sc.data,subset=Disease=='LUAD')

sc.data$Celltype=ifelse(sc.data$Specific.Celltype%in%c('Natural.Killer.Cells',
                                                       'Dendritic.Cells',
                                                       'Plasmacytoid.Dendritic.Cells'),
                        sc.data$Specific.Celltype,
                        sc.data$Celltype)
sc.data$Celltype=ifelse(grepl('.T.Cells',sc.data$Celltype),
                        'T.Cells',
                        sc.data$Celltype)
sc.data$Celltype=ifelse(grepl('Endothelial.Cells',sc.data$Celltype),
                        'Endothelial.Cells',
                        sc.data$Celltype)


library(InstaPrism)

cell.type.labels=sc.data$Celltype
cell.state.labels=cell.type.labels

sc.dat=t(as.matrix(sc.data@assays$RNA$counts))
library(BayesPrism)
sc.dat.filtered <- cleanup.genes(input=sc.dat,
                                 input.type="count.matrix",
                                 species="hs", 
                                 gene.group=c("other_Rb","chrM","chrX","chrY","Rb","Mrp","act","hb","MALAT1") ,
                                 exp.cells=5)

sc.dat.filtered.pc <-  select.gene.type(sc.dat.filtered,
                                         gene.type = c("protein_coding",'lincRNA'))

bk.data=bk.data[,colSums(bk.data)>0]


genes=intersect(colnames(bk.data),colnames(sc.dat.filtered.pc))
print(length(genes))





library(BayesPrism)
mem.maxVSize(10e10)
myPrism <- new.prism(
  reference=sc.dat.filtered.pc[,genes], 
  mixture=bk.data[,genes],
  input.type="count.matrix", 
  cell.type.labels = cell.type.labels, 
  cell.state.labels = cell.type.labels,
  key="Cancer.Cells",
  outlier.cut=0.01,
  outlier.fraction=0.1
)
library(InstaPrism)
InstaPrism.res.initial = InstaPrism(input_type = 'prism',prismObj = myPrism,n.core = 6,n.iter = 10000)

saveRDS(InstaPrism.res.initial,paste0('Results/NSCLC.BayesPrism/','/LUAD.Prism.full.rds'))

####LUSC Deconvolution####

coldata=readRDS('Results/NSCLC.BayesPrism/LUSC.coldata.full.rds')
bk.data=readRDS('Results/NSCLC.BayesPrism/LUSC.Counts.full.rds')
bk.data=bk.data[,rownames(coldata)]
fun=function(x) {
  return(sum(x>=1)/length(x)>=0.1)
}


genes=apply(bk.data,1,fun)
bk.data=bk.data[genes,]

bk.data=t(bk.data)

library(Seurat)
sc.data=readRDS(paste0('Single.Cell.Data/NSCLC/NSCLC.filtered.reference.rds'))
sc.data=UpdateSeuratObject(sc.data)

sc.data$Celltype=ifelse(sc.data$Specific.Celltype%in%c('Natural.Killer.Cells',
                                                       'Dendritic.Cells',
                                                       'Plasmacytoid.Dendritic.Cells'),
                        sc.data$Specific.Celltype,
                        sc.data$Celltype)
sc.data$Celltype=ifelse(grepl('.T.Cells',sc.data$Celltype),
                        'T.Cells',
                        sc.data$Celltype)
sc.data$Celltype=ifelse(grepl('Endothelial.Cells',sc.data$Celltype),
                        'Endothelial.Cells',
                        sc.data$Celltype)

sc.data=subset(sc.data,subset=Disease=='LUSC')

library(InstaPrism)

cell.type.labels=sc.data$Celltype
cell.state.labels=cell.type.labels#ifelse(sc.data$Celltype%in%c('Cancer.Cells','Macrophages','T.Cells'),
#       paste0(sc.data$Celltype,'.',sc.data$seurat_clusters),
#       sc.data$Celltype)

sc.dat=t(as.matrix(sc.data@assays$RNA$counts))
library(BayesPrism)
sc.dat.filtered <- cleanup.genes(input=sc.dat,
                                 input.type="count.matrix",
                                 species="hs", 
                                 gene.group=c("other_Rb","chrM","chrX","chrY","Rb","Mrp","act","hb","MALAT1") ,
                                 exp.cells=5)

sc.dat.filtered.pc <-  select.gene.type(sc.dat.filtered,
                                        gene.type = c("protein_coding",'lincRNA'))

bk.data=bk.data[,colSums(bk.data)>0]

genes=intersect(colnames(bk.data),colnames(sc.dat.filtered.pc))
print(length(genes))





library(BayesPrism)
mem.maxVSize(10e10)
myPrism <- new.prism(
  reference=sc.dat.filtered.pc[,genes], 
  mixture=bk.data[,genes],
  input.type="count.matrix", 
  cell.type.labels = cell.type.labels, 
  cell.state.labels = cell.type.labels,
  key="Cancer.Cells",
  outlier.cut=0.01,
  outlier.fraction=0.1
)
library(InstaPrism)
InstaPrism.res.initial = InstaPrism(input_type = 'prism',prismObj = myPrism,n.core = 6,n.iter = 10000)

saveRDS(InstaPrism.res.initial,paste0('Results/NSCLC.BayesPrism/','/LUSC.Prism.full.rds'))




####Write Expression####
for (i in c('LUAD','LUSC')) {
  InstaPrism.res.initial=readRDS(paste0('Results/NSCLC.BayesPrism/',i,'.Prism.full.rds'))
  theta = t(InstaPrism.res.initial@Post.ini.ct@theta)

  write.table(theta,
              paste0('Results/NSCLC.BayesPrism/',i,'.Cell.fraction.full.tsv'),quote = F,sep = '\t')
}

for (i in c('LUAD','LUSC')) {
  InstaPrism.res.initial=readRDS(paste0('Results/NSCLC.BayesPrism/',i,'.Prism.full.rds'))
  theta = t(InstaPrism.res.initial@Post.ini.ct@theta)
  Z = get_Z_array(InstaPrism.res.initial)
  cell.type.labels=colnames(theta)
  for (j in unique(cell.type.labels)[!unique(cell.type.labels)%in%c('Cycling Cells',
                                                                    'Mixture','Unknown')]) {
    Z.tumor = t(Z[,,j])
    saveRDS(Z.tumor,paste0('Results/NSCLC.BayesPrism/',i,'.',j,'.expression.full.rds'))
  }
  write.table(theta,
              paste0('Results/NSCLC.BayesPrism/',i,'.Cell.fraction.full.tsv'),quote = F,sep = '\t')
}



theta=read.table(paste0('Results/NSCLC.BayesPrism//','/LUAD.Cell.fraction.full.tsv'),header = T,row.names = 1,sep = '\t')
theta=reshape::melt(as.matrix(theta))
colnames(theta)=c('Sample','Celltype','Proportion')
theta$Sample=as.character(theta$Sample)
temp=theta[theta$Celltype=='Cancer.Cells',]
theta$Sample=factor(theta$Sample,levels = temp$Sample[order(temp$Proportion)])
theta$Celltype=relevel(theta$Celltype,ref = 'Cancer.Cells')
colors=readRDS('Single.Cell.Data/colors.rds')
pdf('Results/NSCLC.BayesPrism/LUAD.Fraction.full.pdf')
ggplot(theta,aes(x=Proportion,y=Sample,fill=Celltype))+
  scale_fill_manual(values = colors)+
  geom_bar(stat = 'identity',position = 'fill')+
  theme(axis.text.y = element_blank(),axis.line = element_line(),
        axis.ticks = element_blank())
dev.off()

theta=read.table(paste0('Results/NSCLC.BayesPrism//','/LUSC.Cell.fraction.full.tsv'),header = T,row.names = 1,sep = '\t')
theta=reshape::melt(as.matrix(theta))
colnames(theta)=c('Sample','Celltype','Proportion')
theta$Sample=as.character(theta$Sample)
temp=theta[theta$Celltype=='Cancer.Cells',]
theta$Sample=factor(theta$Sample,levels = temp$Sample[order(temp$Proportion)])
theta$Celltype=relevel(theta$Celltype,ref = 'Cancer.Cells')
colors=readRDS('Single.Cell.Data/colors.rds')
pdf('Results/NSCLC.BayesPrism/LUSC.Fraction.full.pdf')
ggplot(theta,aes(x=Proportion,y=Sample,fill=Celltype))+
  scale_fill_manual(values = colors)+
  geom_bar(stat = 'identity',position = 'fill')+
  theme(axis.text.y = element_blank(),axis.line = element_line(),
        axis.ticks = element_blank())
dev.off()



####Diff_Test####


####Survival####



for (disease in c('LUAD')) {


for (celltype in c( #'Cancer.Cells',
                    #'Fibroblasts',
                    #'Endothelial.Cells',
                    #'Macrophages'
                    'T.Cells','Dendritic.Cells'
)) {
  print(celltype)
  threshold=list('Macrophages'=0.05,
                 'Endothelial.Cells'=0.05,
                 'Fibroblasts'=0.05,
                 'Cancer.Cells'=0.05
  )
  coldata=readRDS(paste0('Results/NSCLC.BayesPrism/',disease,'.coldata.full.rds'))
  Normalized=readRDS(paste0('Results/NSCLC.BayesPrism/',disease,'.',celltype,'.expression.full.rds'))
  Normalized=round(Normalized)
  theta=read.table(paste0('Results/NSCLC.BayesPrism/','/',disease,'.Cell.fraction.full.tsv'),header = T,row.names = 1,sep = '\t')
  theta=theta[rownames(coldata),]
  
  #usable=rownames(theta)[theta[,celltype]>=threshold[[celltype]]]
  usable=colnames(Normalized)[colSums(Normalized)>10000]
  Normalized=Normalized[,usable]
  print(length(usable))
  CPM=(edgeR::cpm(Normalized))
  
  fun <- function(x) {return(sum(x>=10)/length(x)>=0.1)}
  genes=apply(CPM,1,fun)
  Normalized=Normalized[genes,]
  
  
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
  coldata$days_to_death=coldata$days_to_death/365.25
  coldata$time=coldata$days_to_death
  coldata$status = coldata$vital_status

  
  deseq_norm=DESeqDataSetFromMatrix(Normalized[,rownames(coldata)],colData = coldata,design = ~sample)
  deseq_norm <- estimateSizeFactors(deseq_norm)
  deseq_norm=counts(deseq_norm,normalized=T)
  
  Normalized=deseq_norm[,rownames(coldata)]
  

  

  Normalized=log(Normalized+1)
  results=data.frame(genes=rownames(Normalized))
  results$Hazard_ratio=1
  results$pvalue=1
  for (i in 1:nrow(results)) {
    temp=coldata
    temp=cbind(temp,theta[rownames(temp),])
    temp$ajcc_pathologic_stage=as.numeric(factor(temp$ajcc_pathologic_stage))
    
    temp$Signature=ifelse(Normalized[results$genes[i],]>median(Normalized[results$genes[i],]),
                          'High','Low')
    temp$Expression=Normalized[results$genes[i],]
    temp$Expression=scale(temp$Expression)
    temp$Signature=factor(temp$Signature,c('Low','High'))
    temp$given_fraction=0
    if (celltype!='Cancer.Cells') {
      temp$given_fraction=(temp[,celltype])
      
    }
    #cox=coxph(Surv(time, status) ~ Signature,data=temp)
    cox=coxph(Surv(time, status) ~ Expression + age_at_diagnosis+ajcc_pathologic_stage+Cancer.Cells+given_fraction ,data=temp)
    
    test=summary(cox)
    
    #results$pvalue[i]=test$coefficients['SignatureHigh','Pr(>|z|)']
    results$pvalue[i]=test$coefficients['Expression','Pr(>|z|)']
    #results$Hazard_ratio[i]=exp(cox$coefficients)['SignatureHigh']
    results$Hazard_ratio[i]=exp(cox$coefficients)['Expression']
    
    #print(i)
    rm(temp,cox,full)
  }
  results$padj=p.adjust(results$pvalue,method = 'BH')
  #results=results[results$padj<0.05,]
  write.table(results,
              paste0('Results/NSCLC.BayesPrism/',disease,'.',celltype,'.survival.analysis.results.all.years.categorical.tsv'),
              quote = F,sep = '\t')
  
}
}






for (disease in c('LUAD')) {
    coldata=readRDS(paste0('Results/Overall_Results/',disease,'.coldata.full.rds'))
    Normalized=readRDS(paste0('Results/Overall_Results/',disease,'.','Counts.full.rds'))
    Normalized=round(Normalized)

    CPM=(edgeR::cpm(Normalized))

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
    coldata$days_to_death=coldata$days_to_death/365.25
    coldata$time=coldata$days_to_death
    coldata$status = coldata$vital_status
    coldata$time <- apply(coldata[, c("days_to_death", "days_to_last_follow_up")], 1, max, na.rm = TRUE) / 365.25
    coldata$status <- coldata$vital_status
    coldata$age <- coldata$age_at_diagnosis / 365.25
    
    
    CPM=CPM[,rownames(coldata)]
    
    
    
    fun <- function(x) {return(sum(x>10)/length(x)>=0.1)}
    genes=apply(CPM,1,fun)
    Normalized=Normalized[genes,]
    
    
    deseq_norm=DESeqDataSetFromMatrix(Normalized[,rownames(coldata)],colData = coldata,design = ~sample)
    deseq_norm <- estimateSizeFactors(deseq_norm)
    deseq_norm=counts(deseq_norm,normalized=T)
    
    
    
    Normalized=log(deseq_norm+1)
    results=data.frame(genes=rownames(Normalized))
    results$Hazard_ratio=1
    results$pvalue=1
    for (i in 1:nrow(results)) {
      temp=coldata
      temp$Signature=ifelse(Normalized[results$genes[i],]>median(Normalized[results$genes[i],]),
                            'High','Low')
      temp$Expression=Normalized[results$genes[i],]
      temp$Signature=factor(temp$Signature,c('Low','High'))
      cox=coxph(Surv(time, status) ~ Expression + age_at_diagnosis,data=temp)
      test=summary(cox)
      
      results$pvalue[i]=test$coefficients['Expression','Pr(>|z|)']
      results$Hazard_ratio[i]=exp(cox$coefficients)['Expression']
      print(i)
      rm(temp,cox,full)
    }
    results$padj=p.adjust(results$pvalue,method = 'BH')
    #results.filtered=results[results$padj<0.05,]
    celltype='Convoluted'
    write.table(results,
                paste0('Results/NSCLC.BayesPrism/',disease,'.',celltype,'.survival.analysis.results.all.years.categorical.tsv'),
                quote = F,sep = '\t')
    
  
}







for (disease in c('LUAD')) {
  
  
  for (celltype in c( 'Memory.CD4.T.Cells',
                      'Memory.CD8.T.Cells',
                      'Naive.CD4.T.Cells',
                      'Regulatory.T.Cells',
                      'B.Cells',
  )) {
    print(celltype)
    coldata=readRDS(paste0('Results/NSCLC.BayesPrism/',disease,'.coldata.rds'))
    Normalized=readRDS(paste0('Results/NSCLC.BayesPrism/',disease,'.',celltype,'.expression.rds'))
    Normalized=round(Normalized)
    theta=read.table(paste0('Results/NSCLC.BayesPrism/','/',disease,'.Cell.fraction.tsv'),header = T,row.names = 1,sep = '\t')
    theta=theta[rownames(coldata),]
    
    usable=colnames(Normalized)[colSums(Normalized)>0]
    Normalized=Normalized[,usable]
    CPM=(edgeR::cpm(Normalized))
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
    coldata$days_to_death=coldata$days_to_death/365.25
    coldata$time=coldata$days_to_death
    coldata$status = coldata$vital_status
    
    
    Normalized=CPM[,rownames(coldata)]
    
    
    
    fun <- function(x) {return(sum(x>10)/length(x)>=0.25)}
    genes=apply(Normalized,1,fun)
    Normalized=Normalized[genes,]
    Normalized=log(Normalized+1)
    results=data.frame(genes=rownames(Normalized))
    results$Hazard_ratio=1
    results$pvalue=1
    for (i in 1:nrow(results)) {
      temp=coldata
      temp$Signature=ifelse(Normalized[results$genes[i],]>median(Normalized[results$genes[i],]),
                            'High','Low')
      temp$Expression=Normalized[results$genes[i],]
      temp$Signature=factor(temp$Signature,c('Low','High'))
      cox=coxph(Surv(time, status) ~ Expression + age_at_diagnosis,data=temp)
      test=summary(cox)
      
      results$pvalue[i]=test$coefficients['Expression','Pr(>|z|)']
      results$Hazard_ratio[i]=exp(cox$coefficients)['Expression']
      print(i)
      rm(temp,cox,full)
    }
    results$padj=p.adjust(results$pvalue,method = 'BH')
    #results=results[results$padj<0.05,]
    write.table(results,
                paste0('Results/NSCLC.BayesPrism/',disease,'.',celltype,'.survival.analysis.results.tsv'),
                quote = F,sep = '\t')
    
  }
}




####Survival_Comparison####



LUAD=read.table('Results/NSCLC.BayesPrism/LUAD.Convoluted.survival.analysis.results.tsv',header = T)
LUAD=LUAD[LUAD$pvalue<0.05,]
LUAD$Macrophages=0
LUAD$Cancer.Cells=0
LUAD$Fibroblasts=0
LUAD$Endothelial.Cells=0
rownames(LUAD)=LUAD$genes
for (i in 1:nrow(LUAD)) {
  for (j in c( 'Cancer.Cells',
               'Fibroblasts',
               'Endothelial.Cells',
               'Macrophages'
  )) {
    temp=read.table(paste0('Results/NSCLC.BayesPrism/LUAD','.',j,'.survival.analysis.results.tsv'),header = T)
    temp=temp[temp$pvalue<0.05,]
    if (LUAD$genes[i]%in%temp$genes) {
      if (temp$Hazard_ratio[temp$genes==LUAD$genes[i]]>1) {
        LUAD[i,j]=1
      }
      if (temp$Hazard_ratio[temp$genes==LUAD$genes[i]]<(1)) {
        LUAD[i,j]=-1
      }
    }
  }
  print(i)
}
write.table(LUAD,'Results/NSCLC.BayesPrism/LUAD.Convoluted.survival.analysis.vs.deconvoluted.tsv',quote = F,sep = '\t')





pdf('Results/LUAD.Large.heatmap.up.pdf',height = 60)
temp=read.table('Results/NSCLC.BayesPrism/LUAD.Convoluted.survival.analysis.vs.deconvoluted.tsv',header = T,row.names = 1,sep = '\t')
temp=temp[temp$Hazard_ratio>1,]
pheatmap(temp[rowSums(temp[,c('Macrophages','Cancer.Cells','Endothelial.Cells','Fibroblasts')])!=0,c('Macrophages','Cancer.Cells','Endothelial.Cells','Fibroblasts')])
dev.off()

pdf('Results/LUAD.Large.heatmap.down.pdf',height = 60)
temp=read.table('Results/NSCLC.BayesPrism/LUAD.Convoluted.survival.analysis.vs.deconvoluted.tsv',header = T,row.names = 1,sep = '\t')
temp=temp[temp$Hazard_ratio<1,]
pheatmap(temp[rowSums(temp[,c('Macrophages','Cancer.Cells','Endothelial.Cells','Fibroblasts')])!=0,c('Macrophages','Cancer.Cells','Endothelial.Cells','Fibroblasts')])
dev.off()


LUAD=read.table('Results/Overall_Results/LUAD.Convoluted.survival.analysis.results.within.5.years.tsv',header = T)
LUAD=LUAD[LUAD$padj<0.05,]
Overall=list('Convoluted'=LUAD$genes[LUAD$Hazard_ratio>1])


  for (j in c( 'Cancer.Cells',
               'Fibroblasts',
               'Endothelial.Cells',
               'Macrophages'
  )) {
    temp=read.table(paste0('Results/Overall_Results/LUAD','.',j,'.survival.analysis.results.within.5.years.tsv'),header = T)
    temp=temp[temp$padj<0.05,]
    Overall[[j]]=temp$genes[temp$Hazard_ratio>1]
  }
library(UpSetR)
#overlap=Reduce(intersect,Overall)

test=fromList(Overall)
pdf('Manuscript/Convoluted.survival.analysis.vs.deconvoluted.survival.analysis.up.pdf')
(upset(test,keep.order = F))
dev.off()

convoluted_unique=Overall$Macrophages[!Overall$Macrophages%in%c(Overall$Convoluted,Overall$Fibroblasts,Overall$Cancer.Cells,Overall$Endothelial.Cells)]

library(clusterProfiler)

test=enrichGO(overlap,OrgDb = 'org.Hs.eg.db',keyType = 'SYMBOL',ont = 'BP',pAdjustMethod = 'BH',pvalueCutoff = 0.25,universe = LUAD$genes,qvalueCutoff = 0.25)
test=data.frame(test)

write(overlap,'shared.up.txt')


LUAD=read.table('Results/Overall_Results/LUAD.Convoluted.survival.analysis.results.within.5.years.tsv',header = T)
LUAD=LUAD[LUAD$pvalue<0.05,]
Overall=list('Convoluted'=LUAD$genes[LUAD$Hazard_ratio<1])


for (j in c( 'Cancer.Cells',
             'Fibroblasts',
             'Endothelial.Cells',
             'Macrophages'
)) {
  temp=read.table(paste0('Results/Overall_Results/LUAD','.',j,'.survival.analysis.results.within.5.years.tsv'),header = T)
  temp=temp[temp$pvalue<0.05,]
  Overall[[j]]=temp$genes[temp$Hazard_ratio<1]
}

overlap=Reduce(intersect,Overall)

test=fromList(Overall)
pdf('Manuscript/Convoluted.survival.analysis.vs.deconvoluted.survival.analysis.down.pdf')
upset(test,keep.order = F)
dev.off()


test=enrichGO(overlap,OrgDb = 'org.Hs.eg.db',keyType = 'SYMBOL',ont = 'BP',pAdjustMethod = 'BH',pvalueCutoff = 0.25,universe = LUAD$genes,qvalueCutoff = 0.25)
test=data.frame(test)

overlap=Overall$Convoluted[!Overall$Convoluted%in%c(Overall$Cancer.Cells,Overall$Fibroblasts,Overall$Endothelial.Cells,Overall$Macrophages)]
#overlap=Reduce(intersect,Overall)

fraction=list()

for (j in c( 'Cancer.Cells',
             'Fibroblasts',
             'Endothelial.Cells',
             'Macrophages'
)) {
  temp=readRDS(paste0('Results/NSCLC.BayesPrism/LUAD','.',j,'.expression.rds'))
  temp=edgeR::cpm(temp)
  for (i in (overlap)) {
    frac=0
    
    if (i %in% rownames(temp)) {
      frac=sum(temp[i,]>10)/ncol(temp)
        #frac=median(temp[i,])
    }
    fraction[[paste0(i,j)]]=data.frame(gene=i,celltype=j,fraction=frac)
    
  }
  

  print(j)
}



fraction=do.call(rbind,fraction)
test=reshape2::dcast(fraction,gene~celltype,value.var = 'fraction')
rownames(test)=test$gene
test$gene=NULL
pheatmap((test))
####ICA####

for (celltype in c('Macrophages',
                   'Cancer.Cells',
                   'Endothelial.Cells',
                   'Fibroblasts')) {
  print(celltype)
  threshold=list('Macrophages'=0.05,
                 'Endothelial.Cells'=0.05,
                 'Fibroblasts'=0.05,
                 'B.Cells'=0.05,
                 'Cancer.Cells'=0.05
  )
  
  
  coldata=readRDS('Results/NSCLC.BayesPrism/LUAD.coldata.rds')
  Normalized=readRDS(paste0('Results/NSCLC.BayesPrism/LUAD.',celltype,'.expression.rds'))
  Normalized=round(Normalized)
  theta=read.table(paste0('Results/NSCLC.BayesPrism/LUAD.Cell.fraction.tsv'),header = T,row.names = 1,sep = '\t')
  theta=theta[rownames(coldata),]
  
  usable=rownames(theta)[theta[,celltype]>=threshold[[celltype]]]
  Normalized=(as.matrix(round(Normalized)))
  
  Normalized=Normalized[,usable]
  Normalized=(edgeR::cpm(Normalized))
  
  fun=function(x) {
    return(sum(x>10)/length(x)>=0.25)
  }
  genes=apply(Normalized,1,fun)
  Normalized=Normalized[genes,]
  Normalized=log(Normalized+1)
  
  
  Matrix=t(standardise(t(as.matrix(Normalized)),scale = F,center = T))
  rownames(Matrix)=rownames(Normalized)
  colnames(Matrix)=colnames(Normalized)
  print('Start ICA')
  print(dim(Matrix))
  
  
  
  Results=ICARus_complete(Matrix,scale=F,
                          iteration = 100,
                          numberofcores = 6,
                          numbers_of_parameter_for_reproducibility_test = 10,
                          distance_measure = 'euclidean',
                          clustering_algorithm = 'Hierarchical',
                          quality.index.threshold = 0.75,tolerance = 1e-6,max.iteration = 2000)
  
  saveRDS(Results,paste0('Results/NSCLC.BayesPrism/LUAD.',celltype,'.ICARus.rds'))
  
}

celltype='Macrophages'
print(celltype)
threshold=list('Macrophages'=0.05,
               'Endothelial.Cells'=0.05,
               'Fibroblasts'=0.05,
               'B.Cells'=0.05,
               'Cancer.Cells'=0.05
)
coldata=readRDS('Results/NSCLC.BayesPrism/LUAD.coldata.rds')
Normalized=readRDS(paste0('Results/NSCLC.BayesPrism/LUAD.',celltype,'.expression.rds'))
Normalized=round(Normalized)
theta=read.table(paste0('Results/NSCLC.BayesPrism/LUAD.Cell.fraction.tsv'),header = T,row.names = 1,sep = '\t')
theta=theta[rownames(coldata),]

usable=rownames(theta)[theta[,celltype]>=threshold[[celltype]]]
Normalized=(as.matrix(round(Normalized)))

Normalized=Normalized[,usable]
Normalized=(edgeR::cpm(Normalized))

fun=function(x) {
  return(sum(x>=10)/length(x)>=0.25)
}
genes=apply(Normalized,1,fun)
Normalized=Normalized[genes,]
Normalized=log(Normalized+1)


Matrix=t(standardise(t(Normalized),scale = F,center = T))
rownames(Matrix)=rownames(Normalized)
colnames(Matrix)=colnames(Normalized)
print('Start ICA')
print(dim(Matrix))



Results=ICARus_complete(Matrix,scale=F,
                        iteration = 100,
                        numberofcores = 6,
                        numbers_of_parameter_for_reproducibility_test = 10,
                        distance_measure = 'euclidean',
                        clustering_algorithm = 'Hierarchical',
                        quality.index.threshold = 0.75,tolerance = 1e-4,max.iteration = 200)





Results=readRDS('Results/NSCLC.BayesPrism/LUAD.Fibroblasts.ICARus.rds')
coldata=readRDS('Results/NSCLC.BayesPrism/LUAD.coldata.rds')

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
survival.analysis=survival.analysis[!is.na(survival.analysis$days_to_death),]
survival.analysis=survival.analysis[!is.na(survival.analysis$days_to_death),]
#survival.analysis=survival.analysis[survival.analysis$days_to_death/30<=(12*5),]


survival.analysis.results=data.frame(signatures=unique(colnames((Clustered.Affiliation.matrix))))
survival.analysis.results$Regressed.pvalue=-1
survival.analysis.results$Direct.pvalue=-1
survival.analysis.results$HR=1



for (i in 1:nrow(survival.analysis.results)) {
  temp=survival.analysis[,c(survival.analysis.results$signatures[i],'days_to_death','vital_status','race','age_at_diagnosis','gender','tissue_or_organ_of_origin','primary_diagnosis')]
  colnames(temp)[1]='Signature'
  temp$Expression=temp$Signature
  temp$Expression=scale(temp$Expression)
  temp$Signature=ifelse(temp$Signature>median(temp$Signature),
                        'Upper',
                        'Lower')
  temp[temp=='not reported']=NA
  if (length(unique(temp$gender))==1) {
    full=(coxph(Surv(days_to_death, vital_status) ~ Expression+as.numeric(age_at_diagnosis)+as.factor(tissue_or_organ_of_origin)+as.factor(primary_diagnosis),data=temp))#+race+age_at_index,data=temp))
    reduced=(coxph(Surv(days_to_death, vital_status) ~ as.numeric(age_at_diagnosis)+as.factor(tissue_or_organ_of_origin)+as.factor(primary_diagnosis),data=temp))#race+age_at_index,data=temp))
    
  } else {
    full=(coxph(Surv(days_to_death, vital_status) ~ Expression+as.numeric(age_at_diagnosis)+as.factor(gender)+as.factor(tissue_or_organ_of_origin)+as.factor(primary_diagnosis),data=temp))#+race+age_at_index,data=temp))
    reduced=(coxph(Surv(days_to_death, vital_status) ~ as.numeric(age_at_diagnosis)+as.factor(gender)+as.factor(tissue_or_organ_of_origin)+as.factor(primary_diagnosis),data=temp))#race+age_at_index,data=temp))
    
  }
  survival.analysis.results$Regressed.pvalue[i]=anova(full,reduced)[[4]][2]
  #reduced=(survfit(Surv(days_to_death/365, vital_status) ~ 1,data=temp))#race+age_at_index,data=temp))
  #survival.analysis.results$Direct.pvalue[i]=anova(full,reduced)[[4]][2]

    
  cox=coxph(Surv(days_to_death, vital_status) ~ Expression + age_at_diagnosis,data=temp)
  test=summary(cox)
  

  survival.analysis.results$Direct.pvalue[i]=test$coefficients['Expression','Pr(>|z|)']
  survival.analysis.results$HR[i]=exp(cox$coefficients)['Expression']
  
  
  rm(i,temp,full,reduced)
  
}
survival.analysis.results$regress.fdr=p.adjust(survival.analysis.results$Regressed.pvalue,method = 'BH')
survival.analysis.results$direct.fdr=p.adjust(survival.analysis.results$Direct.pvalue,method = 'BH')
temp=survival.analysis.results[survival.analysis.results$regress.fdr<0.25,]
library(fgsea)
stats=Clustered.Signature.matrix[,'signature.2']

stats=stats[order(stats,decreasing = T)]

pathways=gmtPathways('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt')

gsea.results=fgseaMultilevel(pathways = pathways,stats = stats,eps = 0,nPermSimple = 10000,minSize = 50,maxSize = 150)
gsea.results=gsea.results[gsea.results$padj<0.05,]



sig='signature.2'
plot=survival.analysis[,c(sig,'days_to_death','vital_status','race')]
colnames(plot)[1]='Signature'
plot$Signature=ifelse(plot$Signature>=median(plot$Signature),
                      'Upper',
                      'Lower')
plot$Signature=factor( plot$Signature,levels=c('Upper','Lower'))
plot(autoplot(survfit(Surv(days_to_death/30, vital_status) ~ Signature,data=plot)))









results=read.table('Results/NSCLC.BayesPrism/LUAD.Macrophages.survival.analysis.results.tsv')
library(fgsea)
stats=log(results$Hazard_ratio)
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]

pathways=gmtPathways('~/msigdb/c5.go.bp.v7.5.1.symbols.gmt')

gsea.results=fgseaMultilevel(pathways = pathways,stats = stats,eps = 0,nPermSimple = 10000,minSize = 50)
gsea.results=gsea.results[gsea.results$padj<0.05,]









library(msigdbr)
library(clusterProfiler)
library(enrichplot)
#hs_immune_df=msigdbr(species = "Homo sapiens",
#                     category = "C7",
#                     subcategory = 'IMMUNESIGDB')

#hs_immune_df$gs_name=gsub('GOBP_','',hs_immune_df$gs_name)

#hs_immune_df$gs_name=gsub('_',' ',hs_immune_df$gs_name)

hs_immune_df <- read.gmt('~/msigdb/c5.go.bp.v2025.1.Hs.symbols.gmt') 
hs_immune_df$term=gsub('^WP_','',hs_immune_df$term)
hs_immune_df$term=gsub('^GOBP_','',hs_immune_df$term)

hs_immune_df$term=gsub('_',' ',hs_immune_df$term)



results=read.table('Results/NSCLC.BayesPrism/LUAD.Macrophages.survival.analysis.results.tsv')
library(fgsea)
stats=log(results$Hazard_ratio)*(-log10(results$padj))
names(stats)=results$genes
stats=stats[order(stats,decreasing = T)]


gsea.results=GSEA(stats,TERM2GENE = data.frame(gs_name=hs_immune_df$term,
                                                   symbol=hs_immune_df$gene),eps = 0,pvalueCutoff = 0.25,minGSSize = 50)

gsea.results <- pairwise_termsim(gsea.results,showCategory = nrow(gsea.results))
gsea.results.df=(gsea.results@result)
gsea.results.df=gsea.results.df[gsea.results.df$p.adjust<0.05,]
gsea.results.df=gsea.results.df[order(gsea.results.df$NES),]



p2 <- cnetplot(gsea.results,showCategory = gsea.results.df$ID) 

p2$layers[[3]]$aes_params$bg.colour=NULL
p2$layers[[1]]$aes_params$bg.colour=NULL
p2$layers[[2]]$aes_params$bg.colour=NULL
p2$layers[[4]]$aes_params$bg.colour=NULL

sig=results$genes[results$padj<0.05]
sig=c(sig,gsea.results.df$ID)
p2$data=p2$data[p2$data$label%in%sig,]

p2$layers[[1]]$data=p2$layers[[1]]$data[p2$layers[[1]]$data$V2%in%sig,]

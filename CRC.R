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
COAD=readRDS('Data/TCGA-COAD.rds')
COAD.counts=assays(COAD)$unstranded
rowdata=data.frame(rowData(COAD))
rowdata=data.frame(symbol=rowdata$gene_name,row.names = rownames(rowdata),genetype=rowdata$gene_type)

COAD.counts=cbind(rowdata,COAD.counts)
COAD.counts$genetype=NULL

COAD.counts=aggregate(.~symbol,COAD.counts,sum)

rownames(COAD.counts)=COAD.counts$symbol

COAD.counts$symbol=NULL
coldata=data.frame(colData(COAD))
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

saveRDS(as.matrix(COAD.counts[,rownames(coldata)]),'Results/CRC.BayesPrism/COAD.Counts.full.rds')
saveRDS(coldata,'Results/CRC.BayesPrism/COAD.coldata.full.rds')








READ=readRDS('Data/TCGA-READ.rds')
READ.counts=assays(READ)$unstranded
rowdata=data.frame(rowData(READ))
rowdata=data.frame(symbol=rowdata$gene_name,row.names = rownames(rowdata),genetype=rowdata$gene_type)

READ.counts=cbind(rowdata,READ.counts)
READ.counts$genetype=NULL

READ.counts=aggregate(.~symbol,READ.counts,sum)

rownames(READ.counts)=READ.counts$symbol

READ.counts$symbol=NULL
coldata=data.frame(colData(READ))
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

saveRDS(as.matrix(READ.counts[,rownames(coldata)]),'Results/CRC.BayesPrism/READ.Counts.full.rds')
saveRDS(coldata,'Results/CRC.BayesPrism/READ.coldata.full.rds')

####COAD Deconvolution####
coldata=readRDS('Results/CRC.BayesPrism/COAD.coldata.full.rds')
bk.data=readRDS('Results/CRC.BayesPrism/COAD.Counts.full.rds')
bk.data=bk.data[,rownames(coldata)]
fun=function(x) {
  return(sum(x>=1)/length(x)>=0.1)
}


genes=apply(bk.data,1,fun)
bk.data=bk.data[genes,]

bk.data=t(bk.data)

library(Seurat)
sc.data=readRDS(paste0('Single.Cell.Data/COAD/COAD.filtered.reference.rds'))


sc.data$Celltype=gsub('Epithelial.Cells','Cancer.Cells',sc.data$Celltype)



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

saveRDS(InstaPrism.res.initial,paste0('Results/CRC.BayesPrism/','/COAD.Prism.full.rds'))



####READ Deconvolution####
coldata=readRDS('Results/CRC.BayesPrism/READ.coldata.full.rds')
bk.data=readRDS('Results/CRC.BayesPrism/READ.Counts.full.rds')
bk.data=bk.data[,rownames(coldata)]
fun=function(x) {
  return(sum(x>=1)/length(x)>=0.1)
}


genes=apply(bk.data,1,fun)
bk.data=bk.data[genes,]

bk.data=t(bk.data)

library(Seurat)
sc.data=readRDS(paste0('Single.Cell.Data/COAD/COAD.filtered.reference.rds'))


sc.data$Celltype=gsub('Epithelial.Cells','Cancer.Cells',sc.data$Celltype)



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

saveRDS(InstaPrism.res.initial,paste0('Results/CRC.BayesPrism/','/READ.Prism.full.rds'))




####Write Expression####


for (i in c('COAD','READ')) {
  InstaPrism.res.initial=readRDS(paste0('Results/CRC.BayesPrism/',i,'.Prism.full.rds'))
  theta = t(InstaPrism.res.initial@Post.ini.ct@theta)
  
  write.table(theta,
              paste0('Results/CRC.BayesPrism/',i,'.Cell.fraction.full.tsv'),quote = F,sep = '\t')
}

for (i in c('COAD','READ')) {
  InstaPrism.res.initial=readRDS(paste0('Results/CRC.BayesPrism/',i,'.Prism.full.rds'))
  theta = t(InstaPrism.res.initial@Post.ini.ct@theta)
  Z = get_Z_array(InstaPrism.res.initial)
  cell.type.labels=colnames(theta)
  for (j in unique(cell.type.labels)[!unique(cell.type.labels)%in%c('Cycling Cells',
                                                                    'Mixture','Unknown')]) {
    Z.tumor = t(Z[,,j])
    saveRDS(Z.tumor,paste0('Results/CRC.BayesPrism/',i,'.',j,'.expression.full.rds'))
  }
  write.table(theta,
              paste0('Results/CRC.BayesPrism/',i,'.Cell.fraction.full.tsv'),quote = F,sep = '\t')
}




theta=read.table(paste0('Results/CRC.BayesPrism//','/COAD.Cell.fraction.full.tsv'),header = T,row.names = 1,sep = '\t')
theta=reshape::melt(as.matrix(theta))
colnames(theta)=c('Sample','Celltype','Proportion')
theta$Sample=as.character(theta$Sample)
temp=theta[theta$Celltype=='Cancer.Cells',]
theta$Sample=factor(theta$Sample,levels = temp$Sample[order(temp$Proportion)])
theta$Celltype=relevel(theta$Celltype,ref = 'Cancer.Cells')
colors=readRDS('Single.Cell.Data/colors.rds')
pdf('Results/CRC.BayesPrism/COAD.Fraction.full.pdf')
ggplot(theta,aes(x=Proportion,y=Sample,fill=Celltype))+
  scale_fill_manual(values = colors)+
  geom_bar(stat = 'identity',position = 'fill')+
  theme(axis.text.y = element_blank(),axis.line = element_line(),
        axis.ticks = element_blank())
dev.off()

theta=read.table(paste0('Results/CRC.BayesPrism//','/READ.Cell.fraction.full.tsv'),header = T,row.names = 1,sep = '\t')
theta=reshape::melt(as.matrix(theta))
colnames(theta)=c('Sample','Celltype','Proportion')
theta$Sample=as.character(theta$Sample)
temp=theta[theta$Celltype=='Cancer.Cells',]
theta$Sample=factor(theta$Sample,levels = temp$Sample[order(temp$Proportion)])
theta$Celltype=relevel(theta$Celltype,ref = 'Cancer.Cells')
colors=readRDS('Single.Cell.Data/colors.rds')
pdf('Results/CRC.BayesPrism/READ.Fraction.full.pdf')
ggplot(theta,aes(x=Proportion,y=Sample,fill=Celltype))+
  scale_fill_manual(values = colors)+
  geom_bar(stat = 'identity',position = 'fill')+
  theme(axis.text.y = element_blank(),axis.line = element_line(),
        axis.ticks = element_blank())
dev.off()





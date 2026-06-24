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
data=readRDS('Data/TCGA-COAD.rds')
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
saveRDS(bk.dat,'Results/COAD.InstaPrism/Expression.rds')
saveRDS(coldata,'Results/COAD.InstaPrism/coldata.rds')
bk.dat=readRDS('Results/COAD.InstaPrism/Expression.rds')
coldata=readRDS('Results/COAD.InstaPrism/coldata.rds')



library(Seurat)
sc.data=readRDS(paste0('Single.Cell.Data/COAD/COAD.rds'))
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

saveRDS(Prism_Results,paste0('Results/COAD.InstaPrism/','/Prism.rds'))
write.table(theta,paste0('Results/COAD.InstaPrism/','/COAD.Cell.fraction.tsv'),
            quote = F,sep = '\t')
Z = get_Z_array(Prism_Results)
for (j in unique(cell.type.labels)[!unique(cell.type.labels)%in%c('Cycling Cells',
                                                                  'Mixture','Unknown')]) {
  Z.tumor = t(Z[,,j])
  write.table(Z.tumor,paste0('Results/COAD.InstaPrism/','/COAD.',gsub(' ','.',j),'.expression.tsv'),quote = F,sep = '\t')
}


theta=read.table(paste0('Results/COAD.InstaPrism','/COAD.Cell.fraction.tsv'),header = T,row.names = 1,sep = '\t')
theta=reshape::melt(as.matrix(theta))
colnames(theta)=c('Sample','Celltype','Proportion')
theta$Sample=as.character(theta$Sample)
temp=theta[theta$Celltype=='Cancer.Cells',]
theta$Sample=factor(theta$Sample,levels = temp$Sample[order(temp$Proportion)])
theta$Celltype=relevel(theta$Celltype,ref = 'Cancer.Cells')
pdf('Results/COAD.InstaPrism/Fraction.pdf')
ggplot(theta,aes(x=Proportion,y=Sample,fill=Celltype))+geom_bar(stat = 'identity',position = 'fill')+theme(axis.text.y = element_blank())
dev.off()

theta=read.table(paste0('Results/COAD.InstaPrism','/COAD.Cell.fraction.tsv'),header = T,row.names = 1,sep = '\t')
theta=as.matrix(theta)
colnames(theta)[colMedians(theta)>0.05]



files=list.files('Results/COAD.InstaPrism///',pattern = '.expression.tsv')

for (file in files) {
  Normalized=read.table(paste0('Results/COAD.InstaPrism/',file),header = T,row.names = 1,sep = '\t',check.names = F)
  saveRDS(Normalized,paste0('Results/COAD.InstaPrism/',gsub('.tsv','.rds',file)))
}





for (celltype in c('Cancer.Cells',
                   'Fibroblasts',
                   'Macrophages',
                   'Endothelial.Cells'
                   
)) {
  print(celltype)
  coldata=readRDS('Results/COAD.InstaPrism/coldata.rds')
  Normalized=readRDS(paste0('Results/COAD.InstaPrism//COAD.',celltype,'.expression.rds'))
  Normalized=(as.matrix(round(Normalized)))
  Normalized=Normalized[rowsums(Normalized)!=0,]
  Normalized=Normalized[,colsums(Normalized)!=0]
  
  library(DESeq2)
  Normalized=(edgeR::cpm(Normalized))
  fun=function(x) {
    return(sum(x>=1)/length(x)>=0.25)
  }
  genes=apply(Normalized,1,fun)
  Normalized=Normalized[genes,]
  Normalized=log(Normalized+1)

  
  Matrix=(standardise((Normalized),scale = F,center = T))
  rownames(Matrix)=rownames(Normalized)
  colnames(Matrix)=colnames(Normalized)
  
  Results=ICARus_complete(Matrix,measure = 'standard_deviation',
                          iteration = 100,
                          numberofcores = 6,
                          numbers_of_parameter_for_reproducibility_test = 10,
                          distance_measure = 'euclidean',
                          clustering_algorithm = 'Hierarchical',
                          quality.index.threshold = 0.75,tolerance = 1e-8,max.iteration = 5000)
  saveRDS(Results,paste0('Results/COAD.InstaPrism/COAD.',celltype,'.ICA_fast.rds'))
  
}




Results=readRDS('Results/COAD.InstaPrism/COAD.Cancer.Cells.ICA_fast.rds')#ICARus::ICARus_ultrafast(Matrix,numberofcores = 8,numbers_of_parameter_for_reproducibility_test = 10,max.iteration = 10000,tolerance = 1e-10)

coldata=readRDS('Results/COAD.InstaPrism/coldata.rds')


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
    full=(coxph(Surv(days_to_death/30, vital_status) ~ Signature+as.factor(race)+as.numeric(age_at_diagnosis)+as.factor(tissue_or_organ_of_origin)+as.factor(primary_diagnosis),data=temp))#+race+age_at_index,data=temp))
    reduced=(coxph(Surv(days_to_death/30, vital_status) ~ as.factor(race)+as.numeric(age_at_diagnosis)+as.factor(tissue_or_organ_of_origin)+as.factor(primary_diagnosis),data=temp))#race+age_at_index,data=temp))
    
  } else {
    full=(coxph(Surv(days_to_death/30, vital_status) ~ Signature+as.factor(race)+as.numeric(age_at_diagnosis)+as.factor(gender)+as.factor(tissue_or_organ_of_origin)+as.factor(primary_diagnosis),data=temp))#+race+age_at_index,data=temp))
    reduced=(coxph(Surv(days_to_death/30, vital_status) ~ as.factor(race)+as.numeric(age_at_diagnosis)+as.factor(gender)+as.factor(tissue_or_organ_of_origin)+as.factor(primary_diagnosis),data=temp))#race+age_at_index,data=temp))
    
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
  pdf(paste0('Results/COAD.InstaPrism//COAD.',celltype,'.',sig,'.survival.plot.pdf'))
  plot(autoplot(survfit(Surv(days_to_death/30, vital_status) ~ Signature,data=plot)))
  dev.off()
  rm(sig,plot,i)
}




Geneset=gmtPathways('~/msigdb/c6.all.v7.5.1.symbols.gmt')
signature=Clustered.Signature.matrix[,'signature.2']*(1)
names(signature)=rownames(Clustered.Signature.matrix)
signature=signature[order(signature,decreasing = T)]

signature=fgseaMultilevel(Geneset,signature,minSize = 20,maxSize = 500,eps = 0)
signature=signature[signature$padj<0.05,]
signature$pathway=gsub('^REACTOME_','',signature$pathway)
signature$pathway=gsub('^GOBP_','',signature$pathway)
signature$pathway=gsub('^HALLMARK_','',signature$pathway)
signature$pathway=gsub('_',' ',signature$pathway)




signature=signature[order(signature$NES,decreasing = T),]

tested=list()


for ( i in 1:nrow(signature)) {
  temp=unlist(signature$leadingEdge[[i]])
  for (j in temp) {
    if (j %in%names(tested)) {
      tested[[j]]=tested[[j]]+1
    } else {
      tested[[j]]=1
    }
  }
}




signature.detailed=data.frame(genes=rownames(Clustered.Signature.matrix),
                              score=Clustered.Signature.matrix[,'signature.11'])
signature.detailed$enriched.terms=0

for (i in 1:nrow(signature.detailed)) {
  if (signature.detailed$genes[i]%in%names(tested)) {
    signature.detailed$enriched.terms[i]=tested[[signature.detailed$genes[i]]]
  }
}

library(clusterProfiler)





correlation=readRDS('Results/COAD/Correlation.Results.rds')





signature=signature[order(signature$NES,decreasing = T),]
filtered=signature[nchar(signature$pathway)<50,]
filtered=filtered[c(seq(1,20),
                    seq(nrow(filtered)-20,nrow(filtered))),]
filtered$pathway=factor(filtered$pathway,levels=filtered$pathway[order(filtered$NES)])



pdf('Results/COAD.New/COAD.Cancer.Cells.signature.18.biological.pathways.pdf')
ggplot(filtered,aes(x=NES,y=pathway,color=NES,size=(-log10(padj))))+geom_point()+scale_color_gradient2(low='darkblue',
                                                                                                       mid = 'grey',
                                                                                                       high = 'darkred')+theme_bw()

dev.off()



Correlation.Results=readRDS('Results/COAD.New/Correlation.Results.rds')
Correlation.Results.filtered=Correlation.Results[Correlation.Results$Cancer.Signature=='signature.18',]
Correlation.Results.filtered=Correlation.Results.filtered[abs(Correlation.Results.filtered$correlation.coefficient)<0.75,]
Correlation.Results.filtered=Correlation.Results.filtered[Correlation.Results.filtered$padj<0.05,]
Correlation.Results.filtered=Correlation.Results.filtered[order(Correlation.Results.filtered$correlation.coefficient,decreasing = T),]

kneedle(seq(1,sum(Correlation.Results.filtered$correlation.coefficient>0)),
        Correlation.Results.filtered$correlation.coefficient[Correlation.Results.filtered$correlation.coefficient>0])



kneedle(seq(1,sum(Correlation.Results.filtered$correlation.coefficient<0)),
        Correlation.Results.filtered$correlation.coefficient[Correlation.Results.filtered$correlation.coefficient<0])

Correlation.Results.filtered=Correlation.Results.filtered[c(seq(1,kneedle(seq(1,sum(Correlation.Results.filtered$correlation.coefficient>0)),
                                                                          Correlation.Results.filtered$correlation.coefficient[Correlation.Results.filtered$correlation.coefficient>0])[1]),
                                                            seq(nrow(Correlation.Results.filtered)-kneedle(seq(1,sum(Correlation.Results.filtered$correlation.coefficient<0)),
                                                                                                           Correlation.Results.filtered$correlation.coefficient[Correlation.Results.filtered$correlation.coefficient<0])[1],
                                                                nrow(Correlation.Results.filtered))),
]

write.table(Correlation.Results.filtered,'Results/COAD.New/COAD.Cancer.Cells.signature.18.network.tsv',quote = F,sep = '\t',row.names = F)
pdf('../New.Manuscript/UMAP.pdf')
DimPlot(a,label = T,
        cols = c(
          '#1f77b4',
          '#ff7f0e',
          '#d62728',
          '#2ca02c',
          '#9467bd',
          '#8c564b',
          '#e377c2',
          '#7f7f7f'
          
        ))
dev.off()

b=read.table()






test=readRDS('Results/COAD.InstaPrism/COAD.Fibroblasts.ICA_complete.rds')
test=test$Reproducible_Signature_Matrix


signature=test[,'signature.1']
names(signature)=rownames(test)
signature=signature[order(signature,decreasing = T)]
Geneset=gmtPathways('~/msigdb/h.all.v7.5.1.symbols.gmt')
signature=fgseaMultilevel(Geneset,signature,minSize = 10,maxSize = 100,eps = 0,nPermSimple = 10000)
signature=signature[signature$padj<0.05,]
signature$pathway=gsub('^GOBP_','',signature$pathway)
signature$pathway=gsub('^HALLMARK_','',signature$pathway)
signature$pathway=gsub('^REACTOME_','',signature$pathway)

signature$pathway=gsub('_',' ',signature$pathway)


filtered=signature.8[nchar(signature.8$pathway)<50,]
filtered=filtered[c(seq(1,20),
                    seq(nrow(filtered)-20,nrow(filtered))),]
filtered$pathway=factor(filtered$pathway,levels=filtered$pathway[order(filtered$NES)])



pdf('Results/COAD.New/COAD.Cancer.Cells.signature.18.Macro.biological.pathways.pdf')
ggplot(filtered,aes(x=NES,y=pathway,color=NES,size=(-log10(padj))))+geom_point()+scale_color_gradient2(low='darkblue',
                                                                                                       mid = 'grey',
                                                                                                       high = 'darkred')+theme_bw()

dev.off()






Correlation.Results=list()
Cancer.results=readRDS('Results/COAD.New/COAD.Cancer.Cells.ICA_complete.rds')
Cancer.results=Cancer.results$Reproducible_Affiliation_Matrix
it=1
for (i in 1:ncol(Cancer.results)) {
  for (j in c(
    'Macrophages',
    'Endothelial.Cells',
    'Fibroblasts')) {
    temp=readRDS(paste0('Results/COAD.New/COAD.',j,'.ICA_complete.rds'))
    temp=temp$Reproducible_Affiliation_Matrix
    avail=intersect(rownames(Cancer.results),rownames(temp))
    temp1=Cancer.results[avail,]
    temp2=temp[avail,]
    
    for (k in 1:ncol(temp2)) {
      cor.results=cor.test(temp1[,i],temp2[,k])
      temp.results=data.frame(Cancer.Signature=colnames(Cancer.results)[i],
                              Celltype.Signature=paste0(j,'.',colnames(temp2)[k]),
                              Celltype=j,
                              correlation.coefficient=cor.results$estimate,pvalue=cor.results$p.value)
      
      Correlation.Results[[it]]=temp.results
      it=it+1
    }
    print(j)
  }
  print(i)
}

Correlation.Results=do.call(rbind,Correlation.Results)

Correlation.Results$padj=p.adjust(Correlation.Results$pvalue,method = 'BH')

saveRDS(Correlation.Results,'Results/COAD.New/Correlation.Results.rds')

Correlation.Results$correlation.coefficient=ifelse(Correlation.Results$padj<0.05,yes=Correlation.Results$correlation.coefficient,0)


Correlation.Results.matrix=dcast(Correlation.Results,Cancer.Signature~Celltype.Signature,value.var="correlation.coefficient")
rownames(Correlation.Results.matrix)=Correlation.Results.matrix$Cancer.Signature
Correlation.Results.matrix$Cancer.Signature=NULL
Correlation.Results.matrix=t(Correlation.Results.matrix)

row.anno=data.frame(name =Correlation.Results$Celltype.Signature,Celltype=Correlation.Results$Celltype)
row.anno=unique(row.anno)
rownames(row.anno)=row.anno$name
row.anno$name=NULL



Results=readRDS('Results/COAD.New/COAD.Cancer.Cells.ICA_complete.rds')

cols = colorRampPalette(c('darkblue',"white"))(50)
cols = c(cols,colorRampPalette(c('white',"darkred"))(50))





for (celltype in c(
  'Cancer.Cells')) {
  
  
  
  dir.create('Results/COAD.InstaPrism/AJCC/')
  Results=readRDS(paste0('Results/COAD.InstaPrism/COAD.',celltype,'.ICA_complete.rds'))
  
  
  coldata=readRDS('Results/COAD.InstaPrism/coldata.rds')
  
  Clustered.Affiliation.matrix=Results$Reproducible_Affiliation_Matrix#Clustered.Affiliation.matrix[,usable.signature[usable.signature%in%colnames(Results$Clustered.Affiliation.matrix)]]
  Clustered.Signature.matrix=Results$Reproducible_Signature_Matrix#Clustered.Signature.matrix[,usable.signature[usable.signature%in%colnames(Results$Clustered.Affiliation.matrix)]]
  
  survival.analysis=cbind(coldata[rownames(Clustered.Affiliation.matrix),],(Clustered.Affiliation.matrix))
  
  survival.analysis$days_to_death=as.numeric(survival.analysis$days_to_death)
  survival.analysis$vital_status=ifelse(survival.analysis$vital_status=='Dead',
                                        1,
                                        0)
  survival.analysis$days_to_death=ifelse(is.na(survival.analysis$days_to_death)&survival.analysis$vital_status==1,
                                         survival.analysis$days_to_last_follow_up
                                         ,survival.analysis$days_to_death)
  library(ggpubr)
  library(gridExtra)
  
  pdf(paste0('Results/COAD.InstaPrism//AJCC/',celltype,'.ajcc_pathologic_stage.pdf'),width = 25,height = 25)
  signatures=list()
  for (i in colnames(Clustered.Affiliation.matrix)) {
    temp=survival.analysis[!is.na(survival.analysis$ajcc_pathologic_stage),]
    temp$ajcc_pathologic_stage=gsub('Stage IA','Stage I',temp$ajcc_pathologic_stage)
    temp$ajcc_pathologic_stage=gsub('Stage IB','Stage I',temp$ajcc_pathologic_stage)
    temp$ajcc_pathologic_stage=gsub('Stage IIA','Stage II',temp$ajcc_pathologic_stage)
    temp$ajcc_pathologic_stage=gsub('Stage IIB','Stage II',temp$ajcc_pathologic_stage)
    temp$ajcc_pathologic_stage=gsub('Stage IIC','Stage II',temp$ajcc_pathologic_stage)
    
    temp$ajcc_pathologic_stage=gsub('Stage IIIA','Stage III',temp$ajcc_pathologic_stage)
    temp$ajcc_pathologic_stage=gsub('Stage IIIB','Stage III',temp$ajcc_pathologic_stage)
    temp$ajcc_pathologic_stage=gsub('Stage IIIC','Stage III',temp$ajcc_pathologic_stage)
    temp$ajcc_pathologic_stage=gsub('Stage IVA','Stage IV',temp$ajcc_pathologic_stage)
    
    temp$ajcc_pathologic_stage=gsub('Stage IVB','Stage IV',temp$ajcc_pathologic_stage)
    temp$ajcc_pathologic_stage=gsub('Stage IVC','Stage IV',temp$ajcc_pathologic_stage)
    
    temp$ajcc_pathologic_stage=as.factor(temp$ajcc_pathologic_stage)
    #print(i)
    #print(cor(as.numeric(temp$ajcc_pathologic_stage),temp[,i]))
    #plot(ggboxplot(temp,x='ajcc_pathologic_stage',y=i,fill = 'ajcc_pathologic_stage')+theme(axis.text.x = element_text(angle = 45,hjust = 1)))
    plot=ggboxplot(temp,x='ajcc_pathologic_stage',y=i,fill = 'ajcc_pathologic_stage',title = i)+theme(axis.text.x = element_text(angle = 45,hjust = 1))
    signatures[[i]]=plot
  }
  grid.arrange(grobs=signatures)
  
  dev.off()
  
  
  pdf(paste0('Results/COAD.InstaPrism/AJCC/',celltype,'.ajcc_pathologic_t.pdf'),width = 35,height = 35)
  signatures=list()
  
  for (i in colnames(Clustered.Affiliation.matrix)) {
    temp=survival.analysis[!is.na(survival.analysis$ajcc_pathologic_t),]
    temp$ajcc_pathologic_t=gsub('T1a','T1',temp$ajcc_pathologic_t)
    temp$ajcc_pathologic_t=gsub('T1b','T1',temp$ajcc_pathologic_t)
    temp$ajcc_pathologic_t=gsub('T2a','T2',temp$ajcc_pathologic_t)
    temp$ajcc_pathologic_t=gsub('T2b','T2',temp$ajcc_pathologic_t)
    temp$ajcc_pathologic_t=gsub('T4b','T4',temp$ajcc_pathologic_t)
    temp$ajcc_pathologic_t=gsub('T4a','T4',temp$ajcc_pathologic_t)
    
    temp=temp[temp$ajcc_pathologic_t!='TX',]
    temp=temp[temp$ajcc_pathologic_t!='Tis',]
    
    temp$ajcc_pathologic_t=as.factor(temp$ajcc_pathologic_t)
    print(i)
    print(cor(as.numeric(temp$ajcc_pathologic_t),temp[,i]))
    #plot(ggboxplot(temp,x='ajcc_pathologic_t',y=i,fill = 'ajcc_pathologic_t')+theme(axis.text.x = element_text(angle = 45,hjust = 1)))
    plot=ggboxplot(temp,x='ajcc_pathologic_t',y=i,fill = 'ajcc_pathologic_t',title = i)+theme(axis.text.x = element_text(angle = 45,hjust = 1))
    signatures[[i]]=plot
  }
  grid.arrange(grobs=signatures)
  
  dev.off()
  
  
  
  pdf(paste0('Results/COAD.InstaPrism/AJCC/',celltype,'.ajcc_pathologic_m.pdf'),width = 35,height = 35)
  signatures=list()
  
  for (i in colnames(Clustered.Affiliation.matrix)) {
    temp=survival.analysis[!is.na(survival.analysis$ajcc_pathologic_m),]
    temp$ajcc_pathologic_m=gsub('M1a','M1',temp$ajcc_pathologic_m)
    temp$ajcc_pathologic_m=gsub('M1b','M1',temp$ajcc_pathologic_m)
    temp=temp[temp$ajcc_pathologic_m!='MX',]
    temp$ajcc_pathologic_m=as.factor(temp$ajcc_pathologic_m)
    
    plot=ggboxplot(temp,x='ajcc_pathologic_m',y=i,fill = 'ajcc_pathologic_m',title = i)+stat_compare_means(method = 'wilcox.test')+theme(axis.text.x = element_text(angle = 45,hjust = 1))
    signatures[[i]]=plot
    
    #plot(ggboxplot(temp,x='ajcc_pathologic_m',y=i,fill = 'ajcc_pathologic_m')+stat_compare_means(method = 't.test')+theme(axis.text.x = element_text(angle = 45,hjust = 1)))
  }
  grid.arrange(grobs=signatures)
  
  dev.off()
  
  
  pdf(paste0('Results/COAD.InstaPrism/AJCC/',celltype,'.ajcc_pathologic_n.pdf'),width = 35,height = 35)
  signatures=list()
  
  for (i in colnames(Clustered.Affiliation.matrix)) {
    temp=survival.analysis[!is.na(survival.analysis$ajcc_pathologic_n),]
    temp$ajcc_pathologic_n=gsub('N1a','N1',temp$ajcc_pathologic_n)
    temp$ajcc_pathologic_n=gsub('N1b','N1',temp$ajcc_pathologic_n)
    temp$ajcc_pathologic_n=gsub('N1c','N1',temp$ajcc_pathologic_n)
    temp$ajcc_pathologic_n=gsub('N2a','N2',temp$ajcc_pathologic_n)
    temp$ajcc_pathologic_n=gsub('N2b','N2',temp$ajcc_pathologic_n)
    
    temp=temp[temp$ajcc_pathologic_n!='NX',]
    temp$ajcc_pathologic_n=as.factor(temp$ajcc_pathologic_n)
    
    plot=ggboxplot(temp,x='ajcc_pathologic_n',y=i,fill = 'ajcc_pathologic_n',title = i)+theme(axis.text.x = element_text(angle = 45,hjust = 1))
    signatures[[i]]=plot
    
    #plot(ggboxplot(temp,x='ajcc_pathologic_n',y=i,fill = 'ajcc_pathologic_n')+stat_compare_means(method = 't.test')+theme(axis.text.x = element_text(angle = 45,hjust = 1)))
  }
  grid.arrange(grobs=signatures)
  
  dev.off()
  
  
}









library(Biobase)
library(ggplot2)
library(WGCNA)
library(fields)
library(RColorBrewer)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(ggpubr)
library(readxl)
library(stringr)
library(AnnotationDbi)
library(limma)

#### Loading data ####

GeneExpressionSet <- readRDS("MicroarrayAlpert2019Deconvolved.rds")
ImmAgeTable <-readRDS('ImmAgeTable.rds')
ImmAge = ImmAgeTable$pt
names(ImmAge)=ImmAgeTable$Patient


#### Putting ImmAge to expression set ####

for( iSample in 1:dim(GeneExpressionSet)[2]) {
  GeneExpressionSet$ImmAge[iSample]=ImmAge[paste("X",GeneExpressionSet$subject[iSample]," y",GeneExpressionSet$iYear[iSample],sep = "")] }


#### Ordering gene expression data by ImmAge ####

GeneExpression<-exprs(GeneExpressionSet)
ImmAgeSortindex=order(GeneExpressionSet$ImmAge)
GeneExpression=GeneExpression[,ImmAgeSortindex]
ImmAgeCohort=GeneExpressionSet$ImmAge[ImmAgeSortindex]

#### Selecting 20% most variable genes to work with ####

VarianceOfGenes=apply(GeneExpression,1,sd,na.rm=TRUE)/apply(GeneExpression,1,mean,na.rm=TRUE)
VariableGenes=VarianceOfGenes>=quantile(VarianceOfGenes,.8, na.rm=TRUE);
GeneExpression=GeneExpression[VariableGenes,]

#### Excluding 2012 data due to microarray data incongruity ####

validSamples=colSums((is.na(GeneExpression)))==0;
GeneExpression=GeneExpression[, validSamples]
ImmAgeCohort=ImmAgeCohort[validSamples]


#### Phenotype-driven gene correlation network analysis ####

MovingAverageWindow=floor(dim(GeneExpression)[2]/2)

CoregulationMatrix=array(dim = c(length(ImmAgeCohort)-MovingAverageWindow+1,dim(GeneExpression)[1],dim(GeneExpression)[1]))
ImmageAveraged=vector(mode="numeric",length=length(ImmAgeCohort)-MovingAverageWindow+1)

for (iImmagePoint in 1:(length(ImmAgeCohort)-MovingAverageWindow+1))
   {

  ImmageToWorkWith=ImmAgeCohort[iImmagePoint:(iImmagePoint+MovingAverageWindow-1)]
  ImmageAveraged[iImmagePoint]=mean(ImmageToWorkWith);
  DataToWorkWith=GeneExpression[,iImmagePoint:(iImmagePoint+MovingAverageWindow-1)]
  
  CoregulationMatrix[iImmagePoint,,]=stats::cor(t(DataToWorkWith))
  print(iImmagePoint)
}


#Correlating with ImmAge
CorrelationWithImmage=array(dim=c(dim(GeneExpression)[1],dim(GeneExpression)[1]))


for (iGene in 1:dim(GeneExpression)[1])
{ for (jGene in 1:dim(GeneExpression)[1])
{
  CorrelationWithImmage[iGene,jGene]=stats::cor(CoregulationMatrix[,iGene,jGene],ImmageAveraged)
}
  print(iGene)}


#### Clustering genes by their gene-gene correlation correlating with phenotype ####

distance=dist(CorrelationWithImmage,method="canberra")
geneTree = hclust(distance, method = "single");
CorrelationWithImmageClustered=CorrelationWithImmage[geneTree$order,geneTree$order]

#Fig 1b
pdf(paste('CorrelationWithImmageClustered.pdf',sep = ''))
image.plot(CorrelationWithImmageClustered,useRaster = TRUE,col = colorRampPalette(rev(brewer.pal(n = 7, name ="RdYlBu")))(100), legend.lab = 'Correlation of rewiring with IMM-AGE')
dev.off()

#Fig 1b
GroupsOfGenes=cutree(geneTree, h = 1345)
Counts=sort(table(GroupsOfGenes),decreasing = TRUE)
colors=rep_len(c('#8dd3c7','#ffffb3','#bebada','#fb8072','#80b1d3','#fdb462','#b3de69','#fccde5','#d9d9d9','#bc80bd','#ccebc5','#ffed6f'), dim(Counts))
plotDendroAndColors(geneTree,colors=colors[GroupsOfGenes],groupLabels = GroupsOfGenes, abHeight = 1345, dendroLabels=FALSE)


#### Plotting in more detail the phenotype correlation of corregulated genes in the clusters ####
GenesOfInterest=list()
for(i in 1:2) {
  GenesOfInterest[[i]]=rownames(GeneExpression)[GroupsOfGenes==(names(Counts)[i])]
}

GeneExpression2=GeneExpression[unlist(GenesOfInterest),]

# correlating each gene with each gene for the genes of interest
CoregulationMatrix2=array(dim = c(length(ImmAgeCohort)-MovingAverageWindow+1,dim(GeneExpression2)[1],dim(GeneExpression2)[1]))

for (iImmagePoint in 1:(length(ImmAgeCohort)-MovingAverageWindow+1)) {
  DataToWorkWith=GeneExpression2[,iImmagePoint:(iImmagePoint+MovingAverageWindow-1)]
  CoregulationMatrix2[iImmagePoint,,]=stats::cor(t(DataToWorkWith))
  print(iImmagePoint)
}

#Correlating with ImmAge
CorrelationWithImmage2=array(dim=c(dim(GeneExpression2)[1],dim(GeneExpression2)[1]))

for (iGene in 1:dim(GeneExpression2)[1])
{ for (jGene in 1:dim(GeneExpression2)[1])
{
  CorrelationWithImmage2[iGene,jGene]=stats::cor(CoregulationMatrix2[,iGene,jGene],ImmageAveraged)                      
}
  print(iGene)}

colMap=colorRampPalette(brewer.pal(10, "RdYlBu"))(256)
image.plot(CorrelationWithImmage2,useRaster = TRUE, col=colMap)


GenesNo=unlist(lapply(GenesOfInterest, length))

FirstSelection=CoregulationMatrix2[,1:GenesNo[1],(GenesNo[1]+1):(GenesNo[1]+GenesNo[2])]
SecondSelection=CoregulationMatrix2[,1:GenesNo[1],1:GenesNo[1]]
ThirdSelection=CoregulationMatrix2[,(GenesNo[1]+1):(GenesNo[1]+GenesNo[2]),(GenesNo[1]+1):(GenesNo[1]+GenesNo[2])]

dim(FirstSelection)=c(dim(CoregulationMatrix2)[1],GenesNo[1]*(GenesNo[2]))
dim(SecondSelection)=c(dim(CoregulationMatrix2)[1],GenesNo[1]*(GenesNo[1]))
dim(ThirdSelection)=c(dim(CoregulationMatrix2)[1],GenesNo[2]*(GenesNo[2]))
 
#Fig. 1c  
pdf('Fig1cBoxplots.pdf')
par(mfrow=c(1,3))

boxplot(t(SecondSelection),outline=FALSE,col='lightgray',range=1e-5,ylab='Gene-gene correlations',ylim=c(-0.75,0.75),boxwex=1.17)
title("Within CLuster 1")
boxplot(t(ThirdSelection),outline=FALSE,col='lightgray',range=1e-5,xlab='Sliding window position',ylim=c(-0.75,0.75),boxwex=1.17)
title("Within Cluster 2")
boxplot(t(FirstSelection), outline=FALSE,col='lightgray',range=1e-5,ylim=c(-0.75,0.75),boxwex=1.17)
title("Between Cluster 1 and Cluster 2")
dev.off()


#### Functional enrichment of pdCGNA clusters ####


EnrichmentAnalysisGenes=list()

for(i in 1:2) {
  GeneNamesInModule=rownames(GeneExpression)[GroupsOfGenes==names(Counts)[i]]
  EnrichmentAnalysisGenes[[i]]=AnnotationDbi::mapIds(org.Hs.eg.db,GeneNamesInModule,'ENTREZID','SYMBOL')
}
names(EnrichmentAnalysisGenes)=names(Counts)[1:2]

res <- compareCluster(EnrichmentAnalysisGenes, fun="enrichPathway",organism="human")
dotplot(res, by='Count', showCategory=5)

#Fig 1d
res1=enrichPathway(EnrichmentAnalysisGenes[[1]])
barplot(res1@result$p.adjust[1:5],horiz=TRUE, col='black', names.arg=res1@result$Description[1:5],las=2, xlab='- log_10 p_adj', ylim=c(6,2))

res1=enrichPathway(EnrichmentAnalysisGenes[[2]])
barplot(res1@result$p.adjust[1:2],horiz=TRUE, col='black', names.arg=res1@result$Description[1:2],las=2, xlab='- log_10 p_adj', ylim=c(4,1))


#### correlating the correlation between modules with gene expression of all genes ####


#calculating average gene epression along a sliding window for all genes (not only the most variable genes selected initially)

GeneExpressionAll<-exprs(GeneExpressionSet)
GeneExpressionAll=GeneExpressionAll[,ImmAgeSortindex];
GeneExpressionAll=GeneExpressionAll[, validSamples]

AveragedGeneExpression=array(dim = c(dim(GeneExpressionAll)[1],dim(GeneExpressionAll)[2]-MovingAverageWindow+1))
for( iMovingWindow in  1:(dim(AveragedGeneExpression)[2])) {
  AveragedGeneExpression[,iMovingWindow]=rowMeans(GeneExpressionAll[,iMovingWindow:(iMovingWindow+MovingAverageWindow-1)])
}

rownames(AveragedGeneExpression)=rownames(GeneExpressionAll)

#average correlation between genes in the two main clusters for each position of the sliding window
CorTranslInt=rowMedians(FirstSelection)

#relating average gene expression for each gene to the correlation between the two main clusters

CorrelationRewiring=array(dim = c(dim(GeneExpressionAll)[1]))
for (iGene in 1:length(CorrelationRewiring)) {
  CorrelationRewiring[iGene]=stats::cor(AveragedGeneExpression[iGene,],CorTranslInt)
}

rownames(CorrelationRewiring)=rownames(AveragedGeneExpression)



#### functional enrichment (gsea) on the correlation between gene expression and rewiring between the two main gene clusters ####

geneList=as.numeric(CorrelationRewiring)
names(geneList)=AnnotationDbi::mapIds(org.Hs.eg.db,rownames(CorrelationRewiring),'ENTREZID','SYMBOL')
geneList=geneList[!is.na(names(geneList))]

Enrichment=gseWP(sort(geneList,decreasing = TRUE), pvalueCutoff = 0.01, organism = 'Homo sapiens')
Enrichment@result[1:20,c(2,4,7)]

#Fig. 2b
p=clusterProfiler::ridgeplot(Enrichment, showCategory = 10, label_format = 70)
p + scale_fill_gradient(low="red3",high = "blue3") + xlab('Pearson correlation with rewiring')


#### outputting genes for EnrichMiR ####

iTerm=which(Enrichment@result[,2]=='miR targeted genes in lymphocytes')

GenesEnriched=stringr::str_split(Enrichment@result$core_enrichment[iTerm],'/')[[1]]
GenesEnrichedSymbol=AnnotationDbi::mapIds(org.Hs.eg.db,GenesEnriched,'SYMBOL','ENTREZID')

write.table(GenesEnrichedSymbol, file="mirTargets.csv", sep=",", row.names = FALSE, quote = FALSE, col.names = FALSE)
write.table(row.names(GeneExpressionAll), file="background.csv", sep=",", row.names = FALSE, col.names = FALSE, quote = FALSE)

#### checking if the same result could not have been obtained without pdGCNA ####

CorrelationExpImmage=array(dim = c(dim(GeneExpressionAll)[1]))
for (iGene in 1:length(CorrelationExpImmage)) {
  CorrelationExpImmage[iGene]=stats::cor(GeneExpressionAll[iGene,],ImmAgeCohort)
}
rownames(CorrelationExpImmage)=rownames(GeneExpressionAll)

geneList=as.numeric(CorrelationExpImmage)
names(geneList)=AnnotationDbi::mapIds(org.Hs.eg.db,rownames(CorrelationExpImmage),'ENTREZID','SYMBOL')
geneList=geneList[!is.na(names(geneList))]

Enrichment=gseWP(sort(geneList,decreasing = TRUE), pvalueCutoff = 0.05, organism = 'Homo sapiens')
Enrichment@result[1:20,c(2,4,7)]

#Fig
p=clusterProfiler::ridgeplot(Enrichment, showCategory = 10, label_format = 70)
p + scale_fill_gradient(low="red3",high = "blue3") + xlab('Pearson correlation with IMM-AGE')

#### Putting annual change in ImmAge to gene expression set ####

#annual change for the next year 
for( iSample in 1:dim(GeneExpressionSet)[2]){
  if (paste("X",GeneExpressionSet$subject[iSample]," y",GeneExpressionSet$iYear[iSample]+1,sep = "") %in% names(ImmAge)) {
    GeneExpressionSet$ChangeImmAge[iSample]=ImmAge[paste("X",GeneExpressionSet$subject[iSample]," y",GeneExpressionSet$iYear[iSample]+1,sep = "")]-GeneExpressionSet$ImmAge[iSample] }
  else {GeneExpressionSet$ChangeImmAge[iSample]=NA}
}

#annual change for the previous year
for( iSample in 1:dim(GeneExpressionSet)[2]){
  if (paste("X",GeneExpressionSet$subject[iSample]," y",GeneExpressionSet$iYear[iSample]+1,sep = "") %in% names(ImmAge)) {
    GeneExpressionSet$ChangeImmAgePrevYear[iSample]=-ImmAge[paste("X",GeneExpressionSet$subject[iSample]," y",GeneExpressionSet$iYear[iSample]-1,sep = "")]+GeneExpressionSet$ImmAge[iSample] }
  else {GeneExpressionSet$ChangeImmAgePrevYear[iSample]=NA}
}

defaultChange=mean(GeneExpressionSet$ChangeImmAge,na.rm=TRUE)


#### Relating 16S sequencing data analysis to phenotypic quantities ####

BacterialData=read_excel('SupplementaryTables.xlsx', col_names = TRUE, sheet= 'TableS7qPCR', range='A2:G55')

#converting sample names to the ones used in gene expression set
labels=stringr::str_split(BacterialData$`Sample ID`,'-')

BacterialData$SampleName=NA
BacterialData$Visit=NA
for (iSample in 1:dim(BacterialData)[1]) {
BacterialData$SampleName[iSample]=paste0('X', labels[[iSample]][2],' y',as.numeric(labels[[iSample]][4])-6)
BacterialData$Visit[iSample]=labels[[iSample]][3]
}

#Excluding samples from after vaccination
BacterialData=BacterialData[BacterialData$Visit=='01',]
#Excluding samples that had technical issues (see 'Methods' for details)
BacterialData=BacterialData[!(BacterialData$`Sample ID` %in% c('15-015-01-15','15-019-01-15','15-129-01-15')),]

#Assigning ImmAge Change to the samples that were 16S quantified
for (iSample in 1:dim(BacterialData)[1]) {
BacterialData$ImmAge[iSample]=ImmAge[BacterialData$SampleName[iSample]]
BacterialData$ImmAgeChange[iSample]=ImmAge[paste0(str_sub(BacterialData$SampleName[iSample],1,6),(as.numeric(str_sub(BacterialData$SampleName[iSample],7,7))+1))] - ImmAge[BacterialData$SampleName[iSample]]
BacterialData$ImmAgeChangePrevYear[iSample]=-ImmAge[paste0(str_sub(BacterialData$SampleName[iSample],1,6),(as.numeric(str_sub(BacterialData$SampleName[iSample],7,7))-1))] + ImmAge[BacterialData$SampleName[iSample]]
}

#Fig3c next year change, coloured by sign of ImmAge change relative to default
pdf('Fig3c_bySign.pdf')
ggplot(BacterialData,aes( Mean,-log(abs((ImmAgeChange-defaultChange))))) + geom_point(aes(size=10, colour=factor(sign(ImmAgeChange-defaultChange), levels=c(-1,1), labels=c('below-average IMM-AGE change','above-average IMM-AGE change')))) + xlim(0,350) + geom_smooth(method='lm', se=FALSE,formula= y~x)  + stat_cor(label.y=6)+ 
  stat_regline_equation(label.y = 5.5)+ theme_classic()+ theme(legend.position = "right") + guides(size='none') + labs(colour='Sign of change') + scale_colour_manual(values=c('#00BFC4','#F8766D'), na.translate = FALSE)
dev.off()

#Fig3b next year fitted
x=10:300
#these are parameters taken from the fit above
y1=exp(-(0.01*(x)+1.9))+defaultChange
y2=-exp(-(0.01*(x)+1.9))+defaultChange
fittedLine=data.frame(x,y1,y2)
ggplot() + geom_point(data=BacterialData,aes(y=Mean, x=(ImmAgeChange),size=10)) + xlim(-0.15,0.3)  + geom_point()+ 
  geom_vline(xintercept=defaultChange, linetype="dashed", color = "red", size=2)+ theme_classic() + theme(legend.position = "none") + 
  geom_line(data=fittedLine,aes(x= y1, y=x), color = "black")+    geom_line(data=fittedLine,aes(x= y2, y=x), color = "black")

#### Fig3 split by IMM-AGE (median split) ####
#Groups: below vs above the median IMM-AGE
thrImmAge=median(BacterialData$ImmAge, na.rm=TRUE)
immLabs=c('less than median IMM-AGE','more than median IMM-AGE')
BacterialData$ImmAgeGroup=factor(ifelse(BacterialData$ImmAge<=thrImmAge, immLabs[1], immLabs[2]), levels=immLabs)
grpCols=setNames(c('steelblue','firebrick'), immLabs)

#Fig3b split by IMM-AGE: bacterial load vs next-year IMM-AGE change
pdf('Fig3b_byImmAge.pdf')
ggplot(BacterialData[!is.na(BacterialData$ImmAgeChange),],aes(x=ImmAgeChange, y=Mean, colour=ImmAgeGroup)) + geom_point(size=3) + xlim(-0.15,0.3) +
  geom_vline(xintercept=defaultChange, linetype="dashed", colour="grey40", linewidth=1) + scale_colour_manual(values=grpCols) +
  xlab('IMM-AGE change (next year)') + ylab('16S rRNA gene copies / ng total DNA') + labs(colour='IMM-AGE group') + theme_classic()
dev.off()

#Fig3c split by IMM-AGE: bacterial load vs magnitude of excess ageing, per-group linear fit (R and p only)
pdf('Fig3c_byImmAge_linfit.pdf')
ggplot(BacterialData[!is.na(BacterialData$ImmAgeChange),],aes(Mean, -log(abs(ImmAgeChange-defaultChange)), colour=ImmAgeGroup)) + geom_point(size=3) + xlim(0,350) +
  geom_smooth(method='lm', se=FALSE, formula= y~x) + stat_cor(label.y=c(6,5.5)) + scale_colour_manual(values=grpCols) +
  xlab('16S rRNA gene copies / ng total DNA') + ylab('-log(|IMM-AGE change - default|)') + labs(colour='IMM-AGE group') + theme_classic()
dev.off()

#ED Fig3a previous year change
pdf('Fig3prevYear.pdf')
ggplot(BacterialData,aes( Mean,-log(abs((ImmAgeChangePrevYear-defaultChange))))) + geom_point(aes(size=10))  + geom_smooth(method='lm',  se=FALSE,formula= y~x) + stat_cor(label.y=6)+ 
  stat_regline_equation(label.y = 5.5)+ xlim(0,350)+ theme_classic()+ theme(legend.position = "none")
dev.off()


#ED Fig3c current ImmAge
pdf('Fig3currImage.pdf')
ggplot(BacterialData,aes( Mean,ImmAge)) + geom_point(aes(size=10))  + geom_smooth(method='lm',  se=FALSE,formula= y~x) + stat_cor(label.y=0.5)+ 
  stat_regline_equation(label.y =0.75)+ xlim(0,350)+ theme_classic()+ theme(legend.position = "none")
dev.off()

#ED Fig3d current age
Metadata=read_excel('SupplementaryTables.xlsx', col_names = TRUE, sheet= 'TableS6Metadata16S', range='A1:M54')
BacterialData$Age=as.numeric(Metadata$age_integer[match(BacterialData$SampleName,Metadata$paper_naming)])
pdf('Fig3currAge.pdf')
ggplot(BacterialData,aes(Mean,Age)) + geom_point(aes(size=10))  + geom_smooth(method='lm',  se=FALSE,formula= y~x) + stat_cor(label.y=15)+ 
  stat_regline_equation(label.y =0.75)+ xlim(0,350)+ theme_classic()+ theme(legend.position = "none")
dev.off()

#### Investigating the determinants of whether for given bacterial load, the person will get immune older or immune younger ####

## using all data in GeneExpressionSet to get gene expression determinants of whether the person is going to get immune older or younger in the next year

smallGE=GeneExpressionSet[,!is.na(GeneExpressionSet$ChangeImmAge)]
smallGE$younger=as.integer(smallGE$ChangeImmAge<defaultChange)

design <- model.matrix(~factor(smallGE$younger))
colnames(design) <- c("intercept","gettingYounger")
fit <- lmFit(smallGE, design)
fit <- eBayes(fit)

genes<- topTable(fit, coef=2, n=dim(smallGE)[1], adjust="BH", sort.by='t', resort.by='t')

geneList=genes$t
names(geneList)=rownames(genes)
geneList=sort(geneList,decreasing = TRUE)
write.table(names(geneList),"AllGenes.csv",row.names=FALSE,quote=FALSE)
write.table(names(geneList)[1:ceiling(0.05*length(geneList))],"NegAssocForGettingOlderGenes.csv", row.names = FALSE,quote=FALSE)
geneList=sort(geneList,decreasing = FALSE)
write.table(names(geneList)[1:ceiling(0.05*length(geneList))],"PosAssocForGettingOlderGenes.csv", row.names = FALSE,quote=FALSE)
#these files were used with ShinyGO 0.85 for functional overrepresentation analysis using GO Cellular Component ontology

#### Testing correlation with relative presence of specific taxonomic bacterial units to ImmAge and ImmAge change ####

#### testing correlation with relative presence of bacteria and immage and image change, came all negative ####
taxa=c('Phylum','Order','Family','Genus')
taxaSheets=c('TableS9PercentagesPhyla','TableS10PercentagesOrders','TableS11PercentagesFamilies','TableS12PercentagesGenera')
for (iLevel in 1:4) {
  a=read_excel('SupplementaryTables.xlsx',col_names = TRUE, sheet = taxaSheets[iLevel])
  a=a[-1,]
  a=tibble::column_to_rownames(a, var = names(a)[1])
  aclean=a[,match(BacterialData$`Sample ID`,names(a))]
  aclean=t(aclean)
  nTaxa=dim(aclean)[2]
  pVal=c()
  correlation=c()
  for(iTest in 1:nTaxa) {
    b=cor.test(BacterialData$ImmAgeChange,as.numeric(aclean[,iTest]),method='pearson')
    pVal[iTest]=b[[3]]
    correlation[iTest]=b[[4]]
  }
  pVal=pVal*nTaxa
  pVal[pVal>1]=1
  pdf(paste0('ImmAgeChangePvalues',taxa[iLevel],'.pdf'))
  hist(-log10(pVal))
  dev.off()
  print(paste('ImmAgeChange',taxa[iLevel], which(pVal<0.05), colnames(aclean)[which(pVal<0.05)], pVal[which(pVal<0.05)]))
  
  for(iTest in 1:nTaxa) {
    b=cor.test(BacterialData$ImmAge,as.numeric(aclean[,iTest]),method='pearson')
    pVal[iTest]=b[[3]]
    correlation[iTest]=b[[4]]
  }
  pVal=pVal*nTaxa
  pVal[pVal>1]=1
  pdf(paste0('ImmAgePvalues',taxa[iLevel],'.pdf'))
  hist(-log10(pVal))
  dev.off()
  print(paste('ImmAge',taxa[iLevel], which(pVal<0.05), colnames(aclean)[which(pVal<0.05)],pVal[which(pVal<0.05)]))
  
  for(iTest in 1:nTaxa) {
    b=cor.test(BacterialData$ImmAge,as.numeric(aclean[,iTest])*BacterialData$Mean,method='pearson')
    pVal[iTest]=b[[3]]
    correlation[iTest]=b[[4]]
  }
  pVal=pVal*nTaxa
  pVal[pVal>1]=1
  pdf(paste0('ImmAgePvaluesAbsoluteBac',taxa[iLevel],'.pdf'))
  hist(-log10(pVal))
  dev.off()
  print(paste('ImmAge,Abs abundance',taxa[iLevel], which(pVal<0.05), colnames(aclean)[which(pVal<0.05)],pVal[which(pVal<0.05)]))
  
  for(iTest in 1:nTaxa) {
    b=cor.test(BacterialData$ImmAgeChange,as.numeric(aclean[,iTest])*BacterialData$Mean,method='pearson')
    pVal[iTest]=b[[3]]
    correlation[iTest]=b[[4]]
  }
  pVal=pVal*nTaxa
  pVal[pVal>1]=1
  pdf(paste0('ImmAgeChangePvaluesAbsoluteBac',taxa[iLevel],'.pdf'))
  hist(-log10(pVal))
  dev.off()
  print(paste('ImmAgeChange, Abs abundance',taxa[iLevel], which(pVal<0.05), colnames(aclean)[which(pVal<0.05)],pVal[which(pVal<0.05)]))
#this prints out any taxons that after multiple hypothesis correction have p value less than 0.05
  
}


#### Plotting the only taxon with correlation padj<0.05 above####
iLevel=4
aclean=a[,match(BacterialData$`Sample ID`,names(a))]
aclean=t(aclean)

df=data.frame(x=BacterialData$ImmAgeChange, y=as.numeric(aclean[,137])*BacterialData$Mean)
#Ralstonia genus
ggplot(df,aes( y,x))+ geom_point(aes(size=10)) + xlim(0,400) +geom_smooth(method='lm', se=FALSE,formula= y~x)  + stat_cor(label.y=0.200)+ 
  stat_regline_equation(label.y = 0.150)+ theme_classic()+ theme(legend.position = "none")





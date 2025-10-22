#'@description gene marker analysis for different tissues
#'@details Thirty independent gene signatures, source from exoRBase 
#'(http://www.exorbase.org/exoRBase/toIndex) tracking different tissues 
#'(e.g. bladder, kidney and lung) were evaluated. 
#' A signature that tracks Mesenchymal stem cell (MSC) from CellMarker 
#' (http://biocc.hrbmu.edu.cn/CellMarker/index.jsp) 
#' 
#'@author DengChunyu
#'
##########################
#1.load library and data input
##############
library(reshape2)
library(dplyr)
library(GSEABase)
library(GSVA)
library(dplyr)
library(forcats)
library(ggplot2)
library(ggthemes)
library(ggpubr)
setwd("E:/Exosomes/runtime/1.Cell_marker")
#gene marker from exoRBase
#mRNA_ann<-read.table("E:/Exosomes/data/mRNA_ann.txt",header = T,sep = "\t")
#lncRNA_ann<-read.table("E:/Exosomes/data/lncRNA_ann.txt",header = T,sep = "\t")
#human_cellMarkers<-read.table("E:/Exosomes/data/human_cellMarkers.txt",sep = "\t",header = T)
load("E:/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")
load("E:/Exosomes/runtime/0.data_proess/clinical.RData")

#############
#2.deal with marker list
############
mRNA_specific<-mRNA_ann[,c("Gene_name","Specific_exression_tissue")]
lncRNA_specific<-lncRNA_ann[,c("Gene_name","Specific_exression_tissue")]
mRNA_specific<-rbind(mRNA_specific,lncRNA_specific)
mRNA<-intersect(mRNA_specific$Gene_name,rownames(data_namesfpkm_log))
mRNA_specific<-mRNA_specific[!duplicated(mRNA_specific$Gene_name),]
rownames(mRNA_specific)<-mRNA_specific$Gene_name
mRNA_specific<-mRNA_specific[mRNA,]
data_mRNA<-data_namesfpkm_log[mRNA,]
data_mRNA$Specific_exression_tissue<-mRNA_specific$Specific_exression_tissue
data_mRNA<-data_mRNA[!is.na(data_mRNA$Specific_exression_tissue),]

marker_df<-data.frame(gene=rownames(data_mRNA),tissue=data_mRNA$Specific_exression_tissue)
marker_genelist<-tapply(1:dim(marker_df)[1],as.factor(marker_df$tissue) , function(x){
  return(marker_df[x,1])
})
save(marker_genelist,file = "marker_genelist.RData")

##############
#3.compute the tissue marker expression levels for each samples
##########
tissue_speci_expr<-tapply(1:dim(data_mRNA)[1], as.factor(data_mRNA$Specific_exression_tissue), function(x){
  a<-apply(data_mRNA[x,1:116],2,mean)
  return(as.data.frame(unlist(a)))
})

tissue_speci_expr<-as.data.frame(tissue_speci_expr)
rownames(tissue_speci_expr)<-colnames(data_mRNA)[1:116]
median<-apply(tissue_speci_expr,2,median)
sort(median,decreasing = T)
###stem cell

bladder_csc<-c("ALDH1A1","PROM1", "POU5F1","CD24", "CD44", "CD47","CD44", "MUC1","SOX2")
kidney_csc<-c("CXCR4","PROM1")
Mstem_cell<-read.csv("CellMarker_Mstemcell.csv")
Adipose_sc<-unique(c("ENG", "NT5E", "THY1","ENG", "CD14", "ITGB1", "CD34", "CD44", "PTPRC", "NT5E", "THY1","PECAM1"))

marker_genelist$MSC<-Adipose_sc
save(marker_genelist,file = "E:/Exosomes/runtime/1.Cell_marker/marker_genelist.RData")
#Adipose tissue,Bone marrow
#output
for (i in names(marker_genelist)){
  a<-matrix(c(i,paste0(marker_genelist[[i]],collapse = ",")),nrow = 1)
  
  write.table(a,file = "Tissue_marker_lists.txt",
              append =TRUE,quote = FALSE,
              col.names = FALSE,
              row.names = FALSE)
}

##################
#4.data frame for cancer group and clinical features
###############
table(colnames(data_namesfpkm_log)==clinical$Ref.)
data_namesfpkm_log<-data_namesfpkm_log[,clinical$Ref.]
intersect(bladder_csc,rownames(data_namesfpkm_log))
Msc_expr<-data_namesfpkm_log[Adipose_sc,]
Msc_mean<-apply(Msc_expr,2,mean)

bladder_csc_expr<-data_namesfpkm_log[intersect(bladder_csc,rownames(data_namesfpkm_log)),]
bladder_csc_mean<-apply(bladder_csc_expr,2,mean)

kidney_csc_expr<-data_namesfpkm_log[intersect(kidney_csc,rownames(data_namesfpkm_log)),]
kidney_csc_mean<-apply(kidney_csc_expr,2,mean)

stem_cell_df<-data.frame(bladder_cancerstem=bladder_csc_mean,kidney_cancerstem=kidney_csc_mean,Mesenchymal_stem=Msc_mean,Tumor_Type=clinical$Tumor.Type)

table(rownames(tissue_speci_expr)==rownames(stem_cell_df))

stem_cell_df<-stem_cell_df[rownames(tissue_speci_expr),]
tissue_speci_expr$MSC<-stem_cell_df$Mesenchymal_stem
tissue_speci_expr$samples<-rownames(tissue_speci_expr)
tissue_speci_expr<-tissue_speci_expr[,-1]

tissue_speci_expr<-tissue_speci_expr[clinical$Ref.,]
tissue_speci_expr2<-tissue_speci_expr
tissue_speci_expr2$gender<-clinical$Gender
tissue_speci_expr2$`age>60`<-clinical$Age>60
tissue_speci_expr2$smoking<- !is.na(clinical$Years.of.Smoking)
tissue_speci_expr2$Pathologic.Stage<-clinical$Pathologic.Stage
tissue_speci_expr2$Pathologic.Stage[clinical$Pathologic.Stage %in% c("I-II","IIIb","III+","IIIa","IIIa+")]<-"III"
tissue_speci_expr2$Pathologic.Stage[clinical$Pathologic.Stage %in% "I-II"]<-"II"

tissue_speci_expr2$Pathologic.Stage[clinical$Pathologic.Stage %in% "NA"]<-NA
#progress tissues for sex
tissue_speci_expr2$Cervix[which(tissue_speci_expr2$gender=="Male")]<-NA
tissue_speci_expr2$Fallopian.Tube[which(tissue_speci_expr2$gender=="Male")]<-NA
tissue_speci_expr2$Ovary[which(tissue_speci_expr2$gender=="Male")]<-NA
tissue_speci_expr2$Vagina[which(tissue_speci_expr2$gender=="Male")]<-NA
tissue_speci_expr2$Prostate[which(tissue_speci_expr2$gender=="Female")]<-NA
tissue_speci_expr2$Testis[which(tissue_speci_expr2$gender=="Female")]<-NA
tissue_speci_expr2$Uterus[which(tissue_speci_expr2$gender=="Male")]<-NA


group<-clinical$Tumor.Type
group[grepl("control",group)]<-"control"
tissue_speci_expr2$group <-group

a1<-which(clinical$Tumor.Type=="Bladder Cancer")
a2<-which(clinical$Tumor.Type=="Kidney Cancer")
a3<-which(clinical$Tumor.Type=="Bladder cancer control")
a4<-which(clinical$Tumor.Type=="Kidney cancer control")
a5<-which(clinical$Tumor.Type=="Shared control")

#############
#5.plot for all tissues
##############
#deal with outliers
df<-tissue_speci_expr2[,1:31]

stat_df<-lapply(df, function(y){
  Out_stat= boxplot.stats(y)
  #stat<-boxplot(y, plot=FALSE)$out
  return(Out_stat$stats)
})
stat_df<-as.data.frame(stat_df)
rownames(stat_df)<-c("minimum","Q1","Q2","Q3","maximum")
write.csv(stat_df,file = "boxplot_stat_df.csv")
### remove 50% of outliers
df2<-lapply(df, function(x){
  OutVals = boxplot(x)$out
  L<-length(OutVals)
  Nag<-sort(x[which(x %in% OutVals)],decreasing = T)[1:L]
  x[which(x %in% Nag)]<-NA
  return(x)
})
df2<-as.data.frame(df2)
rownames(df2)<-rownames(tissue_speci_expr)
df2$samples<-tissue_speci_expr$samples
df2$group<-tissue_speci_expr$group

ab<-as.data.frame(t(df2[,1:31]))
ab$tissue<-rownames(ab)
gg_median<-apply(tissue_speci_expr[,1:31],2,median)
ab$median<-gg_median

gg_mRNA<-melt(ab,id.vars=c("tissue","median"), variable.name="samples")
gg_midan_df<-data.frame(median=gg_median,tissue=names(gg_median))

#aes(x=fct_reorder(tissue, median,.desc =T)

pdf("mRNA_boxplot.pdf",width = 5,height = 8)
ggplot(gg_mRNA,aes(x=fct_reorder(tissue, median,.desc =F),y=value))+
  geom_boxplot(fill="#098154",outlier.size=0.3) +theme_bw()+
  #geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  #theme(axis.text.x = element_text(angle = 60,vjust = 1,hjust = 1))+
  ylab("Gene expression")+xlab("Tissue")+coord_flip()

dev.off()
###################
#6.plot for clinical features
####################
#calculate wilcox p values
#age/gender/smoking
df3<-tissue_speci_expr2[c(a3,a4,a5),]
gender_p<-lapply(colnames(tissue_speci_expr2)[1:31], function(t){
  a<-which(df3$gender=="Male")
  b<-which(df3$gender=="Female")
  
  wp = tryCatch({ wilcox.test(df3[a,t],df3[b,t])$p.value}, 
                     error = function(e) {NA})
  return(wp)
})
gender_p<-unlist(gender_p)
names(gender_p)<-colnames(tissue_speci_expr2)[1:31]
#age
a<-which(df3$`age>60`)
b<-which(!df3$`age>60`)
age_p<-lapply(colnames(tissue_speci_expr2)[1:31], function(t){
  wp = tryCatch({wilcox.test(df3[a,t],df3[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
age_p<-unlist(age_p)
names(age_p)<-colnames(tissue_speci_expr2)[1:31]
#smoking
a<-which(df3$smoking)
b<-which(!df3$smoking)
smoking_p<-lapply(colnames(tissue_speci_expr2)[1:31], function(t){
  wp = tryCatch({wilcox.test(df3[a,t],df3[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
smoking_p<-unlist(smoking_p)
names(smoking_p)<-colnames(tissue_speci_expr2)[1:31]

gg_clinical<-melt(df3,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")

p_gender <- ggplot(gg_clinical, aes(x = Tissue, y = value,fill = gender))+
  geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set2")+
  xlab("Gene Expression")+ylab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))

p_age <- ggplot(gg_clinical, aes(x = Tissue, y = value,fill = `age>60`))+
  geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set2")+
  ylab("Gene Expression")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),
        legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
p_smoking <- ggplot(gg_clinical, aes(x = Tissue, y = value,fill = smoking))+
  geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set2")+
  xlab("Gene Expression")+ylab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
###stage
df4<-tissue_speci_expr2[a1,]
gg_stage<-melt(df4,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")

p_stage_bladder <- ggplot(na.omit(gg_stage), aes(x = Tissue, y =value,fill=Pathologic.Stage)) + 
  geom_boxplot( outlier.size = 0.3,color="grey",size=0.1)+theme_bw()+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  labs( title="Bladder Cancer",y="Gene Expression")


df5<-tissue_speci_expr2[a2,]
df5<-df5[-which(rownames(df5)=="EVs.48"),]
df5<-df5[-which(rownames(df5)=="EVs.43"),]
gg_stage2<-melt(df5,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")
gg_stage2<-gg_stage2[,c("Pathologic.Stage" ,"samples","Tissue" ,"value")]
p_stage_kidney <- ggplot(na.omit(gg_stage2), aes(x = Tissue, y =value,fill=Pathologic.Stage)) + 
  geom_boxplot( outlier.size = 0.3,color="grey",size=0.1)+theme_bw()+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  labs( title="Kidney Cancer",y="Gene Expression")
###output figures
pdf("p_gender_boxplot.pdf",width = 8,height = 4)
p_gender
dev.off()
pdf("p_age_boxplot.pdf",width = 8,height = 4)
p_age
dev.off()
pdf("p_smoking_boxplot.pdf",width = 8,height = 4)
p_smoking
dev.off()

pdf("p_stage_bladder_boxplot.pdf",width = 10,height = 4)
p_stage_bladder
dev.off()
pdf("p_stage_kidney_boxplot.pdf",width = 10,height = 4)
p_stage_kidney
dev.off()

###################
#7.plot of comparision between cancer and control
##################
tissue_speci_expr<-tissue_speci_expr[clinical$Ref.,]
table(rownames(tissue_speci_expr)==clinical$Ref.)
length(intersect(rownames(tissue_speci_expr),clinical$Ref.))
group<-clinical$Tumor.Type
group[grepl("control",group)]<-"control"
tissue_speci_expr$group <-group

a1<-which(clinical$Tumor.Type=="Bladder Cancer")
a2<-which(clinical$Tumor.Type=="Kidney Cancer")
a3<-which(clinical$Tumor.Type=="Bladder cancer control")
a4<-which(clinical$Tumor.Type=="Kidney cancer control")
a5<-which(clinical$Tumor.Type=="Shared control")

kidney_mat<-tissue_speci_expr[c(a2,a4),]
#计算显著性p值
a<-which(kidney_mat$group=="Kidney Cancer")
b<-which(kidney_mat$group=="control")
kidney_p<-lapply(colnames(kidney_mat)[1:31], function(t){
  wp = tryCatch({wilcox.test(kidney_mat[a,t],kidney_mat[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
kidney_p<-unlist(kidney_p)
names(kidney_p)<-colnames(kidney_mat)[1:31]

gg_kid<-melt(kidney_mat,id.vars = c("samples","group"))
#kidney
p3 <- ggplot(gg_kid, aes(x = variable, y = value,fill = group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set1",direction=-1)+
  ylab("Gene Expression")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))

blad_mat<-tissue_speci_expr[c(a1,a3),]
#blad_mat$group[which(blad_mat$group=="Shared control")]<-"Kidney cancer control"
#statistic p value
a<-which(blad_mat$group=="Bladder Cancer")
b<-which(blad_mat$group=="control")
Bladder_p<-lapply(colnames(blad_mat)[1:31], function(t){
  wp = tryCatch({wilcox.test(blad_mat[a,t],blad_mat[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
Bladder_p<-unlist(Bladder_p)
names(Bladder_p)<-colnames(blad_mat)[1:31]

gg_blad<-melt(blad_mat,id.vars = c("samples","group"))

#bladder
p4 <- ggplot(gg_blad, aes(x = variable, y =value,fill=group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set1")+
  ylab("Gene Expression")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
#figures output

pdf("expr_kidney_boxplot.pdf",width = 8,height = 8)
p3
dev.off()
pdf("expr_bladder_boxplot.pdf",width = 8,height = 4)
p4
dev.off()

#p values output
wilcoxp_value<-data.frame(kidney_Cancer_vs_Normal=kidney_p,Bladder_Cancer_vs_Normal=Bladder_p,gender=gender_p,age=age_p,smoking=smoking_p)
write.csv(wilcoxp_value,file = "SupplementFiles2_wilcoxPvalue.csv")
##radar plot
library(fmsb) 
kid<-kidney_mat[which(kidney_mat$group=="Kidney Cancer"),1:31]
kid_c<-kidney_mat[which(kidney_mat$group=="control"),1:31]
kid_df<-data.frame(KidneyCancer=apply(kid,2 , median),Control=apply(kid_c,2 , median))

kid_df<-kid_df[-which(kid_df$KidneyCancer<0.1 & kid_df$Control<0.1),]
kid_df$max<-rep(1,dim(kid_df)[1])
kid_df$min<-rep(0,dim(kid_df)[1])
kid_df<-kid_df[,c(3,4,1,2)]
kid_df<-as.data.frame(t(kid_df))

colors_border=c( rgb(0.8,0.2,0.5,0.9) ,rgb(0.2,0.5,0.5,0.9))
colors_in=c( rgb(0.8,0.2,0.5,0.4),rgb(0.2,0.5,0.5,0.4))
pdf("radar_kidney.pdf",width = 9)
radarchart( kid_df , axistype=1 , 
            pcol=colors_border , pfcol=colors_in,caxislabels=seq(0,1,0.2),
            cglcol="grey", cglty=1, cglwd=2,axislabcol="black" ,
            vlcex=0.7,calcex=0.7
)

legend(x=1, y=1, legend = rownames(kid_df[-c(1,2),]), bty = "n", pch=20 , col=colors_in , text.col = "#6F7069", cex=1.2, pt.cex=3)
dev.off()
#######
blad<-blad_mat[which(blad_mat$group=="Bladder Cancer"),1:31]
blad_c<-blad_mat[which(blad_mat$group=="control"),1:31]
blad_df<-data.frame(BladderCancer=apply(blad,2 , median),Control=apply(blad_c,2 , median))

blad_df<-blad_df[-which(blad_df$BladderCancer<0.1 & blad_df$Control<0.1),]
blad_df$max<-rep(1.2,dim(blad_df)[1])
blad_df$min<-rep(0,dim(blad_df)[1])
blad_df<-blad_df[,c(3,4,1,2)]
blad_df<-as.data.frame(t(blad_df))

colors_border=c( rgb(0.7,0.5,0.1,0.9),rgb(0.2,0.5,0.5,0.9))
colors_in=c( rgb(0.7,0.5,0.1,0.4),rgb(0.2,0.5,0.5,0.4))
pdf("radar_bladder.pdf",width = 9)
radarchart( blad_df , axistype=1 , 
            pcol=colors_border , pfcol=colors_in,caxislabels=seq(0,1.2,0.2),
            cglcol="grey", cglty=1, cglwd=2,axislabcol="black" ,
            vlcex=0.7,calcex=0.7
)

legend(x=1, y=1, legend = rownames(blad_df[-c(1,2),]), bty = "n", pch=20 , col=colors_in , text.col = "#6F7069", cex=1.2, pt.cex=3)
dev.off()

#########
#intersect for markers and predict biomarker

pre_Kidney<-read.table("E:/Exosomes/runtime/0.data_proess/pre_KidneyCancer.txt",header = T)
pre_bladder<-read.table("E:/Exosomes/runtime/0.data_proess/pre_bladder.txt",header = T)
De_Kidney<-read.table("E:/Exosomes/runtime/0.data_proess/De_KidneyCancer.txt",header = T)
De_bladder<-read.table("E:/Exosomes/runtime/0.data_proess/De_BladderCancer.txt",header = T)

marker_genelist$Bladder
marker_genelist$Kidney

intersect(marker_genelist$Bladder,pre_bladder)
intersect(marker_genelist$Bladder,De_bladder)

intersect(marker_genelist$Kidney,pre_Kidney)
intersect(marker_genelist$Kidney,De_Kidney)

library(org.Hs.eg.db) 
library(clusterProfiler)
eg_bladder <- bitr(De_bladder$BladderCancer, fromType="ENSEMBL", toType='SYMBOL', OrgDb="org.Hs.eg.db") 
head(eg)
eg_Kidney <- bitr(De_Kidney$KidneyCancer, fromType="ENSEMBL", toType='SYMBOL', OrgDb="org.Hs.eg.db") 

k<- bitr(marker_genelist$Kidney, fromType="SYMBOL", toType='ENSEMBL', OrgDb="org.Hs.eg.db") 
setdiff(marker_genelist$Kidney,unique(k$SYMBOL))
#c("ENSG00000278998","ENSG00000215859",)
intersect(marker_genelist$Kidney,eg_Kidney$SYMBOL)
intersect(marker_genelist$Bladder,eg_bladder$SYMBOL)

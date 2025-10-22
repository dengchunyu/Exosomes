##################
#利用新下载的组织marker计算gsva得分
#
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
load("E:/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")
load("E:/Exosomes/runtime/0.data_proess/clinical.RData")
load("E:/Exosomes/runtime/5.gtex_tissue_analysis/marker_genelist_Gtextissue.RData")

data_namesfpkm_log<-data_namesfpkm_log[,clinical$Ref.]
group<-clinical$Tumor.Type
group[grepl("control",group)]<-"control"

a1<-which(clinical$Tumor.Type=="Bladder Cancer")
a2<-which(clinical$Tumor.Type=="Kidney Cancer")
a3<-which(clinical$Tumor.Type=="Bladder cancer control")
a4<-which(clinical$Tumor.Type=="Kidney cancer control")
a5<-which(clinical$Tumor.Type=="Shared control")
######################
#1.利用新下载的组织marker计算gsva得分
###########
gsva_matrix <- gsva(expr=as.matrix(data_namesfpkm_log),
                    gset.idx.list=marker_genelist3,
                    method='ssgsea')

#############
#2.比较癌症与正常组的差异
#########
gsva_df<-as.data.frame(t(gsva_matrix))
gsva_df$group<-group
gsva_df$samples<-rownames(gsva_df)
kidney_mat<-gsva_df[c(a2,a4),]

#计算显著性p值
a<-which(kidney_mat$group=="Kidney Cancer")
b<-which(kidney_mat$group=="control")
kidney_p<-lapply(colnames(kidney_mat)[1:11], function(t){
  wp = tryCatch({wilcox.test(kidney_mat[a,t],kidney_mat[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
kidney_p<-unlist(kidney_p)
names(kidney_p)<-colnames(kidney_mat)[1:11]

gg_kid<-melt(kidney_mat,id.vars = c("samples","group"))
#kidney
pk <- ggplot(gg_kid, aes(x = variable, y = value,fill = group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set1",direction=-1)+
  ylab("ssGSEA Sore")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
#####
#bladder
blad_mat<-gsva_df[c(a1,a3),]
#statistic p value
a<-which(blad_mat$group=="Bladder Cancer")
b<-which(blad_mat$group=="control")
Bladder_p<-lapply(colnames(blad_mat)[1:11], function(t){
  wp = tryCatch({wilcox.test(blad_mat[a,t],blad_mat[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
Bladder_p<-unlist(Bladder_p)
names(Bladder_p)<-colnames(blad_mat)[1:11]

gg_blad<-melt(blad_mat,id.vars = c("samples","group"))

#bladder
pb <- ggplot(gg_blad, aes(x = variable, y =value,fill=group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set1")+
  ylab("ssGSEA Sore")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
#figures output

pdf("ssgsea_kidney_boxplot.pdf",width = 8,height = 4)
pk
dev.off()
pdf("ssgsea_bladder_boxplot.pdf",width = 8,height = 4)
pb
dev.off()

########
#3.比较不同临床类型的差异
#######
gsva_df$gender<-clinical$Gender
gsva_df$`age>60`<-clinical$Age>60
gsva_df$smoking<- !is.na(clinical$Years.of.Smoking)
gsva_df$Pathologic.Stage<-clinical$Pathologic.Stage
gsva_df$Pathologic.Stage[clinical$Pathologic.Stage %in% c("IIIb","III+","IIIa","IIIa+","III","IV")]<-"III-IV"
#gsva_df$Pathologic.Stage[clinical$Pathologic.Stage %in% "I-II"]<-"II"

gsva_df$Pathologic.Stage[clinical$Pathologic.Stage %in% c("I","II")]<-"I-II"

gsva_df$Pathologic.Stage[clinical$Pathologic.Stage %in% "NA"]<-NA
#progress tissues for sex

df3<-gsva_df[c(a3,a4,a5),]

a<-which(df3$gender=="Male")
b<-which(df3$gender=="Female")

gender_p<-lapply(colnames(gsva_df)[1:11], function(t){
    
  wp = tryCatch({ wilcox.test(df3[a,t],df3[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
gender_p<-unlist(gender_p)
names(gender_p)<-colnames(gsva_df)[1:11]
#age
a<-which(df3$`age>60`)
b<-which(!df3$`age>60`)
age_p<-lapply(colnames(gsva_df)[1:11], function(t){
  wp = tryCatch({wilcox.test(df3[a,t],df3[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
age_p<-unlist(age_p)
names(age_p)<-colnames(gsva_df)[1:11]
#smoking
a<-which(df3$smoking)
b<-which(!df3$smoking)
smoking_p<-lapply(colnames(gsva_df)[1:11], function(t){
  wp = tryCatch({wilcox.test(df3[a,t],df3[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
smoking_p<-unlist(smoking_p)
names(smoking_p)<-colnames(gsva_df)[1:11]

gg_clinical<-melt(df3,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")

p_gender <- ggplot(gg_clinical, aes(x = Tissue, y = value,fill = gender))+
  geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set2")+
  ylab("ssGSEA score")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))

p_age <- ggplot(gg_clinical, aes(x = Tissue, y = value,fill = `age>60`))+
  geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set2")+
  ylab("ssGSEA score")+xlab("Tissue")+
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
  ylab("ssGSEA score")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
###stage
##bladder p
df4<-gsva_df[a1,]
a<-which(df4$Pathologic.Stage=="I-II")
b<-which(df4$Pathologic.Stage=="III-IV")
bladder_stage_p<-lapply(colnames(gsva_df)[1:11], function(t){
  wp = tryCatch({wilcox.test(df4[a,t],df4[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
smoking_p<-unlist(smoking_p)
names(smoking_p)<-colnames(gsva_df)[1:11]

##
gg_stage<-melt(df4,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")


p_stage_bladder <- ggplot(na.omit(gg_stage), aes(x = Tissue, y =value,fill=Pathologic.Stage)) + 
  geom_boxplot( outlier.size = 0.3,color="grey",size=0.1)+theme_bw()+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  labs( title="Bladder Cancer",y="ssGSEA score")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))

###kidney
df5<-gsva_df[a2,]
a<-which(df5$Pathologic.Stage=="I-II")
b<-which(df5$Pathologic.Stage=="III-IV")
kidney_stage_p<-lapply(colnames(gsva_df)[1:11], function(t){
  wp = tryCatch({wilcox.test(df5[a,t],df5[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
smoking_p<-unlist(smoking_p)
names(smoking_p)<-colnames(gsva_df)[1:11]



df5<-df5[-which(rownames(df5)=="EVs.48"),]
df5<-df5[-which(rownames(df5)=="EVs.43"),]
gg_stage2<-melt(df5,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")
gg_stage2<-gg_stage2[,c("Pathologic.Stage" ,"samples","Tissue" ,"value")]
p_stage_kidney <- ggplot(na.omit(gg_stage2), aes(x = Tissue, y =value,fill=Pathologic.Stage)) + 
  geom_boxplot( outlier.size = 0.3,color="grey",size=0.1)+theme_bw()+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  labs( title="Kidney Cancer",y="ssGSEA score")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))

###output figures
pdf("ssgsea_gender_boxplot.pdf",width = 6,height = 4)
p_gender
dev.off()
pdf("ssgsea_age_boxplot.pdf",width = 6,height = 4)
p_age
dev.off()
pdf("ssgsea_smoking_boxplot.pdf",width = 6,height = 4)
p_smoking
dev.off()

pdf("ssgsea_stage_bladder_boxplot.pdf",width = 6,height = 4)
p_stage_bladder
dev.off()
pdf("ssgsea_stage_kidney_boxplot.pdf",width = 6,height = 4)
p_stage_kidney
dev.off()

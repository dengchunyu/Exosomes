#################
setwd("E:/OneDrive/Exosomes/runtime/5.gtex_tissue_analysis")
source("E:/OneDrive/Exosomes/src/CIBERSORT-1.04_abs.R")
library(e1071)
library(parallel)
library(preprocessCore)
library(readr)
library(dplyr)
library("ggsci")
library(reshape)
library(ggplot2)
library(forcats)
library(ggplot2)
library(ggthemes)
library(ggpubr)
#load("E:/Exosomes/runtime/1.Cell_marker/marker_genelist.RData")

load("E:/OneDrive/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")
load("E:/OneDrive/Exosomes/runtime/0.data_proess/clinical.RData")

file="E:/OneDrive/Exosomes/data/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct"
exp <- read_tsv(file) #%>% rename(Description=GeneName)
TissueMarker<-read.delim("TissueMarker_TissGDB.txt")
TissueMarker<-unique(TissueMarker[,c(1,3)])
#write.table(TissueMarker,file = "TableS.TissueMarker.txt")
marker_genelist<-tapply(TissueMarker$Gene,as.factor(TissueMarker$tissue), function(ti){
  return(ti)
})
names(marker_genelist)[1]<-"Esophagus"
names(marker_genelist)[21]<-"Thyroid"

########################################################
#一、整合尿液外泌体中的溯源结果

#############
#1.构造特征矩阵
##########
gtex_exp_tissue<-exp

a1<-grepl("Adipose",colnames(exp))
gtex_exp_tissue$Adipose<- apply(exp[,a1],1,mean)

a2<-grepl("Artery",colnames(exp))
gtex_exp_tissue$Artery<- apply(exp[,a2],1,mean)

a3<-grepl("Brain",colnames(exp))
gtex_exp_tissue$Brain<- apply(exp[,a3],1,mean)

a5<-grepl("Colon",colnames(exp))
gtex_exp_tissue$Colon<- apply(exp[,a5],1,mean)

a6<-grepl("Esophagus",colnames(exp))
gtex_exp_tissue$Esophagus<- apply(exp[,a6],1,mean)

a7<-grepl("Heart",colnames(exp))
gtex_exp_tissue$Heart<- apply(exp[,a7],1,mean)

a8<-grepl("Kidney",colnames(exp))
gtex_exp_tissue$Kidney<- apply(exp[,a8],1,mean)

a9<-grepl("Muscle",colnames(exp))
gtex_exp_tissue$Muscle<- apply(exp[,a9],1,mean)
colnames(gtex_exp_tissue)[5]<-"Adrenal_Gland"
t_names<-intersect(names(marker_genelist),colnames(gtex_exp_tissue))
t_names<- setdiff(t_names,c("Uterus","Vagina","Prostate","Fallopian Tube","Testis","Ovary"))
marker_genelist2<-marker_genelist[t_names]
gtex_exp_tissue<-gtex_exp_tissue[,t_names]
gtex_exp_tissue$gene<-exp$Description
rownames(gtex_exp_tissue)<-gtex_exp_tissue$gene

exprSet<-arrange(gtex_exp_tissue)  #把表达量的平均值按从大到小排序
exprSet<-distinct(exprSet,gene,.keep_all = T) # symbol留下第一个
rownames(exprSet)<-exprSet$gene
gtex_exp_tissue<-as.data.frame(exprSet)
gtex_exp_tissue<-dplyr::select(gtex_exp_tissue,-gene) #反向选择去除rowMean这一列

##每个组织的marker基因选取表达平均值top50的基因（不满50的全选）
marker_genelist2<-marker_genelist[colnames(gtex_exp_tissue)]

marker_genelist3<-lapply(marker_genelist2, function(gene){
  if(length(gene)>50){
    exp_gene<-apply(gtex_exp_tissue[gene,],1,mean)
    gene<-gene[order(exp_gene,decreasing = T)[1:50]]
  }
  return(gene)
})

Tmarker_gene<-lapply(names(marker_genelist3), function(x){
  G<-marker_genelist3[[x]]
  G<-paste0(G,collapse = ";")
  return(c(x,G))
})
Tmarker_gene<-t(as.data.frame(Tmarker_gene))
rownames(Tmarker_gene)<-1:18
write.csv(Tmarker_gene,file = "Tissue_marker_genelist.csv")

marker_gene<-intersect(unlist(marker_genelist3),rownames(gtex_exp_tissue))

gtex_mat<-gtex_exp_tissue[marker_gene,]
save(marker_genelist3,file="marker_genelist_Gtextissue.RData")
write.table(gtex_mat,file = "gtex_mat.txt",quote = F,sep = "\t")
write.table(data_namesfpkm_log,file = "data_namesfpkm_log.txt",quote = F,sep = "\t")
save(gtex_mat,file = "D:/OneDrive/Exosomes/runtime/5.gtex_tissue_analysis/gtex_mat.RData")
#####################
#2.计算cibersort结果
###############
#results <- CIBERSORT('sig_matrix_file.txt','mixture_file.txt', perm, QN, absolute, abs_method)
decon_tissue_result<-CIBERSORT(sig_matrix=gtex_mat, mixture_file=data_namesfpkm_log, 
                             file_out="E:/OneDrive/Exosomes/runtime/5.gtex_tissue_analysis",
                             cancer="",
                             perm=500, QN=T, absolute=T, abs_method="sig.score")

save(decon_tissue_result,file = "decon_tissue_result.RData")
write.csv(decon_tissue_result,file = "SupplementFile.decon_tissue_result.csv")

##################
#3.整体结果箱式图展示
##################
#deal with outliers
df<-decon_tissue_result[,1:length(t_names)]

ab<-as.data.frame(t(df))
ab<-lapply(ab, function(x){
  x[x>1]<-1
  return(x)
})
ab<-as.data.frame(ab)
rownames(ab)<-colnames(df)
#rownames(ab)[6]<-"Endothelial.cell(EMT)"
ab$Tissue<-rownames(ab)

gg_mean<-apply(df,2,mean)
ab$mean<-gg_mean

gg_Tissue<-melt(ab,id.vars=c("Tissue","mean"), variable.name="samples")
#gg_median_df<-data.frame(mean=gg_median,Cell=ab$Tissue)

#aes(x=fct_reorder(tissue, mean,.desc =T)

pdf("Tissue_decon_boxplot.pdf",width = 8,height = 8)
ggplot(gg_Tissue,aes(x=fct_reorder(Tissue, mean,.desc =F),y=value))+
  geom_boxplot(fill="#098154",outlier.size=0.3) +theme_bw()+
  #
  #geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  #theme(axis.text.x = element_text(angle = 60,vjust = 1,hjust = 1))+
  ylab("absolute Proportion")+xlab("Tissue")+coord_flip()

dev.off()

###################
#7.plot of comparision between cancer and control
##################

df<-df[clinical$Ref.,]

table(rownames(df)==clinical$Ref.)
length(intersect(rownames(df),clinical$Ref.))
group<-clinical$Tumor.Type
group[grepl("control",group)]<-"control"
group_df<- as.data.frame(df)
group_df$group <- unlist(group)

a1<-which(clinical$Tumor.Type=="Bladder Cancer")
a2<-which(clinical$Tumor.Type=="Kidney Cancer")
a3<-which(clinical$Tumor.Type=="Bladder cancer control")
a4<-which(clinical$Tumor.Type=="Kidney cancer control")
a5<-which(clinical$Tumor.Type=="Shared control")

kidney_mat<-group_df[c(a2,a4),]
#计算显著性p值
a<-which(kidney_mat$group=="Kidney Cancer")
b<-which(kidney_mat$group=="control")
kidney_p<-lapply(colnames(kidney_mat)[1:length(t_names)], function(t){
  wp = tryCatch({wilcox.test(kidney_mat[a,t],kidney_mat[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
kidney_p<-unlist(kidney_p)
names(kidney_p)<-colnames(kidney_mat)[1:length(t_names)]
kidney_mat$samples<-rownames(kidney_mat)
gg_kid<-melt(kidney_mat,id.vars = c("samples","group"))
#kidney
library(ggthemes)
library(ggpubr)
library(hrbrthemes)
library(ggstatsplot)
p3 <- ggplot(gg_kid, aes(x = variable, y = value,fill = group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set1",direction=-1)+
  ylab("Proportion")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))


#############################
blad_mat<-group_df[c(a1,a3),]
#blad_mat$group[which(blad_mat$group=="Shared control")]<-"Kidney cancer control"
#statistic p value
a<-which(blad_mat$group=="Bladder Cancer")
b<-which(blad_mat$group=="control")
Bladder_p<-lapply(colnames(blad_mat)[1:length(t_names)], function(t){
  wp = tryCatch({wilcox.test(blad_mat[a,t],blad_mat[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
Bladder_p<-unlist(Bladder_p)
names(Bladder_p)<-colnames(blad_mat)[1:length(t_names)]
blad_mat$samples<-rownames(blad_mat)
gg_blad<-melt(blad_mat,id.vars = c("samples","group"))

#bladder
p4 <- ggplot(gg_blad, aes(x = variable, y =value,fill=group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set1")+
  ylab("Proportion")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
#figures output

pdf("GtexTissue_kidney_boxplot.pdf",width = 8,height = 5)
p3
dev.off()
pdf("GtexTissue_bladder_boxplot.pdf",width = 8,height = 5)
p4
dev.off()

#p values output
wilcoxp_value<-data.frame(kidney_Cancer_vs_Normal=kidney_p,Bladder_Cancer_vs_Normal=Bladder_p)
write.csv(wilcoxp_value,file = "SupplementFiles_GtexTissue_wilcoxPvalue.csv")
##radar plot
library(fmsb) 
kid<-kidney_mat[which(kidney_mat$group=="Kidney Cancer"),1:length(t_names)]
kid_c<-kidney_mat[which(kidney_mat$group=="control"),1:length(t_names)]
kid_df<-data.frame(KidneyCancer=apply(kid,2 , median),Control=apply(kid_c,2 , median))

kid_df<-kid_df[-which(kid_df$KidneyCancer<0.001 & kid_df$Control<0.001),]
kid_df$max<-rep(0.1,dim(kid_df)[1])
kid_df$min<-rep(0,dim(kid_df)[1])
kid_df<-kid_df[,c(3,4,1,2)]
kid_df<-as.data.frame(t(kid_df))

colors_border=c( rgb(0.8,0.2,0.5,0.9) ,rgb(0.2,0.5,0.5,0.9))
colors_in=c( rgb(0.8,0.2,0.5,0.4),rgb(0.2,0.5,0.5,0.4))
pdf("Gtex_radar_kidney.pdf",width = 9)
radarchart( kid_df , axistype=1, 
            pcol=colors_border , pfcol=colors_in,caxislabels=seq(0,0.2,0.05),
            cglcol="grey", cglty=1, cglwd=2,axislabcol="black" ,
            vlcex=0.7,calcex=0.7
)

legend(x=1, y=1, legend = rownames(kid_df[-c(1,2),]), bty = "n", pch=20 , col=colors_in , text.col = "#6F7069", cex=1.2, pt.cex=3)
dev.off()
#######
blad<-blad_mat[which(blad_mat$group=="Bladder Cancer"),1:length(t_names)]
blad_c<-blad_mat[which(blad_mat$group=="control"),1:length(t_names)]
blad_df<-data.frame(BladderCancer=apply(blad,2 , median),Control=apply(blad_c,2 , median))

blad_df<-blad_df[-which(blad_df$BladderCancer<0.001 & blad_df$Control<0.001),]
blad_df$max<-rep(0.1,dim(blad_df)[1])
blad_df$min<-rep(0,dim(blad_df)[1])
blad_df<-blad_df[,c(3,4,1,2)]
blad_df<-as.data.frame(t(blad_df))

colors_border=c( rgb(0.7,0.5,0.1,0.9),rgb(0.2,0.5,0.5,0.9))
colors_in=c( rgb(0.7,0.5,0.1,0.4),rgb(0.2,0.5,0.5,0.4))
pdf("Gtex_radar_bladder.pdf",width = 9)
radarchart( blad_df , axistype=1 , 
            pcol=colors_border , pfcol=colors_in,caxislabels=seq(0,0.1,0.02),
            cglcol="grey", cglty=1, cglwd=2,axislabcol="black" ,
            vlcex=0.7,calcex=0.7
)

legend(x=1, y=1, legend = rownames(blad_df[-c(1,2),]), bty = "n", pch=20 , col=colors_in , text.col = "#6F7069", cex=1.2, pt.cex=3)
dev.off()

###############################################################
#2.两个癌症的尿液外泌体溯源结果的比较
blca<-clinical$Ref.[clinical$Tumor.Type=="Bladder Cancer"]
kica<-clinical$Ref.[clinical$Tumor.Type=="Kidney Cancer"]
#对去卷积结果进行癌症分组
blca_decon<-ab[,blca]
gg_mean_blca<-apply(blca_decon,1,mean)
blca_decon$mean<-gg_mean_blca
blca_decon$tissue<-rownames(blca_decon)

kica_decon<-ab[,kica]
gg_mean_kica<-apply(kica_decon,1,mean)
kica_decon$mean<-gg_mean_kica
kica_decon$tissue<-rownames(kica_decon)

###为画图做准备，计算
gg_blca<-melt(blca_decon,id.vars=c("tissue","mean"), variable.name="samples")
gg_kica<-melt(kica_decon,id.vars=c("tissue","mean"), variable.name="samples")

pblca<-ggplot(gg_blca,aes(x=tissue,y=value))+
  geom_boxplot(fill="#E64B35FF",outlier.size=0.3) +theme_bw()+
  #
  #geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  #theme(axis.text.x = element_text(angle = 60,vjust = 1,hjust = 1))+
  ylab("absolute Proportion")+xlab("Tissue")+labs(title="Bladder Cancer")+coord_flip()


pkica<-ggplot(gg_kica,aes(x=tissue,y=value))+
  geom_boxplot(fill="#4DBBD5FF",outlier.size=0.3) +theme_bw()+
  #
  #geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  #theme(axis.text.x = element_text(angle = 60,vjust = 1,hjust = 1))+
  ylab("absolute Proportion")+xlab("Tissue")+labs(title="Kidney Cancer")+coord_flip()
library(ggpubr) 
pdf("cancer_Tissuedecon_result.pdf")
ggarrange(pblca, pkica,           
          labels = c("A", "B"),           
          ncol = 2, nrow = 1)
dev.off()
#####
#比较箱式图
#######
gg_kica$type<-rep("Kidney Cancer",nrow(gg_kica))
gg_blca$type<-rep("Bladder Cancer",nrow(gg_blca))
gg_compare<-rbind(gg_kica,gg_blca)
p4 <- ggplot(gg_compare, aes(x = tissue, y = value,fill = type))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_npg()+
  ylab("Proportion")+xlab("Tissue")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
pdf("tissue_cancer_compare.pdf")
p4
dev.off()


# #####################################
# table(colnames(data_namesfpkm_log)==clinical$Ref.)
# data_namesfpkm_log<-data_namesfpkm_log[,clinical$Ref.]
# intersect(bladder_csc,rownames(data_namesfpkm_log))
# 
# group_df<-group_df[clinical$Ref.,]
# group_df2<-group_df
# group_df2$gender<-clinical$Gender
# group_df2$`age>60`<-clinical$Age>60
# group_df2$smoking<- !is.na(clinical$Years.of.Smoking)
# group_df2$Pathologic.Stage<-clinical$Pathologic.Stage
# group_df2$Pathologic.Stage[clinical$Pathologic.Stage %in% c("I-II","IIIb","III+","IIIa","IIIa+")]<-"III"
# group_df2$Pathologic.Stage[clinical$Pathologic.Stage %in% "I-II"]<-"II"
# 
# group_df2$Pathologic.Stage[clinical$Pathologic.Stage %in% "NA"]<-NA
# #progress tissues for sex
# # group_df2$Cervix[which(group_df2$gender=="Male")]<-NA
# # group_df2$Fallopian.Tube[which(group_df2$gender=="Male")]<-NA
# # group_df2$Ovary[which(group_df2$gender=="Male")]<-NA
# # group_df2$Vagina[which(group_df2$gender=="Male")]<-NA
# # group_df2$Prostate[which(group_df2$gender=="Female")]<-NA
# # group_df2$Testis[which(group_df2$gender=="Female")]<-NA
# # group_df2$Uterus[which(group_df2$gender=="Male")]<-NA
# 
# 
# group<-clinical$Tumor.Type
# group[grepl("control",group)]<-"control"
# group_df2$group <-group
# 
# a1<-which(clinical$Tumor.Type=="Bladder Cancer")
# a2<-which(clinical$Tumor.Type=="Kidney Cancer")
# a3<-which(clinical$Tumor.Type=="Bladder cancer control")
# a4<-which(clinical$Tumor.Type=="Kidney cancer control")
# a5<-which(clinical$Tumor.Type=="Shared control")
# 
# 
# ###################
# #6.plot for clinical features
# ####################
# #calculate wilcox p values
# #age/gender/smoking
# df3<-group_df2[c(a3,a4,a5),]
# gender_p<-lapply(colnames(group_df2)[1:length(t_names)], function(t){
#   a<-which(df3$gender=="Male")
#   b<-which(df3$gender=="Female")
#   
#   wp = tryCatch({ wilcox.test(df3[a,t],df3[b,t])$p.value}, 
#                 error = function(e) {NA})
#   return(wp)
# })
# gender_p<-unlist(gender_p)
# names(gender_p)<-colnames(group_df2)[1:length(t_names)]
# #age
# a<-which(df3$`age>60`)
# b<-which(!df3$`age>60`)
# age_p<-lapply(colnames(group_df2)[1:length(t_names)], function(t){
#   wp = tryCatch({wilcox.test(df3[a,t],df3[b,t])$p.value}, 
#                 error = function(e) {NA})
#   return(wp)
# })
# age_p<-unlist(age_p)
# names(age_p)<-colnames(group_df2)[1:length(t_names)]
# #smoking
# a<-which(df3$smoking)
# b<-which(!df3$smoking)
# smoking_p<-lapply(colnames(group_df2)[1:length(t_names)], function(t){
#   wp = tryCatch({wilcox.test(df3[a,t],df3[b,t])$p.value}, 
#                 error = function(e) {NA})
#   return(wp)
# })
# smoking_p<-unlist(smoking_p)
# names(smoking_p)<-colnames(group_df2)[1:length(t_names)]
# df3$samples<-rownames(df3)
# gg_clinical<-melt(df3,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")
# 
# p_gender <- ggplot(gg_clinical, aes(x = variable, y = value,fill = gender))+
#   geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
#   theme_bw()+scale_fill_brewer(palette = "Set2")+
#   xlab("Proportion")+ylab("Tissue")+
#   theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
#   stat_compare_means(method ="wilcox.test", 
#                      hide.ns=T,label="p.signif",
#                      color="red",size=5,
#                      symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
#                                        symbols = c("****", "***", "**", "*", "ns")))
# 
# p_age <- ggplot(gg_clinical, aes(x = variable, y = value,fill = `age>60`))+
#   geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
#   theme_bw()+scale_fill_brewer(palette = "Set2")+
#   ylab("Proportion")+xlab("Tissue")+
#   theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),
#         legend.position="right")+
#   stat_compare_means(method ="wilcox.test", 
#                      hide.ns=T,label="p.signif",
#                      color="red",size=5,
#                      symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
#                                        symbols = c("****", "***", "**", "*", "ns")))
# p_smoking <- ggplot(gg_clinical, aes(x = variable, y = value,fill = smoking))+
#   geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
#   theme_bw()+scale_fill_brewer(palette = "Set2")+
#   xlab("Proportion")+ylab("Tissue")+
#   theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
#   stat_compare_means(method ="wilcox.test", 
#                      hide.ns=T,label="p.signif",
#                      color="red",size=5,
#                      symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
#                                        symbols = c("****", "***", "**", "*", "ns")))
# ###stage
# group_df2$samples<-rownames(group_df2)
# 
# df4<-group_df2[a1,]
# gg_stage<-melt(df4,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")
# 
# p_stage_bladder <- ggplot(na.omit(gg_stage), aes(x = variable, y =value,fill=Pathologic.Stage)) + 
#   geom_boxplot( outlier.size = 0.3,color="grey",size=0.1)+theme_bw()+
#   theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
#   stat_compare_means(method ="kruskal.test", 
#                      hide.ns=T,label="p.signif",
#                      color="red",size=5,
#                      symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
#                                        symbols = c("****", "***", "**", "*", "ns")))+
#   labs( title="Bladder Cancer",y="Proportion",x="Tissue")
# 
# 
# df5<-group_df2[a2,]
# df5<-df5[-which(rownames(df5)=="EVs.48"),]
# df5<-df5[-which(rownames(df5)=="EVs.43"),]
# gg_stage2<-melt(df5,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Tissue")
# gg_stage2<-gg_stage2[,c("Pathologic.Stage" ,"samples","variable" ,"value")]
# p_stage_kidney <- ggplot(na.omit(gg_stage2), aes(x = variable, y =value,fill=Pathologic.Stage)) + 
#   geom_boxplot( outlier.size = 0.3,color="grey",size=0.1)+theme_bw()+
#   theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
#   stat_compare_means(method ="kruskal.test", 
#                      hide.ns=T,label="p.signif",
#                      color="red",size=5,
#                      symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
#                                        symbols = c("****", "***", "**", "*", "ns")))+
#   labs( title="Kidney Cancer",y="Gene Expression",x="Tissue")
# ###output figures
# pdf("p_gender_boxplot.pdf",width = 8,height = 4)
# p_gender
# dev.off()
# pdf("p_age_boxplot.pdf",width = 8,height = 4)
# p_age
# dev.off()
# pdf("p_smoking_boxplot.pdf",width = 8,height = 4)
# p_smoking
# dev.off()
# 
# pdf("p_stage_bladder_boxplot.pdf",width = 10,height = 4)
# p_stage_bladder
# dev.off()
# pdf("p_stage_kidney_boxplot.pdf",width = 10,height = 4)
# p_stage_kidney
# dev.off()
# 
###################
#计算样本比例
#################
a1<-which(clinical$Tumor.Type=="Bladder Cancer")
a2<-which(clinical$Tumor.Type=="Kidney Cancer")
a3<-which(clinical$Tumor.Type=="Bladder cancer control")
a4<-which(clinical$Tumor.Type=="Kidney cancer control")
a5<-which(clinical$Tumor.Type=="Shared control")

decon_tissue_result2<-decon_tissue_result[,1:11]
decon_tissue_result2<-decon_tissue_result2[clinical$Ref.,]

all_proportion<-apply(decon_tissue_result2,2,function(x) length(which(x >= 0.01))/116)

kidney_c<-apply(decon_tissue_result2[c(a2),],2,function(x) length(which(x >= 0.01))/length(a2))
kidney_t<-apply(decon_tissue_result2[a4,],2,function(x) length(which(x >= 0.01))/length(a4))

bladder_c<-apply(decon_tissue_result2[a1,],2,function(x) length(which(x >= 0.01))/length(a1))
bladder_t<-apply(decon_tissue_result2[c(a3),],2,function(x) length(which(x >= 0.01))/length(c(a3)))

lnc_positive_df<-data.frame(Tissue=names(kidney_c),
                            `Kidney Cancer`=kidney_c,
                            `Kidney Control`=kidney_t,
                            `Bladder Cancer`=bladder_c,
                            `Bladder Control`=bladder_t,
                            All=all_proportion)
lnc_positive_df<-lnc_positive_df[c("Bladder","Lung","Colon",
                                   "Brain","Thyroid","Adrenal.Gland",
                                   "Esophagus","Kidney","Stomach",
                                   "Liver","Pancreas"),]
##
#热图

library(gplots)
library(RColorBrewer)
coul <- colorRampPalette(brewer.pal(8, "OrRd"))(25)#换个好看的颜色
Ca<-as.matrix(lnc_positive_df[,c(6,2:5)])

hM <- format(round(Ca, 2))#对数据保留2位小数
pdf("heatmap_lncRNA.pdf")
heatmap.2(Ca,
          trace="none",#不显示trace
          col=coul,#修改热图颜色
          density.info = "none",#图例取消density
          key.xlab ='Positive Ratio',
          key.title = "LncRNA",
          main = "LncRNA",
          cexRow = 1.2,cexCol = 1.2,#修改横纵坐标字体
          Rowv = F,Colv = F, #去除聚类
          margins = c(8, 18),
          cellnote = hM,notecol='black'#添加相关系数的值及修改字体颜色
)
dev.off()




#############
setwd("D:/OneDrive/Exosomes/runtime/6.HCL_cell_analysis")
source("D:/OneDrive/Exosomes/src/CIBERSORT-1.04_abs.R")
library(e1071)
library(parallel)
library(preprocessCore)
library(readr)
library(dplyr)
library(reshape)
library(ggplot2)
library(forcats)
load("D:/OneDrive/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")
load("D:/OneDrive/Exosomes/runtime/0.data_proess/clinical.RData")

HCL_average_expression<-read.csv("E:/Exosomes/data/HCL_102_average_expression.csv",row.names = 1)
HCL_cell_Info<-read.table("E:/Exosomes/data/HCL_Fig1_cell_Info.txt",sep = "\t",header = T)
cluster_markers_HCL<-read.csv("E:/Exosomes/runtime/2.deconclution/cluster_markers_HCL.csv")
##############

HCL_cell_cluster<-HCL_cell_Info[which(HCL_cell_Info$stage=="Adult"),c("cluster","celltype")]
HCL_cell_cluster<-unique(HCL_cell_cluster)

cells<-c(#"Epithelial cell",
         "Proliferating T cell",
         "Hepatocyte/Endodermal cell",
         "B cell","Macrophage",
         "Stromal cell","Basal cell",
         "Fibroblast","Dendritic cell",
         "Antigen presenting cell (RPS high)",
         "Neutrophil",#"Endothelial cell",
         "Monocyte","T cell","Mast cell",
         "Endothelial cell (endothelial to mesenchymal transition)",
         "Kidney intercalated cell",
         #"Enterocyte progenitor",
         "Smooth muscle cell",
         "Oligodendrocyte",
         "Proximal tubule progenitor",
         "Pancreas exocrine cell",
         "Thyroid follicular cell"
         )
HCL_cell_cluster<-HCL_cell_cluster[HCL_cell_cluster$celltype %in% cells,]
cl<-paste0("Cluster",HCL_cell_cluster$cluster)
Mean_cluster_expression<-tapply(cl,as.factor(HCL_cell_cluster$celltype), function(cluster){
  a<-HCL_average_expression[,cluster]
  if(length(cluster)>1){
    a<-apply(a, 1, mean)
  }
  a<-data.frame(a)
  rownames(a)<-rownames(HCL_average_expression)
  return(a)
})

Mean_cluster_expression<-as.data.frame(Mean_cluster_expression)
rownames(Mean_cluster_expression)<-rownames(HCL_average_expression)
##############
#
colnames(cluster_markers_HCL)
intersect(colnames(cluster_markers_HCL),cells)
cluster_markers_HCL2<-cluster_markers_HCL[,c(4,104,103,101,98,97,90,93,92,
                                                      89,86,85,84,82,81,76,75,73,72,70,
                                                      69,68,62,61,55,54,52,51,49,47,48,45,44,
                                                      39,40,41,38,37,36,35,34,31,30,27,25,
                                                      23,20,18,15,8,6,4,5)]
colnames(cluster_markers_HCL2)
cell_markers_HCL2<-list()
#cell_markers_HCL2$Epithelialcell<- unique(unlist(cluster_markers_HCL2[,c(4,13,23,27,36)]))
cell_markers_HCL2$Proliferating_Tcell<- unique(unlist(cluster_markers_HCL2[,25]))
cell_markers_HCL2$Hepatocyte_Endodermal_cell<- unique(unlist(cluster_markers_HCL2[,48]))
cell_markers_HCL2$B_cell<- unique(unlist(cluster_markers_HCL2[,c(3,35)]))
cell_markers_HCL2$Macrophage<- unique(unlist(cluster_markers_HCL2[,c(1,15,19,26,31,52)]))
cell_markers_HCL2$Stromal_cell<- unique(unlist(cluster_markers_HCL2[,c(5,24,37,43)]))
cell_markers_HCL2$Basal_cell<- unique(unlist(cluster_markers_HCL2[,c(16,20)]))
cell_markers_HCL2$Fibroblast<- unique(unlist(cluster_markers_HCL2[,c(18,34,38,47,51)]))
cell_markers_HCL2$Dendritic_cell<- unique(unlist(cluster_markers_HCL2[,c(6,45)]))
cell_markers_HCL2$APC_RPShigh<- unique(unlist(cluster_markers_HCL2[,33]))
cell_markers_HCL2$Neutrophil<- unique(unlist(cluster_markers_HCL2[,c(9,28,29)]))
#cell_markers_HCL2$Endothelial_cell<- unique(unlist(cluster_markers_HCL2[,46]))
cell_markers_HCL2$Monocyte<- unique(unlist(cluster_markers_HCL2[,c(41,49)]))
cell_markers_HCL2$T_cell<- unique(unlist(cluster_markers_HCL2[,c(44,50)]))
cell_markers_HCL2$Mast_cell<- unique(unlist(cluster_markers_HCL2[,10]))
cell_markers_HCL2$Endothelial_cell_EMT<- unique(unlist(cluster_markers_HCL2[,21]))
cell_markers_HCL2$Kidney_intercalated_cell<- unique(unlist(cluster_markers_HCL2[,2]))
#cell_markers_HCL2$Enterocyte_progenitor<- unique(unlist(cluster_markers_HCL2[,22]))
cell_markers_HCL2$Smooth_muscle_cell<- unique(unlist(cluster_markers_HCL2[,c(14,32,39)]))
cell_markers_HCL2$Oligodendrocyte<- unique(unlist(cluster_markers_HCL2[,42]))
cell_markers_HCL2$Proximal_tubule_progenitor<- unique(unlist(cluster_markers_HCL2[,11]))
cell_markers_HCL2$Pancreas_exocrine_cell<- unique(unlist(cluster_markers_HCL2[,30]))
cell_markers_HCL2$Thyroid_follicular_cell<- unique(unlist(cluster_markers_HCL2[,40]))


cell_markers_HCL3<-lapply(cell_markers_HCL2, function(gene){
  if(length(gene)>100){
    exp_gene<-apply(Mean_cluster_expression[gene,],1,mean)
    gene<-gene[order(exp_gene,decreasing = T)[1:100]]
  }
  return(gene)
})

Cmarker_gene<-lapply(names(cell_markers_HCL3), function(x){
  G<-cell_markers_HCL3[[x]]
  G<-paste0(G,collapse = ";")
  return(c(x,G))
})
Cmarker_gene<-t(as.data.frame(Cmarker_gene))
rownames(Cmarker_gene)<-1:20
write.csv(Cmarker_gene,file = "Cell_marker_genelist.csv")


marker_genes<-unique(unlist(cell_markers_HCL3))

Cell_HCL_deconv<-Mean_cluster_expression[marker_genes,]
save(Cell_HCL_deconv,file = "Cell_HCL_deconv.RData")
save(cell_markers_HCL3,file = "cell_markers_HCL.RData")
write.csv(cell_markers_HCL3,file = "Cellmarkers_HCL_dencon.csv")

decon_cell_result<-CIBERSORT(sig_matrix=Cell_HCL_deconv, mixture_file=data_namesfpkm_log, 
          file_out="E:/Exosomes/runtime/6.HCL_cell_analysis",
          cancer="",
          perm=500, QN=T, absolute=T, abs_method="sig.score")
save(decon_cell_result,file = "decon_cell_result.RData")
write.csv(decon_cell_result,file = "SupplementFile.decon_cell_result.csv")
##################
#3.整体结果箱式图展示
##################
#deal with outliers
df<-decon_cell_result[,1:length(cell_markers_HCL3)]

ab<-as.data.frame(t(df))
rownames(ab)[5]<-"Endothelial.cell(EMT)"
ab$Cell<-rownames(ab)

gg_median<-apply(df,2,median)
ab$median<-gg_median

gg_cell<-melt(ab,id.vars=c("Cell","median"), variable.name="samples")
gg_median_df<-data.frame(median=gg_median,Cell=ab$Cell)

#aes(x=fct_reorder(Cell, median,.desc =T)
pdf("cell_decon_boxplot.pdf",width = 8,height = 8)
ggplot(gg_cell,aes(x=fct_reorder(Cell, median,.desc =F),y=value))+
  geom_boxplot(fill="#098154",outlier.size=0.3,outlier.shape = NA) +theme_bw()+
  #geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  #theme(axis.text.x = element_text(angle = 60,vjust = 1,hjust = 1))+
  ylab("Proportion")+xlab("Cell")+coord_flip()

dev.off()

###################
#7.plot of comparision between cancer and control
##################
df<-df[clinical$Ref.,]
colnames(df)[5]<-"Endothelial.cell(EMT)"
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
kidney_p<-lapply(colnames(kidney_mat)[1:length(cell_markers_HCL3)], function(t){
  wp = tryCatch({wilcox.test(kidney_mat[a,t],kidney_mat[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
kidney_p<-unlist(kidney_p)
names(kidney_p)<-colnames(kidney_mat)[1:length(cell_markers_HCL3)]
kidney_mat$samples<-rownames(kidney_mat)
gg_kid<-melt(kidney_mat,id.vars = c("samples","group"))
#kidney
library(ggthemes)
library(ggpubr)
p3 <- ggplot(gg_kid, aes(x = variable, y = value,fill = group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set1",direction=-1)+
  ylab("Proportion")+xlab("Cell")+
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
Bladder_p<-lapply(colnames(blad_mat)[1:length(cell_markers_HCL3)], function(t){
  wp = tryCatch({wilcox.test(blad_mat[a,t],blad_mat[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
Bladder_p<-unlist(Bladder_p)
names(Bladder_p)<-colnames(blad_mat)[1:length(cell_markers_HCL3)]
blad_mat$samples<-rownames(blad_mat)
gg_blad<-melt(blad_mat,id.vars = c("samples","group"))

#bladder
p4 <- ggplot(gg_blad, aes(x = variable, y =value,fill=group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_brewer(palette = "Set1")+
  ylab("Proportion")+xlab("Cell")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
#figures output

pdf("Cell_kidney_boxplot.pdf",width = 8,height = 5)
p3
dev.off()
pdf("Cell_bladder_boxplot.pdf",width = 8,height = 5)
p4
dev.off()

#p values output
wilcoxp_value<-data.frame(kidney_Cancer_vs_Normal=kidney_p,Bladder_Cancer_vs_Normal=Bladder_p)
write.csv(wilcoxp_value,file = "SupplementFiles_Cell_wilcoxPvalue.csv")


################
#
library(ggsci)
library(ggthemes)
library(ggpubr)
library(hrbrthemes)
library(ggstatsplot)
gg_cancer<-rbind(gg_blad,gg_kid)

gg_cancer<-gg_cancer[gg_cancer$group %in% c("Bladder Cancer","Kidney Cancer"),]
p5 <- ggplot(gg_cancer, aes(x = variable, y =value,fill=group))+
  geom_boxplot(outlier.shape = NA)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  theme_bw()+scale_fill_npg()+
  ylab("Proportion")+xlab("Cell")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))

pdf("cancer_compare.pdf")
p5
dev.off()

##radar plot
library(fmsb) 
kid<-kidney_mat[which(kidney_mat$group=="Kidney Cancer"),1:length(cell_markers_HCL3)]
kid_c<-kidney_mat[which(kidney_mat$group=="control"),1:length(cell_markers_HCL3)]
kid_df<-data.frame(KidneyCancer=apply(kid,2 , median),Control=apply(kid_c,2 , median))

kid_df<-kid_df[-which(kid_df$KidneyCancer<0.001 & kid_df$Control<0.001),]
kid_df$max<-rep(0.2,dim(kid_df)[1])
kid_df$min<-rep(0,dim(kid_df)[1])
kid_df<-kid_df[,c(3,4,1,2)]
kid_df<-as.data.frame(t(kid_df))

colors_border=c( rgb(0.8,0.2,0.5,0.9) ,rgb(0.2,0.5,0.5,0.9))
colors_in=c( rgb(0.8,0.2,0.5,0.4),rgb(0.2,0.5,0.5,0.4))
pdf("Cell_radar_kidney.pdf",width = 9)
radarchart( kid_df , axistype=1, 
            pcol=colors_border , pfcol=colors_in,caxislabels=seq(0,0.2,0.05),
            cglcol="grey", cglty=1, cglwd=2,axislabcol="black" ,
            vlcex=0.7,calcex=0.7
)

legend(x=1, y=1, legend = rownames(kid_df[-c(1,2),]), bty = "n", pch=20 , col=colors_in , text.col = "#6F7069", cex=1.2, pt.cex=3)
dev.off()
#######
blad<-blad_mat[which(blad_mat$group=="Bladder Cancer"),1:length(cell_markers_HCL3)]
blad_c<-blad_mat[which(blad_mat$group=="control"),1:length(cell_markers_HCL3)]
blad_df<-data.frame(BladderCancer=apply(blad,2 , median),Control=apply(blad_c,2 , median))

blad_df<-blad_df[-which(blad_df$BladderCancer<0.001 & blad_df$Control<0.001),]
blad_df$max<-rep(0.2,dim(blad_df)[1])
blad_df$min<-rep(0,dim(blad_df)[1])
blad_df<-blad_df[,c(3,4,1,2)]
blad_df<-as.data.frame(t(blad_df))

colors_border=c( rgb(0.7,0.5,0.1,0.9),rgb(0.2,0.5,0.5,0.9))
colors_in=c( rgb(0.7,0.5,0.1,0.4),rgb(0.2,0.5,0.5,0.4))
pdf("Cell_radar_bladder.pdf",width = 9)
radarchart( blad_df , axistype=1 , 
            pcol=colors_border , pfcol=colors_in,caxislabels=seq(0,0.2,0.05),
            cglcol="grey", cglty=1, cglwd=2,axislabcol="black" ,
            vlcex=0.7,calcex=0.7
)

legend(x=1, y=1, legend = rownames(blad_df[-c(1,2),]), bty = "n", pch=20 , col=colors_in , text.col = "#6F7069", cex=1.2, pt.cex=3)
dev.off()

###################
library("scMappR")


# table(colnames(data_namesfpkm_log)==clinical$Ref.)
# data_namesfpkm_log<-data_namesfpkm_log[,clinical$Ref.]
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
# #progress Cells for sex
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
# gender_p<-lapply(colnames(group_df2)[1:23], function(t){
#   a<-which(df3$gender=="Male")
#   b<-which(df3$gender=="Female")
#   
#   wp = tryCatch({ wilcox.test(df3[a,t],df3[b,t])$p.value}, 
#                 error = function(e) {NA})
#   return(wp)
# })
# gender_p<-unlist(gender_p)
# names(gender_p)<-colnames(group_df2)[1:23]
# #age
# a<-which(df3$`age>60`)
# b<-which(!df3$`age>60`)
# age_p<-lapply(colnames(group_df2)[1:23], function(t){
#   wp = tryCatch({wilcox.test(df3[a,t],df3[b,t])$p.value}, 
#                 error = function(e) {NA})
#   return(wp)
# })
# age_p<-unlist(age_p)
# names(age_p)<-colnames(group_df2)[1:23]
# #smoking
# a<-which(df3$smoking)
# b<-which(!df3$smoking)
# smoking_p<-lapply(colnames(group_df2)[1:23], function(t){
#   wp = tryCatch({wilcox.test(df3[a,t],df3[b,t])$p.value}, 
#                 error = function(e) {NA})
#   return(wp)
# })
# smoking_p<-unlist(smoking_p)
# names(smoking_p)<-colnames(group_df2)[1:23]
# df3$samples<-rownames(df3)
# gg_clinical<-melt(df3,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Cell")
# 
# p_gender <- ggplot(gg_clinical, aes(x = variable, y = value,fill = gender))+
#   geom_boxplot(outlier.size = 0.3,color="grey",size=0.1)+#geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
#   theme_bw()+scale_fill_brewer(palette = "Set2")+
#   ylab("Proportion")+xlab("Cell")+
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
#   ylab("Proportion")+xlab("Cell")+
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
#   ylab("Proportion")+xlab("Cell")+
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
# gg_stage<-melt(df4,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Cell")
# 
# p_stage_bladder <- ggplot(na.omit(gg_stage), aes(x = variable, y =value,fill=Pathologic.Stage)) + 
#   geom_boxplot( outlier.size = 0.3,color="grey",size=0.1)+theme_bw()+
#   theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
#   stat_compare_means(method ="kruskal.test", 
#                      hide.ns=T,label="p.signif",
#                      color="red",size=5,
#                      symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
#                                        symbols = c("****", "***", "**", "*", "ns")))+
#   labs( title="Bladder Cancer",y="Proportion",x="Cell")
# 
# 
# df5<-group_df2[a2,]
# df5<-df5[-which(rownames(df5)=="EVs.48"),]
# df5<-df5[-which(rownames(df5)=="EVs.43"),]
# gg_stage2<-melt(df5,id.vars=c("Pathologic.Stage","samples","gender","age>60","smoking","group"), variable.name="Cell")
# gg_stage2<-gg_stage2[,c("Pathologic.Stage" ,"samples","variable" ,"value")]
# p_stage_kidney <- ggplot(na.omit(gg_stage2), aes(x = variable, y =value,fill=Pathologic.Stage)) + 
#   geom_boxplot( outlier.size = 0.3,color="grey",size=0.1)+theme_bw()+
#   theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
#   stat_compare_means(method ="kruskal.test", 
#                      hide.ns=T,label="p.signif",
#                      color="red",size=5,
#                      symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
#                                        symbols = c("****", "***", "**", "*", "ns")))+
#   labs( title="Kidney Cancer",y="Proportion",x="Cell")
# ###output figures
# pdf("p_gender_Cellboxplot.pdf",width = 8,height = 4)
# p_gender
# dev.off()
# pdf("p_age_Cellboxplot.pdf",width = 8,height = 4)
# p_age
# dev.off()
# 
# #######################
# #干细胞
# pdf("p_smoking_Cellboxplot.pdf",width = 8,height = 4)
# p_smoking
# dev.off()
# 
# pdf("p_stage_bladder_Cellboxplot.pdf",width = 10,height = 4)
# p_stage_bladder
# dev.off()
# pdf("p_stage_kidney_Cellboxplot.pdf",width = 10,height = 4)
# p_stage_kidney
# dev.off()


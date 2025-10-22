#'@description Visualize deconvolution result
#'@details 
#'@author DengChunyu
#'
#############
#1.load library and data input
#############
setwd("E:/Exosomes/runtime/2.deconclution")
load("E:/Exosomes/runtime/2.deconclution/decon_result2.0.RData")
library("ggplot2")
library("reshape2")
library(stringr)
library(ggthemes)
library(dplyr)
library(forcats)
library(ggpubr)
library(ggthemes)
library(scales)
library(RColorBrewer)
load("E:/Exosomes/runtime/0.data_proess/clinical.RData")

#######
#2.Integrate plot for all samples
#########
rownames(clinical)<-clinical$Ref.
table(clinical$Ref.==rownames(decon_result))
clinical<-clinical[rownames(decon_result),]
clinical$Histological.Type[clinical$Tumor.Type=="Bladder cancer control"]
group<-clinical$Tumor.Type

tissue_name<-lapply(colnames(decon_result[,1:14]), function(x){
  return(strsplit(x, split = "Adult",fixed=T)[[1]][2])
})

decon_result2<-as.data.frame(t(decon_result[,1:14]))
rownames(decon_result2)<-unlist(tissue_name)
median<-apply(decon_result2, 1, median)
decon_result2$tissue <- rownames(decon_result2)
decon_result2$median <-median

gg_decon<-melt(decon_result2, id.vars=c("tissue","median"),value.name="proportion")
color<-wsj_pal()(6)

pdf("deconvol_plot.pdf",width = 7,height = 4)
ggplot(gg_decon, aes(x=fct_reorder(tissue, median,.desc =T), y= proportion))+
  geom_boxplot(color=color[2],outlier.shape = NA)+theme_bw()+
  geom_point(position="jitter",pch=16,alpha=0.25,size=0.5)+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  xlab("Tissue")+ylab("Proportion")
dev.off()

decon_result3<-decon_result2[1:length(tissue),1:116]
##############
#3,plot for comparation for cancer and control
####################
tissue_name<-unlist(tissue_name)
decon_result3<-as.data.frame(t(decon_result3))
decon_result3$group<-group
decon_result3$samples<-rownames(decon_result3)
##
a<-which(decon_result3$group=="Kidney Cancer")
b<-which(decon_result3$group=="Kidney cancer control")
c<-which(decon_result3$group=="Bladder Cancer")
d<-which(decon_result3$group=="Bladder cancer control")
e<-which(decon_result3$group=="Shared control")
#wilcox p values
kidney_p<-lapply(colnames(decon_result3)[1:14], function(t){
  wp = tryCatch({wilcox.test(decon_result3[a,t],decon_result3[b,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
kidney_p<-unlist(kidney_p)
names(kidney_p)<-colnames(decon_result3)[1:14]

Bladder_p<-lapply(colnames(decon_result3)[1:14], function(t){
  wp = tryCatch({wilcox.test(decon_result3[c,t],decon_result3[d,t])$p.value}, 
                error = function(e) {NA})
  return(wp)
})
Bladder_p<-unlist(Bladder_p)
names(Bladder_p)<-colnames(decon_result3)[1:14]
cancer_p<-data.frame(kidney_wilcox_p,Bladder_wilcox_p)
write.csv(cancer_p,file = "SupplementFile5.wilcox_p.csv")

gg_decon<-melt(decon_result3, id.vars=c("group","samples"),value.name="proportion")
a1<-which(gg_decon$group=="Bladder Cancer")
a2<-which(gg_decon$group=="Bladder cancer control")
a3<-which(gg_decon$group=="Kidney Cancer")
a4<-which(gg_decon$group=="Kidney cancer control")
a5<-which(gg_decon$group=="Shared control")

###3.1 boxplot for different group
#Bladder
gg_Bladder<-gg_decon[c(a1,a2),]
##
gg_Bladder$group[which(gg_Bladder$group=="Shared control")]<-"Bladder cancer control"

p_b <- ggplot(gg_Bladder, aes(x = variable, y =proportion,fill=group))+
  geom_boxplot( outlier.size =0.5)+theme_bw()+scale_fill_brewer(palette = "Set1")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  xlab("Tissue")+ylab("Proportion")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
pdf("Bladder_compare.pdf",height = 4,width = 8)
p_b
dev.off()

gg_kidney<-gg_decon[c(a3,a4),]
gg_kidney$group[which(gg_kidney$group=="Shared control")]<-"Kidney cancer control"

p_k <- ggplot(gg_kidney, aes(x = variable, y =proportion,fill=group))+
  geom_boxplot(outlier.size =0.5)+theme_bw()+scale_fill_brewer(palette = "Set1")+
  xlab("Tissue")+ylab("Proportion")+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),legend.position="right")+
  stat_compare_means(method ="wilcox.test", 
                     hide.ns=T,label="p.signif",
                     color="red",size=5,
                     symnum.args= list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                                       symbols = c("****", "***", "**", "*", "ns")))
pdf("kidney_compare.pdf",height = 4,width = 8)
p_k
dev.off()

##########3.2 stackplot
b1<-brewer.pal(9, "BuGn")[3:9];b2<-brewer.pal(9,"Blues")[3:9]
colors<-c(b1,b2)
p3<-ggbarplot(gg_Bladder,x="samples",y="proportion",fill ="variable",color="variable",
              palette = colors)+xlab("Samples")+ylab("Proportion") 
p3<-p3+theme(axis.text.x = element_blank(),legend.position="right") 
p3<-p3+facet_wrap(~group,scales="free") 

p4<-ggbarplot(gg_kidney,x="samples",y="proportion",fill ="variable",color="variable",
              palette = colors) 
p4<-p4+theme(axis.text.x = element_blank(),legend.position="right") 
p4<-p4+facet_wrap(~group,scales="free") +xlab("Samples")+ylab("Proportion")
pdf("Bladder_stackplot.pdf",width = 9)
p3
dev.off()
pdf("kidney_stackplot.pdf",width = 9)
p4
dev.off()
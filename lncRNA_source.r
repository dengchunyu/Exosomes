###############
##筛选LNCrna的组织特异性marker
###########
#读取数据
library(readr)
library(dplyr)
library(reshape2)
setwd("E:/OneDrive/Exosomes/runtime/8.lncRNA_result")
lncRNA_ann<-read.delim(file = "E:/OneDrive/Exosomes/data/lncRNA_ann.txt")
table(lncRNA_ann$Specific_exression_tissue)
lncRNA_ann<-lncRNA_ann[lncRNA_ann$Specific_exression_tissue %in% 
               c("Bladder","Lung","Colon","Brain","Thyroid",
                 "Adrenal Gland","Esophagus","Kidney","Stomach",
                 "Liver","Pancreas"),]
file="E:/OneDrive/Exosomes/data/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct"
exp <- read_tsv(file)
gtex_exp_tissue<-exp
#rownames(gtex_exp_tissue)<-gtex_exp_tissue$Description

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
colnames(gtex_exp_tissue)[5]<-"Adrenal Gland"

t_names<-intersect(unique(lncRNA_ann$Specific_exression_tissue),colnames(gtex_exp_tissue))
gtex_exp_tissue<-gtex_exp_tissue[,t_names]
gtex_exp_tissue$gene<-exp$Description

rownames(gtex_exp_tissue)<-gtex_exp_tissue$gene

exprSet<-arrange(gtex_exp_tissue)  #把表达量的平均值按从大到小排序
exprSet<-distinct(exprSet,gene,.keep_all = T) # symbol留下第一个
rownames(exprSet)<-exprSet$gene
gtex_exp_tissue<-as.data.frame(exprSet)
gtex_exp_tissue<-dplyr::select(gtex_exp_tissue,-gene) #反向选择去除rowMean这一列

intersect(lncRNA_ann$Gene_name,rownames(gtex_exp_tissue))
#
gtex_exp_tissue<-gtex_exp_tissue[intersect(lncRNA_ann$Gene_name,rownames(gtex_exp_tissue)),]

gtex_exp_tissue<-gtex_exp_tissue[-which(apply(gtex_exp_tissue, 1, sum)==0),]
gtex_exp_tissue<-log2(gtex_exp_tissue+1)
######################
#计算
################
load("E:/OneDrive/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")
load("E:/OneDrive/Exosomes/runtime/0.data_proess/clinical.RData")

gtex_exp_tissue<-gtex_exp_tissue[intersect(rownames(data_namesfpkm_log),rownames(gtex_exp_tissue)),]
data_namesfpkm_log2<-data_namesfpkm_log[rownames(gtex_exp_tissue),]

lncRNA_specific<-lncRNA_ann[,c("Gene_name","Specific_exression_tissue")]

lncRNA<-intersect(lncRNA_specific$Gene_name,rownames(data_namesfpkm_log2))
lncRNA_specific<-lncRNA_specific[!duplicated(lncRNA_specific$Gene_name),]
rownames(lncRNA_specific)<-lncRNA_specific$Gene_name
lncRNA_specific<-lncRNA_specific[lncRNA,]
data_lncRNA<-data_namesfpkm_log2[lncRNA,]
data_lncRNA$Specific_exression_tissue<-lncRNA_specific$Specific_exression_tissue
data_lncRNA<-data_lncRNA[!is.na(data_lncRNA$Specific_exression_tissue),]

marker_df<-data.frame(gene=rownames(data_lncRNA),tissue=data_lncRNA$Specific_exression_tissue)
write.csv(table(marker_df$tissue),file = "LncRNA_marker.csv")
marker_df<-marker_df[order(marker_df$tissue),]
write.csv(marker_df,file = "LncRNA_markers.csv",row.names = F)

marker_genelist<-tapply(1:dim(marker_df)[1],as.factor(marker_df$tissue) , function(x){
  return(marker_df[x,1])
})
save(marker_genelist,file = "marker_genelist_lncRNA.RData")


tissue_speci_expr<-tapply(1:dim(data_lncRNA)[1], as.factor(data_lncRNA$Specific_exression_tissue), function(x){
  a<-apply(data_lncRNA[x,1:116],2,mean)
  return(as.data.frame(unlist(a)))
})

tissue_speci_expr<-as.data.frame(tissue_speci_expr)
rownames(tissue_speci_expr)<-colnames(data_lncRNA)[1:116]
median<-apply(tissue_speci_expr,2,median)
sort(median,decreasing = T)


table(colnames(data_namesfpkm_log2)==clinical$Ref.)
data_namesfpkm_log2<-data_namesfpkm_log2[,clinical$Ref.]


tissue_speci_expr$samples<-rownames(tissue_speci_expr)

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

group<-clinical$Tumor.Type
group[grepl("control",group)]<-"control"
tissue_speci_expr2$group <-group

a1<-which(clinical$Tumor.Type=="Bladder Cancer")
a2<-which(clinical$Tumor.Type=="Kidney Cancer")
a3<-which(clinical$Tumor.Type=="Bladder cancer control")
a4<-which(clinical$Tumor.Type=="Kidney cancer control")
a5<-which(clinical$Tumor.Type=="Shared control")

##################
#plot
#############
df<-tissue_speci_expr2[,1:11]

stat_df<-lapply(df, function(y){
  Out_stat= boxplot.stats(y)
  #stat<-boxplot(y, plot=FALSE)$out
  return(Out_stat$stats)
})
stat_df<-as.data.frame(stat_df)
rownames(stat_df)<-c("minimum","Q1","Q2","Q3","maximum")
write.csv(stat_df,file = "boxplot_lncRNA_stat_df.csv")
### remove 50% of outliers
# df2<-lapply(df, function(x){
#   OutVals = boxplot(x)$out
#   L<-length(OutVals)
#   Nag<-sort(x[which(x %in% OutVals)],decreasing = T)[1:L]
#   x[which(x %in% Nag)]<-NA
#   return(x)
# })
df2<-as.data.frame(df)
rownames(df2)<-rownames(tissue_speci_expr)
df2$samples<-tissue_speci_expr$samples
df2$group<-tissue_speci_expr$group

ab<-as.data.frame(t(df2[,1:11]))
ab$tissue<-rownames(ab)
gg_median<-apply(tissue_speci_expr[,1:11],2,median)
ab$median<-gg_median

gg_lncRNA<-melt(ab,id.vars=c("tissue","median"), variable.name="samples")
gg_midan_df<-data.frame(median=gg_median,tissue=names(gg_median))

#aes(x=fct_reorder(tissue, median,.desc =T)
library(ggplot2)
library(forcats)
library("reshape2")
library(stringr)
library(ggthemes)
library(ggthemes)
library(dplyr)
library(forcats)
library(ggpubr)
library(ggthemes)
library(scales)
library(RColorBrewer)
pdf("mRNA_boxplot.pdf",width = 5,height = 8)
ggplot(gg_lncRNA,aes(x=fct_reorder(tissue, median,.desc =F),y=value))+
  geom_boxplot(fill="#098154",outlier.size=0,outlier.alpha =0) +theme_bw()+
  #geom_point(position="jitter",pch=16,size=0.2,alpha=0.45)+
  #theme(axis.text.x = element_text(angle = 60,vjust = 1,hjust = 1))+
  ylab("Gene expression")+xlab("Tissue")+coord_flip()

dev.off()
color<-wsj_pal()(6)
gg_lncRNA$tissue<-factor(gg_lncRNA$tissue,levels = rev(c("Bladder","Lung","Colon",
                                                     "Brain","Thyroid","Adrenal.Gland",
                                                     "Esophagus","Kidney","Stomach",
                                                     "Liver","Pancreas")))
pdf("lncRNA_boxplot.pdf",width = 17)
ggplot(gg_lncRNA, aes(x=tissue, y= value))+
  geom_boxplot(color=color[2],outlier.shape = NA)+theme_bw()+
  #geom_point(position="jitter",pch=16,alpha=0.25,size=0.5)+
  #@theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  #scale_y_continuous(limits = c(0,1.5))+
  xlab("Tissue")+ylab("Gene expression")+coord_flip()
dev.off()

###############
#cancer vs control
###############

kidney_mat<-tissue_speci_expr2[c(a2,a4),c(1:12,17)]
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
gg_kid$group<-factor(gg_kid$group)
gg_kid$variable<-factor(gg_kid$variable)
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

all_proportion<-apply(tissue_speci_expr2[,1:11],2,function(x) length(which(x >= 0.01))/116)

kidney_c<-apply(tissue_speci_expr2[a2,1:11],2,function(x) length(which(x >= 0.01))/length(a2))
kidney_t<-apply(tissue_speci_expr2[a4,1:11],2,function(x) length(which(x >= 0.01))/length(a4))

bladder_c<-apply(tissue_speci_expr2[a1,1:11],2,function(x) length(which(x >= 0.01))/length(a1))
bladder_t<-apply(tissue_speci_expr2[a3,1:11],2,function(x) length(which(x >= 0.01))/length(a3))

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

####################
#
group<-clinical[,c("Tumor.Type","Ref.")]
heat_mat<-data_namesfpkm_log2
heat_mat<-heat_mat[,group$Ref.]

ac=data.frame(group=group$Tumor.Type)
#str_locate(ac$group,"control")
#ac$group[66:116]<-"Others controls"
heat_mat[heat_mat>10]=10


rownames(ac)=colnames(heat_mat)
annotation_colors<-ac
annotation_colors$group[which(annotation_colors$group=="Bladder Cancer")]<-"#E99497"
annotation_colors$group[which(annotation_colors$group=="Kidney Cancer")]<-"#01937C"
annotation_colors$group[which(annotation_colors$group=="Bladder cancer control")]<-"#FFC074"
annotation_colors$group[which(annotation_colors$group=="Kidney cancer control")]<-"#B6C867"
annotation_colors$group[which(annotation_colors$group=="Shared control")]<-"#FAF1E6"

#lapply(names(marker_sort), function(tissue){

pheatmap(heat_mat,show_colnames =F,
         color = colorRampPalette(c("white", "firebrick3"))(50),
         show_rownames = F,
         cluster_cols = T,
         annotation_colors=list(group=c("Bladder Cancer"="#E99497",
                                        "Bladder cancer control"="#FFC074",
                                        "Kidney Cancer"="#01937C",
                                        "Kidney cancer control"="#B6C867",
                                        "Shared control"="#FAF1E6")),
         cluster_rows=F,
         annotation_col=ac,
         #gaps_row=c(5,10,15,20,25,30,35,40,45,50,55),
         height=5,
         fontsize_row=8,
         filename = "heatmap_markerLncRNA.pdf") #列名注释信息为ac即分组信息

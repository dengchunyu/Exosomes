#'@description Construct signature matrix and compute proportions for tissues
#'@details CIBERSORT (https://cibersort.stanford.edu).
#'single-cell RNA-seq data from HCL(http://bis.zju.edu.cn/HCL/)
#'@import CIBERSORT-1.03.R
#'@author DengChunyu
#'
######################
#1,library packages, load data,and source code
###############
setwd("E:/Exosomes/runtime/2.deconclution")
source("E:/Exosomes/src/CIBERSORT-1.03.R")
library(e1071)
library(parallel)
library(preprocessCore)
load("E:/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")

HCL_average_expression<-read.csv("E:/Exosomes/data/HCL_102_average_expression.csv",row.names = 1)
HCL_cell_Info<-read.table("E:/Exosomes/data/HCL_Fig1_cell_Info.txt",sep = "\t",header = T)
cluster_markers_HCL<-read.table("E:/Exosomes/data/cluster_markers_HCL.txt",sep = "\t",header = T)
write.csv(cluster_markers_HCL,file = "E:/Exosomes/runtime/2.deconclution/cluster_markers_HCL.csv")
cluster_markers_HCL<-read.csv("E:/Exosomes/runtime/2.deconclution/cluster_markers_HCL.csv")
load("marker_genelist.RData")

################
#2.deal with HCL data frame for tissues
################
HCL_cell_Info<-HCL_cell_Info[,c("sample","cluster","stage")]
HCL_cell_Info<-HCL_cell_Info[HCL_cell_Info$stage=="Adult",]

#select cluster
cluster_names<-tapply(HCL_cell_Info$sample, factor(HCL_cell_Info$cluster), function(x){
  return(names(which.max(table(x))))
})
HCL_average_expression<-HCL_average_expression[,as.numeric(names(cluster_names))]

colnames(HCL_average_expression)<-cluster_names
#select tissues
tissue<-c("AdultKidney","AdultBladder","AdultAdrenalGland","AdultLung",
          "AdultProstate","AdultMuscle","AdultAdipose",
  "AdultSpleen","AdultThyroid",
  "AdultStomach","AdultPeripheralBlood","AdultPancreas","AdultLiver",
  "AdultHeart")
#integrate subcluster data
tissue_expr<-lapply(tissue, function(y){
  fa<-which(colnames(HCL_average_expression)==y)
  if(length(fa)>1){
    a<-HCL_average_expression[,fa]
    mean_a<-apply(a,1,mean)
  }else{
    mean_a<-HCL_average_expression[,fa]
  }

  return(mean_a)
})
HCL_average_expression2<-as.data.frame(tissue_expr)
colnames(HCL_average_expression2)<-tissue

##############
#3.Get tissue specific matrix, based on gene marker list
############
names(marker_genelist)
tissue2<-c("Kidney","Bladder","Adrenal Gland","Lung","Prostate","Muscle","Adipose",
           "Spleen","Thyroid","Stomach","Whole Blood","Pancreas","Liver","Heart")
marker_tissue2<-lapply(tissue2,function(t){
  a<-intersect(rownames(HCL_average_expression2),marker_genelist[[t]])
  return(a)
})
names(marker_tissue2)<-tissue2

allgene_markers_HCL<-unique(unlist(marker_tissue2))
for (i in 1:17) {
  print(length(tissue_specific_gene[[i]]))
}
####Go enrichment analysis
library(org.Hs.eg.db)
library(clusterProfiler)

Go_list<-lapply(marker_tissue2, function(tissue_gene){
  eg <- bitr(tissue_gene, fromType="SYMBOL", toType=c("ENTREZID","SYMBOL"), OrgDb="org.Hs.eg.db")
  
  go <-enrichGO(gene = eg$ENTREZID,
                   OrgDb=org.Hs.eg.db,
                   ont = "ALL",
                   pAdjustMethod = "BH",
                   minGSSize = 1,
                   pvalueCutoff = 1,
                   qvalueCutoff = 1,
                   readable = TRUE)
  return(as.data.frame(go@result))
})


gg_gp_df<-lapply(Go_list, function(x){
  return(as.vector(x[1,c("Description","p.adjust")]))
})
gg_gp_df<-matrix(unlist(gg_gp_df),byrow = T,ncol = 2)
colnames(gg_gp_df)<-c("Description","p.adjust")
# tissue_name<-lapply(names(Go_list), function(x){
#   return(strsplit(x, split = "Adult",fixed=T)[[1]][2])
# })

gg_gp_df2<-data.frame(Description=gg_gp_df[,1],p.adjust=gg_gp_df[,2])
gg_gp_df2$tissue<-names(Go_list)
gg_gp_df2$logadjp<- -log2(as.numeric(gg_gp_df2$p.adjust))
###
p<-ggplot(gg_gp_df2)+
  geom_bar(aes(x=Description,y=logadjp,fill=tissue),
           stat="identity")+ 
  theme(axis.text.x = element_text(size=6,vjust = 1, 
                                   hjust = 1, angle =45),
        panel.background=element_rect(color='black', fill='transparent'))+ 
  #scale_x_discrete(limits=factor(kegg_up_bar1[,2])) +
  theme_bw()+coord_flip()
pdf("barplot_go.pdf")
p
dev.off()
write.csv(gg_gp_df2,file = "go_tissue.csv")

#save the tissue specific matrix
save(tissue_specific_gene,file = "E:/Exosomes/runtime/2.deconclution/tissue_specific_gene.RData")
specifc_mat<-HCL_average_expression2[unlist(allgene_markers_HCL),]
write.table(specifc_mat,file = "E:/Exosomes/runtime/2.deconclution/21_tissue_specifc_mat.txt",quote = F,sep = "\t")

##################
#4. Compute deconvolution results
#################
length(intersect(rownames(data_namesfpkm_log),unlist(tissue_specific_gene)))
decon_result<-CIBERSORT(sig_matrix=specifc_mat, mixture_file=data_namesfpkm_log, perm=1000, QN=TRUE)

save(decon_result,file = "decon_result2.0.RData")
write.csv(decon_result,file = "SupplementFile4.deconvolve_proportion_result.csv")

################################
#计算细胞类型特异的特征矩阵

HCL_cell_cluster<-HCL_cell_Info[which(HCL_cell_Info$stage=="Adult"),c("cluster","celltype")]
HCL_cell_cluster<-unique(HCL_cell_cluster)

cells<-c("Epithelial cell","Proliferating T cell",
         "Hepatocyte/Endodermal cell",
         "B cell","Macrophage","Stromal cell","Basal cell",
"Fibroblast","Dendritic cell",
"Antigen presenting cell (RPS high)",
"Neutrophil","Endothelial cell",
"Monocyte","T cell","Mast cell",
"Fibroblast",
"Endothelial cell (endothelial to mesenchymal transition)")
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
cluster_markers_HCL2<-cluster_markers_HCL[,c(3,4,102,103,100,91,96,97,88,87,85,83,81,80,
79,75,74,72,71,70,69,68,61,60,54,48,51,53,50,48,47,41,44,43,40,
39,36,38,37,30,35,41,31,33,28,29,26,17,24,22,14,7,5)]
marker_genes<-unique(unlist(cluster_markers_HCL2))

Cell_HCL_data<-Mean_cluster_expression[marker_genes,]
save(Cell_HCL_data,file = "E:/Exosomes/runtime/3.scMapper/Cell_HCL_data")
write.csv(cluster_markers_HCL2,file = "E:/Exosomes/runtime/3.scMapper/Cellmarkers_HCL.csv")

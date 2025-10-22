#'基于组织类型top10的基因计算富集分析的通路
#'
#设置路径和导入包
library(ggplot2) 
library(ggthemes)
library(org.Hs.eg.db) 
#BiocManager::install("clusterProfiler")
#BiocManager::install("org.Hs.eg.db")
library(clusterProfiler) 
library(cowplot)
library(reshape2)
library(pheatmap)
library(RColorBrewer)
require(stringr)

setwd("E:/OneDrive/Exosomes/runtime/4.enrichment")

#'0.导入数据，表达数据和基因marker数据
load("E:/OneDrive/Exosomes/runtime/5.gtex_tissue_analysis/marker_genelist_Gtextissue.RData")
load("E:/OneDrive/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")
load("E:/OneDrive/Exosomes/runtime/0.data_proess/clinical.RData")
#'1.得到不同组织类型top10的基因
#MSC， bladder， Colon， Lung ，Kidney， Esophagus
tissue<-names(marker_genelist3)
# tissue<-c("Lung","Adrenal Gland","Brain","Bladder","Kidney","Colon","Thyroid",
#           "Esophagus","Stomach","Spleen")

# marker_sort<-lapply(tissue, function(t){
#   m<-marker_genelist3[[t]]
#   print(length(m))
#   mean_m<-apply(data_namesfpkm_log[m,],1,mean)
#   return(names(sort(mean_m,decreasing = T))[1:10])
# })
# names(marker_sort)<-tissue

##2 heatmap
group<-clinical[,c("Tumor.Type","Ref.")]
heat_mat<-data_namesfpkm_log[unlist(marker_genelist3),]
heat_mat<-heat_mat[,group$Ref.]

#n=t(scale(t(heat_mat)))
#通过“scale”对log-ratio数值进行归一化，现在的dat是行名为探针，列名为样本名，由于scale这个函数应用在不同组数据间存在差异时，需要行名为样本，因此需要用t(dat[cg,])来转换，最后再转换回来

#pheatmap(n,show_colnames =F,show_rownames = F)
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
           filename = "heatmap_markergene.pdf") #列名注释信息为ac即分组信息
  
#})


# xx<-pheatmap(biological_pathways_mat,cluster_row =FALSE ,cluster_col = FALSE,
#              legend = TRUE,border=FALSE,angle_col="45",border_color="grey",
#              color=colorRampPalette(brewer.pal(n=7,name="Oranges"))(100),na_col="white")


#'2.基于这些基因计算富集的通路
Go_Kegg_result<-lapply(marker_sort, function(marker_gene){
  eg <- bitr(marker_gene, fromType="SYMBOL", toType=c("ENTREZID","ENSEMBL",'SYMBOL'), 
             OrgDb="org.Hs.eg.db") 
  #2.1.go富集分析 
  go <-enrichGO(gene = eg$ENTREZID,
                OrgDb=org.Hs.eg.db,
                ont = "BP",
                pAdjustMethod = "BH",
                minGSSize = 2,
                #pvalueCutoff = 0.01,
                #qvalueCutoff = 0.01,
                readable = TRUE)
  kegg <- enrichKEGG(eg$ENTREZID, 
                     organism = 'hsa',
                     keyType = 'kegg', 
                     #pvalueCutoff = 0.01,
                     pAdjustMethod = 'BH',
                     minGSSize = 2)
                     #qvalueCutoff = 0.01)
  return(list(GO=go@result,KEGG=kegg@result))
  
})

#'3.画富集分析通路图
#as.data.frame(kegg_down@result)
####################GO富集结果柱状图
#c("Bladder","Colon","Lung","Kidney","Esophagus","MSC")
tissue<-names(marker_sort)
Go_BP_tissue<-lapply(tissue, function(ti){
  go_result <- as.data.frame(Go_Kegg_result[[ti]]$GO)
  gg_gp1<-go_result[,c("Description","p.adjust","geneID")]
  #colnames(gg_gp1)[3]<-"Type"
  gg_gp1$log10.adj.p<- -log10(gg_gp1$p.adjust)
  gg_gp1<-gg_gp1[order(gg_gp1$log10.adj.p,decreasing = T),]
  gg_gp1$tissue<-ti
  gg_gp1<-gg_gp1[!duplicated(gg_gp1$geneID),]
  if(length(gg_gp1$Description)>5){
    gg_gp1<-gg_gp1[1:3,]
  }
  print(paste0(ti," is end!"))
  return(gg_gp1)
})

  ####
  gg_gp_all<-rbind(Go_BP_tissue[[1]],Go_BP_tissue[[2]],Go_BP_tissue[[3]],
                   Go_BP_tissue[[4]],Go_BP_tissue[[5]],Go_BP_tissue[[6]],
                   Go_BP_tissue[[7]],Go_BP_tissue[[8]],Go_BP_tissue[[9]],
                   Go_BP_tissue[[10]],Go_BP_tissue[[11]])
  
  write.csv(gg_gp_all,file = "Go_markergene.csv")
  gg_gp_all$Descrip_gene<-paste0(gg_gp_all$Description,"|",gg_gp_all$geneID)
  
  gg_gp_all$Description<-factor(gg_gp_all$Description,levels=rev(unique(gg_gp_all$Description)))
  p1<-ggplot(gg_gp_all, aes(x=Description, y=log10.adj.p,fill=tissue))+
    geom_bar(position = "dodge",stat = "identity")+theme_classic()+
    labs(x = "", y = "-log10(adjust p)", 
         title = "GO result")+
    #scale_x_discrete(limits=factor(gg_gp$Description)) +
    coord_flip()+scale_fill_brewer(palette = "Set3")+
    geom_text(aes(label = geneID), size=2.5,position = position_dodge(0.9))
  
  pdf("go_marker.pdf",width = 7,height = 8)
  p1
  dev.off()

###############
  KEGG_tissue<-lapply(tissue, function(ti){
    KEGG_result <- as.data.frame(Go_Kegg_result[[ti]]$KEGG)
    
    if(dim(KEGG_result)[1]!=0){
      gg_gp1<-KEGG_result[,c("Description","p.adjust","geneID")]
      #colnames(gg_gp1)[3]<-"Type"
      gg_gp1$log10.adj.p<- -log10(gg_gp1$p.adjust)
      gg_gp1<-gg_gp1[order(gg_gp1$log10.adj.p,decreasing = T),]
      gg_gp1$tissue<-ti
      gg_gp1<-gg_gp1[!duplicated(gg_gp1$geneID),]
      if(length(gg_gp1$Description)>5){
        gg_gp1<-gg_gp1[1:3,]
      }
      paste0(ti," is end!")
      return(gg_gp1)
    }
    
  })
  
  kegg_all<-rbind(KEGG_tissue[[1]],KEGG_tissue[[2]],KEGG_tissue[[3]],KEGG_tissue[[4]],
                  KEGG_tissue[[5]],KEGG_tissue[[6]],
                  KEGG_tissue[[7]],KEGG_tissue[[8]],KEGG_tissue[[9]],KEGG_tissue[[10]],
                  KEGG_tissue[[11]]
                  )
  write.csv(kegg_all,file = "kegg_markergene.csv")
  
  kegg_id <- bitr(kegg_all$geneID, fromType="ENTREZID", toType=c("ENTREZID",'SYMBOL'), 
             OrgDb="org.Hs.eg.db") 
  
  kegg_all$geneName<-kegg_id$SYMBOL[match(kegg_all$geneID,kegg_id$ENTREZID)]
  #kegg_all$geneName[is.na(kegg_all$geneName)]<-c("ITGB1/PTPRC/PECAM1","ITGB1/CD44","ITGB1/PECAM1","ITGB1/CD44","ITGB1/CD44")
  

 kegg_plot<-kegg_all
   kegg_plot$geneName<-kegg_all$geneName[match(kegg_plot$Description,kegg_all$Description)]
   
   gene_symbol<-lapply(strsplit(kegg_plot$geneID, "/"),function(a){
    b<-bitr(a, fromType="ENTREZID", toType=c("ENTREZID",'SYMBOL'), 
          OrgDb="org.Hs.eg.db") 
     return(paste0(b$SYMBOL,collapse="|"))
   })
  
  kegg_plot$descrip_gene<-unlist(gene_symbol)
  
  
  kegg_plot$Description<-factor(kegg_plot$Description,levels=unique(kegg_plot$Description))
  p2<-ggplot(kegg_plot, aes(x=Description, y=log10.adj.p,fill=tissue))+
    geom_bar(position = "dodge",stat = "identity")+theme_classic()+
    labs(x = "", y = "-log10(adjust p)", 
         title = "KEGG result")+
    #scale_x_discrete(limits=factor(gg_gp$Description)) +
    coord_flip()+scale_fill_brewer(palette = "Set3")+
    geom_text(aes(label = descrip_gene),size=2.5, position = position_dodge(0.9))
  
  pdf("kegg_marker.pdf",width = 7,height = 6)
  p2
  dev.off()
  ############
  #
  
  ##########################
  #细胞的基因分析
  ####################################
  load("E:/Exosomes/runtime/6.HCL_cell_analysis/cell_markers_HCL.RData")
  
  names(cell_markers_HCL3)
  cell<-c("Endothelial_cell_EMT",
            "Neutrophil",
            "Smooth_muscle_cell",
            "Kidney_intercalated_cell",
            "Oligodendrocyte",
            "Pancreas_exocrine_cell",
            "B_cell",
            "Proximal_tubule_progenitor",
            "Dendritic_cell",
            "Monocyte",
            "Basal_cell")
  
  
  marker_sort<-lapply(cell, function(t){
    m<-cell_markers_HCL3[[t]]
    print(length(m))
    mean_m<-apply(data_namesfpkm_log[m,],1,mean)
    return(names(sort(mean_m,decreasing = T))[1:20])
  })
  names(marker_sort)<-cell
  
  ##2 heatmap
  group<-clinical[,c("Tumor.Type","Ref.")]
  heat_mat<-data_namesfpkm_log[unlist(marker_sort),]
  heat_mat<-heat_mat[,group$Ref.]
  
  #n=t(scale(t(heat_mat)))
  #通过“scale”对log-ratio数值进行归一化，现在的dat是行名为探针，列名为样本名，由于scale这个函数应用在不同组数据间存在差异时，需要行名为样本，因此需要用t(dat[cg,])来转换，最后再转换回来
  
  #pheatmap(n,show_colnames =F,show_rownames = F)
  ac=data.frame(group=group$Tumor.Type)
  #str_locate(ac$group,"control")
  #ac$group[66:116]<-"Others controls"
  heat_mat[heat_mat>10]=10
  
  
  rownames(ac)=colnames(heat_mat)
  
  pheatmap(heat_mat,show_colnames =F,
           color = colorRampPalette(c("white", "firebrick3"))(50),
           show_rownames = T,
           cluster_cols = T,
           cluster_rows=F,
           #annotation_col=ac,
           filename = 'heatmap_markergene.pdf') #列名注释信息为ac即分组信息
  
  
  # xx<-pheatmap(biological_pathways_mat,cluster_row =FALSE ,cluster_col = FALSE,
  #              legend = TRUE,border=FALSE,angle_col="45",border_color="grey",
  #              color=colorRampPalette(brewer.pal(n=7,name="Oranges"))(100),na_col="white")
  
  
  #'2.基于这些基因计算富集的通路
  Go_Kegg_result<-lapply(marker_sort, function(marker_gene){
    eg <- bitr(marker_gene, fromType="SYMBOL", toType=c("ENTREZID","ENSEMBL",'SYMBOL'), 
               OrgDb="org.Hs.eg.db") 
    #2.1.go富集分析 
    go <-enrichGO(gene = eg$ENTREZID,
                  OrgDb=org.Hs.eg.db,
                  ont = "BP",
                  pAdjustMethod = "BH",
                  minGSSize = 2,
                  #pvalueCutoff = 0.01,
                  #qvalueCutoff = 0.01,
                  readable = TRUE)
    kegg <- enrichKEGG(eg$ENTREZID, 
                       organism = 'hsa',
                       keyType = 'kegg', 
                       #pvalueCutoff = 0.01,
                       pAdjustMethod = 'BH',
                       minGSSize = 2)
    #qvalueCutoff = 0.01)
    return(list(GO=go,KEGG=kegg))
    
  })
  
  #'3.画富集分析通路图
  as.data.frame(kegg_down@result)
  ####################GO富集结果柱状图
  #c("Bladder","Colon","Lung","Kidney","Esophagus","MSC")
  Go_BP_cell<-lapply(cell, function(ti){
    go_result <- as.data.frame(Go_Kegg_result[[ti]]$GO)
    gg_gp1<-go_result[,c("Description","p.adjust","geneID")]
    #colnames(gg_gp1)[3]<-"Type"
    gg_gp1$log10.adj.p<- -log10(gg_gp1$p.adjust)
    gg_gp1<-gg_gp1[order(gg_gp1$log10.adj.p,decreasing = T),]
    gg_gp1$cell<-ti
    gg_gp1<-gg_gp1[!duplicated(gg_gp1$geneID),]
    if(length(gg_gp1$Description)>5){
      gg_gp1<-gg_gp1[1:5,]
    }
    return(gg_gp1)
  })
  
  ####
  gg_gp_all<-rbind(Go_BP_cell[[1]],Go_BP_cell[[2]],Go_BP_cell[[3]],
                   Go_BP_cell[[4]],Go_BP_cell[[5]],Go_BP_cell[[6]],
                   Go_BP_cell[[7]],Go_BP_cell[[8]],Go_BP_cell[[9]],
                   Go_BP_cell[[10]])
  
  write.csv(gg_gp_all,file = "Go_markergene.csv")
  #ggplot(gg_gp,aes(x=factor(Description)),fill=ONTOLOGY) + geom_bar()
  
  #gg_gp_all<-rbind(gg_gp1,gg_gp2[1:5,],gg_gp3[1:5,],gg_gp5,gg_gp6[1:5,])
  gg_gp_all$Descrip_gene<-paste0(gg_gp_all$Description,"|",gg_gp_all$geneID)
  
  gg_gp_all$Description<-factor(gg_gp_all$Description,levels=rev(unique(gg_gp_all$Description)))
  p1<-ggplot(gg_gp_all, aes(x=Description, y=log10.adj.p,fill=cell))+
    geom_bar(position = "dodge",stat = "identity")+theme_classic()+
    labs(x = "", y = "-log10(adjust p)", 
         title = "GO result")+
    #scale_x_discrete(limits=factor(gg_gp$Description)) +
    coord_flip()+scale_fill_hc()+
    geom_text(aes(label = geneID), size=2.5,position = position_dodge(0.9))
  
  pdf("go_marker.pdf",width = 10,height = 12)
  p1
  dev.off()
  
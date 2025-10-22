library(ggplot2) 
library(ggthemes)
library(org.Hs.eg.db) 
library(ggpubr)
setwd("E:/OneDrive/Exosomes/runtime/3.scMapper")
####################
#bladder_upregulated
####################
load("E:/OneDrive/Exosomes/runtime/3.scMapper/Cell_scMappR_baldder/upregulated/Cell_scMappR_baldder__reordered_pathways.RData")

names(biological_pathways)[6]<-"Endothelial.cell.EMT"
Cell_bp<-lapply(names(biological_pathways)[c(6,13,14,7,12)],function(Cell){
  cell_bp_df<-biological_pathways[[Cell]]
  cell_bp_df$adj.p<-p.adjust(cell_bp_df$p.value,method = "BH")
  cell_bp_df<-cell_bp_df[1:5,]
  cell_bp_df$Cell<-Cell
  return(cell_bp_df)
})
Cell_bp_df1<- rbind(Cell_bp[[1]],Cell_bp[[2]],Cell_bp[[3]],Cell_bp[[4]],Cell_bp[[5]])
Cell_bp_df1$log10.adj.p<- -log10(Cell_bp_df1$adj.p)

Cell_bp_df1$term_name<-factor(Cell_bp_df1$term_name,levels=rev(unique(Cell_bp_df1$term_name)))

p_bladder_up<-ggplot(Cell_bp_df1, aes(x=term_name, y=log10.adj.p,fill=Cell))+
  geom_bar(position = "dodge",stat = "identity")+theme_classic()+
  labs(x = "", y = "-log10(adjust p)", 
       title = "Cell BP result for up regulated DEGs of baldder cancer")+
  coord_flip()+scale_fill_wsj()

#####################
#bladder downregulated
#################
load("E:/OneDrive/Exosomes/runtime/3.scMapper/Cell_scMappR_baldder/downregulated/Cell_scMappR_baldder__reordered_pathways.RData")

names(biological_pathways)[6]<-"Endothelial.cell.EMT"

Cell_bp<-lapply(names(biological_pathways)[c(6,13,14,7,12)],function(Cell){
  cell_bp_df<-biological_pathways[[Cell]]
  cell_bp_df$adj.p<-p.adjust(cell_bp_df$p.value,method = "BH")
  cell_bp_df<-cell_bp_df[1:5,]
  cell_bp_df$Cell<-Cell
  return(cell_bp_df)
})
Cell_bp_df2<- rbind(Cell_bp[[1]],Cell_bp[[2]],Cell_bp[[3]],Cell_bp[[4]],Cell_bp[[5]])
Cell_bp_df2$log10.adj.p<- -log10(Cell_bp_df2$adj.p)
Cell_bp_df2$term_name<-factor(Cell_bp_df2$term_name,levels=rev(unique(Cell_bp_df2$term_name)))

p_bladder_down<-ggplot(Cell_bp_df2, aes(x=term_name, y=log10.adj.p,fill=Cell))+
  geom_bar(position = "dodge",stat = "identity")+theme_classic()+
  labs(x = "", y = "-log10(adjust p)", 
       title = "Cell BP result for down regulated DEGs of baldder cancer")+
  coord_flip()+scale_fill_wsj()


##################
#kidney upregulated
################
load("E:/OneDrive/Exosomes/runtime/3.scMapper/Cell_scMappR_Kidney/upregulated/Cell_scMappR_Kidney__reordered_pathways.RData")
names(biological_pathways)[6]<-"Endothelial.cell.EMT"

Cell_bp<-lapply(names(biological_pathways)[c(6,13,14,7,12)],function(Cell){
  cell_bp_df<-biological_pathways[[Cell]]
  cell_bp_df$adj.p<-p.adjust(cell_bp_df$p.value,method = "BH")
  cell_bp_df<-cell_bp_df[1:5,]
  cell_bp_df$Cell<-Cell
  return(cell_bp_df)
})
Cell_bp_df3<- rbind(Cell_bp[[1]],Cell_bp[[2]],Cell_bp[[3]],Cell_bp[[4]],Cell_bp[[5]])
Cell_bp_df3$log10.adj.p<- -log10(Cell_bp_df3$adj.p)

Cell_bp_df3$term_name<-factor(Cell_bp_df3$term_name,levels=rev(unique(Cell_bp_df3$term_name)))

p_kidney_up<-ggplot(Cell_bp_df3, aes(x=term_name, y=log10.adj.p,fill=Cell))+
  geom_bar(position = "dodge",stat = "identity")+theme_classic()+
  labs(x = "", y = "-log10(adjust p)", 
       title = "Cell BP result for up regulated DEGs of kidney cancer")+
  coord_flip()+scale_fill_wsj()

#################
#kidney downregulated
load("E:/OneDrive/Exosomes/runtime/3.scMapper/Cell_scMappR_Kidney/downregulated/Cell_scMappR_Kidney__reordered_pathways.RData")
names(biological_pathways)[6]<-"Endothelial.cell.EMT"

Cell_bp<-lapply(names(biological_pathways)[c(6,13,14,7,12)],function(Cell){
  cell_bp_df<-biological_pathways[[Cell]]
  cell_bp_df$adj.p<-p.adjust(cell_bp_df$p.value,method = "BH")
  cell_bp_df<-cell_bp_df[1:5,]
  cell_bp_df$Cell<-Cell
  return(cell_bp_df)
})
Cell_bp_df4<- rbind(Cell_bp[[1]],Cell_bp[[2]],Cell_bp[[3]],Cell_bp[[4]],Cell_bp[[5]])
Cell_bp_df4$log10.adj.p<- -log10(Cell_bp_df4$adj.p)

Cell_bp_df4$term_name<-factor(Cell_bp_df4$term_name,levels=rev(unique(Cell_bp_df4$term_name)))

p_kidney_down<-ggplot(Cell_bp_df4, aes(x=term_name, y=log10.adj.p,fill=Cell))+
  geom_bar(position = "dodge",stat = "identity")+theme_classic()+
  labs(x = "", y = "-log10(adjust p)", 
       title = "Cell BP result for down regulated DEGs of kidney cancer")+
  coord_flip()+scale_fill_wsj()

pdf("up_down_Cell_BP.pdf",width = 15,height = 10)
ggarrange(p_kidney_up,p_kidney_down,p_bladder_down,p_bladder_up,
          #labels = c("A", "B", "C",),
          ncol = 2, nrow = 2)
dev.off()

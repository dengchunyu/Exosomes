
load("E:/OneDrive/Exosomes/runtime/3.scMapper/Cell_bladder_scmapper.RData")

pathways<-lapply(1:length(Cell_bladder_scmapper$paths$BPs),function(i){
  a<-Cell_bladder_scmapper$paths$BPs[[i]][,"term_name"]
return(a)
})
pathways<-unlist(pathways)
a<-sort(table(pathways),decreasing=T)
pathways2<-names(a[1:20])
###############
bp_df<-Cell_bladder_scmapper$paths$BPs[[1]][,c("term_name","p_value")]
bp_df$cell<-names(Cell_bladder_scmapper$paths$BPs)[1]

for(i in 2:length(Cell_bladder_scmapper$paths$BPs)){
  a<-Cell_bladder_scmapper$paths$BPs[[i]][,c("term_name","p_value")]
  if(dim(a)[1]>0){
    rownames(a)<-a$term_name
    a<-a[intersect(a$term_name,pathways2),]
    a$cell<-names(Cell_bladder_scmapper$paths$BPs)[i]
    bp_df<-rbind(bp_df,a)
  }
  print(paste0(i," is end"))
}


library(reshape2)
bp_df<-bp_df[,c(1,3,2)]
bp_df$p_value<- -log2(bp_df$p_value)
bp_mat<-dcast(data=bp_df,term_name ~ cell)
bp_mat<-as.data.frame(bp_mat)
rownames(bp_mat)<-bp_mat$term_name
bp_mat<-bp_mat[,-1]

library(ggplot2)
ggplot(data = bp_df, aes(x=term_name, y=cell, fill=p_value)) + 
  geom_tile()
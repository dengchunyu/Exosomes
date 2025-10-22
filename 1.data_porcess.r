#'@description The preprogress to urine exosomes datasets.
#'@author DengChunyu
#'
#####################
#1. input data and library
################
fdefault<-list(setwd="E:/Exosomes/data",
               clinical="E:/Exosomes/data/clinical.csv",
               fpkm="116EVssample.fpkm.txt")
library(stringr)
library(ggplot2)
library(reshape2)
setwd(fdefault$setwd)

clinical<-read.csv(fdefault$clinical,header = T)
data_fpkm<-read.table(fdefault$fpkm,sep = "\t",header = T,row.names = 1)

#########################
#2.clinical data input
######################
### - change .
write.csv(table(clinical$Histological.Type),file = "histologocal.csv")

clinical$Ref.<-str_replace_all(clinical$Ref.,"-",".")
samples<-intersect(colnames(data_fpkm),clinical$Ref.)
save(clinical,file = "E:/Exosomes/runtime/0.data_proess/clinical.RData")

table(clinical[clinical$Tumor.Type=="Bladder cancer control","Gender"])
table(clinical[clinical$Tumor.Type=="Shared control","Gender"])

range(clinical[clinical$Tumor.Type=="Shared control","Age"])

#################
#3.First analysis for gene expression profiles
################
#58302 ids ,5867 id are 0, remove these ids.
data_fpkm<-data_fpkm[which(apply(data_fpkm,1,sum)!=0),]
write.table(data_fpkm,file = "E:/Exosomes/runtime/0.data_proess/data_fpkm.txt",sep = "\t",quote = F)
data_fpkm_log<- log2(data_fpkm+1)
save(data_fpkm_log,file = "E:/Exosomes/runtime/0.data_proess/data_fpkm_log.RData")

## data distribution
data_fpkm_log$geneid<-rownames(data_fpkm_log)
gg_den<-melt(data_fpkm_log,id.vars = "geneid")
pdf("E:/Exosomes/runtime/0.data_proess/data_denisity.pdf")
ggplot(gg_den, aes(x=value, color=variable, fill=variable))+ 
  geom_density(alpha = 0.5)+
  theme(legend.position = "none")
dev.off()

#################
#4.gene annotation
###############
library("rtracklayer")
gtf1 <- rtracklayer::import('E:/H2A.Z/refGenome/gencode.v32.annotation.gtf')
gtf_df <- as.data.frame(gtf1)
rm(gtf1)
# select column gene_name,gene_id,gene_biotype
geneid_df <- dplyr::select(gtf_df,c(gene_name,gene_id,transcript_type))

geneid_df<-unique(geneid_df)
geneid_df<-geneid_df[!is.na(geneid_df$transcript_type),]
geneid_df$gene_id<-unlist(str_sub(geneid_df$gene_id,1,15))
a<-geneid_df[which(geneid_df$transcript_type=="protein_coding"),]
pcg<-length(intersect(a$gene_id,rownames(data_fpkm_log)))

geneid<-rownames(data_fpkm_log)
diff_pcg<-setdiff(geneid,a$gene_id)
b<-geneid_df[which(geneid_df$transcript_type=="lncRNA"),]
lncrna<-length(intersect(b$gene_id,diff_pcg))

diff_lnrna<-setdiff(diff_pcg,b$gene_id)
c<-geneid_df[which(geneid_df$transcript_type=="miRNA"),]
mirna<-length(intersect(c$gene_id,diff_lnrna))

diff_mirna<-setdiff(diff_lnrna,c$gene_id)
table(geneid_df[geneid_df$gene_id %in% diff_mirna,]$transcript_type)


geneid<-intersect(rownames(data_fpkm_log),geneid_df$gene_id)

#length(match(rownames(data_fpkm_log),geneid_df$gene_id))

write.csv(sort(table(geneid$transcript_type),decreasing = T),file = "E:/Exosomes/runtime/0.data_proess/geneType.csv")
####convert ID
geneid_df2<-geneid_df[,1:2]
geneid_df2<-unique(geneid_df2)
geneid_df2$gene_id<-unlist(str_sub(geneid_df2$gene_id,1,15))
colnames(geneid_df2)[2]<-"geneid"
data_namesfpkm_log<-inner_join(geneid_df2,data_fpkm_log,by="geneid")
data_namesfpkm_log<-data_namesfpkm_log[!duplicated(data_namesfpkm_log$gene_name),]
rownames(data_namesfpkm_log)<- data_namesfpkm_log$gene_name
data_namesfpkm_log<-data_namesfpkm_log[,3:118]
#save data
save(data_namesfpkm_log,file = "E:/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")

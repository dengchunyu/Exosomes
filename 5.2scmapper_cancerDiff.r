##
#kidney和bladder癌症的差异的基因溯源

####
library(ggplot2)
library(ggthemes)
library(ggpubr)
library(hrbrthemes)
library(ggstatsplot)
library(org.Hs.eg.db) 
library("scMappR")

#导入数据
#外泌体表达数据，临床数据
setwd("D:/OneDrive/Exosomes/runtime/7.cancer_sompare")
load("D:/OneDrive/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")
load("D:/OneDrive/Exosomes/runtime/0.data_proess/clinical.RData")
library("scMappR")
#####
#1,计算两个癌症之间的差异基因
######
blca<-clinical$Ref.[clinical$Tumor.Type=="Bladder Cancer"]
kica<-clinical$Ref.[clinical$Tumor.Type=="Kidney Cancer"]
#对去卷积结果进行癌症分组
blca_expr<-data_namesfpkm_log[,blca]
kica_expr<-data_namesfpkm_log[,kica]

threshold<-sort(unique(unlist(data_namesfpkm_log)),decreasing = F)[length(unique(unlist(data_namesfpkm_log)))*0.1]

test_result<-lapply(rownames(blca_expr), function(gene){
  exprb<-unlist(blca_expr[gene,])
  exprk<-unlist(kica_expr[gene,])
  
  pbk<- t.test(exprb,exprk)$p.value
  
  x1<-mean(as.numeric(as.vector(exprb)))
  x2<-mean(as.numeric(as.vector(exprk)))
  if(x1 < threshold){x1<-threshold}
  if(x2 < threshold){x2<-threshold}
  
  fpk<-log2(x2/x1);
  return(c(pk_pvalue=pbk,AB_lfc=fpk))
})
test_result<-as.data.frame(t(as.data.frame(test_result)))
rownames(test_result)<-rownames(blca_expr)
test_result<-na.omit(test_result)
test_result$adjpk_pvalue<-p.adjust(test_result$pk_pvalue)

save(test_result,file = "Cancer_test_result.RData")

##选择差异表达基因
bk_index<-intersect(which(test_result$pk_pvalue < 0.05),which(abs(test_result$AB_lfc)>log2(2)))
cancer_de<-test_result[bk_index,]
cancer_de$gene_name<-rownames(cancer_de)
colnames(cancer_de)[1:2]<- c("pvalue","log2fc")
#
cancer_de<-cancer_de[order(abs(cancer_de$log2fc),decreasing = T)[1:nrow(cancer_de)],]

clinical_cancer<-clinical[clinical$Tumor.Type %in% c("Bladder Cancer","Kidney Cancer"),c("Ref.","Tumor.Type")]
Tumor.Type<-clinical_cancer$Tumor.Type
#
bulk_normalized<-2^data_namesfpkm_log[,clinical_cancer$Ref.]
bulk_normalized<-scale(as.matrix(bulk_normalized),center = TRUE)
bulk_normalized<-as.data.frame(bulk_normalized)
colnames(bulk_normalized)<-paste0(colnames(bulk_normalized),Tumor.Type)
####1.tissue
load("D:/OneDrive/Exosomes/runtime/5.gtex_tissue_analysis/gtex_mat.RData")
intersect(rownames(gtex_mat),cancer_de$gene_name)
cancer_de2<-cancer_de[intersect(rownames(gtex_mat),cancer_de$gene_name),c(4,1,2)]

cancerCompare_scmapper<- scMappR_and_pathway_analysis(count_file=bulk_normalized, 
                                                signature_matrix=gtex_mat, 
                                                DEG_list=cancer_de2, 
                                                case_grep = "Kidney",
                                                control_grep = "Bladder", 
                                                #rda_path = "E:/Exosomes/data/scMappR_Data-master/scMappR_Data-master", 
                                                max_proportion_change = 10, print_plots = TRUE, 
                                                plot_names = "scMappR_CancerCompare_", theSpecies = "human", 
                                                output_directory = "scMappR_CancerCompare",
                                                sig_matrix_size = 3000, up_and_downregulated = TRUE, 
                                                internet = TRUE, toSave = TRUE,path = "D:/OneDrive/Exosomes/runtime/7.cancer_sompare")

######2.cell
load("D:/OneDrive/Exosomes/runtime/3.scMapper/Cell_HCL_data.RData")
cancerCompare_scmapper2<- scMappR_and_pathway_analysis(count_file=bulk_normalized, 
                                                      signature_matrix=Cell_HCL_data, 
                                                      DEG_list=cancer_de2, 
                                                      case_grep = "Kidney",
                                                      control_grep = "Bladder", 
                                                      #rda_path = "E:/Exosomes/data/scMappR_Data-master/scMappR_Data-master", 
                                                      max_proportion_change = 10, print_plots = TRUE, 
                                                      plot_names = "scMappR_CancerCompareCell_", theSpecies = "human", 
                                                      output_directory = "scMappR_CancerCompareCell",
                                                      sig_matrix_size = 3000, up_and_downregulated = TRUE, 
                                                      internet = TRUE, toSave = TRUE,path = "D:/OneDrive/Exosomes/runtime/7.cancer_sompare")

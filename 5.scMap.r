#OddsRatioSignature$SRA585365_Pancreas

library("scMappR")

#signature_matrix_download <- get_signature_matrices("all") # get all matrices and celltype labels
#load("D:/WorkFiles/Exosomes/data/scMappR_Data-master/scMappR_Data-master/PBMC_scMappR_and_pathway_analysis_example.rda")

###########################
setwd("E:/OneDrive/Exosomes/runtime/3.scMapper")
load("E:/OneDrive/Exosomes/data/clinical.RData")
load("E:/OneDrive/Exosomes/runtime/0.data_proess/data_namesfpkm_log.RData")

load("E:/OneDrive/Exosomes/data/scMappR_Data-master/scMappR_Data-master/human_cell_markers.rda")

bladder_bulk_de<-read.csv("E:/OneDrive/Exosomes/data/BVSCS.log2FC0.585.Pvalue0.05.anno.csv")
#tissue_specifc_mat<-read.table("E:/OneDrive/Exosomes/runtime/2.deconclution/Deconvolve_SignatureMatrix.txt",header = T,sep = "\t")

# load("D:/WorkFiles/Exosomes/data/scMappR_Data-master/scMappR_Data-master/human_tissue_celltype_scMappR.rda")
# "Kidney cortex"
# "Kidney"
# "Bladder"
# length(na.omit(str_extract(names(gmt),"Bladder"))
#####################
#bladder
##################
bladder_bulk_de<-bladder_bulk_de[bladder_bulk_de$gene_biotype %in% c("protein_coding","lincRNA"),]
bladder_bulk_de<-bladder_bulk_de[,c("external_gene_name","Pvalue","log2FC")]
colnames(bladder_bulk_de)<- c("gene_name","padj","log2fc")
bladder_bulk_de<-bladder_bulk_de[!duplicated(bladder_bulk_de$gene_name),]
#
bladder_bulk_de<-bladder_bulk_de[order(abs(bladder_bulk_de$log2fc),decreasing = T)[1:3900],]
clinical_baldder<-clinical[clinical$Tumor.Type %in% c("Bladder Cancer","Bladder cancer control","Shared control"),c("Ref.","Tumor.Type")]
Tumor.Type<-rep("Control",length(clinical_baldder$Tumor.Type))
Tumor.Type[clinical_baldder$Tumor.Type=="Bladder Cancer"]<-"Cancer"
#
bulk_normalized<-2^data_namesfpkm_log[,clinical_baldder$Ref.]
bulk_normalized<-scale(as.matrix(bulk_normalized),center = TRUE)
bulk_normalized<-as.data.frame(bulk_normalized)
colnames(bulk_normalized)<-paste0(colnames(bulk_normalized),Tumor.Type)
####1.tissue
 bladder_degene<-intersect(rownames(tissue_specifc_mat),bladder_bulk_de$gene_name)
 bladder_bulk_de2<-bladder_bulk_de[bladder_bulk_de$gene_name %in% bladder_degene,]

bladder_scmapper<- scMappR_and_pathway_analysis(count_file=bulk_normalized, 
                                                signature_matrix=tissue_specifc_mat, 
                                                DEG_list=bladder_bulk_de2, 
                                      case_grep = "Cancer",
                                      control_grep = "Control", 
                                      #rda_path = "E:/Exosomes/data/scMappR_Data-master/scMappR_Data-master", 
                                      max_proportion_change = 10, print_plots = TRUE, 
                                      plot_names = "scMappR_baldder_", theSpecies = "human", 
                                      output_directory = "scMappR_baldder",
                                      sig_matrix_size = 3000, up_and_downregulated = TRUE, 
                                      internet = TRUE, toSave = TRUE,path = "E:/OneDrive/Exosomes/runtime/3.scMapper")
###2.cell
load("E:/OneDrive/Exosomes/runtime/3.scMapper/Cell_HCL_data.RData")
bladder_degene<-intersect(rownames(Cell_HCL_data),bladder_bulk_de$gene_name)
bladder_bulk_de2<-bladder_bulk_de[bladder_bulk_de$gene_name %in% bladder_degene,]

up_gene<-bladder_bulk_de2$gene_name[bladder_bulk_de2$log2fc>0]
down_gene<-bladder_bulk_de2$gene_name[bladder_bulk_de2$log2fc<0]

Cell_bladder_scmapper<- scMappR_and_pathway_analysis(count_file=bulk_normalized, 
                                                signature_matrix=Cell_HCL_data, 
                                                DEG_list=bladder_bulk_de2, 
                                                case_grep = "Cancer",
                                                control_grep = "Control", 
                                                #rda_path = "E:/Exosomes/data/scMappR_Data-master/scMappR_Data-master", 
                                                max_proportion_change = 10, print_plots = TRUE, 
                                                plot_names = "Cell_scMappR_baldder_", theSpecies = "human", 
                                                output_directory = "Cell_scMappR_baldder",
                                                sig_matrix_size = 3000, up_and_downregulated = TRUE, 
                                                internet = TRUE, toSave = TRUE,path = "E:/OneDrive/Exosomes/runtime/3.scMapper")

save(Cell_bladder_scmapper,file = "E:/OneDrive/Exosomes/runtime/Cell_bladder_scmapper.RData")

# sc_up_gene<-intersect(up_gene,rownames(Cell_bladder_scmapper$cellWeighted_Foldchanges$cellWeighted_Foldchange))
# sc_down_gene<-intersect(down_gene,rownames(Cell_bladder_scmapper$cellWeighted_Foldchanges$cellWeighted_Foldchange))

####################
#######kidney
#######################
####kidney<-c("FBXO33","APP","LTBP4","AIP","POFUT1","CCAR1","FTO","PLEC","HSPA1B","PUM2")
Kidney_bulk_de<-read.csv("E:/OneDrive/Exosomes/data/AVSCA.log2FC0.585.Pvalue0.05.anno.csv")
Kidney_bulk_de<-Kidney_bulk_de[Kidney_bulk_de$gene_biotype %in% c("protein_coding","lincRNA"),]
Kidney_bulk_de<-Kidney_bulk_de[,c("external_gene_name","Pvalue","log2FC")]
colnames(Kidney_bulk_de)<- c("gene_name","padj","log2fc")
Kidney_bulk_de<-Kidney_bulk_de[!duplicated(Kidney_bulk_de$gene_name),]

#
# OddsRatioSig_Kidney<-OddsRatioSignature$SRA615504_Kidney
# rownames(OddsRatioSig_Kidney)<-toupper(rownames(OddsRatioSignature$SRA615504_Kidney))
#
clinical_Kidney<-clinical[clinical$Tumor.Type %in% c("Kidney Cancer","Kidney cancer control"),c("Ref.","Tumor.Type")]
Tumor.Type<-rep("Control",length(clinical_Kidney$Tumor.Type))
Tumor.Type[clinical_Kidney$Tumor.Type=="Kidney Cancer"]<-"Cancer"

#
bulk_normalized<-2^data_namesfpkm_log[,clinical_Kidney$Ref.]
bulk_normalized<-scale(as.matrix(bulk_normalized),center = TRUE)
bulk_normalized<-as.data.frame(bulk_normalized)

colnames(bulk_normalized)<-paste0(colnames(bulk_normalized),Tumor.Type)
#1.tissue
Kidney_degene<-intersect(rownames(OddsRatioSig_Kidney),Kidney_bulk_de$gene_name)
#Kidney_bulk_de2<-Kidney_bulk_de[Kidney_bulk_de$gene_name %in% Kidney_degene,]


Kidney_scmapper<- scMappR_and_pathway_analysis(count_file=bulk_normalized, 
                                                signature_matrix=OddsRatioSig_Kidney, 
                                                DEG_list=Kidney_bulk_de, 
                                                case_grep = "Cancer",
                                                control_grep = "Control", 
                                                drop_unknown_celltype=F,
                                                #rda_path = "E:/Exosomes/data/scMappR_Data-master/scMappR_Data-master", 
                                                max_proportion_change = 10, print_plots = TRUE, 
                                                plot_names = "scMappR_kidney_", theSpecies = "human", 
                                                output_directory = "scMappR_kidney",
                                                sig_matrix_size = 3000, up_and_downregulated = TRUE, 
                                                internet = TRUE, toSave = TRUE,path = "E:/OneDrive/Exosomes/runtime//3.scMapper")

#2.cell
Kidney_degene<-intersect(rownames(Cell_HCL_data),Kidney_bulk_de$gene_name)
Kidney_bulk_de2<-Kidney_bulk_de[Kidney_bulk_de$gene_name %in% Kidney_degene,]

# Kup_gene<-Kidney_bulk_de2$gene_name[Kidney_bulk_de2$log2fc>0]
# Kdown_gene<-Kidney_bulk_de2$gene_name[Kidney_bulk_de2$log2fc<0]

Cell_Kidney_scmapper<- scMappR_and_pathway_analysis(count_file=bulk_normalized, 
                                                     signature_matrix=Cell_HCL_data, 
                                                     DEG_list=Kidney_bulk_de2, 
                                                     case_grep = "Cancer",
                                                     control_grep = "Control", 
                                                     #rda_path = "E:/Exosomes/data/scMappR_Data-master/scMappR_Data-master", 
                                                     max_proportion_change = 10, print_plots = TRUE, 
                                                     plot_names = "Cell_scMappR_Kidney_", theSpecies = "human", 
                                                     output_directory = "Cell_scMappR_Kidney",
                                                     sig_matrix_size = 3000, up_and_downregulated = TRUE, 
                                                     internet = TRUE, toSave = TRUE,path = "E:/OneDrive/Exosomes/runtime/3.scMapper")
save(Cell_Kidney_scmapper,file = "E:/OneDrive/Exosomes/runtime/3.scMapper/Cell_Kidney_scmapper.RData")
Ksc_up_gene<-intersect(Kup_gene,rownames(Cell_Kidney_scmapper$cellWeighted_Foldchanges$cellWeighted_Foldchange))
Ksc_down_gene<-intersect(Kdown_gene,rownames(Cell_Kidney_scmapper$cellWeighted_Foldchanges$cellWeighted_Foldchange))

#######################
#寻找预测marker的位置
bladder_df<-Cell_bladder_scmapper$cellWeighted_Foldchanges$cellWeighted_Foldchange
#
rownames(bladder_df)
pre_marker<-c("EIF3CL",
              "PPP2R2A",
              "ARL4C",
              "SF3A1",
              "DDX17",
              "CD248",
              "SLC46A3",
              "RPL19",
              "SNX27",
              "COL1A1",
              "PCGF5",
              "AUP1",
              "RPLP0",
              "CIT",
              "PNMA5",
              "PWP1",
              "MT-ATP8",
              "STARD3NL",
              "BICD2")

rownames(bladder_bulk_de2)<-bladder_bulk_de2$gene_name
de_marker<-bladder_bulk_de2[pre_marker,]
down_gene<-bladder_bulk_de2



Cell_bladder_scmapper<- scMappR_and_pathway_analysis(count_file=bulk_normalized, 
                                                     signature_matrix=Cell_HCL_data, 
                                                     DEG_list=bladder_bulk_de2, 
                                                     case_grep = "Cancer",
                                                     control_grep = "Control", 
                                                     #rda_path = "E:/Exosomes/data/scMappR_Data-master/scMappR_Data-master", 
                                                     max_proportion_change = 10, print_plots = TRUE, 
                                                     plot_names = "Cell_scMappR_baldder_", theSpecies = "human", 
                                                     output_directory = "Cell_scMappR_baldder",
                                                     sig_matrix_size = 3000, up_and_downregulated = TRUE, 
                                                     internet = TRUE, toSave = TRUE,path = "E:/Exosomes/runtime/3.scMapper")

save(Cell_bladder_scmapper,file = "E:/Exosomes/runtime/Cell_bladder_scmapper.RData")

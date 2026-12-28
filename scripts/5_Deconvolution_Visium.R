#' Script to run deconvolution pipeline on spatial spots and plot results
#' Starting form integrated object Integration_SpatialSamples.R and 
#' reference object from 4_scRNAseq_Ref.R
#' 
#' Author: Irene Marin Goni
#' Project: CDCP1_spatial
#' Mayo Clinic MPET Department
#' 
#' Workflow:
#' 1. Load integrated data
#' 2. Find SCT Markers in each assay
#' 3. Run deconvolution pipeline using reference data (find anchors and transfer data)
#' 4. Assign label to spot by majority vote and save object
#' 5. Basic plots
#' 6. Quantify
#' 7. Save tables
#' More plots in 6_Plots_Deconvolution.R
#' 
# Required libraries ------------------------------------------------------

library(Seurat)
library(dplyr)
library(openxlsx)
source("./scripts/custom_functions.R")

# Set directory paths -----------------------------------------------------
project_names <- c("WTSaline", "KOSaline","WTFibrosis","KOFibrosis")

# Load starting objects ---------------------------------------------------

data_merged <- readRDS('./Seurat_objects_rev/INTEGRATED_SCT_Spatial_RNA.rds')

# From ReferenceSC
mouseTAC_5w_SCT <- readRDS('./Seurat_objects_rev/ref_mouseTAC_5w_SCT.rds')
table(mouseTAC_5w_SCT$CellType)

# Deconvolution -----------------------------------------------------------
set.seed(123)
data_merged<- PrepSCTFindMarkers(data_merged)
data_merged_deconvolved <- DeconvolvePipeline(data_merged,
                                              ref = mouseTAC_5w_SCT,
                                              ref.red = "pca",
                                              cells2deconv = mouseTAC_5w_SCT$CellType)
data_merged_deconvolved <- DeconvolvePipeline(data_merged_deconvolved,
                                                 ref = mouseTAC_5w_SCT,
                                                 ref.red = "pca",
                                                 cells2deconv = mouseTAC_5w_SCT$SubCluster,
                                                 reduction.name = "predictions2")

# Assign labels -----------------------------------------------------------
prediction_categ <- GetTransferPredictions(data_merged_deconvolved, score.filter = 0.25)
table(prediction_categ)
data_merged_deconvolved$prediction_categ <- as.data.frame(factor(prediction_categ,levels= c("CM", "FB", "EC")))
saveRDS(data_merged_deconvolved,'./Seurat_objects_rev/DECONVOLV_SCT_Spatial_RNA.rds')

data_merged_deconvolved$prediction_categ2 <- GetTransferPredictions(data_merged_deconvolved,
                                                                    assay= "predictions2", 
                                                                    score.filter = 0.25)
saveRDS(data_merged_deconvolved,'./Seurat_objects_rev/DECONVOLV_SCT_Spatial_RNA2.rds')

rm(data_merged)
# Explore results 
# General cell types ------------------------------------------------------

# Set assay to predictions
DefaultAssay(data_merged_deconvolved) <- def.assay <- "predictions"
data_merged_deconvolved@active.assay
dim(data_merged_deconvolved)

rowSums(data_merged_deconvolved@assays[[def.assay]]$data)
rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)
no_detected <- which(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[-7]<0.01)
detected <- which(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[-7]>0.01)

# Summary results plots
pie(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[-7],main = "Predicted cells proportions")
barplot(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[-7],ylim = c(0,1),col = 1:6, main = "Predicted cells proportions")

pie(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[detected],main = "Predicted cells proportions")
barplot(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[detected],ylim = c(0,1),col = 1:6, main = "Predicted cells proportions")
# Assigne labels
barplot(table(prediction_categ)[c(1,3,2)],col = c("#F8766D","#00BA38","#00BFC4"))


# Quantification of ridgeplots 
### WARNING!! Do not use data from Ridgeplot since it uses ggridges::geom_density_ridges()
### which uses a kernel to estimate the density distribution, thus inferring negative values

# Used original prediction data
plot_df <- as.data.frame(t(data_merged_deconvolved@assays[[def.assay]]$data[detected,]))
plot_df$project_name <- data_merged_deconvolved$project_names
plot_df <- reshape2::melt(plot_df)
colnames(plot_df) <- c("project_name","celltype","value")

# plot_df %>% group_by(celltype,project_name) %>% mutate(mean=mean(value))
summary_overall <- plot_df %>%
  group_by(celltype,project_name) %>% 
  summarize(
    mean_value = signif(mean(value),2),
    median_value = signif(median(value),2),
    sd_value = signif(sd(value),2),
    min_value = signif(min(value),2),
    max_value = signif(max(value),2)
  )
summary_overall
summary_overall$project_names <- factor(summary_overall$project_name,levels=project_names)
s2 <- reshape2::recast(summary_overall[,c(1,2,3)], celltype~ project_name)[c(3,1,2,4),]  # mean
s3 <- reshape2::recast(summary_overall[,c(1,2,4)], celltype~ project_name)[c(3,1,2,4),]# median
# mean
print(s2)
# median
print(s3)

# Subclusters -------------------------------------------------------------

DefaultAssay(data_merged_deconvolved) <- def.assay <- "predictions2"
data_merged_deconvolved@active.assay
dim(data_merged_deconvolved)
rowSums(data_merged_deconvolved@assays[[def.assay]]$data)
rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)
no_detected <- which(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[-43]<0.01)
detected <- which(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[-43]>0.01)


detected_CM <- sort(names(detected)[grepl(pattern = "CM", x = names(detected))])

detected_FB <- sort(names(detected)[grepl(pattern = "FB", x = names(detected))])

detected_EC <- sort(names(detected)[grepl(pattern = "EC", x = names(detected))])

# Sumamry results plots
pie(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[detected],main = "Predicted cells proportions")
barplot(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[detected],ylim = c(0,1),col = 1:6, main = "Predicted cells proportions")

# Used original prediction data
plot_df <- as.data.frame(t(data_merged_deconvolved@assays[[def.assay]]$data[detected,]))
plot_df$project_name <- data_merged_deconvolved$project_names
plot_df <- reshape2::melt(plot_df)
colnames(plot_df) <- c("project_name","celltype","value")

# plot_df %>% group_by(celltype,project_name) %>% mutate(mean=mean(value))
summary_overall2 <- plot_df %>%
  group_by(celltype,project_name) %>% 
  summarize(
    mean_value = signif(mean(value),2),
    median_value = signif(median(value),2),
    sd_value = signif(sd(value),2),
    min_value = signif(min(value),2),
    max_value = signif(max(value),2)
  )

summary_overall2
summary_df <- reshape2::recast(summary_overall2[,1:3], project_name~ celltype)

summary_df <- summary_df[,c("project_name",detected_CM,detected_FB,detected_EC)]

summary_df_recast <- reshape2::recast(summary_overall2[,1:3], celltype~ project_name,) # mean
summary_df_recast$celltype <- as.character(summary_df_recast$celltype)
s4 <- summary_df_recast[order(summary_df_recast$celltype,decreasing = F),]

summary_df_recast <- reshape2::recast(summary_overall2[,c(1,2,4)], celltype~ project_name,) # median
summary_df_recast$celltype <- as.character(summary_df_recast$celltype)
s5 <- summary_df_recast[order(summary_df_recast$celltype,decreasing = F),]

reshape2::recast(summary_overall2[,1:3], celltype~ project_name)[c(10,7,9,5,3),] # mean CM
reshape2::recast(summary_overall2[,c(1,2,4)], celltype~ project_name)[c(10,7,9,5,3),]# median CM

reshape2::recast(summary_overall2[,1:3], celltype~ project_name)[c(6,4,8,11,2,1),] # mean FB
reshape2::recast(summary_overall2[,c(1,2,4)], celltype~ project_name)[c(6,4,8,11,2,1),]# median FB



# Save tables -------------------------------------------------------------
# Save sumamaries
write.table(summary_overall,file = './outputs/summary_celtypes.tsv', sep = "\t",quote = F)
write.table(summary_overall2,file = './outputs/summary_celtypes_sublusters.tsv', sep = "\t",quote = F)

# Create a new workbook
wb <- createWorkbook()

# Add data to different sheets
addWorksheet(wb, "summary_deconvclusters")
writeData(wb, "summary_deconvclusters", summary_overall)
addWorksheet(wb, "mean_deconvclust")
writeData(wb, "mean_deconvclust", s2)
addWorksheet(wb, "median_deconvclust")
writeData(wb, "median_deconvclust", s3)

addWorksheet(wb, "summary_deconv_subclusters")
writeData(wb, "summary_deconv_subclusters", summary_overall2)
addWorksheet(wb, "mean_deconv_subclust")
writeData(wb, "mean_deconv_subclust", s4)
addWorksheet(wb, "median_deconv_subclust")
writeData(wb, "median_deconv_subclust", s5)
# Save the workbook
saveWorkbook(wb, "./outputs/deconvolution_tables.xlsx", overwrite = TRUE)

##-####
message("END OF FILE!")


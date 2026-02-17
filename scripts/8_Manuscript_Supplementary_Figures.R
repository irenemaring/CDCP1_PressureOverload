#' Script to plot final manuscript figures
#' Starting form deconvolved object 5_Deconvolution_Visium.R and 
#' 
#' Author: Irene Marin Goni
#' Project: CDCP1_spatial
#' Mayo Clinic MPET Department
#' 
#' Workflow:
#' 1. Load data and libraries
#' 2. Plot Spatial dimplots
#' 3. Plot Ridge plots
#' 4. Plot barplots
# Required libraries ------------------------------------------------------

library(Seurat)
library(ggplot2)
library(gt)
library(patchwork)
library(dplyr)
library(tidyr)
library(reshape2)
library(RColorBrewer)
library(scales)
# Set names ---------------------------------------------------------------

project_names <- c("WTSaline", "KOSaline","WTFibrosis","KOFibrosis")
project_labels = c("Saline WT", "Saline KO","AngII/PE WT","AngII/PE KO")
# Load starting objects ---------------------------------------------------
data_merged_deconvolved <- readRDS('./DECONVOLV_SCT_Spatial_RNA2.rds')
subset_obj <- subset(data_merged_deconvolved, project_names %in% c("WTFibrosis","KOFibrosis"))

DefaultAssay(data_merged_deconvolved) <- def.assay <- "predictions2"
no_detected <- which(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[-43]<0.01)
detected <- which(rowMeans(data_merged_deconvolved@assays[[def.assay]]$data)[-43]>0.01)
detected_CM <- sort(names(detected)[grepl(pattern = "CM", x = names(detected))])
detected_FB <- sort(names(detected)[grepl(pattern = "FB", x = names(detected))])
detected_EC <- sort(names(detected)[grepl(pattern = "EC", x = names(detected))])
# Supplementary Figure 4A Spatial CM subtypes -----------------------------
pdf('./figures/Supplementary_Figure_4A_CMsubtypes.pdf', width=18,height = 15)
SpatialFeaturePlot(data_merged_deconvolved, keep.scale = "all",
                   features = detected_CM,
                   pt.size.factor = 1.6, ncol = 4, crop = TRUE) + plot_layout(guides = "collect")
dev.off()
# Supplementary Figure 4B Table CM subtypes -----------------------------
plot_df <- as.data.frame(t(data_merged_deconvolved@assays[["predictions2"]]$data[detected_CM,]))
plot_df$project_name <- data_merged_deconvolved$project_names
plot_df <- reshape2::melt(plot_df)
colnames(plot_df) <- c("project_name","celltype","value")
plot_df$celltype <- factor(plot_df$celltype,levels=sort(names(table(plot_df$celltype))))
plot_df_normalized <- plot_df %>%
  group_by(project_name) %>%
  mutate(total = sum(value),
         normalized_value = value / total) %>%
  ungroup()

gt_table <- plot_summary_table(plot_df, color = FALSE)
gt_table_color <- plot_summary_table(plot_df, color = TRUE)
gtsave(gt_table,  filename = "./figures/summary_table_CMsubtypes.pdf")
gtsave(gt_table,  filename = "./figures/summary_table_CMsubtypes.png")
gtsave(gt_table_color,  filename = "./figures/summary_table_CMsubtypes_color.png")

# Supplementary Figure 4A Spatial FB/EC subtypes -----------------------------
pdf('./figures/Supplementary_Figure_5A_FBsubtypes.pdf', width=18,height = 10)
SpatialFeaturePlot(data_merged_deconvolved, keep.scale = "all",
                   features = detected_FB,
                   pt.size.factor = 1.6, ncol = 4, crop = TRUE) + plot_layout(guides = "collect")
SpatialFeaturePlot(data_merged_deconvolved, keep.scale = "all",
                   features = detected_EC,
                   pt.size.factor = 1.6, ncol = 4, crop = TRUE) + plot_layout(guides = "collect")
dev.off()
# Supplementary Figure 5B Table FB/EC subtypes -----------------------------
plot_df <- as.data.frame(t(data_merged_deconvolved@assays[["predictions2"]]$data[c(detected_FB,detected_EC),]))
plot_df$project_name <- data_merged_deconvolved$project_names
plot_df <- reshape2::melt(plot_df)
colnames(plot_df) <- c("project_name","celltype","value")
plot_df$celltype <- factor(plot_df$celltype,levels=names(table(plot_df$celltype)))
plot_df_normalized <- plot_df %>%
  group_by(project_name) %>%
  mutate(total = sum(value),
         normalized_value = value / total) %>%
  ungroup()

gt_table <- plot_summary_table(plot_df, color = FALSE)
gt_table_color <- plot_summary_table(plot_df, color = TRUE)
gtsave(gt_table,  filename = "./figures/summary_table_FB_ECsubtypes.pdf")
gtsave(gt_table,  filename = "./figures/summary_table_FB_ECsubtypes.png")
gtsave(gt_table_color,  filename = "./figures/summary_table_FB_ECsubtypes_color.png")

# Supplementary Figure 6A Spots CM4 predicitons-----------------------------
DefaultAssay(subset_obj) <- "predictions2"
p <- SpatialFeaturePlot(subset_obj, features = c("CM4")) & theme(
      legend.position = "right",
      legend.direction = "vertical"
    )  
pdf("./figures/Supplementary_Figure6A_SpatialFeaturePlot_CM4.pdf", width = 5, height = 5)
p[[1]] + NoLegend() |  p[[2]] | plot_layout(guides="collect") 
dev.off()

# Supplementary Figure 6B Spots CM6 predicitons-----------------------------
DefaultAssay(subset_obj) <- "predictions2"
p <- SpatialFeaturePlot(subset_obj, features = c("CM6")) & theme(
      legend.position = "right",
      legend.direction = "vertical"
    )  
pdf("./figures/Supplementary_Figure6B_SpatialFeaturePlot_CM6.pdf", width = 5, height = 5)
p[[1]]  |  p[[2]] | plot_layout(guides="collect") 
dev.off()


 ##  -------------------------------------------------- 
 # Violinplot of CM7 and FB5 gene expression of "Loxl2" in subset_obj
 subset_obj2 <- subset(data_merged_deconvolved, prediction_categ2 !="Unassigned")
DefaultAssay(subset_obj2) <- "SCT"
Idents(subset_obj2) <- "prediction_categ2"
gene_list <- c("Col1a2","Fn1","Mmp2","Loxl2","Ccn2")
p <- DotPlot(subset_obj2,features = gene_list, cluster.idents = TRUE  ) & theme(
      legend.position = "right",
      legend.direction = "vertical"
    )
p
dev.off()

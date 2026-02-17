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
# source("./scripts/custom_functions.R")
get_palette <- function(types, palette_name, skip = 2) {
  n <- length(types)
  full_palette <- brewer.pal(9, palette_name)
  
  # Trim lightest colors
  usable_colors <- full_palette[(skip + 1):9]
  
  # In case fewer usable colors than needed, interpolate
  if (n > length(usable_colors)) {
    colors <- colorRampPalette(usable_colors)(n)
  } else {
    colors <- usable_colors[1:n]
  }
  
  setNames(colors, types)
}

# Set names ---------------------------------------------------------------

project_names <- c("WTSaline", "KOSaline","WTFibrosis","KOFibrosis")
project_labels = c("Saline WT", "Saline KO","AngII/PE WT","AngII/PE KO")
# Load starting objects ---------------------------------------------------
data_merged_deconvolved <- readRDS('./DECONVOLV_SCT_Spatial_RNA2.rds')

# Figure 4A Umap original ------------------------------------------------
DefaultAssay(data_merged_deconvolved) <- "SCT"
Idents(data_merged_deconvolved) <- "project_names"
pdf("./figures/Figure4A_UMAP_original.pdf", width = 8, height = 6)
DimPlot(data_merged_deconvolved, reduction="umap_original")
dev.off()
png("./figures/Figure4A_UMAP_original.png", width = 2000, height = 1600, res = 300)
DimPlot(data_merged_deconvolved, reduction="umap_original")
dev.off()
# Figure 4B: Deconvolution -----------------------------------------------

DefaultAssay(data_merged_deconvolved) <- "predictions"
pdf("./figures/Figure4B_Deconvolution.pdf", width = 10, height = 10)
SpatialFeaturePlot(data_merged_deconvolved, features = c("CM","FB","EC","T")) + plot_layout(guides="collect")
dev.off()
png("./figures/Figure4B_Deconvolution.png", width = 2000, height = 1600, res = 300)
SpatialFeaturePlot(data_merged_deconvolved, features = c("CM","FB","EC","T")) + plot_layout(guides="collect")
dev.off()

# Figure 4C Table ---------------------------------------------------------

no_detected <- which(rowMeans(data_merged_deconvolved@assays[["predictions"]]$data)[-7]<0.01)
detected <- which(rowMeans(data_merged_deconvolved@assays[["predictions"]]$data)[-7]>0.01)

plot_df <- as.data.frame(t(data_merged_deconvolved@assays[["predictions"]]$data[detected,]))
plot_df$project_name <- data_merged_deconvolved$project_names
plot_df <- reshape2::melt(plot_df)
colnames(plot_df) <- c("project_name","celltype","value")
plot_df$celltype <- factor(plot_df$celltype, levels = c("CM", "FB", "EC", "T"), labels = c("CM", "FB", "EC", "T cells"))
plot_df_normalized <- plot_df %>%
  group_by(project_name) %>%
  mutate(total = sum(value),
         normalized_value = value / total) %>%
  ungroup()

gt_table <- plot_summary_table(plot_df, color = FALSE)
gt_table_color <- plot_summary_table(plot_df, color = TRUE)

gtsave(gt_table,  filename = "./figures/summary_table.pdf")
gtsave(gt_table,  filename = "./figures/summary_table.png")
gtsave(gt_table_color,  filename = "./figures/summary_table_color.png")

# Figure 1D Spot Gene expression ------------------------------------------
DefaultAssay(data_merged_deconvolved) <- "SCT"
subset_obj <- subset(data_merged_deconvolved, project_names %in% c("WTFibrosis","KOFibrosis"))

gene_list <- c("Col1a2","Fn1","Mmp2","Loxl2")

plots <- lapply(gene_list, function(gene) {
  
  SpatialFeaturePlot(subset_obj, features = gene)  &
    theme(
      legend.position = "right",
      legend.direction = "vertical"
    ) &
    guides(
      fill = guide_colorbar(
        direction = "vertical",
        barheight = unit(4, "cm"),
        barwidth  = unit(0.5, "cm")
      )
    ) 
})
pdf("./figures/Figure4D_Spot_Gene_Expression.pdf", width = 5, height = 5)
print(plots)
dev.off()

# Figure 4E Predicted lables ----------------------------------------------------
detected2 <- which(rowMeans(data_merged_deconvolved@assays[["predictions2"]]$data)[-43]>0.01)
plot_df <- as.data.frame(t(data_merged_deconvolved@assays[["predictions2"]]$data[detected2,]))
plot_df$project_name <- data_merged_deconvolved$project_names
plot_df <- reshape2::melt(plot_df)
colnames(plot_df) <- c("project_name","celltype","value")
plot_df$celltype <- factor(plot_df$celltype,levels=sort(names(table(plot_df$celltype))))
plot_df_normalized <- plot_df %>%
  group_by(project_name) %>%
  mutate(total = sum(value),
         normalized_value = value / total) %>%
  ungroup()
celltypes <- unique(plot_df_normalized$celltype)
# Create color palette (use custom function)
# Split cell types by prefix
cm_types <- sort(grep("^CM", celltypes, value = TRUE))
ec_types <- sort(grep("^EC", celltypes, value = TRUE))
fb_types <- sort(grep("^FB", celltypes, value = TRUE))
# Generate colors
cm_colors <- get_palette(cm_types, "Reds")
ec_colors <- get_palette(ec_types, "Blues")
fb_colors <- get_palette(fb_types, "Greens")
# Combine color list
celltype_colors <- c(cm_colors, ec_colors, fb_colors)

# Barplot
pdf("./figures/Figure4E_Barplot_Predicted_Labels.pdf", width = 6, height = 6)
ggplot(plot_df_normalized, aes(fill = celltype, y = normalized_value, x = project_name)) + 
  geom_bar(position = "stack", stat = "identity") + 
  theme_classic() +
  ylab("Proportion") +
  xlab("") +
  scale_x_discrete(labels = c(
    "WTSaline" = project_labels[1],
    "KOSaline" = project_labels[2],
    "WTFibrosis" = project_labels[3],
    "KOFibrosis" = project_labels[4]
  )) +
  labs(fill = "Cell subtype") +
  scale_y_continuous(labels = percent) +
  scale_fill_manual(values = celltype_colors) +
    ggtitle("Predicted cell subtype labels")+
  theme(
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(face = "bold", size = 12),
    legend.title = element_text(face = "plain", size = 10),
    legend.text = element_text(face = "plain", size = 10)
  )

dev.off()

# Figure 4F Dotplot Markers --------- -------------------------------------------------- 
# Figure 4G Predicted Spatial FB5- --------- -------------------------------------------------- 
DefaultAssay(subset_obj) <- "predictions2"
Idents(subset_obj)
p <- SpatialFeaturePlot(subset_obj, features = c("FB5")) & theme(
      legend.position = "right",
      legend.direction = "vertical"
    )  
pdf("./figures/Figure4F_SpatialFeaturePlot_FB5.pdf", width = 5, height = 5)
p[[1]] |  p[[2]] | plot_layout(guides="collect") 
dev.off()

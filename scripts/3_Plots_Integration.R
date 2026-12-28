#' Script to plot integrated object clustering results
#' Starting from integrated object from 2_Integration_SpatialSamples.R
#' 
#' Author: Irene Marin Goni
#' Mayo Clinic MPET Department
#' # Required libraries ------------------------------------------------------

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(RColorBrewer)
library(purrr)
library(tibble)
library(clustree)
library(cluster)
library(harmony)
source("./scripts/custom_functions.R")
# Set directory paths -----------------------------------------------------

project_names <- c("WTSaline", "KOSaline","WTFibrosis","KOFibrosis")
spatial_path <- paste0(getwd(),"/data/spatial/")

spatial_samples_dirs<- list.files(spatial_path)[1:4]


sample_dir_list <- lapply(paste0(spatial_path, spatial_samples_dirs), print)
sample_dir_files_list <- lapply(paste0(spatial_path, spatial_samples_dirs), list.files)
print(spatial_samples_dirs)
print(sample_dir_files_list[[1]])


# Load starting objects ---------------------------------------------------

# From Re-analysis_2.R
integrated_data <- readRDS('./data/spatial/Seurat_Objects/INTEGRATED_SCT_Spatial_RNA.rds')

Idents(integrated_data) = "opt_clust_integrated"

# Reduce meta-data 

spam_cols <- grepl(paste0(DefaultAssay(integrated_data), "_snn_res"),
                   colnames(integrated_data@meta.data)) |
  grepl("seurat_clusters",colnames(integrated_data@meta.data))

integrated_data@meta.data <- integrated_data@meta.data[,!spam_cols]

# Print QC file ------------------------------------------------------

original_pca_plt <- DimPlot(object = integrated_data, 
                            reduction = "pca", 
                            pt.size = .1, 
                            group.by = "project_names")

corrected_pca_plt <- DimPlot(object = integrated_data, 
                             reduction = "harmony", 
                             pt.size = .1, 
                             group.by = "project_names")
umap_corrected_sample <- DimPlot(object = integrated_data, 
                                 reduction = "umap_harmony", 
                                 pt.size = .1, 
                                 group.by = "project_names")

umap_corrected_clustering <- DimPlot(object = integrated_data, 
                                     reduction = "umap_harmony", 
                                     pt.size = .1, 
                                     group.by = "opt_clust_integrated")

umap_sample <- DimPlot(object = integrated_data, 
                       reduction = "umap_original", 
                       pt.size = .1, 
                       group.by = "project_names")

umap_clustering <- DimPlot(object = integrated_data, 
                           reduction = "umap_original", 
                           pt.size = .1, 
                           group.by = "opt_clust")
umap_clustering_integr <- DimPlot(object = integrated_data, 
                           reduction = "umap_original", 
                           pt.size = .1, 
                           group.by = "opt_clust_integrated")
spatial_UMAP_clusters <-SpatialDimPlot(object = integrated_data,
                                       group.by = "opt_clust_integrated",
                                       pt.size.factor = 1.6,
                                       ncol = 4,
                                       crop = TRUE) +
  plot_layout(guides = "collect")


pdf(file = "./figures_new/integration/SCTHarmony_Integration_02182025.pdf", height = 10, width = 12)
original_pca_plt
corrected_pca_plt
umap_sample+umap_clustering+umap_clustering_integr
umap_corrected_sample+umap_corrected_clustering
spatial_UMAP_clusters
dev.off()

##-####
message("END OF FILE!")
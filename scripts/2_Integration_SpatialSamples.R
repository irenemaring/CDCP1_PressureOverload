#' Script to run basic Seurat pipeline and integration of spatial samples 
#' Starting from QC filtered files from 1_Exploration_SpatialSamples.R
#'
#' Author: Irene Marin Goni
#' Project: CDCP1_spatial
#' Mayo Clinic MPET Department
#' 
#' Workflow:
#' 1. Basic Seurat Pipeline in Spatial object (based in Saez Lab scripts):
#' Function: TransformDataPipeline(
#' 	SCTtransform +
#'	Normalization +
#'	Scale
#'	intra-sample clustering +
#'	Plots)
#' 2. Merge Objects in one
#' 3. Calculate HVG and select top 3000 common and across samples
#' 4. Integration
#' 5. UMAPs and Clustering in integrated objects and plots of cluster analysis
#' 6. Save objects
#' DONE!
#' Next steps: Use 3_Plots_Integration.R for plot and Deconvolution_Visium.R for spot deconvolution

# Required libraries ------------------------------------------------------
rm(list=ls())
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
# From Exploration_SpatialSamples.R
Spatial_RNA_filtered <-  readRDS('./Seurat_objects_rev/FILTERED_Spatial_RNA_list.rds')

# PRINT STATS
sapply(Spatial_RNA_filtered,function(x){
  print(median(colSums(x@assays$Spatial$counts>0)))
  dim(x@assays$Spatial$counts)[2]
})

# 1. Run basic Seurat pipeline -----------------------------------------------

Spatial_RNA_Transformed <- lapply(seq_along(project_names), function(i){
  # This function performs SCT transformation, then LogNorm and Cluster analysis
  TransformDataPipeline(Spatial_RNA_filtered[[i]],
                        project_name = project_names[i],
                        SCT = TRUE,
                        norm_meth = 'LogNormalize',
			                  fig_path = "./figures_new/integration/")})
names(Spatial_RNA_Transformed) <- project_names

saveRDS(Spatial_RNA_Transformed,'./Seurat_objects_rev/TRANSFORMED_SCT_Spatial_RNA_list.rds')

# 2. Merge Objects -----------------------------------------------------------

Spatial_RNA_Transformed <- readRDS('./Seurat_objects_rev/TRANSFORMED_SCT_Spatial_RNA_list.rds')
n_spots_QC <- sapply(Spatial_RNA_Transformed,dim)[2,]
Spatial_RNA_Transformed.combined <- merge(Spatial_RNA_Transformed[[1]],
                                       y = c(Spatial_RNA_Transformed[[2]],
                                             Spatial_RNA_Transformed[[3]],
                                             Spatial_RNA_Transformed[[4]]),
                                       add.cell.ids = c("WTSaline","KOSaline","WTFibrosis","KOFibrosis"),
                                       project = "Spatial_CDCP1")
# Create project metadata
Spatial_RNA_Transformed.combined@meta.data$project_names <- factor(sapply(X = strsplit(colnames(Spatial_RNA_Transformed.combined), split = "_"),
                                                                       FUN = "[", 1),levels = project_names)
# Create Treatment and Condition metadata

Spatial_RNA_Transformed.combined@meta.data$condition <- factor(rep(c("WT","KO","WT","KO"),n_spots_QC), levels = c("WT", "KO"))
table(Spatial_RNA_Transformed.combined@meta.data$condition)
Spatial_RNA_Transformed.combined@meta.data$treatment <- factor(rep(c("Saline","Saline","AngII/PE","AngII/PE"), n_spots_QC), levels = c("Saline","AngII/PE"))
table(Spatial_RNA_Transformed.combined@meta.data$treatment)

# 3.Calculate HVG -----------------------------------------------------------
# Calculate HVG per sample - Here we assume that batch and sample effects aren't as strong
# since cell-types and niches should be greater than the number of batches

hvg_list <- lapply(Spatial_RNA_Transformed, function(x) {
  # 
  # x <- FindVariableFeatures(x, selection.method = "vst", 
  #                           nfeatures = 3000)
  var_genes_df <- HVFInfo(x)
  if(SCT){
    var_genes_df <- var_genes_df[order(var_genes_df$residual_variance,decreasing = T)[1:3000],]
  }else{
    rank_varfeat <- order(x@assays$Spatial@meta.data$vf_vst_counts_rank,decreasing = F)
    var_genes_df <- var_genes_df[rank_varfeat[1:3000],]
  }
  out <- cbind(rownames(var_genes_df),var_genes_df)
  colnames(out) <- c("gene",colnames(HVFInfo(x)))
  out
  })

upset_list <- lapply(hvg_list, function(x) {x$gene})
upset_df <- UpSetR::fromList(upset_list)
upsetplot <- UpSetR::upset(upset_df,order.by = "degree")
# Highly variable genes across samples (intersect with 4 or 3 samples)
upsetplot

# Fair selection of remaining genes (intersect between two samples)
hvg_df <- do.call(rbind, hvg_list)
# Get intersection number
hvg_table <-hvg_df$gene %>%  table(  ) %>%
  sort(decreasing = TRUE)
# Select genes within 2 samples from table
selected_genes2 <- data.frame(
  name = names(hvg_table),
  value = as.numeric(hvg_table),
  stringsAsFactors = FALSE) %>% filter(value==2)
# Select genes within 2 samples in data.frame with variance info
hvg_df2 <- hvg_df[hvg_df$gene%in%selected_genes2$name,]
# Order variable genes by residual variance
if(SCT){
  hvg_df2 <- hvg_df2[order(hvg_df2$residual_variance,decreasing = T),]
}else{
  hvg_df2 <- hvg_df2[order(hvg_df2$variance.standardized,decreasing = T),]
}
hvg_df2 <- hvg_df2[!duplicated(hvg_df2$gene),]

selected_genes34 <- data.frame(
  name = names(hvg_table),
  value = as.numeric(hvg_table),
  stringsAsFactors = FALSE) %>%
  filter(value>2)

# Select top genes up to 3000
genes_to_keep <- hvg_df2[1:(3000-nrow(selected_genes34)),]

# Check distribution among samples
barplot(table(stringr::str_extract(rownames(genes_to_keep),
                                   pattern = "^[A-Z a-z]*")))

# VarFeats
gene_selection <- c(selected_genes34$name ,genes_to_keep$gene)
length(gene_selection)
saveRDS(list(upset_list=upset_list,
             upsetplot=upsetplot,
             final_genelist = gene_selection),"./Seurat_objects_rev/upsetplotHVG.rds")
write.table(gene_selection,"./outputs/commonHVG_integration.csv")

# Re-process it before integration ----------------------------------------

Spatial_RNA_Transformed.combined <- Spatial_RNA_Transformed.combined %>%
  ScaleData(verbose = FALSE) %>% 
  RunPCA(features = gene_selection, 
         npcs = 30, 
         verbose = FALSE) 

# Integrate the data with HARMONY -----------------------
rm(Spatial_RNA_Transformed)
set.seed(123)
integrated_data <- RunHarmony(Spatial_RNA_Transformed.combined,
                              group.by.vars="project_names",
                              reduction.use = "pca",
                              plot_convergence = TRUE,
                              assay.use = "SCT",
                              reduction.save = "harmony",
                              max.iter.harmony = 20)

# Create the UMAPs with new reduction and PCA -----------
set.seed(123)
integrated_data <- integrated_data %>% 
  RunUMAP(reduction = "harmony", dims = 1:30,
          reduction.name = "umap_harmony") %>%
  RunUMAP(reduction = "pca", dims = 1:30,
          reduction.name = "umap_original")
# Find clusters in integrated object with new reduction ---------------

integrated_data <- FindNeighbors(integrated_data, 
                         reduction = "harmony", 
                         dims = 1:30)

# Clustering and optimization -------------------------
print("Optimizing clustering")

seq_res <- seq(0.2, 1.5, 0.2)

integrated_data <- FindClusters(integrated_data,
                                resolution = seq_res,
                                verbose = F)

clustree_plt <- clustree(integrated_data, 
                         prefix = paste0(DefaultAssay(integrated_data), "_snn_res."))


# Optimize clustering ------------------------------------------------------
cell_dists <- dist(integrated_data@reductions$harmony@cell.embeddings,
                   method = "euclidean")
cluster_info <- integrated_data@meta.data[,grepl(paste0(DefaultAssay(integrated_data),"_snn_res"),
                                                 colnames(integrated_data@meta.data))] %>%
  dplyr::mutate_all(as.character) %>%
  dplyr::mutate_all(as.numeric)


silhouette_res <- sapply(colnames(cluster_info), function(x){
  if(length(unique(cluster_info[,x]))==1){return(0)}
  si <- silhouette(cluster_info[,x], cell_dists)
  summary(si)$avg.width
})

silhouette_plots <- lapply(colnames(cluster_info), function(x){
  if(length(unique(cluster_info[,x]))==1){return(0)}
  si <- silhouette(cluster_info[,x], cell_dists)
  plot_shilouette(si,x)
})
integrated_data[["bestSilhouette_clust_integrated"]] <- integrated_data[[names(which.max(silhouette_res))]]

pdf(file = "./figures_new/integration/ClusterAnalysis_SCTHarmony_Integration.pdf", height = 10, width = 12)
clustree_plt
silhouette_plots
dev.off()

# Based on visual analysis of clustree and Silhouette we determined best cluster resolution at 

optim_clus_res <- 0.8
integrated_data[["opt_clust_integrated"]] <- integrated_data[[paste0(DefaultAssay(integrated_data), "_snn_res.",optim_clus_res)]]

saveRDS(integrated_data,'./Seurat_objects_rev/INTEGRATED_SCT_Spatial_RNA.rds')

##-####
message("END OF FILE!")
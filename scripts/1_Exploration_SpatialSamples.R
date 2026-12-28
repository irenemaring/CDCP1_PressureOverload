#' Script to perform EDA and initial QC of CDCP1 spatial samples 
#'
#' Author: Irene Marin Goni
#' Project: CDCP1_spatial
#' Mayo Clinic MPET Department
#' 
#' 1. Load raw data
#' 2. Merge in one object and add metadata (necessary to plot)
#' 3. Plot pre-QC plots
#' 4. Filter by manual cloupe spots and feature thresholds on individual objects
#' 5. Merge in one object and add metadata (necessary to plot)
#' 6. Plot post-QC plots
#' 7. Save objects
#' DONE! 
#' Next step: 2_Integration_SpatialSamples.R


# Required libraries ------------------------------------------------------
rm(list=ls())
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
source("./scripts/custom_functions.R")

# Set directory  paths ----------------------------------------------------

spatial_path <- paste0(getwd(),"/data/spatial/")

spatial_samples_dirs <- list.files(spatial_path)
print(spatial_samples_dirs)

project_names <- c("WTSaline", "KOSaline","WTFibrosis","KOFibrosis")


sample_dir_list <- lapply(paste0(spatial_path, spatial_samples_dirs), print)
sample_dir_files_list <- lapply(paste0(spatial_path, spatial_samples_dirs), list.files)


# 1. Load data ---------------------------------------------------------------

Spatial_RNA <- list()
for (sample in seq(spatial_samples_dirs)[1:4]){
  
  Spatial_RNA[[sample]] <- Load10X_Spatial(paste0(spatial_path, spatial_samples_dirs[sample]),
                                            filename = "raw_feature_bc_matrix.h5",
                                            assay = "Spatial",
                                            filter.matrix = FALSE,
                                            to.upper = FALSE,
                                            image = NULL,
                                            slice = project_names[sample]) # Name for the stored image of the tissue slic
}
names(Spatial_RNA) <- project_names
n_spots_init <- sapply(Spatial_RNA,dim)[2,]
n_spots_init

# 2. Merging in one object to plot ---------------------------------------------

Spatial_RNA.combined <- merge(Spatial_RNA[[1]],
			      y = c(Spatial_RNA[[2]],Spatial_RNA[[3]],Spatial_RNA[[4]]),
                              add.cell.ids = project_names,
                              project = "Spatial_CDCP1")
# Create project metadata
Spatial_RNA.combined@meta.data$project_names <- factor(sapply(X = strsplit(colnames(Spatial_RNA.combined), split = "_"),
                                                              FUN = "[", 1),levels = project_names)
# Create Treatment and Condition metadata
n_spots <- sapply(Spatial_RNA,dim)[2,]
names(n_spots) <- project_names
Spatial_RNA.combined@meta.data$condition <- factor(rep(c("WT","KO","WT","KO"), n_spots), levels = c("WT", "KO"))
table(Spatial_RNA.combined@meta.data$condition)
Spatial_RNA.combined@meta.data$treatment <- factor(rep(c("Saline","Saline","AngII/PE","AngII/PE"), n_spots), levels = c("Saline","AngII/PE"))
table(Spatial_RNA.combined@meta.data$treatment)

# Check removed spots (0 counts)
n_spots_init-n_spots

# 3. Pre QC plots ------------------------------------------------------------
# Add features to plot
Spatial_RNA.combined <- add_features(Spatial_RNA.combined)

# Manual plots (ignore) ------------------------------------------------------------
# Manual Visualization
mydata <- FetchData(object = Spatial_RNA.combined, vars = c('nCount_Spatial',  'nFeature_Spatial','percent_hb', 'project_names', 'condition','treatment'))


plot1 <- ggplot(mydata, aes(x = project_names, y = nCount_Spatial, fill = project_names)) +
                geom_violin() +
                # geom_jitter(size = 0.1, alpha = 0.3,width = 0.025) +
                theme_classic() +
          ggtitle('nCounts Spatial')+ NoLegend()

plot2 <- ggplot(mydata, aes(x = project_names, y = nFeature_Spatial, fill = project_names)) +
                geom_violin() +
                # geom_jitter(size = 0.1, alpha = 0.3,width = 0.025) +
                theme_classic() +
          ggtitle('nFeature Spatial')+ NoLegend()

plot3 <- ggplot(mydata, aes(x = project_names, y = percent_hb, fill = project_names)) +
                geom_violin() +
                # geom_boxplot(size = 0.1, alpha = 0.3,na.rm = T) +
                theme_classic() +
          ggtitle('percent_hb Spatial')+ NoLegend()

plot_all <- wrap_plots(plot1, plot2, plot3, ncol=3)
plot_all

# 3. Pre-QC plots ---------------------------------------------------------

qc_p1 <- Spatial_RNA.combined@meta.data %>%
  ggplot(aes(x = nCount_Spatial, y = nFeature_Spatial, col= project_names)) +
  geom_point() +
  theme_bw() +
  ggtitle("Original data", subtitle = paste0("Total nspots ", ncol(Spatial_RNA.combined)))

dev.off()
pdf('./figures/QC/pre_QC_violinplots.pdf')
VlnPlot(Spatial_RNA.combined,
        features = c("nCount_Spatial", "nFeature_Spatial",  "percent_hb"),
        group.by = "project_names",
        pt.size = 0, ncol = 3)


VlnPlot(Spatial_RNA.combined,
        features = c("nCount_Spatial", "nFeature_Spatial",  "percent_hb"),
        group.by = "treatment",
        pt.size = 0, ncol = 3)

VlnPlot(Spatial_RNA.combined,
        features = c("nCount_Spatial", "nFeature_Spatial",  "percent_hb"),
        group.by = "condition",
        pt.size = 0, ncol = 3)
SpatialFeaturePlot(Spatial_RNA.combined, features = c("nCount_Spatial"),
                   ncol = 2, keep.scale = "all")
SpatialFeaturePlot(Spatial_RNA.combined, features = c("nFeature_Spatial"),
                   ncol = 2, keep.scale = "all")
SpatialFeaturePlot(Spatial_RNA.combined, features = c("percent_hb"),
                   ncol = 2, keep.scale = "all")
qc_p1
qc_p1 + facet_wrap("project_names",nrow = 4)
dev.off()

# 4. QC Filter ---------------------------------------------------------------

# Manual subset in Loupe browser by Irene Marin 
cLoupe_slice_list <- lapply(sample_dir_list[1:4], function(path) { read.csv(paste0(path,'/Keep_Spots_refined.csv'), header = T)})
names(cLoupe_slice_list) <- project_names
sapply(cLoupe_slice_list,function(x) table(x$Keep_Spots))

# cLoupe_slice_merged <- lapply(seq(project_names), function(x){
# cLoupe_slice_list[[x]]$Barcode <- paste0(project_names[x],"_",cLoupe_slice_list[[x]]$Barcode)
# return(cLoupe_slice_list[[x]])
# })
# cLoupe_slice_merged <- do.call(rbind,cLoupe_slice_merged)

Spatial_RNA_filtered <- lapply(seq(project_names), function(i){
  
  obj <-  FilterSamples(Spatial_RNA[[i]],
                        cLoupe_slice_list[[i]],
                        nCount_Spatial_minth = 1200 ,
                        nFeature_Spatial_minth = 50,
                        nCount_Spatial_maxth = 3e4 ,
                        nFeature_Spatial_maxth = 8e3,
                        percent_hb_th = 5,
                        total_gene_count_th = 10)
})

names(Spatial_RNA_filtered) <- project_names

n_spots_QC <- sapply(Spatial_RNA_filtered,dim)[2,]
names(n_spots_QC) <- project_names

# Check removed spots (based on thresholds)
n_spots_init-n_spots_QC
n_removed <- signif(n_spots_QC/n_spots_init*100,4)
message(paste("% of removed spots from RAW data:",paste0(n_removed,"%", collapse = ", ")))

# 5. Merging in one object to plot ---------------------------------------

Spatial_RNA_filtered.combined <- merge(Spatial_RNA_filtered[[1]],
                                       y = c(Spatial_RNA_filtered[[2]],
                                             Spatial_RNA_filtered[[3]],
                                             Spatial_RNA_filtered[[4]]),
                                       add.cell.ids = c("WTSaline","KOSaline","WTFibrosis","KOFibrosis"),
                                       project = "Spatial_CDCP1")
# Create project metadata
Spatial_RNA_filtered.combined@meta.data$project_names <- factor(sapply(X = strsplit(colnames(Spatial_RNA_filtered.combined), split = "_"),
                                                                       FUN = "[", 1),levels = project_names)
# Create Treatment and Condition metadata
Spatial_RNA_filtered.combined@meta.data$condition <- factor(rep(c("WT","KO","WT","KO"),n_spots_QC), levels = c("WT", "KO"))
table(Spatial_RNA_filtered.combined@meta.data$condition)
Spatial_RNA_filtered.combined@meta.data$treatment <- factor(rep(c("Saline","Saline","AngII/PE","AngII/PE"), n_spots_QC), levels = c("Saline","AngII/PE"))
table(Spatial_RNA_filtered.combined@meta.data$treatment)

# 6. Post-QC plots ---------------------------------------------------------

qc_p2 <- Spatial_RNA_filtered.combined@meta.data %>%
  ggplot(aes(x = nCount_Spatial, y = nFeature_Spatial, col= project_names)) +
  geom_point() +
  theme_bw() +
  ggtitle("Original data", subtitle = paste0("Total nspots ", ncol(Spatial_RNA.combined)))

# Visualize data
pdf('./figures/QC/post_QC_violinplots.pdf')
VlnPlot(Spatial_RNA_filtered.combined,
        features = c("nCount_Spatial", "nFeature_Spatial",  "percent_hb"),
        group.by = "project_names",
        pt.size = 0, ncol = 3)

VlnPlot(Spatial_RNA_filtered.combined,
        features = c("nCount_Spatial", "nFeature_Spatial",  "percent_hb"),
        group.by = "treatment",
        pt.size = 0, ncol = 3)

VlnPlot(Spatial_RNA_filtered.combined,
        features = c("nCount_Spatial", "nFeature_Spatial",  "percent_hb"),
        group.by = "condition",
        pt.size = 0, ncol = 3)


SpatialFeaturePlot(Spatial_RNA_filtered.combined,features = c("nCount_Spatial"),
                     ncol = 2, keep.scale = "all")
SpatialFeaturePlot(Spatial_RNA_filtered.combined,features = c("nFeature_Spatial"),
                     ncol = 2, keep.scale = "all")
SpatialFeaturePlot(Spatial_RNA_filtered.combined,features = c("percent_hb"),
                     ncol = 2, keep.scale = "all")
qc_p2
qc_p2 + facet_wrap("project_names",nrow = 4)
dev.off()

# 7. Save data    ------------------------------------------------------------

saveRDS(Spatial_RNA,'./Seurat_objects_rev/RAW_Spatial_RNA_list.rds')
saveRDS(Spatial_RNA.combined,'./Seurat_objects_rev/RAW_Spatial_RNA_merged.rds')

saveRDS(Spatial_RNA_filtered,'./Seurat_objects_rev/FILTERED_Spatial_RNA_list.rds')
saveRDS(Spatial_RNA_filtered.combined,'./Seurat_objects_rev/FILTERED_Spatial_RNA_merged.rds')

##-####
message("END OF FILE!")
#' Script to prepare scRNAseq reference data for deconvolution of spatial data
#' Author: Irene Marin Goni
#' Mayo Clinic MPET Department
#' 
#' Data downloaded from GSE120064 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi)
#' Article source; https://www.ahajournals.org/doi/10.1161/CIRCULATIONAHA.119.043053#d1e398

library(Seurat)
library(dplyr)
library(ggplot2)
library(reshape2)
data_path <- paste0(getwd(),"/data/GSE120064_REF_scRNAseq/")
dir.exists(data_path)
list.files(data_path)

# Load data ---------------------------------------------------------------

rawcounts <- read.csv(paste0(data_path,"GSE120064_TAC_raw_umi_matrix.csv"),row.names = 1)
dim(rawcounts) # 36950 11492
cell_metadata <-  read.delim(paste0(data_path,"GSE120064_TAC_clean_cell_info_summary.txt"))
dim(cell_metadata) # 11492     9
# Create SeuratObject  ----------------------------------------------------

# We next use the count matrix to create a Seurat object.
# The object serves as a container that contains both data (like the count matrix)
# and analysis (like PCA, or clustering results) for a single-cell dataset.

# Not using further filtering as the number of cells in rawcounts corresponds to the article's QC filtered number

mouseTAC_raw <- CreateSeuratObject(counts = rawcounts,
                               project = "CDCP1_ref", 
                               min.cells = 1,
                               min.features = 1,
                               meta.data = cell_metadata)
# Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
# Warning: Data is of class data.frame. Coercing to dgCMatrix.
saveRDS(mouseTAC_raw, './Seurat_objects_rev/mouseTAC_raw.rds')

# Add info
mouseTAC_raw <- PercentageFeatureSet(mouseTAC_raw, "^Hb.*-", col.name = "percent_hb")
# Visualize reference data.
pdf('./figures_new/QC/reference_raw_violinplots.pdf')
VlnPlot(mouseTAC_raw, features = c("nFeature_RNA", "nCount_RNA"))
# See if there are any differences by group (may be batch effects)
VlnPlot(mouseTAC_raw, features = c("nFeature_RNA", "nCount_RNA"), group.by = "condition")
VlnPlot(mouseTAC_raw, features = c("nFeature_RNA", "nCount_RNA"), group.by = "group")
VlnPlot(mouseTAC_raw, features = c("nFeature_RNA","nCount_RNA"), ncol=1, group.by = "sample")
VlnPlot(mouseTAC_raw, features = c("nFeature_RNA","nCount_RNA"), ncol=1, group.by = "plate_id")
VlnPlot(mouseTAC_raw, features = c("nFeature_RNA", "nCount_RNA"), ncol=1, group.by = "CellType")
VlnPlot(mouseTAC_raw, features = c("percent_hb"), ncol=1, group.by = "CellType")
pie(table(cell_metadata$CellType)/length(cell_metadata$CellType))
dev.off()
# Filter cells with %Hb genes > 10%  
mouseTAC_raw <- subset(mouseTAC_raw, percent_hb < 10) # 11492  > 11135 samples

# We are only interested in the 5w samples
mouseTAC_5w <- subset(mouseTAC_raw, sample %in% c( "5w_1",  "5w_2",  "5w_3",  "5w_4",  "5w_5",  "5w_6"))
mouseTAC_5w # 2569 samples

# Visualize 5w reference data
pdf('./figures_new/QC/reference_raw_5weeks_violinplots.pdf')
VlnPlot(mouseTAC_5w, features = c("nFeature_RNA", "nCount_RNA"), group.by = "condition")
VlnPlot(mouseTAC_5w, features = c("nFeature_RNA", "nCount_RNA"), group.by = "group")
VlnPlot(mouseTAC_5w, features = c("nFeature_RNA","nCount_RNA"), ncol=1, group.by = "sample")
VlnPlot(mouseTAC_5w, features = c("nFeature_RNA","nCount_RNA"), ncol=1, group.by = "plate_id")
VlnPlot(mouseTAC_5w, features = c("nFeature_RNA", "nCount_RNA"), ncol=1, group.by = "CellType")
VlnPlot(mouseTAC_5w, features = c("percent_hb"), ncol=1, group.by = "CellType")
pie(table(mouseTAC_5w$CellType)/length(mouseTAC_5w$CellType))
dev.off()

# Create reference, normalize and plot UMAP
#  SCTransform: alternative Normalization that replaces NormalizeData(), ScaleData(), and FindVariableFeatures().
mouseTAC_SCT <- SCTransform(mouseTAC_5w, verbose = TRUE)
mouseTAC_SCT <- RunPCA(mouseTAC_SCT,verbose = TRUE)
pdf('./figures_new/deconvolution/reference_SCT_5weeks.pdf', width = 20)
# plot variable features with  labels
plot1 <- VariableFeaturePlot(mouseTAC_SCT)
LabelPoints(plot = plot1, points = top10, repel = TRUE)
VizDimLoadings(mouseTAC_SCT, dims = 1:2, reduction = "pca")
DimHeatmap(mouseTAC_SCT, dims = 1:6, cells = 500, balanced = TRUE)
ElbowPlot(mouseTAC_SCT,ndims = 50)

mouseTAC_SCT <- FindNeighbors(mouseTAC_SCT, dims = 1:10)
mouseTAC_SCT <- FindClusters(mouseTAC_SCT, resolution = 0.5)
mouseTAC_SCT <- RunUMAP(mouseTAC_SCT, dims = 1:10)

DimPlot(mouseTAC_SCT, reduction = "umap", label = T) +
  DimPlot(mouseTAC_SCT,group.by = "CellType", reduction = "umap", label = T) +
  DimPlot(mouseTAC_SCT,group.by = "SubCluster", reduction = "umap", label = T)


df_plot <- melt(mouseTAC_SCT@meta.data[,c("CellType","SubCluster")])
df_plot %>%
  ggplot(aes(x = forcats::fct_infreq(SubCluster),fill=CellType)) +
  geom_bar() +
  labs(x = "SubCluster",title = "Number of cells per SubCluster")+theme_bw()+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
dev.off()

# Save objects
saveRDS(mouseTAC_5w,'./Seurat_objects_rev/ref_mouseTAC_5w.rds')
saveRDS(mouseTAC_SCT,'./Seurat_objects_rev/ref_mouseTAC_5w_SCT.rds')

message("END OF FILE!")
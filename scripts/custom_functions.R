#' Script with helper functions fo process spatial data
#' Author: Irene Marin Goni
#' Mayo Clinic MPET Department
#'
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(RColorBrewer)
library(scales)
library(ggrepel)
library(patchwork)
library(purrr)
library(tibble)
# library(clustree)
library(cluster)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(VennDiagram)

# ADD MITO, HEMOBLOGIN and RIBOSOMAL feature metadata

add_features <- function(obj,name) {
  # obj <-  CreateSeuratObject(counts = obj@assays$Spatial$counts, project = name, meta.data = obj@meta.data)
  # obj <- subset(obj, nCount_Spatial > 0 & nFeature_Spatial > 0)
  obj <- PercentageFeatureSet(obj, "^mt-", col.name = "percent_mito")
  message(paste("Percent of Mitochondrial genes:", mean(obj$percent_mito, na.rm = T)))
  print(summary(obj$percent_mito))
  obj <- PercentageFeatureSet(obj, "^Hb.*-", col.name = "percent_hb")
  message(paste("Percent of Hb genes:", mean(obj$percent_hb, na.rm = T)))
  print(summary(obj$percent_hb))
  obj <- PercentageFeatureSet(obj, "^Rp-", col.name = "percent_rb")
  message(paste("Percent of Ribosomal genes:", mean(obj$percent_rb, na.rm = T)))
  print(summary(obj$percent_rb))
  message(paste("nCounts"))
  print(summary(obj$nCount_Spatial))
  message(paste("nFeatures"))
  print(summary(obj$nFeature_Spatial))
  return(obj)
}

# FILTER SAMPLES FROM RAW DATA BASED ON CLOUPE AND FEATURE THRESHOLDS
FilterSamples <- function(obj, 
                          cLoupe_slice = NULL,
                          nCount_Spatial_minth = 0 ,
                          nFeature_Spatial_minth = 0,
                          nCount_Spatial_maxth = NULL ,
                          nFeature_Spatial_maxth = NULL,
                          percent_hb_th = 0,
                          percent_mito_th = 0,
                          percent_ribo_th = 0,
                          total_gene_count_th = 0) {
  if (!is.null(cLoupe_slice)){
  # Remove spots by cLoupe manual selection
    message("Removing out tissue spots")
    barcodes_to_keep <- cLoupe_slice$Barcode[cLoupe_slice$Keep_Spots=="Keep_Spots"]
    obj  <- subset(obj, cells = barcodes_to_keep)
    print(paste("Dimensions filtered object:", dim(obj)[1], dim(obj)[2]))
  }
  
  # Add features (use add_features function)
  message("Adding features")
  obj <- add_features(obj)
  
  # Filter according to Hb and mt thresholds
  message("Filter spots by percent Hb, Rb and Mt features")
  obj <- subset(obj, percent_hb < percent_hb_th & percent_mito <= percent_mito_th & percent_rb <= percent_ribo_th)
  
  # Select genes to keep based on total counts accross spots
  message("Filter low expressed genes accross spots")
  genes_keep <- which(rowSums(x = obj@assays$Spatial$counts) > total_gene_count_th)
  obj <- obj[genes_keep,]
  
  # Recalculate the number of genes and reads per spot
  obj$nFeature_Spatial_filt <- colSums(GetAssayData(obj, assay = "Spatial") > 0)
  obj$nCount_Spatial_filt <- colSums(GetAssayData(obj, assay = "Spatial"))
  
  # Filter according to nFeature and nCoutns thresholds (min)
  message("Filter spots by min nFeature and nCounts")
  # To avoid error log_umi = 0 in SCT and NAs in PercentageFeatureSet need to 
  # at least nCount_Spatial_filt > 0 & nFeature_Spatial_filt > 0
  obj <-subset(obj, nCount_Spatial_filt > nCount_Spatial_minth & nFeature_Spatial_filt > nFeature_Spatial_minth)
  
  # Filter according to nFeature and nCounts thresholds (max)
  message("Filter spots by max nFeature and nCounts")
  if(is.null(nCount_Spatial_maxth)){nCount_Spatial_maxth <- max(obj$nCount_Spatial_filt)}
  if(is.null(nFeature_Spatial_maxth)){nFeature_Spatial_maxth <- max(obj$nFeature_Spatial_filt)}
  # To avoid error log_umi = 0 in SCT and NAs in PercentageFeatureSet need to 
  # at least nCount_Spatial > 0 & nFeature_Spatial > 0
  obj <-subset(obj, nCount_Spatial_filt <= nCount_Spatial_maxth & nFeature_Spatial_filt <= nFeature_Spatial_maxth)
  return(obj)
}

# Transform data pipeline function (necessary for integration)
TransformDataPipeline <- function(obj,
                                  project_name,
                                  SCT = NULL,
                                  norm_meth = 'LogNormalize',
                                  fig_path = "./"){
  # SCT transform normalization ------------------------------------
  if(SCT){
    # Scale/Norm/SCT pipeline + PCA
    obj <-  SCTransform(obj,
                        assay = "Spatial",
                        # vars.to.regress = "percent_hb",
                        verbose = F)
    DefaultAssay(obj) <- "SCT"
  }else{
    obj <- FindVariableFeatures(obj, 
                                selection.method = 'vst', 
                                nfeatures = 3000, 
                                verbose = FALSE)
    DefaultAssay(obj) <- "Spatial"
  }
                             
  # cpm normalization ----------------------------------------------
  obj <- NormalizeData(obj, 
                       normalization.method = norm_meth, 
                       scale.factor = 10000, 
                       verbose = F)
  
  # dimensionality reduction --------------------------------------------------
 
  obj <- ScaleData(obj, 
                   verbose = F, 
                   features = rownames(obj)) %>%
    RunPCA(verbose = TRUE) %>%
    RunUMAP(reduction = 'pca', dims = 1:30, verbose = F)
  
  # Start clustering --------------------------------------------------------------------
  
  obj <- FindNeighbors(obj, reduction = "pca", dims = 1:30)
  obj <- FindClusters(obj, 
                      cluster.name = "noOpt_clusters",
                      verbose = F)
 
  
  print("Optimizing clustering")
  # Optimize ---------------------------------------------------------------------------------
  seq_res <- seq(0.2, 1.5, 0.2)
    
  obj <- FindClusters(obj, 
                        resolution = seq_res,
                        verbose = F)
  cell_dists <- dist(obj@reductions$pca@cell.embeddings,
                     method = "euclidean")
  
  cluster_info <- obj@meta.data[,grepl(paste0(DefaultAssay(obj), "_snn_res"),
                                                 colnames(obj@meta.data))] %>%
    dplyr::mutate_all(as.character) %>%
    dplyr::mutate_all(as.numeric)
  
  silhouette_res <- sapply(colnames(cluster_info), function(x){
    if(length(unique(cluster_info[,x]))==1){return(0)}
    si <- silhouette(cluster_info[,x], cell_dists)
    summary(si)$avg.width
  })
  
  optm_res <- names(which.max(silhouette_res))
  obj[["opt_clust"]] <- obj[[optm_res]] 

  # Reduce meta-data -------------------------------------------------------------------------
  spam_cols <- grepl(paste0(DefaultAssay(obj), "_snn_res"),
                     colnames(obj@meta.data)) |
    grepl("seurat_clusters", colnames(obj@meta.data))

  obj@meta.data <- obj@meta.data[,!spam_cols]
  
  # Plot final cluster resolution --------------------------------------------------------------------
  final_embedding1 <- DimPlot(obj, group.by = "noOpt_clusters") +
    ggtitle(paste0("n spots ",
                   ncol(obj)))
  
  spatial_embedding1 <- SpatialDimPlot(obj,
                                      group.by = "noOpt_clusters",
                                      label = TRUE,
                                      label.size = 0,
                                      stroke = 0,image.alpha = 0.7,
                                      label.box = F)
  
  qc_panel_a <- cowplot::plot_grid(final_embedding1, spatial_embedding1, ncol = 2)
  
  final_embedding2 <- DimPlot(obj, group.by = "opt_clust") +
    ggtitle(paste0("n spots ", 
                   ncol(obj), 
                   " ",
                   optm_res))
  
  spatial_embedding2 <- SpatialDimPlot(obj,
                                      group.by = "opt_clust",
                                      label = TRUE, 
                                      label.size = 0,
                                      stroke = 0, image.alpha = 0.7,
                                      label.box = F)
  
  qc_panel_b <- cowplot::plot_grid(final_embedding2, spatial_embedding2, ncol = 2)
  # Silhouette
  cluster_info_plot <- obj@meta.data[,c("noOpt_clusters","opt_clust")] %>%  
    dplyr::mutate_all(as.character) %>%
    dplyr::mutate_all(as.numeric)
  
  silhouette_plots <- lapply(colnames(cluster_info_plot), function(x){
    si <- silhouette(cluster_info_plot[,x], cell_dists)
    plot_shilouette(si,x)
  })
  
  qc_panel_c <- cowplot::plot_grid(plotlist = silhouette_plots)
  p <-  FeaturePlot(obj, features = c("percent_hb",
                                      "nCount_Spatial",
                                      "nFeature_Spatial"),ncol = 3)
  
  qc_panel_d <- wrap_plots(final_embedding1+final_embedding2,
                           patchwork::patchworkGrob(p),nrow=2)
  
  # Plot QC files
  print("plotting qc features")
  if(SCT){
  pdf(file = paste0(fig_path, project_name, '_SCT_transformed_plot.pdf'), width = 16, height = 8)
  }else{pdf(file = paste0(fig_path, project_name, '_transformed_plot.pdf'), width = 16, height = 8)
  }
  plot(qc_panel_a)
  plot(qc_panel_b)
  plot(qc_panel_c)
  plot(qc_panel_d)
  dev.off()
  message("\nFinished Transformation\n")
  return(obj)

}



SparkPipeline <- function(obj, project_name, out_path){
  # Adapted from https://github.com/saezlab/visium_heart/blob/master/st_snRNAseq/01.1_spatial_QC_reading/run_spark.R
  counts <- GetAssayData(obj, assay = "Spatial") %>% as.matrix %>% t %>% as.data.frame
  
  geometry <- GetTissueCoordinates(obj)
  colnames(geometry) <- c("row", "col", "barcode")

  
  # just to be cautious, we will align the counts and locations ourselves 
  merged <- merge(counts %>% rownames_to_column("barcode"), 
                  geometry %>% select("barcode", "row", "col"), by = "barcode")
  # delete unnecesary objects
  rm(obj)
  rm(counts)
  rm(geometry)
  
  spark.counts <- merged %>% select(-c("barcode","row","col")) %>% t
  colnames(spark.counts) <- merged %>% pull("barcode")
  
  #SPARK cannot handle NA's
  spark.counts[is.na(spark.counts)] <- 0
  
  genes_nreads_total <- (rowSums(spark.counts > 0)/ncol(spark.counts))
  genes_nreads_total <- genes_nreads_total[genes_nreads_total >= 0.01]
  
  spark.counts <- spark.counts[names(genes_nreads_total), ]
  
  #Let's reduce the feature space (genes with super low counts)
  spark.location <- merged %>% column_to_rownames("barcode") %>% select("row", "col")
  
  rm(merged)
  sparkX <- sparkx(spark.counts,
                   spark.location,
                   numCores=1,
                   option="mixture")
  
  write.csv(sparkX$res_mtest %>% 
              rownames_to_column("gene"), 
            file = paste0(out_path,"/",project_name,"_SPARK_results.csv"), col.names = T)
  return(sparkX)
}

GSE_analysis <- function(geneList,Annotation_DB){
  # Adapted from https://github.com/saezlab/visium_heart/blob/master/st_snRNAseq/01.1_spatial_QC_reading/run_spark_ora.R
  
  ResultsDF = matrix(0,nrow = length(Annotation_DB), ncol = 5)
  rownames(ResultsDF) = names(Annotation_DB)
  colnames(ResultsDF) = c("GenesInPathway","GenesInList","GeneNames","p_value","adjPval")
  DB_genecontent = length(unique(unlist(Annotation_DB)))
  
  GenesDB = DB_genecontent 
  SelectedGenes = length(geneList)  
  for(gset in rownames(ResultsDF)){
    GP = length(Annotation_DB[[gset]][[1]])
    GL = length(intersect(Annotation_DB[[gset]][[1]],geneList))
    
    ResultsDF[gset,"GenesInList"] = GL
    ResultsDF[gset,"GenesInPathway"] = GP
    ResultsDF[gset,"GeneNames"] = paste(intersect(Annotation_DB[[gset]][[1]],geneList),collapse = ",")
    ResultsDF[gset,"p_value"] = phyper(q=GL - 1, m=GP, n=GenesDB-GP, k=SelectedGenes, lower.tail = FALSE, log.p = FALSE)
  }
  ResultsDF[,"adjPval"] = p.adjust(ResultsDF[,"p_value"],method = "BH")
  ResultsDF = data.frame(ResultsDF,stringsAsFactors = F)
  ResultsDF = ResultsDF[order(ResultsDF[,"p_value"]),]
  
  ResultsDF = ResultsDF %>% 
    rownames_to_column("gset") %>% 
    mutate_at(c("GenesInPathway","GenesInList",
                "p_value","adjPval"), 
              as.numeric) %>% 
    mutate(adjPval=signif(adjPval,3)) %>% 
    mutate(GeneRatio = GenesInList/GenesInPathway) %>% 
    mutate(GeneRatio=signif(GeneRatio,3))
    
  return(ResultsDF)
  
}

# Deconvolution pipeline function
DeconvolvePipeline <- function(obj,
                               ref, 
                               ref.red = NULL,
                               ref.assay = "SCT", 
                               reduction.name = "predictions",
                               cells2deconv) {
            # obj: ST Object to deconvolve
            # ref: reference singe-cell Object
            # ref.red: reduction to use from reference data. If null PCA will be computed and used.
            # ref.assay: assay to use from the reference data 
            # cells2deconv: vector of celltype annotation labels to use from ref
  
  # Deconvolution
  anchors <- FindTransferAnchors(reference = ref,
                                 reduction = "pcaproject",
                                 query = obj,
                                 reference.reduction = ref.red,
                                 reference.assay = ref.assay,
                                 query.assay = "SCT",
                                 normalization.method = "SCT")
  
  predictions.assay <- TransferData(anchorset = anchors, 
                                    refdata = cells2deconv, 
                                    prediction.assay = TRUE,
                                    weight.reduction = obj[["pca"]], 
                                    dims = 1:30)
  
  obj[[reduction.name]] <- predictions.assay
  DefaultAssay(obj) <- reduction.name
  return(obj)
}


# Plotting Functions ------------------------------------------------------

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

# Plot shilouette clustering
plot_shilouette <- function(sil.obj, snn, print.summary = TRUE, ...){
  df <- as.data.frame(sil.obj[, 1:3], stringsAsFactors = TRUE)
  # order by cluster and by sil_width
  df <- df[order(df$cluster, df$sil_width), ]
  if(!is.null(rownames(df))){ df$name <- factor(rownames(df), levels = rownames(df))
  }else {df$name <- as.factor(1:nrow(df))}
  df$cluster <- as.factor(df$cluster)
  mapping <- aes(x = sil_width, y = name, fill = cluster)
 
   p <- ggplot(df, mapping) +
     geom_bar(stat="identity") +
    labs(y = "", x = "Silhouette width Si",
         title = paste0("Clusters silhouette plot for SNN resolution of ", snn),
         subtitle =   paste0("\n Average silhouette width: ", 
                        round(mean(df$sil_width), 4)))+
    geom_vline(xintercept = mean(df$sil_width), linetype = "dashed", color = "red" )+
    theme(axis.text.y=element_blank(),axis.ticks=element_blank())
   
   recap <-summary(sil.obj)
   n <- as.matrix(summary(sil.obj)$clus.sizes)
   sil.sum <- data.frame(cluster = names(recap$clus.avg.widths), size =  as.matrix(recap$clus.sizes),
                         ave.sil.width = round(recap$clus.avg.widths,4), stringsAsFactors = TRUE)
   if(print.summary) {print(sil.sum)}
   message( "SNN resolution of ", snn, " average silhouette width: ", round(recap$avg.width,4))
   return(p)
}


# Plot Ridgeplots
plot_ridge_clusters <- function(group=NULL, obj= NULL, project_names=NULL, project_labels = NULL){
  
  if (is.null(group)){stop("Need group")}
  if (is.null(obj)){stop("Need seurat object")}
  if (is.null(project_names)){stop("Need project names")}
  if (is.null(project_labels)){
    project_labels = project_names
    message("Using project names as labels")}
  reorder_default_colors <- c("#001840","#7290C1","#f5c400","#fcedb2")
  
  ridge_list <- RidgePlot(object = obj,
                          idents = project_names,
                          features = group,
                          fill.by = "ident",
                          ncol = 2,
                          same.y.lims = T,
                          combine = F, 
                          sort = F)
  
  for (i in seq_along(ridge_list)){
    ridge_list[[i]] <-  ridge_list[[i]]+  xlab("Cell type proportion %") + ylab("Condition") + theme(legend.position = "none")
    ridge_list[[i]]$data$ident <-  factor(ridge_list[[i]]$data$ident, 
                                          levels = rev(project_names),
                                          labels = rev(project_labels))
    ridge_list[[i]] <- ridge_list[[i]] + 
      scale_fill_discrete(breaks = project_names,
                          type = rev(reorder_default_colors),
                          labels = project_labels) +
      theme(plot.title = element_text(size = 30),
            axis.title.x = element_text(size = 20), # X-axis title size
            axis.title.y = element_text(size = 20), # Y-axis title size
            axis.text.x = element_text(size = 12),  # X-axis text size
            axis.text.y = element_text(size = 12))   # Y-axis text size
  }
  patchwork::wrap_plots(ridge_list, ncol = 1)
}

plot_ridge_subclustersBis <- function(group=NULL, obj= NULL, project_names=NULL, project_labels = NULL){
  
  if (is.null(group)){stop("Need group")}
  if (is.null(obj)){stop("Need seurat object")}
  if (is.null(project_names)){stop("Need project names")}
  if (is.null(project_labels)){
    project_labels = project_names
    message("Using project names as labels")}
  
  reorder_default_colors <- c("#001840","#7290C1","#f5c400","#fcedb2")
  ridge_list <- RidgePlot(object = obj,
                          cols = reorder_default_colors,
                          idents = project_names,
                          stack = T,
                          features = group,
                          fill.by = "ident",
                          same.y.lims = T,
                          combine = F,
                          sort = F) +
    xlab("Cell type proportion %") + ylab("") +
    scale_fill_discrete(breaks = project_names,
                        labels = project_labels,
                        type = rev(reorder_default_colors)) +
    theme(
      axis.title.x = element_text(size = 20), # X-axis title size
      strip.text = element_text(size = 20), # Y-axis title size
      axis.text.x = element_text(size = 12),  # X-axis text size
      axis.text.y = element_blank())   # Y-axis text size
  
  ridge_list$data$ident <-  factor(ridge_list$data$ident, levels = rev(project_names))
  ridge_list
}

my_dotplot_enrichment <- function(clusterP_obj,
                                  subtitle="",
                                  category = 30,
                                  wraplabel=30){
  dotplot(clusterP_obj,
          showCategory = category,
          label_format = wraplabel) + scale_color_viridis() + 
    ggtitle(label = "",
            subtitle = subtitle)+
  theme(
    axis.title.x = element_blank(),
    plot.subtitle = element_text(family = "Arial",face = "bold", size = 12),
    axis.title = element_text(family = "Arial",face = "bold", size = 12),
    axis.text = element_text(family = "Arial",face = "bold", size = 12),
    legend.title = element_text(family = "Arial", face = "plain", size = 10),
    legend.text = element_text(family = "Arial", face = "plain", size = 10)
  )
}
#' Create enhanced GSEA dotplot visualization
#'
#' @param gsea_result A GSEA result object from clusterProfiler
#' @param n_pathways Number of top pathways to show for each direction (default: 10)
#' @param wrap_width Character width for wrapping pathway descriptions (default: 40)
#' @param viridis_option Viridis palette option (default: "D" - viridis)
#'
#' @return A ggplot object
#'
#' @examples
#' # For a single GSEA result:
#' plot_gsea_enhanced(gsea_KEGG)
#'
#' # For multiple GSEA results:
#' p1 <- plot_gsea_enhanced(gsea_KEGG, viridis_option = "D")
#' p2 <- plot_gsea_enhanced(gsea_GO, n_pathways = 8, viridis_option = "A")
#'
plot_gsea_enhanced <- function(gsea_result, n_pathways = 10, wrap_width = 40, 
                               viridis_option = "D") {
  
  # Load necessary libraries
  require(ggplot2)
  require(dplyr)
  require(stringr)
  require(viridis)
  
  # Convert GSEA result to data frame
  gsea_df <- as.data.frame(gsea_result)
  
  # Check if we have results
  if(nrow(gsea_df) == 0) {
    return(ggplot() + 
             annotate("text", x = 0.5, y = 0.5, label = "No significant pathways found") +
             theme_void())
  }
  
  # Filter top positive and negative NES pathways and add regulation category
  top_positive <- gsea_df %>%
    filter(NES > 0) %>%
    arrange(p.adjust,desc(NES)) %>%
    slice_head(n = n_pathways) %>%
    mutate(Regulation = "Upregulated")
  
  top_negative <- gsea_df %>%
    filter(NES < 0) %>%
    arrange(p.adjust,NES) %>%
    slice_head(n = n_pathways) %>%
    mutate(Regulation = "Downregulated")
  
  # Combine the top positive and negative pathways
  top_pathways <- bind_rows(top_positive, top_negative)
  
  # If no results after filtering
  if(nrow(top_pathways) == 0) {
    return(ggplot() + 
             annotate("text", x = 0.5, y = 0.5, label = "No significant pathways found") +
             theme_void())
  }
  
  # Wrap pathway descriptions for better display
  top_pathways <- top_pathways %>%
    mutate(
      # Create wrapped description
      Wrapped_Description = sapply(Description, 
                                   function(x) str_wrap(x, width = wrap_width),
                                   USE.NAMES = FALSE),
      # Keep original NES values - don't take absolute value
      display_NES = NES
    )
  
  # Create a custom ggplot dot plot with facets
  ggplot(top_pathways, aes(x = reorder(Wrapped_Description, display_NES), y = display_NES)) +
    geom_point(aes(size = setSize, color = p.adjust)) +
    scale_color_viridis(
      option = viridis_option,
      direction = -1,  # Reverse direction to make small p-values darker
      name = "Adjusted\np-value"
    ) +
    scale_size_continuous(range = c(3, 10), name = "Gene Set Size") +
    facet_wrap(~ Regulation, scales = "free_y") +  # Facet by regulation status with free scales
    coord_flip() +  # Flip coordinates for better readability
    labs(
      title = "Top Enriched Pathways from GSEA",
      subtitle = paste0("Top ", n_pathways, " pathways in each direction"),
      x = "Pathway", 
      y = "Normalized Enrichment Score (NES)"
    ) +
    theme_minimal() +
    theme(
      axis.text.y = element_text(family = "Arial",size = 9),
      axis.title = element_text(family = "Arial",size = 10),
      strip.text = element_text(family = "Arial",size = 11, face = "bold"),  # Facet labels
      plot.title = element_text(family = "Arial",size = 12, face = "bold"),
      plot.subtitle = element_text(family = "Arial",size = 11, color = "darkgrey"),
      panel.spacing = unit(1, "lines"),  # More space between facets
      legend.position = "right",
      legend.box = "vertical",  # Stack legends vertically
      # panel.grid.major.y = element_blank()  # Remove horizontal grid lines for cleaner look
    )
}

#' Create enhanced GSEA lollipop plot visualization
#'
#' @param gsea_result A GSEA result object from clusterProfiler
#' @param n_pathways Number of top pathways to show for each direction (default: 10)
#' @param wrap_width Character width for wrapping pathway descriptions (default: 40)
#' @param viridis_option Viridis palette option (default: "D" - viridis)
#' @param line_size Size of the lollipop stick (default: 0.5)
#' @param line_color Color of the lollipop stick (default: "gray50")
#'
#' @return A ggplot object
#'
#' @examples
#' # For a single GSEA result:
#' plot_gsea_lollipop(gsea_KEGG)
#'
#' # For multiple GSEA results with custom parameters:
#' p1 <- plot_gsea_lollipop(gsea_KEGG, viridis_option = "D")
#' p2 <- plot_gsea_lollipop(gsea_GO, n_pathways = 8, viridis_option = "A")
#'
plot_gsea_lollipop <- function(gsea_result, n_pathways = 10, wrap_width = 40, 
                               viridis_option = "D", line_size = 0.5, line_color = "gray50") {
  
  # Load necessary libraries
  require(ggplot2)
  require(dplyr)
  require(stringr)
  require(viridis)
  
  # Convert GSEA result to data frame
  gsea_df <- as.data.frame(gsea_result)
  
  # Check if we have results
  if(nrow(gsea_df) == 0) {
    return(ggplot() + 
             annotate("text", x = 0.5, y = 0.5, label = "No significant pathways found") +
             theme_void())
  }
  
  # Filter top positive and negative NES pathways and add regulation category
  top_positive <- gsea_df %>%
    filter(NES > 0) %>%
    arrange(p.adjust,desc(NES)) %>%
    slice_head(n = n_pathways) %>%
    mutate(Regulation = "Upregulated")
  
  top_negative <- gsea_df %>%
    filter(NES < 0) %>%
    arrange(p.adjust,NES) %>%
    slice_head(n = n_pathways) %>%
    mutate(Regulation = "Downregulated")
  
  # Combine the top positive and negative pathways
  top_pathways <- bind_rows(top_positive, top_negative)
  
  # If no results after filtering
  if(nrow(top_pathways) == 0) {
    return(ggplot() + 
             annotate("text", x = 0.5, y = 0.5, label = "No significant pathways found") +
             theme_void())
  }
  
  # Wrap pathway descriptions for better display
  top_pathways <- top_pathways %>%
    mutate(
      # Create wrapped description
      Wrapped_Description = sapply(Description, 
                                   function(x) str_wrap(x, width = wrap_width),
                                   USE.NAMES = FALSE),
      # Keep original NES values
      display_NES = NES
    )
  
  # Create a custom ggplot lollipop plot with facets
  ggplot(top_pathways, aes(x = reorder(Wrapped_Description, display_NES), y = display_NES)) +
    # Add the lollipop "stick" (line from zero to the point)
    geom_segment(aes(xend = reorder(Wrapped_Description, display_NES), 
                     y = 0, yend = display_NES),
                 color = line_color, size = line_size) +
    # Add the lollipop "head" (point at the end)
    geom_point(aes(size = setSize, color = p.adjust)) +
    # Add a reference line at y=0
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray70", size = 0.5) +
    # Color scale using viridis
    scale_color_viridis(
      option = viridis_option,
      direction = -1,  # Reverse direction to make small p-values darker
      name = "Adjusted\np-value"
    ) +
    scale_size_continuous(range = c(3, 10), name = "Gene Set Size") +
    facet_wrap(~ Regulation, scales = "free_y") +  # Facet by regulation status with free scales
    coord_flip() +  # Flip coordinates for better readability
    labs(
      title = "GSEA Pathway Enrichment - Lollipop Plot",
      subtitle = paste0("Top ", n_pathways, " pathways in each direction"),
      x = "Pathway", 
      y = "Normalized Enrichment Score (NES)"
    ) +
    theme_minimal() +
    theme(
      axis.text.y = element_text(family = "Arial",size = 9),
      axis.title = element_text(family = "Arial",size = 10),
      strip.text = element_text(family = "Arial",size = 11, face = "bold"),  # Facet labels
      plot.title = element_text(family = "Arial",size = 12, face = "bold"),
      plot.subtitle = element_text(family = "Arial",size = 11, color = "darkgrey"),
      panel.spacing = unit(1, "lines"),  # More space between facets
      legend.position = "right",
      legend.box = "vertical",  # Stack legends vertically
      panel.grid.major.y = element_blank(),  # Remove horizontal grid lines for cleaner look
      panel.grid.minor = element_blank()     # Remove minor grid lines for cleaner look
    )
}
# VOLCANO, VENN and DENSITY PLOTS -----------------------------------------

# Plot Volcano plots from FindMarkers
create_volcano_plot <- function(data,
                                pval_cutoff = 1e-5,
                                log2fc_cutoff = 1,
                                legend_title = "Significance",
                                text = FALSE) {
  
  # Create the base plot
  volcano_plot <- ggplot(data, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
    geom_point(aes(color = p_val_adj < pval_cutoff & abs(avg_log2FC) > log2fc_cutoff), alpha = 0.6) +  # Highlight significant genes
    scale_color_manual(values = c("gray", "red")) +  # Set colors (non-significant = gray, significant = red)
    theme_minimal() +
    labs(
      title = "Volcano Plot of Differential Expression",
      subtitle = paste("Significance: Adjusted pvalue <", pval_cutoff, "and |Log2FC| > 1:",log2fc_cutoff ),
      x = "Log2 Fold Change",
      y = "-Log10 Adjusted P-value",
      color = legend_title
    ) +
    theme(
      plot.title = element_text(size = 16, face = "bold"),
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 14)
    ) + 
    coord_cartesian(ylim = c(0, 350))  # Adjust y-limits
  
  # Filter the data for significant genes
  filter_data <- data %>%
    filter(p_val_adj < pval_cutoff & abs(avg_log2FC) > log2fc_cutoff)
  
  # If 'text' is set to "yes", add gene labels using geom_text_repel
  if (text) {
    volcano_plot <- volcano_plot + geom_text_repel(
      data = filter_data,  # Filtered data for significant genes
      aes(label = rownames(filter_data)),  # Use row names as gene labels
      size = 3, box.padding = 0.35, point.padding = 0.5, segment.color = "gray50",
      max.overlaps = 10, force = 10
    )
  }
  
  return(volcano_plot)
}

# Venn Diagram
create_venn_diagram <- function(set_list, category_names=NULL, fill_colors = c("red", "green", "blue"), 
                                alpha = 0.5, cex = 5, cat_cex = 1.5, cat_pos = c(325, 30, 180),cat.dist = 0.1) {

  if(is.null(category_names)){category_names <-  names(set_list)}
  message("Plotting sets: ",paste0(category_names, collapse = ' / '))
  # Check that the number of sets and category names match
  if(length(set_list) != length(category_names)) {
    stop("The number of sets and category names must be the same.")
  }
  # Create the Venn diagram
  venn.plot <- venn.diagram(
    x = set_list,                              # List of sets
    category.names = category_names,           # Names for the sets
    filename = NULL,                           # Prevent saving to file
    output = TRUE,                             # Return the diagram as an object
    col = "black",                             # Border color
    fill = fill_colors,                        # Fill color for each set
    alpha = alpha,                             # Transparency of the fill
    cat.col = fill_colors,                     # Category label color
    cat.cex = cat_cex,                         # Category label font size
    cex = cex,                                # Value font size  
    cat.dist = cat.dist, 
    cat.pos = cat_pos                          # Category label positioning
  )
  
  # Draw the Venn diagram
  grid.draw(venn.plot)
}

# Density
plot_density_DEG_genes <-
  function(de_markers, mycolor, sub_title = "") {
    ggplot(de_markers, aes(x =  avg_log2FC)) +
      geom_histogram(
        aes(y = ..density..),
        fill = 'white',
        color = mycolor,
        alpha = 0.5
      ) +
      geom_density(color = "black", size = 1) +
      geom_ribbon(
        aes(ymin = 0, ymax = ..density..),
        fill = mycolor,
        alpha = 0.85,
        stat = "density"
      ) +
      labs(
        title = "",
        subtitle = sub_title,
        # subtitle = paste("Cluster",mycolor-1 ),
        x = "avg_log2FC",
        y = "Density"
      ) +
      theme_minimal()+
      theme(
        plot.subtitle = element_text(family = "Arial",face = "bold", size = 12),
        axis.title = element_text(family = "Arial",face = "bold", size = 12),
        axis.text = element_text(family = "Arial",face = "bold", size = 12),
        legend.title = element_text(family = "Arial", face = "plain", size = 10),
        legend.text = element_text(family = "Arial", face = "plain", size = 10)
      )
  }


# Custom findMarkers adn Enrichments --------------------------------------


# Custom FindMarkers 
myFindMarkers <- function(obj,
                          ident.1, ident.2 = NULL, 
                          group.by = NULL, 
                          subset.ident = NULL,
                          only.pos = FALSE){
  if(is.null(group.by) && is.null(subset.ident)){
    df <- FindMarkers(
      obj,
      ident.2 = ident.2,
      ident.1 = ident.1,
      only.pos = only.pos,
      recorrect_umi = FALSE)
  }else if(is.null(subset.ident)){
    df <- FindMarkers(
      obj,
      group.by = group.by,
      ident.2 = ident.2,
      ident.1 = ident.1,
      only.pos = only.pos,
      recorrect_umi = FALSE)
    }else if (is.null(group.by)) {
      df <- FindMarkers(
        obj,
        subset.ident = subset.ident,
        ident.2 = ident.2,
        ident.1 = ident.1,
        only.pos = only.pos,
        recorrect_umi = FALSE)
    }else{
      df <- FindMarkers(
        obj,
        subset.ident = subset.ident,
        group.by = group.by,
        ident.2 = ident.2,
        ident.1 = ident.1,
        only.pos = only.pos,
        recorrect_umi = FALSE)
    }
    df <-  df %>%
      mutate(sign = p_val < 5e-2) %>% # only pval
      mutate(sign2 =  (abs(avg_log2FC) > 1 & # pval and log2FC > 1
                         p_val < 5e-2)) %>%
      mutate(sign3 = (p_val_adj < 5e-2)) %>% # only p.adjust 
      mutate(sign4 =  (abs(avg_log2FC) > 1 &
                         p_val_adj < 5e-2)) #padjsut and log2FC > 1
  
return(list(DEGs = df))
}
  
# Enrichment
run_enrichment_analysis <- function(genes,
                                    universe =NULL,
                                    org = "mmu",
                                    pvalueCutoff = 0.05, 
                                    qvalueCutoff = 0.05,
                                    pAdjustMethod = "BH") {

  if (!(org %in% c("mmu", "hsa"))) {
    stop("Invalid organism! Please use 'mmu' for mouse or 'hsa' for human.")
  }
  # Select the correct annotation database
  if(org == "mmu"){OrgDb = org.Mm.eg.db}else{OrgDb = org.Hs.eg.db}
  gene_entrez_universe <- keys(org.Mm.eg.db, keytype = "SYMBOL")
  if(!is.null(universe)){
    gene_entrez_universe <- bitr(universe, fromType = "SYMBOL",toType = "ENTREZID",OrgDb = OrgDb)
    }
  # Convert gene symbols to ENTREZ IDs
  gene_entrez <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = OrgDb)
  
  # Gene Ontology (GO) Enrichment Analysis
  go_enrich_BP <- enrichGO(
    gene         = gene_entrez$ENTREZID,
    OrgDb        = OrgDb,          
    ont          = "BP", 
    universe = gene_entrez_universe$ENTREZID,
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = pAdjustMethod,                 
    qvalueCutoff = qvalueCutoff,                  
    readable     = TRUE                   
  )
  go_enrich_MF <- enrichGO(
    gene         = gene_entrez$ENTREZID,
    OrgDb        = OrgDb,          
    ont          = "MF", 
    universe = gene_entrez_universe$ENTREZID,
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = pAdjustMethod,                 
    qvalueCutoff = qvalueCutoff,                  
    readable     = TRUE                   
  )
  go_enrich_CC <- enrichGO(
    gene         = gene_entrez$ENTREZID,
    OrgDb        = OrgDb,          
    ont          = "CC", 
    universe = gene_entrez_universe$ENTREZID,
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = pAdjustMethod,                 
    qvalueCutoff = qvalueCutoff,                  
    readable     = TRUE                   
  )
  # KEGG Pathway Enrichment Analysis
  kegg_enrich <- enrichKEGG(
    gene         = gene_entrez$ENTREZID,
    organism     = org, 
    universe = gene_entrez_universe$ENTREZID,
    pAdjustMethod = pAdjustMethod,                 
    qvalueCutoff = qvalueCutoff,
    pvalueCutoff = pvalueCutoff
  )
  # Function to check enrichment result and return NULL if empty
  safe_dotplot <- function(enrich_result, subtitle) {
    if ( sum(enrich_result@result$p.adjust < pvalueCutoff)==0) {
      message("No enrichment results for: ", subtitle)
      return(NULL)  # Return NULL if empty
    }
    
    return(
      dotplot(enrich_result, showCategory = 15, x = "count", size = "GeneRatio", color = "p.adjust") + 
        ggtitle("Enrichment", subtitle)
    )
  }

  # Generate dot plots safely
  plot_go_dot_BP <- safe_dotplot(go_enrich_BP, "GO Biological Process")+ scale_color_viridis()
  plot_go_dot_MF <- safe_dotplot(go_enrich_MF, "GO Molecular Function")+ scale_color_viridis()
  plot_go_dot_CC <- safe_dotplot(go_enrich_CC, "GO Celular Component")+ scale_color_viridis()
  plot_kegg_dot  <- safe_dotplot(kegg_enrich, "KEGG pathways")
  
  # Remove NULL plots before combining
  plots_list <- list(plot_go_dot_BP, plot_go_dot_MF, plot_go_dot_CC, plot_kegg_dot)
  plots_list <- Filter(Negate(is.null), plots_list)  # Remove NULL values
  
  # Combine only if there are valid plots
  if (length(plots_list) != 4) {
    combined_plot <- tryCatch(
      patchwork::wrap_plots(plots_list),
      error = function(e) {
        message("❌ Error in combined_plot: ", e$message)
        return(NULL)
      }
    )
    }else {
    combined_plot <-  patchwork::wrap_plots(plots_list, nrow=2)
  }
  # Print the final combined plot if it exists
  if (!is.null(combined_plot)) {
    print(combined_plot)
  } else {
    message("⚠️ Plot combination failed.")
  }
  
  return(list(Results=list(BP=go_enrich_BP,
                           MF=go_enrich_MF,
                           CC=go_enrich_CC,
                           KEGG=kegg_enrich),
              Plots=list(BP=plot_go_dot_BP,
                         MF=plot_go_dot_MF,
                         CC=plot_go_dot_CC,
                         KEGG=plot_kegg_dot,
                         comb=combined_plot)))
}

# Example usage:
# fibrosis_genes <- c("Col1a1", "Tgfb1", "Mmp2", "Fn1", "Acta2")  # Replace with your genes
# run_enrichment_analysis(fibrosis_genes, organism = "mmu", pvalueCutoff = 0.05, qvalueCutoff = 0.05)

# Enrichment
run_gsea_analysis <- function(DE_result,
                                    org = "mmu",
                                    pvalueCutoff = 0.05, 
                                    pAdjustMethod = "BH") {
  
  if (!(org %in% c("mmu", "hsa"))) {
    stop("Invalid organism! Please use 'mmu' for mouse or 'hsa' for human.")
  }
  # Select the correct annotation database
  if(org == "mmu"){OrgDb = org.Mm.eg.db}else{OrgDb = org.Hs.eg.db}

  min_nonzero <- min(DE_result$p_val_adj[DE_result$p_val_adj > 0])
  DE_result$p_val_adj[DE_result$p_val_adj == 0] <- min_nonzero * 0.1 
  DE_result$p_val_adj[DE_result$p_val_adj == 1] <- 0.9999
  DE_result <- DE_result %>% mutate(gsea_rank = avg_log2FC *(-log10(p_val_adj)))
  genes <- DE_result$gsea_rank
  names(genes) <- rownames(DE_result)
  genes_sorted <- sort(genes, decreasing=T)
  # Convert gene symbols to ENTREZ IDs
  gene_entrez <- bitr(names(genes_sorted), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = OrgDb)
  names(genes_sorted) <- gene_entrez$ENTREZID
  print(any(genes_sorted ==0))
  # Gene Ontology (GO) Enrichment Analysis
  go_enrich_BP <- gseGO(
    geneList    = genes_sorted,
    OrgDb        = OrgDb,          
    ont          = "BP", 
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = pAdjustMethod                
  )
  go_enrich_MF <- gseGO(
    geneList    = genes_sorted,
    OrgDb        = OrgDb,          
    ont          = "MF", 
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = pAdjustMethod                
  )
  go_enrich_CC <- gseGO(
    geneList    = genes_sorted,
    OrgDb        = OrgDb,          
    ont          = "CC", 
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = pAdjustMethod                
  )
  # KEGG Pathway Enrichment Analysis
  kegg_enrich <- gseKEGG(
    geneList    = genes_sorted,
    organism     = org, 
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = pAdjustMethod                
  )
  # Function to check enrichment result and return NULL if empty
  safe_dotplot <- function(enrich_result, subtitle) {
    if ( sum(enrich_result@result$p.adjust < pvalueCutoff)==0) {
      message("No enrichment results for: ", subtitle)
      return(NULL)  # Return NULL if empty
    }
    
    return(
      dotplot(enrich_result, showCategory = 15, x = "count", size = "GeneRatio", color = "p.adjust") + 
        ggtitle("Enrichment", subtitle)
    )
  }
  
  # Generate dot plots safely
  plot_go_dot_BP <- safe_dotplot(go_enrich_BP, "GO Biological Process")+ scale_color_viridis()
  plot_go_dot_MF <- safe_dotplot(go_enrich_MF, "GO Molecular Function")+ scale_color_viridis()
  plot_go_dot_CC <- safe_dotplot(go_enrich_CC, "GO Celular Component")+ scale_color_viridis()
  plot_kegg_dot  <- safe_dotplot(kegg_enrich, "KEGG pathways")
  
  # Remove NULL plots before combining
  plots_list <- list(plot_go_dot_BP, plot_go_dot_MF, plot_go_dot_CC, plot_kegg_dot)
  plots_list <- Filter(Negate(is.null), plots_list)  # Remove NULL values
  

  # Combine only if there are valid plots
  if (length(plots_list) != 4) {
    combined_plot <- tryCatch(
      patchwork::wrap_plots(plots_list),
      error = function(e) {
        message("❌ Error in combined_plot: ", e$message)
        return(NULL)
      }
    )
  }else {
    combined_plot <-  patchwork::wrap_plots(plots_list, nrow=2)
  }
  # Print the final combined plot if it exists
  if (!is.null(combined_plot)) {
    print(combined_plot)
  } else {
    message("⚠️ Plot combination failed.")
  }
  
  
  return(list(Results=list(BP=go_enrich_BP,
                           MF=go_enrich_MF,
                           CC=go_enrich_CC,
                           KEGG=kegg_enrich),
              PlotsGSEA=list(BP=plot_go_dot_BP,
                         MF=plot_go_dot_MF,
                         CC=plot_go_dot_CC,
                         KEGG=plot_kegg_dot,
                         comb=combined_plot)))
}


# Volcano and density plots -----------------------------------------------



# Get module scores function -----------------------------------------------------------------------------------
#' Copyright (c) [2020] [Ricardo O. Ramirez Flores]
#' roramirezf@uni-heidelberg.de
#' Modified by Irene Marin Goni
#' Generates a module score matrix
#' 
#' @param visium_slide: Seurat object
#' @param MS_regulon: list of gene sets
#' @return a visium object
library(dorothea)
library(viper)
library(decoupleR)
get_wmean_score <- function(visium_slide, 
                            network,
                            assay = "RNA",
                            module_name = "user_gsets") {
  
  
  gset_mat <- decoupleR::run_wmean(network = network,
                        mat = GetAssayData(visium_slide, assay = assay),
                        .source = "source",
                        .target = "target",
                        .mor = "mor",
                        .likelihood = "likelihood",
                        times = 100)
  
  gset_mat <- gset_mat %>% 
    dplyr::filter(statistic == "norm_wmean") %>%
    dplyr::select(-c("statistic","p_value")) %>%
    pivot_wider(names_from = condition, values_from = score) %>%
    column_to_rownames("source") %>%
    as.matrix()
  
  visium_slide[[module_name]] <- CreateAssayObject(data = gset_mat)
  
  return(visium_slide)
}

# CDCP1 in Pressure-Overload-Induced Cardiac Fibrosis

Analysis repository for spatial transcriptomic data in **“Cdcp1 Deletion Attenuates Pressure Overload-Induced Cardiac Fibrosis and Adverse Remodeling in Mice”**. 

The manuscript is accepted for publication in *Communications Medicine*.

## Abstract

Cardiac fibrosis contributes to heart failure progression, but effective antifibrotic therapies remain limited. Human genetic studies associate lower CDCP1 expression with myocardial recovery, and CDCP1 promotes cardiac fibroblast proliferation in vitro. However, its role in cardiac fibrosis in vivo was previously unknown.

Wild-type and Cdcp1 exon 1-deleted mice received continuous angiotensin II/phenylephrine (AngII/PE) or saline infusion for 28 days. Cardiac remodeling was assessed by serial echocardiography, and interstitial fibrosis was quantified by picrosirius red staining. Cardiac tissue was further characterized by bulk RNA sequencing, exploratory spatial transcriptomics, and flow cytometry. CDCP1 was also silenced in human ventricular fibroblasts.

AngII/PE-treated Cdcp1-knockout mice had lower left ventricular mass index and approximately 40% less interstitial collagen than treated wild-type mice, despite similar ventricular wall thickness. Bulk RNA sequencing showed attenuation of extracellular matrix, inflammatory, and profibrotic gene programs. Exploratory spatial profiling was directionally concordant with the histologic and bulk transcriptomic findings. Flow cytometry found no genotype-dependent differences in baseline fibroblast or endothelial-cell frequencies. In human ventricular fibroblasts, CDCP1 silencing reduced extracellular matrix gene expression and collagen I deposition without increasing cleaved caspase-3.

These findings indicate that CDCP1 contributes to cardiac fibrotic remodeling in vivo and promotes matrix-producing fibroblast responses. CDCP1 may therefore represent a potential target for further antifibrotic investigation.

## Study Design

The primary analysis compared four experimental groups:

| Genotype | Treatment | Group label |
|---|---|---|
| Wild type | Saline | `WTSaline` |
| Cdcp1 knockout | Saline | `KOSaline` |
| Wild type | AngII/PE | `WTFibrosis` |
| Cdcp1 knockout | AngII/PE | `KOFibrosis` |

The repository contains the spatial transcriptomic and plotting workflows that support the manuscript. The analyses include:

- Quality control and integration of four Visium spatial transcriptomics samples.
- Harmony-based integration and clustering.
- Deconvolution of spatial spots using a mouse transverse aortic constriction single-cell RNA-seq reference.
- Spatial and manuscript-level visualization of genotypic and treatment effects.
- Quantification of predicted cardiomyocyte, fibroblast, endothelial, and immune states.

![Graphical Abstract](graphical_abstract_spatial_T.png)

## Repository Structure

```text
.
+-- scripts/
¦   +-- 1_Exploration_SpatialSamples.R
¦   +-- 2_Integration_SpatialSamples.R
¦   +-- 3_Plots_Integration.R
¦   +-- 4_scRNAseq_Ref.R
¦   +-- 5_Deconvolution_Visium.R
¦   +-- 7_Manuscript_figures.R
¦   +-- 8_Manuscript_Supplementary_Figures.R
¦   +-- custom_functions.R
¦   +-- plot_functions.R
+-- LICENSE
```

## Analysis Workflow

Run scripts from the repository root.

1. **`1_Exploration_SpatialSamples.R`** — loads raw Visium spatial objects, inspects quality metrics, applies spot-level QC, and performs manual tissue-spot filtering.
2. **`2_Integration_SpatialSamples.R`** — normalizes and transforms each sample, identifies highly variable genes, integrates the samples with Harmony, performs clustering, and saves the integrated Seurat object.
3. **`3_Plots_Integration.R`** — visualizes batch integration, clustering, and spatial distributions.
4. **`4_scRNAseq_Ref.R`** — creates the single-cell RNA-seq reference from GSE120064, filters hemoglobin-high cells, selects the 5-week samples, and prepares the SCT reference.
5. **`5_Deconvolution_Visium.R`** — transfers reference cell-type labels to spatial spots and quantifies major and subcluster-level predictions.
6. **`7_Manuscript_figures.R`** — generates main manuscript spatial transcriptomic figures.
7. **`8_Manuscript_Supplementary_Figures.R`** — generates supplementary spatial and subcluster figures.

## Requirements

The scripts were developed in R using the following packages:

- CRAN: `Seurat`, `ggplot2`, `patchwork`, `dplyr`, `tidyr`, `purrr`, `tibble`, `RColorBrewer`, `clustree`, `cluster`, `harmony`, `reshape2`, `scales`, `gt`, `ggrepel`, `openxlsx`, `stringr`, `UpSetR`, `VennDiagram`
- Bioconductor: `clusterProfiler`, `org.Mm.eg.db`, `enrichplot`, `dorothea`, `viper`, `decoupleR`


## Data and Reproducibility

Raw spatial data, Seurat objects, bulk RNA-seq results, echocardiography data, histology data, and source data used for figures are not included in this repository.

The single-cell reference is based on public data from **GEO accession GSE120064**.


## Publication

**Ghazal R, Srinivas AN, Wang M, Cao JJL, Wang L, Marín-Goñi I, et al.** “Cdcp1 Deletion Attenuates Pressure Overload-Induced Cardiac Fibrosis and Adverse Remodeling in Mice.” *Communications Medicine*, forthcoming.

### Authors

Rachad Ghazal, MD; Akshatha N. Srinivas, PhD; Min Wang, MD, MSc; Jenny Jia Ling Cao, MB BChir; Li Wang, MD, PhD; Irene Marín-Goñi, PharmD, MS; William Sherman, MS; August John, PhD; Hridyanshu Vyas, MBBS; Carolyn M. Roos, MS; Runqing Huang, MD, PhD; Rachel M. Gilbert, PhD; Nichole A. Schussler, BS; Tamas Ordog, MD; Chen Wang, PhD; Christy E. Trussoni, MS; Do Young Lim, PhD; Darren J. Baker, PhD, M.S.; Gianfranco Sinagra, MD; Richard Weinshilboum, MD; Duan Liu, PhD; Laura J. Lambert, PhD; Jordan Miller, PhD; Daniel J. Tschumperlin, PhD; and Naveen L. Pereira, MD.

### Repository authorship

Irene Marín-Goñi

## License

This repository is licensed under the [MIT License](LICENSE).

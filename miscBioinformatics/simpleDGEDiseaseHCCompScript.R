# this was a simple first pass basically looking at DGE between disease and HC
library(Seurat)
library(Matrix)
library(dplyr)
library(ggplot2)
library(monocle3)
library(SeuratWrappers)
library(EnhancedVolcano)
library(tidyverse)
library(cowplot)
library(patchwork)
library(WGCNA)
library(hdWGCNA)
library(harmony)
library(igraph)
library(magrittr)
library(JASPAR2020)
library(JASPAR2024)
library(motifmatchr)
library(TFBSTools)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(GenomicRanges)
library(xgboost)
library(presto)
library(SeuratDisk)
library(anndata)
library(hdf5r)
library(Matrix)
library(dplyr)
library(ggplot2)
library(tidyr)

Sys.setenv(TMPDIR = "E:/Rtemp", TMP = "E:/Rtemp", TEMP = "E:/Rtemp")
unlink(tempdir(), recursive = TRUE)   # clear the cached temp
tempdir(check = TRUE)                  # force re-evaluation
tempdir()                              # confirm it now shows E:/Rtemp

ALSData<- readRDS('/Users/pennerc/Downloads/ALS_Microglia_v1.rds')
PDData<- readRDS('/Users/pennerc/Downloads/PD_Microglia_v2.rds')
ADData<- readRDS('/Users/pennerc/Downloads/SEA-AD_Microglia-Only-AllDonors.rds')


unique(ALSData$Diagnosis)
unique(PDData$Diagnosis)
unique(ADData$diagnosis)


#ok to start out we are going to look at the differences between HC and various diseases to see if we can have a data driven approach to GPNMB high stuff

Idents(ALSData) <- "diagnosis"

#=======================
FeaturePlot(ALSData, c('P2RY12','GPNMB','CD74','ACSL1','MRC1'), reduction="umap")


FeaturePlot(ALSData, c('P2RY12','GPNMB','INSIG1'), reduction="umap")


unique(ALSData$Diagnosis)


unique(ALSData$diagnosis_detailed)

# Join layers (Seurat v5) and set identity
ALSData <- JoinLayers(ALSData)
Idents(ALSData) <- "diagnosis_detailed"

# DEG: NC vs ALS  (positive avg_log2FC = up in ALS)
HCvsALS.markers <- FindMarkers(
  ALSData,
  ident.1         = "sALS",
  ident.2         = "C9ALS",
  test.use        = "wilcox",
  min.pct         = 0,
  logfc.threshold = 0
)

EnhancedVolcano(HCvsALS.markers,
                rownames(HCvsALS.markers),
                x ="avg_log2FC",
                y ="p_val",
                title = 'HC vs ALS',
                pCutoff = 10e-6,
                FCcutoff = 1,
                pointSize = 3.0,
                labSize = 3.0)




# Top 100 genes UP in ALS, ranked by p-value
up_in_ALS <- HCvsALS.markers[HCvsALS.markers$avg_log2FC > 0, ]
up_in_ALS <- up_in_ALS[order(up_in_ALS$p_val), ][1:100, ]
topHits_upINALS <- rownames(up_in_ALS)


down_in_ALS <- HCvsALS.markers[HCvsALS.markers$avg_log2FC < 0, ]
down_in_ALS <- down_in_ALS[order(down_in_ALS$p_val), ][1:100, ]
topHits_downINALS <- rownames(down_in_ALS)



# Score each cell on the ALS-up module
ALSData <- AddModuleScore(
  ALSData,
  features = list(topHits_upINALS),
  name     = "Top100_ALSup"
)

# Score each cell on the ALS-up module
ALSData <- AddModuleScore(
  ALSData,
  features = list(topHits_downINALS),
  name     = "Top100_ALSDown"
)

#just looking at sd, I think this approach is legit... 

sd(ALSData$Top100_ALSup1)
sd(ALSData$Top100_ALSDown1)
ALSData$ALS_polarized <- ALSData$Top100_ALSup1 - ALSData$Top100_ALSDown1

# Where the ALS-up signature localizes in UMAP space
FeaturePlot(
  ALSData,
  features  = c("Top100_ALSup1","Top100_ALSDown1","ALS_polarized","GPNMB"),   # AddModuleScore appends "1"
  reduction = "umap",
  label     = TRUE
) & scale_color_gradientn(colours = c("grey85", "orange", "firebrick"))

## now look at the correlation of all genes across each cell with the polarized module score

# Top 500 DEGs by p-value, regardless of direction
top150_genes <- rownames(HCvsALS.markers[order(HCvsALS.markers$p_val), ][1:150, ])

# Restrict to ALS cells only
als_cells <- colnames(ALSData)[ALSData$Diagnosis == "ALS"]

# Expression matrix subset to those genes x ALS cells
expr  <- GetAssayData(ALSData, assay = "RNA", layer = "data")[top150_genes, als_cells]
score <- ALSData$ALS_polarized[als_cells]

# Correlation of each gene with the polarized score across ALS cells
cor_vec <- as.vector(cor(t(as.matrix(expr)), score))
names(cor_vec) <- rownames(expr)

cor_dfALS <- data.frame(gene = names(cor_vec), cor = cor_vec)
cor_dfALS <- cor_dfALS[order(-cor_dfALS$cor), ]
head(cor_dfALS, 20)
tail(cor_dfALS, 20)


# Output directory
out_dir <- "/Volumes/PC60/scRNASeqAnalyses/ConsensussMappingHCvsDisease/ALS"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Full DEG table (gene as a column so it isn't lost on write)
write.csv(
  data.frame(gene = rownames(HCvsALS.markers), HCvsALS.markers, row.names = NULL),
  file = file.path(out_dir, "HCvsALS_DEGs_all.csv"),
  row.names = FALSE
)

# Gene–polarized-score correlations (ALS cells)
write.csv(
  cor_dfALS,
  file = file.path(out_dir, "HCvsALS_polarized_correlations.csv"),
  row.names = FALSE
)

#######

# --- Per-cluster comparison: module score vs GPNMB vs a homeostatic marker ---
VlnPlot(
  ALSData,
  features = c("ALS_polarized", "GPNMB", "Top100_ALSDown1"),
  group.by = "seurat_clusters",   # swap for your cluster column if named differently
  pt.size  = 0,                   # drop the jitter; 590K-ish cells makes it unreadable
  ncol     = 1
)

## okay now let's look at AD




ADData <- readRDS('/Users/pennerc/Downloads/SEA-AD_Microglia-Only-AllDonors.rds')

# Inspect structure before committing to column/label names
Idents(ADData) <- "diagnosis"
FeaturePlot(ADData, c('P2RY12','GPNMB','CD74','MT-ND3','MRC1'), reduction="umap")
FeaturePlot(ADData, c('P2RY12','GPNMB','INSIG1'), reduction="umap")
unique(ADData$diagnosis)            # <- confirm the AD vs control labels here

# Join layers (Seurat v5) and set identity
ADData <- JoinLayers(ADData)
Idents(ADData) <- "diagnosis"

# Drop mitochondrial and ribosomal genes before DEG
all_genes <- rownames(ADData)
mt_ribo   <- grep("^MT-|^RP[SL]", all_genes, value = TRUE)
keep_genes <- setdiff(all_genes, mt_ribo)


# DEG: NC vs ALS  (positive avg_log2FC = up in ALS)
HCvsAD.markers <- FindMarkers(
  ADData,
  ident.1         = "AD",
  ident.2         = "Control",
  test.use        = "wilcox",
  min.pct         = 0,
  logfc.threshold = 0
)



# Drop mitochondrial and ribosomal genes from the results table
mt_ribo <- grep("^MT-|^RP[SL]", rownames(HCvsAD.markers), value = TRUE)
HCvsAD.markers <- HCvsAD.markers[!rownames(HCvsAD.markers) %in% mt_ribo, ]

EnhancedVolcano(HCvsAD.markers,
                rownames(HCvsAD.markers),
                x ="avg_log2FC",
                y ="p_val",
                title = 'HC vs AD',
                pCutoff = 10e-6,
                FCcutoff = 1,
                pointSize = 3.0,
                labSize = 3.0)







# Top 100 genes UP in AD, ranked by p-value
up_in_AD <- HCvsAD.markers[HCvsAD.markers$avg_log2FC > 0, ]
up_in_AD <- up_in_AD[order(up_in_AD$p_val), ][1:100, ]
topHits_upINAD <- rownames(up_in_AD)

down_in_AD <- HCvsAD.markers[HCvsAD.markers$avg_log2FC < 0, ]
down_in_AD <- down_in_AD[order(down_in_AD$p_val), ][1:100, ]
topHits_downINAD <- rownames(down_in_AD)

# Score each cell on the AD-up module
ADData <- AddModuleScore(
  ADData,
  features = list(topHits_upINAD),
  name     = "Top100_ADup"
)
# Score each cell on the AD-down module
ADData <- AddModuleScore(
  ADData,
  features = list(topHits_downINAD),
  name     = "Top100_ADDown"
)

sd(ADData$Top100_ADup1)
sd(ADData$Top100_ADDown1)
ADData$AD_polarized <- ADData$Top100_ADup1 - ADData$Top100_ADDown1

# Where the AD-up signature localizes in UMAP space
FeaturePlot(
  ADData,
  features  = c("Top100_ADup1","Top100_ADDown1","AD_polarized","GPNMB"),
  reduction = "umap",
  label     = TRUE
) & scale_color_gradientn(colours = c("grey85", "#E07B00", "#7B2D8B"))

## Correlation of top DEGs with the polarized module score, AD cells only
top150_genes <- rownames(HCvsAD.markers[order(HCvsAD.markers$p_val), ][1:150, ])

# Restrict to AD cells only
ad_cells <- colnames(ADData)[ADData$diagnosis == "AD"]

expr  <- GetAssayData(ADData, assay = "RNA", layer = "data")[top150_genes, ad_cells]
score <- ADData$AD_polarized[ad_cells]

cor_vec <- as.vector(cor(t(as.matrix(expr)), score))
names(cor_vec) <- rownames(expr)

cor_dfAD <- data.frame(gene = names(cor_vec), cor = cor_vec)
cor_dfAD <- cor_dfAD[order(-cor_dfAD$cor), ]
head(cor_dfAD, 20)
tail(cor_dfAD, 20)





# Output directory
out_dir <- "/Volumes/PC60/scRNASeqAnalyses/ConsensussMappingHCvsDisease/AD"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Full DEG table (gene as a column so it isn't lost on write)
write.csv(
  data.frame(gene = rownames(HCvsAD.markers), HCvsAD.markers, row.names = NULL),
  file = file.path(out_dir, "HCvsAD_DEGs_all.csv"),
  row.names = FALSE
)

# Gene–polarized-score correlations (ALS cells)
write.csv(
  cor_dfAD,
  file = file.path(out_dir, "HCvsAD_polarized_correlations.csv"),
  row.names = FALSE
)


#######
# --- Per-cluster comparison: module score vs GPNMB vs a homeostatic marker ---
VlnPlot(
  ADData,
  features = c("AD_polarized", "GPNMB", "Top100_ADDown1"),
  group.by = "seurat_clusters",
  pt.size  = 0,
  ncol     = 1
)



## ok now finally with PD

PDData<- readRDS("E:/ConsensussMappingHCvsDisease/PD_Microglia_updatedHarmony_v3.rds")


# Inspect structure before committing to column/label names
Idents(PDData) <- "diagnosis"




DimPlot(PDData, reduction = "umap", group.by = "dataset_source")




FeaturePlot(PDData, c('P2RY12','GPNMB','CD74','MT-ND3','MRC1'), reduction="umap")
FeaturePlot(PDData, c('P2RY12','GPNMB','INSIG1'), reduction="umap")
unique(PDData$diagnosis)            #





# Join layers (Seurat v5) and set identity
PDData <- JoinLayers(PDData)


Idents(PDData) <- "Diagnosis"

all_genes  <- rownames(PDData)
mt_ribo    <- grep("^MT-|^RP[SL]", all_genes, value = TRUE)
keep_genes <- setdiff(all_genes, mt_ribo)

HCvsPD.markers <- FindMarkers(
  PDData,
  ident.1         = "PD",
  ident.2         = "NC",
  features        = keep_genes,
  test.use        = "wilcox",
  min.pct         = 0,
  logfc.threshold = 0
)


HCvsPD.markers["GPNMB", ]











# Drop mitochondrial and ribosomal genes from the results table
mt_ribo <- grep("^MT-|^RP[SL]", rownames(HCvsPD.markers), value = TRUE)
HCvsPD.markers <- HCvsPD.markers[!rownames(HCvsPD.markers) %in% mt_ribo, ]

EnhancedVolcano(HCvsPD.markers,
                rownames(HCvsPD.markers),
                x ="avg_log2FC",
                y ="p_val_adj",
                title = 'HC vs PD',
                pCutoff = 10e-6,
                FCcutoff = 1,
                pointSize = 3.0,
                labSize = 3.0)


# Top 100 genes UP in PD, ranked by p-value
up_in_PD <- HCvsPD.markers[HCvsPD.markers$avg_log2FC > 0, ]
up_in_PD <- up_in_PD[order(up_in_PD$p_val), ][1:100, ]
topHits_upINPD <- rownames(up_in_PD)

down_in_PD <- HCvsPD.markers[HCvsPD.markers$avg_log2FC < 0, ]
down_in_PD <- down_in_PD[order(down_in_PD$p_val), ][1:100, ]
topHits_downINPD <- rownames(down_in_PD)

# Score each cell on the PD-up module
PDData <- AddModuleScore(
  PDData,
  features = list(topHits_upINPD),
  name     = "Top100_PDup"
)
# Score each cell on the PD-down module
PDData <- AddModuleScore(
  PDData,
  features = list(topHits_downINPD),
  name     = "Top100_PDDown"
)

sd(PDData$Top100_PDup1)
sd(PDData$Top100_PDDown1)
PDData$PD_polarized <- PDData$Top100_PDup1 - PDData$Top100_PDDown1

# Where the PD-up signature localizes in UMAP space
FeaturePlot(
  PDData,
  features  = c("Top100_PDup1","Top100_PDDown1","PD_polarized","GPNMB"),
  reduction = "umap",
  label     = TRUE
) & scale_color_gradientn(colours = c("grey85", "#E07B00", "#7B2D8B"))

## Correlation of top DEGs with the polarized module score, PD cells only
top150_genes <- rownames(HCvsPD.markers[order(HCvsPD.markers$p_val), ][1:150, ])

# Restrict to PD cells only
pd_cells <- colnames(PDData)[PDData$Diagnosis == "PD"]

expr  <- GetAssayData(PDData, assay = "RNA", layer = "data")[top150_genes, pd_cells]
score <- PDData$PD_polarized[pd_cells]

cor_vec <- as.vector(cor(t(as.matrix(expr)), score))
names(cor_vec) <- rownames(expr)

cor_dfPD <- data.frame(gene = names(cor_vec), cor = cor_vec)
cor_dfPD <- cor_dfPD[order(-cor_dfPD$cor), ]
head(cor_dfPD, 20)
tail(cor_dfPD, 20)

# Output directory
out_dir <- "/Volumes/PC60/scRNASeqAnalyses/ConsensussMappingHCvsDisease/PD"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Full DEG table (gene as a column so it isn't lost on write)
write.csv(
  data.frame(gene = rownames(HCvsPD.markers), HCvsPD.markers, row.names = NULL),
  file = file.path(out_dir, "HCvsPD_DEGs_all.csv"),
  row.names = FALSE
)

# Gene–polarized-score correlations (PD cells)
write.csv(
  cor_dfPD,
  file = file.path(out_dir, "HCvsPD_polarized_correlations.csv"),
  row.names = FALSE
)

#######
# --- Per-cluster comparison: module score vs GPNMB vs a homeostatic marker ---
VlnPlot(
  PDData,
  features = c("PD_polarized", "GPNMB", "Top100_PDDown1"),
  group.by = "seurat_clusters",
  pt.size  = 0,
  ncol     = 1
)





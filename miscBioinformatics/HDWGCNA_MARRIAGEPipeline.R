# a new pipeline to do joint hdwgcna analyses (concensus network and/or cross disease confirmation)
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










## hmm ok, now let's move on to hdwgcna stuff

# I'll just rerun from scratch for all of them then create a sloppy concensus network, there is a better way to do this but for the immediate future I'll just focus on
#getting the figure finished

## download all the raw matrices and whatnot


# ============================================================
## Step 1 download all the raw matrices and whatnot




ALSData<- readRDS("E:/ConsensussMappingHCvsDisease/ALS_Microglia_v1.rds")
PDData<- readRDS("E:/ConsensussMappingHCvsDisease/PD_Microglia_updatedHarmony_v3.rds")
ADData<- readRDS("E:/ConsensussMappingHCvsDisease/SEA-AD_Microglia-Only-AllDonors.rds")


DimPlot(PDData)


# ============================================================
# STEP 2: Split off healthy controls into a separate object
# ============================================================
# ALS: Diagnosis == "NC" are controls
ALS_ctrl <- ALSData[, ALSData$Diagnosis == "NC"]
ALS_dz   <- ALSData[, ALSData$Diagnosis == "ALS"]

# PD: Diagnosis == "NC" are controls
PD_ctrl  <- PDData[, PDData$Diagnosis == "NC"]
PD_dz    <- PDData[, PDData$Diagnosis == "PD"]

# AD: diagnosis == "Control" are controls
AD_ctrl  <- ADData[, ADData$diagnosis == "Control"]
AD_dz    <- ADData[, ADData$diagnosis == "AD"]

# stash controls for later
controls <- list(ALS = ALS_ctrl, PD = PD_ctrl, AD = AD_ctrl)
#saveRDS(controls, '/Volumes/PC60/consensus_controls_stashed.rds')



AD_dz$Diagnosis <- AD_dz$diagnosis
AD_dz$diagnosis <- NULL


# ============================================================
# STEP 3: Remove ribosomal and mitochondrial genes from each
#   RPS*, RPL*, MRPS*, MRPL*, MT-*  
# ============================================================
strip_ribo_mito <- function(obj) {
  g <- rownames(obj)
  drop <- grepl("^RP[SL]", g) |      # cytoplasmic ribosomal
    grepl("^MRP[SL]", g) |     # mitochondrial ribosomal
    grepl("^MT-", g)           # mitochondrially-encoded
  message(sprintf("  dropping %d ribo/mito genes of %d", sum(drop), length(g)))
  obj[!drop, ]
}

ALS_dz <- strip_ribo_mito(ALS_dz)
PD_dz  <- strip_ribo_mito(PD_dz)
AD_dz  <- strip_ribo_mito(AD_dz)



# ============================================================
# STEP 4: Genes expressed in >=3% of cells in ALL THREE datasets
# ============================================================
expr_frac <- function(obj, thr = 0.03) {
  m <- GetAssayData(obj, assay = "RNA", layer = "counts")
  names(which(Matrix::rowMeans(m > 0) >= thr))
}

common_genes <- Reduce(intersect, list(
  expr_frac(ALS_dz), expr_frac(PD_dz), expr_frac(AD_dz)
))
message(sprintf("Shared genes expressed in >=3%% of cells in all three: %d", length(common_genes)))

ALS_dz <- ALS_dz[common_genes, ]
PD_dz  <- PD_dz[common_genes, ]
AD_dz  <- AD_dz[common_genes, ]





# ============================================================
# STEP 5: Consensus WGCNA  
# ============================================================

# --- 5a. Tag dataset of origin AND cell type, then MERGE ---
ALS_dz$WGCNA_group <- "ALS"; PD_dz$WGCNA_group <- "PD"; AD_dz$WGCNA_group <- "AD"
# every cell is microglia — SetMultiExpr needs a cell_type value in group_name
ALS_dz$cell_type <- "Microglia"
PD_dz$cell_type  <- "Microglia"
AD_dz$cell_type  <- "Microglia"



seurat_consensus <- merge(ALS_dz, y = list( AD_dz,PD_dz))
seurat_consensus <- JoinLayers(seurat_consensus)
stopifnot(all(c("WGCNA_group","cell_type") %in% colnames(seurat_consensus@meta.data)))

# --- 5b. Seurat processing + Harmony on the MERGED object 
seurat_consensus <- NormalizeData(seurat_consensus)
seurat_consensus <- FindVariableFeatures(seurat_consensus, nfeatures = 3000)
seurat_consensus <- ScaleData(seurat_consensus)
seurat_consensus <- RunPCA(seurat_consensus)
seurat_consensus <- harmony::RunHarmony(seurat_consensus, group.by.vars = "WGCNA_group")
seurat_consensus <- RunUMAP(seurat_consensus, reduction='harmony', dims=1:30, min.dist=0.3)

# --- 5c. Setup for WGCNA ---
seurat_consensus <- SetupForWGCNA(
  seurat_consensus,
  gene_select = "custom",       
  gene_list   = common_genes,
  wgcna_name  = "consensus"
)








# --- 5d. Metacells (tutorial: group by cell_type + sample + consensus var) ---
seurat_consensus <- MetacellsByGroups(
  seurat_consensus,
  group.by         = c("cell_type", "WGCNA_group"),  # add a donor/Sample col here if you have one
  ident.group      = "cell_type",
  k                = 25,
  max_shared       = 12,
  min_cells        = 50,
  target_metacells = 250,
  reduction        = "harmony"
)
seurat_consensus <- NormalizeMetacells(seurat_consensus)

table(GetMetacellObject(seurat_consensus)$WGCNA_group)   # confirm all 3 survived
#saveRDS(seurat_consensus,"D:/scRNASeqAnalyses/ConsensussMappingHCvsDisease/concensusForHDWGCNAMarriage.rds")



#seurat_consensus=readRDS("D:/scRNASeqAnalyses/ConsensussMappingHCvsDisease/concensusForHDWGCNAMarriage.rds")


FeaturePlot(seurat_consensus, c('P2RY12','GPNMB','CD74','CX3CR1','TREM2','LGALS3'), reduction="umap")
FeaturePlot(seurat_consensus, c('P2RY12','GPNMB','HSPB1','HSPD1','TREM2','LGALS3'), reduction="umap")


DimPlot(seurat_consensus, reduction = "umap", group.by = "Diagnosis")

DimPlot(seurat_consensus, reduction = "umap",  label = TRUE)


VlnPlot(
  seurat_consensus,
  features = c("GPNMB", "P2RY12"),
  group.by = "seurat_clusters",
  pt.size  = 0,
  ncol     = 1
)

#there is one cluster that is all BAMs as designated by MRC1 expression I'm going to remove them

seurat_consensus <- subset(seurat_consensus,idents=6, invert=TRUE )



FeaturePlot(seurat_consensus, c("nCount_RNA","nFeature_RNA","percent.mt"), reduction="umap")
FeaturePlot(seurat_consensus, c("MKI67", "TOP2A"), reduction="umap")

# --- 5e. Multi-expression: cell type in group_name, DATASETS in multi.group.by ---
seurat_consensus <- SetMultiExpr(
  seurat_consensus,
  group_name     = "Microglia",       # NOT the datasets
  group.by       = "cell_type",
  multi.group.by = "WGCNA_group",     # the datasets go here
  multi_groups   = NULL               # NULL = use all groups in WGCNA_group
)

# --- 5f. Soft power per dataset ---
seurat_consensus <- TestSoftPowersConsensus(seurat_consensus)
plot_list <- PlotSoftPowers(seurat_consensus)
consensus_groups <- unique(seurat_consensus$WGCNA_group)
p_list <- lapply(seq_along(consensus_groups), function(i){
  plot_list[[i]][[1]] + ggtitle(consensus_groups[[i]]) +
    theme(plot.title = element_text(hjust = 0.5))
})
wrap_plots(p_list, ncol = 2)

names(GetMultiExpr(seurat_consensus))


# --- 5g. Construct consensus network (edit soft_power per 5f) ---
seurat_consensus <- ConstructNetwork(
  seurat_consensus,
  soft_power = c(7, 10,8),   # one per dataset; EDIT after 5f
  consensus  = TRUE,
  tom_name   = "consensus_GPNMB_TOM",
  overwrite_tom   = TRUE,
  minModuleSize   = 25,
  mergeCutHeight  = 0.2,
  detectCutHeight = 0.95,
  deepSplit       = 4

)


#minModuleSize   = 25,
#mergeCutHeight  = 0.2,
#detectCutHeight = 0.95,
#deepSplit       = 4


PlotDendrogram(seurat_consensus, main = "Consensus Dendrogram (ALS/AD/PD)")

# --- 5h. Eigengenes + connectivity (tutorial argument forms) ---
seurat_consensus <- ModuleEigengenes(seurat_consensus, group.by.vars = "WGCNA_group")
seurat_consensus <- ModuleConnectivity(seurat_consensus,
                                       group_name = "Microglia", group.by = "cell_type")



modules <- GetModules(seurat_consensus)          # gene → module + kME table
subset(modules, gene_name == "GPNMB")            # which module is GPNMB in?
gpnmb_module <- subset(modules, gene_name == "GPNMB")$module[1]


hub_df <- GetHubGenes(seurat_consensus, n_hubs = 25)
subset(hub_df, module == gpnmb_module)

#KME Plot


# --- All modules together (built-in) ---
PlotKMEs(seurat_consensus, ncol = 5)   # one panel per module, hub genes labeled

# --- GPNMB-high module only (red) ---
library(ggplot2)
library(ggrepel)

mod <- "brown"   # change as needee
kme_col <- paste0("kME_", mod)

df <- GetModules(seurat_consensus)
df <- df[df$module == mod, ]
df <- df[order(-df[[kme_col]]), ]
df$rank <- seq_len(nrow(df))
df$label <- ifelse(df$rank <= 10, df$gene_name, NA)   # label top 10 hubs

#lil plot showing everything
ggplot(df, aes(x = rank, y = .data[[kme_col]])) +
  geom_point(color = mod, size = 2) +
  geom_text_repel(aes(label = label), max.overlaps = Inf, size = 3) +
  labs(x = "Rank", y = paste0("kME (", mod, ")"),
       title = paste0(mod, " module — GPNMB-high")) +
  theme_bw()

#bar plot

top10 <- head(df[order(-df[[kme_col]]), ], 15)

ggplot(top10, aes(x = reorder(gene_name, .data[[kme_col]]), y = .data[[kme_col]])) +
  geom_col(fill = mod) +
  coord_flip() +
  labs(x = NULL, y = paste0("kME (", mod, ")"),
       title = paste0(mod, " module — top 15 hubs")) +
  theme_bw()


seurat_consensus <- RunModuleUMAP(seurat_consensus, n_hubs = 5, n_neighbors = 15, min_dist = 0.3)



ModuleUMAPPlot(seurat_consensus, edge.alpha = 0.5, sample_edges = TRUE,
               keep_grey_edges = FALSE, edge_prop = 0.075, label_hubs = 10)


HubGeneNetworkPlot(seurat_consensus,n_hubs=10, n_other=6, edge_prop = 0.75,edge.alpha =0.25)



#saveRDS(seurat_consensus,"E:/concensusForHDWGCNAMarriage_PD_AD_ALS_Final.rds")

seurat_consensus=readRDS("F:/ConsensussMappingHCvsDisease/concensusForHDWGCNAMarriage_PD_AD_ALS_Final.rds")




## might as well do tf mapping across the whole gamut 



# B-TF: MotifScan + OverlapModulesMotifs fresh on seu_B
# Rebuild pfm_core in case Part B is run in a fresh session without Part 5
if (!exists("pfm_core")) {
  library(JASPAR2024)
  library(TFBSTools)
  library(RSQLite)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(EnsDb.Hsapiens.v86)
  library(motifmatchr)
  library(xgboost)
  jaspar_db <- JASPAR2024()
  sq24      <- dbConnect(SQLite(), db(jaspar_db))
  pfm_core  <- getMatrixSet(
    x    = sq24,
    opts = list(collection   = "CORE",
                tax_group    = "vertebrates",
                all_versions = FALSE)
  )
}


seu_B <-seurat_consensus

seu_B <- MotifScan(seu_B, species_genome = "hg38",
                   pfm = pfm_core, EnsDb = EnsDb.Hsapiens.v86)
seu_B <- OverlapModulesMotifs(seu_B)

tf_genes_B      <- unique(GetMotifs(seu_B)$gene_name)
network_genes_B <- modules_B %>% filter(module != "grey") %>% pull(gene_name)
genes_use_B     <- unique(c(tf_genes_B, network_genes_B, "GPNMB"))

seu_B <- SetWGCNAGenes(seu_B, genes_use_B)
seu_B <- SetDatExpr(
  seu_B,
  group_name = "All_ALS_Microglia",
  group.by   = "WGCNA_group",
  assay      = "RNA",
  slot       = "data"
)

model_params <- list(
  objective = "reg:squarederror",
  max_depth = 1,
  eta       = 0.1,
  nthread   = 8,
  alpha     = 0.5
)
seu_B    <- ConstructTFNetwork(seu_B, model_params)
tf_net_B <- GetTFNetwork(seu_B)

gpnmb_tf_B <- tf_net_B %>% filter(gene == "GPNMB") %>% arrange(desc(Gain))
if (nrow(gpnmb_tf_B) == 0)
  stop("GPNMB not in Part B TF network — check genes_use_B.")

gpnmb_expr_B <- as.numeric(GetAssayData(seu_B, layer = "data")["GPNMB", ])

top_tfs_B <- gpnmb_tf_B %>%
  slice_head(n = 20) %>%
  mutate(
    gpnmb_cor = sapply(tf, function(tf_name) {
      if (!tf_name %in% rownames(seu_B)) return(NA_real_)
      cor(as.numeric(GetAssayData(seu_B, layer = "data")[tf_name, ]),
          gpnmb_expr_B, method = "pearson", use = "complete.obs")
    })
  )

write.csv(top_tfs_B,
          file.path(OUT_DIR_TABLES, "PartB_TF_GPNMB_Regulators_AllMicroglia.csv"),
          row.names = FALSE)
write.csv(gpnmb_tf_B,
          file.path(OUT_DIR_TABLES, "PartB_TF_Network_GPNMB_Full_AllMicroglia.csv"),
          row.names = FALSE)

tf_dir_B <- top_tfs_B %>%
  filter(!is.na(gpnmb_cor)) %>%
  mutate(direction   = ifelse(gpnmb_cor >= 0, "Activator", "Repressor"),
         signed_gain = Gain * sign(gpnmb_cor))

bar_df_B <- bind_rows(
  tf_dir_B %>% filter(direction == "Activator") %>% slice_max(Gain, n = 5),
  tf_dir_B %>% filter(direction == "Repressor") %>% slice_max(Gain, n = 5)
) %>% mutate(tf = factor(tf, levels = tf[order(signed_gain)]))

p_bar_B <- ggplot(bar_df_B, aes(x = tf, y = signed_gain, fill = direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  coord_flip() +
  scale_fill_manual(values = c("Activator" = "#B2182B", "Repressor" = "#2166AC")) +
  theme_classic(base_size = 12) + theme(legend.position = "bottom") +
  labs(title    = "TF Regulators of GPNMB — All ALS Microglia",
       subtitle = "Top 5 activators vs top 5 repressors | XGBoost Gain × sign(r_GPNMB) | ALS",
       x = NULL, y = "Signed XGBoost Gain", fill = NULL)

png(file.path(OUT_DIR, "PartB_TF_BarPlot_GPNMB_AllMicroglia.png"),
    width = 7, height = 5, units = "in", res = 300)
print(p_bar_B)
dev.off()




















## on to frank pseudotime, woohoo!

# Convert Seurat object to Monocle3 CDS (Cell Data Set)
#removing the homeostatic 2 cluster (it messes with trajectory analysis)
microGliaOnly <- seurat_consensus



cds <- as.cell_data_set(microGliaOnly)
cds
#reorienting data correctly, thank you to bionformagician who covers this explicitly in her video https://www.youtube.com/watch?v=iq4T_uzMFcY

fData(cds)$gene_short_name <- rownames(fData(cds) ) 


#retrieve clustering information so we can integrate seurat w/ monocle3

#1 add partition
recreate.partition <-c(rep(1,length(cds@colData@rownames))) #making an empty vector (we want everything to be one partition since we are only looking at microglia)
names(recreate.partition) <- cds@colData@rownames
recreate.partition<- as.factor(recreate.partition)

cds@clusters$UMAP$partitions <-recreate.partition
#add cluster info
list_cluster <- microGliaOnly@active.ident
cds@clusters$UMAP$clusters <-list_cluster
#add umap coordinates

cds@int_colData@listData$reducedDims$UMAP <- microGliaOnly@reductions$umap@cell.embeddings


FeaturePlot(seurat_consensus, c('P2RY12'), reduction="umap")




# 1. Constrain the graph itself
cds <- learn_graph(
  cds,
  use_partition = FALSE,
  close_loop    = FALSE,          
  learn_graph_control = list(
    ncenter            = 1000,     
    minimal_branch_len = 10,      
    prune_graph        = TRUE,
    geodesic_distance_ratio = 1/3,
    euclidean_distance_ratio = 1
  )
)


#this will open an interactive plot to pick the root
plot_cells(cds, color_cells_by = "cluster",
           label_principal_points = TRUE)   





cds <- order_cells(cds, root_pr_nodes = "Y_71")   








# Visualize the trajectory
plot_cells(cds,
           color_cells_by ='pseudotime',
           label_groups_by_cluster = FALSE,
           label_branch_points = FALSE,
           label_roots = FALSE,
           label_leaves= FALSE)


#find genes that are differentially expressed across the trajectory

deg_micro <- graph_test(cds, neighbor_graph = 'principal_graph', cores=8 )




deg_micro %>%
  arrange(q_value) %>%
  filter(status =='OK') %>%
  head(200)




FeaturePlot(seurat_consensus, c('LINC00486','GPNMB','HSPH1','HSPB1','RBFOX1','LGALS3'), reduction="umap")

# fraction of cells expressing each gene (counts > 0)
counts_mat <- counts(cds)                       # genes x cells sparse matrix
pct_expr <- Matrix::rowMeans(counts_mat > 0) * 100   # % cells expressing, per gene

pct_df <- data.frame(gene_short_name = rownames(counts_mat),
                     pct_expressing  = pct_expr)

# join onto your top_genes table
top_genes <- top_genes %>%
  dplyr::left_join(pct_df, by = "gene_short_name") %>%
  dplyr::arrange(dplyr::desc(morans_I))

print(top_genes)



# Create bar plot of Moran's I values for top genes
ggplot(top_genes, aes(x = reorder(gene_short_name, morans_I), y = morans_I, fill = -log10(q_value))) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(
    title = "Top Genes by Moran's I",
    x = "Gene",
    y = "Moran's I Value",
    fill = "-log10(q-value)"
  ) +
  scale_fill_gradient(low = "blue", high = "red") +  # Color gradient for significance
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 8), 
    plot.title = element_text(hjust = 0.5)
  )


FeaturePlot(microGliaOnly, features = c("DNAJA4","DIAPH3","DNAJB1","CHORDC1","TALAM1", "NEAT1","KCNMA1","GPNMB", "SLC11A1","HLA-DRA","PLCG2","PLIN2","NUPR1", "VIM","SORL1","HAMP"))


############################### this all failed for unknown reasons... sigh

#rerruning, eventually these will all be individual functions, I can sometimes get mixed. up as I just walk through the code
# Run graph test to identify significantly changing genes along the trajectory

#this is a weird bug with this function thanks to "fjrosello" for the fix https://github.com/cole-trapnell-lab/monocle3/issues/623


deg_results <- graph_test(cds, neighbor_graph = 'knn', cores = 4)

# Filter genes with significant q-values (adjusted p-value threshold)
sig_genes <- deg_results %>%
  filter(q_value < 0.05) %>%
  arrange(q_value)  # Rank genes by significance

# View top genes


# Select the significant genes for clustering
gene_module_df <- find_gene_modules(
  cds[valid_genes, ], 
  resolution = 1e-3  
)


saveRDS(cds,'F:/ConsensussMappingHCvsDisease/ammendedPseudotimeCombinedData.rds')


#########################

genes_of_interest <- c("GPNMB")  

plot_genes_in_pseudotime(cds[genes_of_interest, ], min_expr = 0.00001) +
  theme_minimal() +
  labs(title = "Expression of Selected Genes Across Pseudotime")


genes_of_interest <- c("RAB42")  

plot_genes_in_pseudotime(cds[genes_of_interest, ], min_expr = 0.000001) +
  theme_minimal() +
  labs(title = "Expression of Selected Genes Across Pseudotime")




# get and plot pseudotime
cds$monocle3_pseudotime <- pseudotime(cds)
data.pseudo <- as.data.frame(colData(cds))

ggplot(data.pseudo, aes(monocle3_pseudotime, ident, fill = ident)) +
  geom_boxplot()

# Plot GPNMB expression over pseudotime
plot_genes_in_pseudotime(cds[c("LPL", "APOE", "GPNMB","SPP1","TREM2")] )
plot_genes_in_pseudotime(cds[c("LPL", "APOE", "GPNMB","TREM2")] )

plot_genes_in_pseudotime(cds[c("RAB42", "CD74", "CD163","GPNMB")] )
plot_genes_in_pseudotime(cds[c("P2RY12", "CX3CR1", "TMEM119", "CD74")] )

plot_genes_in_pseudotime(cds["GPNMB"] )
plot_genes_in_pseudotime(cds["APOE"] )
plot_genes_in_pseudotime(cds["LPL"] )
plot_genes_in_pseudotime(cds["SPP1"] )
plot_genes_in_pseudotime(cds[c("CD74","GPNMB","RAB42","APOE")] )


plot_genes_in_pseudotime(cds[c("AIF1")] )
plot_genes_in_pseudotime(cds[c("RPL27")] )



plot_genes_in_pseudotime(cds["TREM2"] )

genes_of_interest <- c("GPNMB", "APOE", "TREM2", "CX3CR1","RAB42","CD163")  


gene_pseudotime_cor <- apply(exprs(cds[genes_of_interest, ]), 1, function(gene_expr) {
  cor(pseudotime(cds), gene_expr, method = "pearson", use = "complete.obs")
})

print(gene_pseudotime_cor)


genes_of_interest <- c("GPNMB")  

pheatmap::pheatmap(
  exprs(cds[genes_of_interest, ]),
  cluster_cols = FALSE,
  scale = "row",
  main = "Expression of Selected Genes Across Pseudotime"
)


library(ggplot2)

library(ggplot2)

pseudotime_vals <- pseudotime(cds)

for (gene in genes_of_interest) {
  data <- data.frame(
    pseudotime = pseudotime_vals,
    expression = exprs(cds[gene, ]),
    gene = gene
  )
  
  ggplot(data, aes(x = pseudotime, y = expression)) +
    geom_point() +
    geom_smooth(method = "loess") +
    ggtitle(paste("Expression of", gene, "over Pseudotime")) +
    theme_minimal()
}



# Aggregate expression data for the custom module
custom_module_expr <- aggregate_gene_expression(cds, "CustomModule")

# Plot the expression of the module over pseudotime
plot_cells(cds, color_cells_by = "CustomModule") +
  theme_minimal() +
  labs(title = "Custom Module Expression Along Pseudotime")






#let's be a bit more specific with our evals

































##hmm some inconsistencies so I'll just do something simple to start

library(eulerr)



GPNMBModuleALS <- read.csv('/Volumes/PC60/scRNASeqAnalyses/WGCNAREsultsConcensus/PartB_WGCNA_All_Modules_Top200_Hubs_ALS.csv')
GPNMBModuleAD <- read.csv('/Volumes/PC60/scRNASeqAnalyses/WGCNAREsultsConcensus/PartB_WGCNA_All_Modules_Top200_Hubs_AD.csv')
GPNMBModulePD <- read.csv('/Volumes/PC60/scRNASeqAnalyses/WGCNAREsultsConcensus/PartB_WGCNA_All_Modules_Top200_Hubs_PD.csv')




# Step 1: find the module GPNMB belongs to in each disease, then pull its members
get_gpnmb_module <- function(df) {
  mod <- df$module[df$gene_name == "GPNMB"][1]
  if (is.na(mod)) stop("GPNMB not found")
  df$gene_name[df$module == mod]
}

als <- get_gpnmb_module(GPNMBModuleALS)
ad  <- get_gpnmb_module(GPNMBModuleAD)
pd  <- get_gpnmb_module(GPNMBModulePD)



# Step 2: overlap across all three diseases
core_overlap <- Reduce(intersect, list(als, ad, pd))
cat("\nGenes shared across ALS ∩ AD ∩ PD (", length(core_overlap), "):\n", sep="")
print(sort(core_overlap))

# Optional: pairwise overlaps
cat("\nALS∩AD:", length(intersect(als, ad)),
    "| ALS∩PD:", length(intersect(als, pd)),
    "| AD∩PD:",  length(intersect(ad, pd)), "\n")

# Step 3: Euler diagram
gene_list <- list(ALS = als, AD = ad, PD = pd)
fit <- euler(gene_list)

p <- plot(fit,
          fills = list(fill = c("#7B2D8B", "#2E8B57", "#E07B00"), alpha = 0.6),
          edges = list(col = "grey30", lwd = 1.5),
          labels = list(fontsize = 14, fontface = "bold"),
          quantities = list(fontsize = 12),
          main = "GPNMB-high Module Overlap")
print(p)

# Save
ggplot2::ggsave("GPNMB_module_euler.pdf", p, width = 6, height = 6)






##




# --- Coalesced top-30 correlated genes across ALS and AD (no double counting) ---
als_top30 <- head(cor_dfALS[order(-cor_dfALS$cor), "gene"], 20)
ad_top30  <- head(cor_dfAD[order(-cor_dfAD$cor),  "gene"], 20)

combined_hits <- union(als_top30, ad_top30)
length(combined_hits)   # how many unique genes after coalescing

# --- hdWGCNA module membership ---
# als / ad here are the GPNMB hdWGCNA module gene lists from get_gpnmb_module()
in_ALS_mod <- combined_hits %in% als
in_AD_mod  <- combined_hits %in% ad

overlap <- data.frame(
  gene        = combined_hits,
  in_ALS_corr = combined_hits %in% als_top30,
  in_AD_corr  = combined_hits %in% ad_top30,
  in_ALS_WGCNA = in_ALS_mod,
  in_AD_WGCNA  = in_AD_mod
)
overlap$in_either_WGCNA <- overlap$in_ALS_WGCNA | overlap$in_AD_WGCNA
overlap$in_both_WGCNA   <- overlap$in_ALS_WGCNA & overlap$in_AD_WGCNA

# Sort so WGCNA hits surface first
overlap <- overlap[order(-overlap$in_either_WGCNA, -overlap$in_both_WGCNA, overlap$gene), ]
overlap

# --- Quick counts ---
cat("Unique combined hits:", length(combined_hits), "\n")
cat("In ALS WGCNA module:", sum(in_ALS_mod), "\n")
cat("In AD WGCNA module:",  sum(in_AD_mod), "\n")
cat("In either module:",    sum(overlap$in_either_WGCNA), "\n")
cat("In both modules:",     sum(overlap$in_both_WGCNA), "\n")






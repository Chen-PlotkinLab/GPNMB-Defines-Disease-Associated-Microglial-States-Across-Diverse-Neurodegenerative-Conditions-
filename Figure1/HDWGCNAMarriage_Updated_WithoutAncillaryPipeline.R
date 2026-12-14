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




## hmm ok, now let's move on to hdwgcna stuff

# I'll just rerun from scratch for all of them then create a sloppy concensus network, there is a better way to do this but for the immediate future I'll just focus on
#getting the figure finished

## download all the raw matrices and whatnot


# ============================================================
## Step 1 download all the raw matrices and whatnot




ALSData<- readRDS("F:/ConsensussMappingHCvsDisease/ALS_Microglia_v1.rds")
PDData<- readRDS("F:/ConsensussMappingHCvsDisease/PD_Microglia_updatedHarmony_v3.rds")
ADData<- readRDS("F:/ConsensussMappingHCvsDisease/SEA-AD_Microglia-Only-AllDonors.rds")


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

evalPlot <- RunPCA(seurat_consensus)

DimPlot(evalPlot, reduction = "pca", group.by = "WGCNA_group", label = TRUE)
rm(evalPlot)


# --- 5b. Seurat processing + Harmony on the MERGED object 
seurat_consensus <- NormalizeData(seurat_consensus)
seurat_consensus <- FindVariableFeatures(seurat_consensus, nfeatures = 3000)
seurat_consensus <- ScaleData(seurat_consensus)
seurat_consensus <- RunPCA(seurat_consensus)



seurat_consensus <- harmony::RunHarmony(seurat_consensus, group.by.vars = "WGCNA_group")
seurat_consensus <- RunUMAP(seurat_consensus, reduction='harmony', dims=1:30, min.dist=0.3)



DimPlot(seurat_consensus, reduction = "pca", group.by = "WGCNA_group", label = TRUE)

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


DimPlot(seurat_consensus, reduction = "pca", group.by = "Diagnosis")

DimPlot(seurat_consensus, reduction = "pca",  label = TRUE)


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


HubGeneNetworkPlot(seurat_consensus,n_hubs=20, n_other=0, edge_prop = 0.75,edge.alpha =0.5)



#saveRDS(seurat_consensus,"E:/concensusForHDWGCNAMarriage_PD_AD_ALS_Final.rds")

seurat_consensus=readRDS("F:/ConsensussMappingHCvsDisease/concensusForHDWGCNAMarriage_PD_AD_ALS_Final.rds")


#ok let's see how our modules are enriched in each of our diseases vs HC


rm(seurat_consensus); gc()



ALSData<- readRDS("F:/ConsensussMappingHCvsDisease/ALS_Microglia_v1.rds")
PDData<- readRDS("F:/ConsensussMappingHCvsDisease/PD_Microglia_updatedHarmony_v3.rds")
ADData<- readRDS("F:/ConsensussMappingHCvsDisease/SEA-AD_Microglia-Only-AllDonors.rds")


library(hdWGCNA)
# kME-ranked genes per module from the consensus object
hub_df <- GetHubGenes(seurat_consensus, n_hubs = 20)   # module, gene_name, kME
# -> named list of gene vectors, one per module
module_lists <- split(hub_df$gene_name, hub_df$module)

# add module lists based on UCell ranking 
ALSData <- AddModuleScore_UCell(ALSData, features = module_lists)
PDData  <- AddModuleScore_UCell(PDData,  features = module_lists)

ADData <- AddModuleScore_UCell(ADData, features = module_lists,
                               chunk.size = 500,   # smaller chunks = less peak RAM
                               ncores = 3)          # parallel workers each copy data; keep at 1 when RAM-bound 



ADData$orig.ident
ADData$diagnosis



PDData$orig.ident
PDData$ID
PDData$Diagnosis

library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)   # wilcox effect size + tidy tests
ADData$sample_id


library(ggplot2)
#setting params
control_label <- "NC"
module_cols   <- grep("_UCell$", colnames(ALSData@meta.data), value = TRUE)

# --- 1.  here we are looking at the average value across all cells per patient and creating pseudobulk values
donor_scores <- ALSData@meta.data %>%
  dplyr::select(donor = donor_id, group = Diagnosis, dplyr::all_of(module_cols)) %>%
  dplyr::group_by(donor, group) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(module_cols), mean), .groups = "drop")


#sanity check since across harmonization things can shift 
cat("Donors per group:\n"); print(dplyr::count(donor_scores, group))

# --- 2. have to reformat for analysis
donor_long_ALS <- donor_scores %>%
  tidyr::pivot_longer(dplyr::all_of(module_cols),
                      names_to = "module", values_to = "score") %>%
  dplyr::mutate(module = sub("_UCell$", "", module),
                group  = relevel(factor(group), ref = control_label))

# --- 3.running our stats Per-module Wilcoxon + effect size + signed delta ---
stats <- donor_long %>%
  dplyr::group_by(module) %>%
  rstatix::wilcox_test(score ~ group) %>%
  rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj")

eff <- donor_long %>%
  dplyr::group_by(module) %>%
  rstatix::wilcox_effsize(score ~ group)

delta <- donor_long %>%
  dplyr::group_by(module, group) %>%
  dplyr::summarise(m = mean(score), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = group, values_from = m)
disease_col <- setdiff(colnames(delta), c("module", control_label))
delta <- delta %>% dplyr::mutate(delta = .data[[disease_col]] - .data[[control_label]])

results <- stats %>%
  dplyr::left_join(dplyr::select(eff, module, effsize), by = "module") %>%
  dplyr::left_join(dplyr::select(delta, module, delta), by = "module") %>%
  dplyr::arrange(dplyr::desc(abs(delta))) %>%
  dplyr::select(module, statistic, effsize, delta, p, p.adj, p.adj.signif) %>%
  dplyr::as_tibble()

print(results, n = Inf)
write.csv(results, "ALS_module_enrichment_NCvsALS.csv", row.names = FALSE)

# --- 4. Figure 1: all modules, NC vs ALS, donor points on boxplots ---
p1 <- ggplot(donor_long, aes(group, score, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.8) +
  facet_wrap(~ module, scales = "free_y") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top") +
  labs(x = NULL, y = "Donor-mean UCell score",
       title = "ALS vs NC module enrichment (donor-level pseudobulk)")
ggsave("Fig1_ALS_modules.pdf", p1, width = 11, height = 8)

# --- 5. Figure 2: modules ranked by signed difference ---
rank_df <- results %>% dplyr::mutate(module = factor(module, levels = module[order(delta)]))
p2 <- ggplot(rank_df, aes(delta, module, fill = delta > 0)) +
  geom_col() +
  geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_manual(values = c(`FALSE` = "#2980b9", `TRUE` = "#c0392b"),
                    labels = c("Higher in NC", "Higher in ALS"), name = NULL) +
  theme_bw(base_size = 11) +
  labs(x = "Δ mean UCell score (ALS − NC)", y = NULL,
       title = "Modules ranked by ALS vs NC difference")
ggsave("Fig2_ALS_ranking.pdf", p2, width = 8, height = 6)


print(p1) print(p2)



#nice now let's do the same for PD this is super hacky to just do three seperate runs but there are some specifics with naming and things



library(ggplot2)

# setting params
control_label <- "NC"
module_cols   <- grep("_UCell$", colnames(PDData@meta.data), value = TRUE)

# --- 1. average value across all cells per patient -> pseudobulk values ---
donor_scores <- PDData@meta.data %>%
  dplyr::select(donor = ID, group = Diagnosis, dplyr::all_of(module_cols)) %>%
  dplyr::group_by(donor, group) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(module_cols), mean), .groups = "drop")

# sanity check
cat("Donors per group:\n"); print(dplyr::count(donor_scores, group))

# --- 2. reformat for analysis (drop grey = unassigned bin) ---
donor_long <- donor_scores %>%
  tidyr::pivot_longer(dplyr::all_of(module_cols),
                      names_to = "module", values_to = "score") %>%
  dplyr::mutate(module = sub("_UCell$", "", module),
                group  = relevel(factor(group), ref = control_label)) %>%
  dplyr::filter(module != "grey")

# --- 3. per-module Wilcoxon + effect size + signed delta ---
stats <- donor_long %>%
  dplyr::group_by(module) %>%
  rstatix::wilcox_test(score ~ group) %>%
  rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj")

eff <- donor_long %>%
  dplyr::group_by(module) %>%
  rstatix::wilcox_effsize(score ~ group)

delta <- donor_long %>%
  dplyr::group_by(module, group) %>%
  dplyr::summarise(m = mean(score), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = group, values_from = m)
disease_col <- setdiff(colnames(delta), c("module", control_label))
delta <- delta %>% dplyr::mutate(delta = .data[[disease_col]] - .data[[control_label]])

results <- stats %>%
  dplyr::left_join(dplyr::select(eff, module, effsize), by = "module") %>%
  dplyr::left_join(dplyr::select(delta, module, delta), by = "module") %>%
  dplyr::arrange(dplyr::desc(abs(delta))) %>%
  dplyr::select(module, statistic, effsize, delta, p, p.adj, p.adj.signif) %>%
  dplyr::as_tibble()

print(results, n = Inf)
write.csv(results, "PD_module_enrichment_NCvsPD.csv", row.names = FALSE)

# --- 4. Figure 1: all modules, NC vs PD, donor points on boxplots ---
p1 <- ggplot(donor_long, aes(group, score, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.8) +
  facet_wrap(~ module, scales = "free_y") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top") +
  labs(x = NULL, y = "Donor-mean UCell score",
       title = "PD vs NC module enrichment (donor-level pseudobulk)")
ggsave("Fig1_PD_modules.pdf", p1, width = 11, height = 8)

# --- 5. Figure 2: modules ranked by signed difference ---
rank_df <- results %>% dplyr::mutate(module = factor(module, levels = module[order(delta)]))
p2 <- ggplot(rank_df, aes(delta, module, fill = delta > 0)) +
  geom_col() +
  geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_manual(values = c(`FALSE` = "#2980b9", `TRUE` = "#c0392b"),
                    labels = c("Higher in NC", "Higher in PD"), name = NULL) +
  theme_bw(base_size = 11) +
  labs(x = "Δ mean UCell score (PD − NC)", y = NULL,
       title = "Modules ranked by PD vs NC difference")
ggsave("Fig2_PD_ranking.pdf", p2, width = 8, height = 6)

print(p1); print(p2)



#ok finally AD




library(ggplot2)

# setting params
control_label <- "Control"
donor_col     <- "sample_id"
module_cols   <- grep("_UCell$", colnames(ADData@meta.data), value = TRUE)

# --- 1. average value across all cells per donor -> pseudobulk values ---
donor_scores <- ADData@meta.data %>%
  dplyr::select(donor = dplyr::all_of(donor_col),
                group = diagnosis, dplyr::all_of(module_cols)) %>%
  dplyr::group_by(donor, group) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(module_cols), mean), .groups = "drop")

# sanity check
cat("Donors per group:\n"); print(dplyr::count(donor_scores, group))

# --- 2. reformat for analysis (drop grey = unassigned bin) ---
donor_long <- donor_scores %>%
  tidyr::pivot_longer(dplyr::all_of(module_cols),
                      names_to = "module", values_to = "score") %>%
  dplyr::mutate(module = sub("_UCell$", "", module),
                group  = relevel(factor(group), ref = control_label)) %>%
  dplyr::filter(module != "grey")

# --- 3. per-module Wilcoxon + effect size + signed delta ---
stats <- donor_long %>%
  dplyr::group_by(module) %>%
  rstatix::wilcox_test(score ~ group) %>%
  rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj")

eff <- donor_long %>%
  dplyr::group_by(module) %>%
  rstatix::wilcox_effsize(score ~ group)

delta <- donor_long %>%
  dplyr::group_by(module, group) %>%
  dplyr::summarise(m = mean(score), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = group, values_from = m)
disease_col <- setdiff(colnames(delta), c("module", control_label))
delta <- delta %>% dplyr::mutate(delta = .data[[disease_col]] - .data[[control_label]])

results <- stats %>%
  dplyr::left_join(dplyr::select(eff, module, effsize), by = "module") %>%
  dplyr::left_join(dplyr::select(delta, module, delta), by = "module") %>%
  dplyr::arrange(dplyr::desc(abs(delta))) %>%
  dplyr::select(module, statistic, effsize, delta, p, p.adj, p.adj.signif) %>%
  dplyr::as_tibble()

print(results, n = Inf)
write.csv(results, "AD_module_enrichment_ControlvsAD.csv", row.names = FALSE)

# --- 4. Figure 1: all modules, Control vs AD, donor points on boxplots ---
p1 <- ggplot(donor_long, aes(group, score, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.8) +
  facet_wrap(~ module, scales = "free_y") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top") +
  labs(x = NULL, y = "Donor-mean UCell score",
       title = "AD vs Control module enrichment (donor-level pseudobulk)")
ggsave("Fig1_AD_modules.pdf", p1, width = 11, height = 8)

# --- 5. Figure 2: modules ranked by signed difference ---
rank_df <- results %>% dplyr::mutate(module = factor(module, levels = module[order(delta)]))
p2 <- ggplot(rank_df, aes(delta, module, fill = delta > 0)) +
  geom_col() +
  geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_manual(values = c(`FALSE` = "#2980b9", `TRUE` = "#c0392b"),
                    labels = c("Higher in Control", "Higher in AD"), name = NULL) +
  theme_bw(base_size = 11) +
  labs(x = "Δ mean UCell score (AD − Control)", y = NULL,
       title = "Modules ranked by AD vs Control difference")
ggsave("Fig2_AD_ranking.pdf", p2, width = 8, height = 6)

print(p1); print(p2)








##




library(dplyr); library(tidyr); library(ggplot2); library(ggsignif)

# =====================================================================
# Helper: pseudobulk + Wilcoxon for one disease, returns tagged long + results
# =====================================================================
run_disease <- function(obj, donor_col, group_col, control_label, disease) {
  mc <- grep("_UCell$", colnames(obj@meta.data), value = TRUE)
  
  ds <- obj@meta.data %>%
    dplyr::select(donor = dplyr::all_of(donor_col),
                  group = dplyr::all_of(group_col), dplyr::all_of(mc)) %>%
    dplyr::group_by(donor, group) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(mc), mean), .groups = "drop")
  
  long <- ds %>%
    tidyr::pivot_longer(dplyr::all_of(mc), names_to = "module", values_to = "score") %>%
    dplyr::mutate(module = sub("_UCell$", "", module),
                  group  = relevel(factor(group), ref = control_label)) %>%
    dplyr::filter(module != "grey") %>%
    dplyr::mutate(disease = disease,
                  cond = ifelse(as.character(group) == control_label, "HC", disease))
  
  res <- long %>%
    dplyr::group_by(module) %>%
    rstatix::wilcox_test(score ~ group) %>%
    rstatix::adjust_pvalue(method = "BH") %>%
    rstatix::add_significance("p.adj") %>%
    dplyr::mutate(disease = disease)
  
  list(long = long, res = res)
}

# --- run all three ---
als <- run_disease(ALSData, "donor_id",  "Diagnosis", "NC",      "ALS")
pd  <- run_disease(PDData,  "ID",        "Diagnosis", "NC",      "PD")
ad  <- run_disease(ADData,  "sample_id", "diagnosis", "Control", "AD")

all_long <- bind_rows(als$long, pd$long, ad$long)
all_res  <- bind_rows(als$res,  pd$res,  ad$res)

# =====================================================================
# Brown module bar plot: HC vs each disease, with significance bars
# =====================================================================
mod <- "brown"

plot_df <- all_long %>%
  dplyr::filter(module == mod) %>%
  mutate(cond = factor(cond, levels = c("HC", "PD", "AD", "ALS")))

# per-disease bar summary (mean + SE across donors)
bar_df <- plot_df %>%
  group_by(disease, cond) %>%
  summarise(mean = mean(score),
            se   = sd(score) / sqrt(dplyr::n()), .groups = "drop")

# significance label per disease, from BH-adjusted Wilcoxon for this module
sig_df <- all_res %>%
  dplyr::filter(module == mod) %>%
  dplyr::select(disease, p.adj, p.adj.signif)

# colours: PD orange, AD green, ALS purple, HC grey
cond_cols <- c(HC = "grey60", PD = "#E69F00", AD = "#009E73", ALS = "#8856A7")

p <- ggplot(bar_df, aes(cond, mean, fill = cond)) +
  geom_col(width = 0.7, colour = "grey20") +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  geom_jitter(data = plot_df, aes(cond, score),
              width = 0.12, size = 1.1, alpha = 0.5, inherit.aes = FALSE) +
  facet_wrap(~ disease, scales = "free_x") +
  scale_fill_manual(values = cond_cols, guide = "none") +
  theme_bw(base_size = 12) +
  labs(x = NULL, y = paste0(mod, " module UCell score"),
       title = paste0(mod, " module: HC vs disease (donor-level pseudobulk)"))

# add BH-adjusted significance bracket per facet (HC vs that disease)
p <- p + geom_signif(
  data = sig_df,
  aes(xmin = "HC", xmax = disease,
      annotations = p.adj.signif, y_position = max(bar_df$mean + bar_df$se) * 1.08),
  manual = TRUE, inherit.aes = FALSE, textsize = 4, tip_length = 0.02)

ggsave("Brown_module_HCvsDisease.pdf", p, width = 9, height = 4.5)
print(p)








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



#ok now fusing everything


# =====================================================================
# TF predictors of module UCell scores — metacell-level XGBoost
# =====================================================================
library(Seurat); library(hdWGCNA); library(UCell); library(xgboost)
library(dplyr); library(ggplot2)
library(JASPAR2024); library(TFBSTools); library(RSQLite)
library(BSgenome.Hsapiens.UCSC.hg38); library(EnsDb.Hsapiens.v86); library(motifmatchr)

out_dir <- "F:/ConsensussMappingHCvsDisease"

# ---- 0. consensus object + module gene sets ----
seurat_consensus <- readRDS(file.path(out_dir, "concensusForHDWGCNAMarriage_PD_AD_ALS_Final.rds"))

hub_df       <- GetHubGenes(seurat_consensus, n_hubs = 20)
module_lists <- split(hub_df$gene_name, hub_df$module)   # same top-20 sets as disease scoring

# ---- 1. JASPAR motifs + scan on the hdWGCNA object (writes into @misc of seu_B) ----
jaspar_db <- JASPAR2024()
sq24      <- dbConnect(SQLite(), db(jaspar_db))
pfm_core  <- getMatrixSet(x = sq24,
                          opts = list(collection = "CORE", tax_group = "vertebrates",
                                      all_versions = FALSE))

seu_B <- seurat_consensus
stopifnot(!is.null(GetActiveWGCNAName(seu_B)))


seu_B <- MotifScan(seu_B, species_genome = "hg38",
                   pfm = pfm_core, EnsDb = EnsDb.Hsapiens.v86)



seu_B <- OverlapModulesMotifs(seu_B)

tf_genes_B <- unique(GetMotifs(seu_B)$gene_name)
stopifnot(length(tf_genes_B) > 0)

# ---- 2. metacell object: normalise + UCell score with the same module lists ----
mc <- GetMetacellObject(seu_B)
mc <- NormalizeData(mc)
mc <- AddModuleScore_UCell(mc, features = module_lists)

# ---- 3. TF feature matrix (metacells x TFs) + dataset dummies ----
tf_genes <- intersect(tf_genes_B, rownames(mc))
cat("TFs in metacell object:", length(tf_genes), "of", length(tf_genes_B), "\n")

ok  <- !is.na(mc$WGCNA_group)
mc  <- mc[, ok]
grp <- factor(mc$WGCNA_group)
print(table(grp))

X_all <- t(as.matrix(GetAssayData(mc, layer = "data")[tf_genes, ]))
X_all <- cbind(X_all, model.matrix(~ grp - 1))
dim(X_all)

# ---- 4. motif prior per module ----
motif_ov <- GetMotifOverlap(seu_B)
print(head(motif_ov))                                # confirm column names once
motif_prior <- motif_ov %>%
  dplyr::select(module, tf, fdr) %>%
  dplyr::mutate(motif_enriched = fdr < 0.05)

# ---- 5. model ----
model_params <- list(
  objective = "reg:squarederror",
  max_depth = 1,
  eta       = 0.1,
  nthread   = 8,
  alpha     = 0.5
)

fit_module <- function(mod, nrounds_max = 500) {
  y       <- mc@meta.data[[paste0(mod, "_UCell")]]
  members <- module_lists[[mod]]
  feats   <- setdiff(colnames(X_all), members)        # drop intrinsic (member) TFs
  X       <- X_all[, feats]
  dtrain  <- xgb.DMatrix(X, label = y)
  
  cv  <- xgb.cv(params = model_params, data = dtrain, nrounds = nrounds_max,
                nfold = 5, early_stopping_rounds = 20, verbose = 0)
  nr  <- cv$best_iteration
  r2  <- 1 - min(cv$evaluation_log$test_rmse_mean)^2 / var(y)
  fit <- xgb.train(params = model_params, data = dtrain, nrounds = nr)
  
  imp <- xgb.importance(model = fit) %>%
    dplyr::rename(tf = Feature) %>%
    dplyr::filter(tf %in% tf_genes) %>%               # drop batch dummies from the ranking
    dplyr::mutate(
      module    = mod,
      score_cor = sapply(tf, function(tf_name)
        cor(X_all[, tf_name], y, method = "pearson", use = "complete.obs")),
      direction   = ifelse(score_cor >= 0, "Activator", "Repressor"),
      signed_gain = Gain * sign(score_cor),
      cv_r2       = r2,
      nrounds     = nr) %>%
    dplyr::left_join(motif_prior %>% dplyr::filter(module == mod) %>%
                       dplyr::select(tf, motif_enriched), by = "tf") %>%
    dplyr::mutate(motif_enriched = dplyr::coalesce(motif_enriched, FALSE))
  
  list(importance = imp,
       intrinsic  = tibble::tibble(module = mod, tf = intersect(members, tf_genes)),
       cv_r2      = r2)
}

mods_run <- setdiff(names(module_lists), c("grey", "blue"))
fits     <- setNames(lapply(mods_run, fit_module), mods_run)

tf_module_net <- dplyr::bind_rows(lapply(fits, `[[`, "importance"))
intrinsic_tfs <- dplyr::bind_rows(lapply(fits, `[[`, "intrinsic"))
r2_tbl        <- tibble::tibble(module = mods_run, cv_r2 = sapply(fits, `[[`, "cv_r2")) %>%
  dplyr::arrange(dplyr::desc(cv_r2))
print(r2_tbl)

write.csv(tf_module_net, file.path(out_dir, "TF_ModuleScore_XGB_AllModules.csv"), row.names = FALSE)
write.csv(intrinsic_tfs, file.path(out_dir, "TF_ModuleScore_IntrinsicTFs.csv"), row.names = FALSE)
write.csv(r2_tbl,        file.path(out_dir, "TF_ModuleScore_CVR2.csv"),         row.names = FALSE)

# ---- 6. bar plots: top 5 activators / repressors per module ----
bar_df <- tf_module_net %>%
  dplyr::group_by(module, direction) %>%
  dplyr::slice_max(Gain, n = 5) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(module, signed_gain) %>%
  dplyr::mutate(id = factor(paste(module, tf), levels = paste(module, tf)))

p_bar <- ggplot(bar_df, aes(x = id, y = signed_gain, fill = direction, colour = motif_enriched)) +
  geom_col(width = 0.7, linewidth = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  coord_flip() +
  scale_x_discrete(labels = function(x) sub("^\\S+ ", "", x)) +
  scale_fill_manual(values = c("Activator" = "#B2182B", "Repressor" = "#2166AC")) +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = NA),
                      labels = c("no", "yes"), name = "Motif enriched in module") +
  facet_wrap(~ module, scales = "free_y", ncol = 4) +
  theme_classic(base_size = 10) + theme(legend.position = "bottom") +
  labs(title    = "TF Regulators of Module UCell Scores — All Microglia (metacells)",
       subtitle = "Top 5 activators vs top 5 repressors | XGBoost Gain × sign(r_score) | member TFs excluded",
       x = NULL, y = "Signed XGBoost Gain", fill = NULL)

ggsave(file.path(out_dir, "TF_ModuleScore_XGB_BarPlots.pdf"), p_bar, width = 14, height = 10)
print(p_bar)
































## cemetery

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

# alright this will be our goterms caller with attached venn diagram producer... or something


library(ggvenn)
library(Seurat)
library(Matrix)
library(dplyr)
library(ggplot2)
library(reticulate)
library(readr)
library(stringr)
library(purrr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)


ALSResults= read_csv("C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/figures/ALS/DGE_GPNMB_high_Combined_vs_Rest_ALS.csv")
PDResults= read_csv("C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/figures/PD/harmonized_new/Volcano/results/tables/DGE_Cluster6_vs_Rest_PD.csv")
ADResults= read_csv("C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/figures/AD/DGE_Cluster5_vs_Rest_AD.csv")




## now let's remove genes that aren't present in all datasets 

## Find the intersection of genes across all 3 datasets
common_genes <- Reduce(intersect, list(ALSResults$gene, ADResults$gene, PDResults$gene))

## Filter each dataset to only common genes
ALSResults_filtered <-ALSResults[ALSResults$gene %in% common_genes, ]
ADResults_filtered  <-ADResults[ADResults$gene %in% common_genes, ]
PDResults_filtered  <-PDResults[PDResults$gene %in% common_genes, ]


## Now cutting mitochondrial and ribosomal genes idk exactly how this will look
mito_ribo_pattern <- "^MT-|^MTRNR|^RPS|^RPL|^MRPS|^MRPL"

ALSResults_filtered <- ALSResults_filtered[!grepl(mito_ribo_pattern, ALSResults_filtered$gene), ]
ADResults_filtered  <- ADResults_filtered[!grepl(mito_ribo_pattern,  ADResults_filtered$gene), ]
PDResults_filtered  <- PDResults_filtered[!grepl(mito_ribo_pattern,  PDResults_filtered$gene), ]


## 1. Define thresholds
padj_cutoff <- 0.05
logfc_cutoff <- 0.5

## 2. Get up/down gene sets for each disease ----

# AD
AD_up <- ADResults_filtered %>%
  dplyr::filter(p_val_adj < padj_cutoff,
                avg_log2FC > logfc_cutoff) %>%
  pull(`gene`)

AD_down <- ADResults_filtered %>%
  dplyr::filter(p_val_adj < padj_cutoff,
                avg_log2FC < -logfc_cutoff) %>%
  pull(`gene`)

# PD
PD_up <- PDResults_filtered %>%
  dplyr::filter(p_val_adj < padj_cutoff,
                avg_log2FC > logfc_cutoff) %>%
  pull(`gene`)

PD_down <- PDResults_filtered %>%
  dplyr::filter(p_val_adj < padj_cutoff,
                avg_log2FC < -logfc_cutoff) %>%
  pull(`gene`)

# ALS
ALS_up <- ALSResults_filtered %>%
  dplyr::filter(p_val_adj < padj_cutoff,
                avg_log2FC > logfc_cutoff) %>%
  pull(`gene`)

ALS_down <- ALSResults_filtered %>%
  dplyr::filter(p_val_adj < padj_cutoff,
                avg_log2FC < -logfc_cutoff) %>%
  pull(`gene`)

## 3. Venn diagrams for up and down ----

# Upregulated
venn_up_list <- list(
  AD  = AD_up,
  PD  = PD_up,
  ALS = ALS_up
)

ggvenn(venn_up_list,
       fill_alpha = 0.5,
       show_percentage = FALSE)+
  ggtitle("Shared Upregulated Genes (padj < 0.05  log2FC > 0.5)")

# Downregulated
venn_down_list <- list(
  AD  = AD_down,
  PD  = PD_down,
  ALS = ALS_down
)

ggvenn(venn_down_list,
       fill_alpha = 0.5,
       show_percentage = FALSE)+
  ggtitle("Shared Downregulated Genes (padj < 0.05  log2FC > 0.5)")


## Combined Venn (up + down significant DEGs per disease)
ALS_sig <- c(ALS_up, ALS_down)
AD_sig  <- c(AD_up,  AD_down)
PD_sig  <- c(PD_up,  PD_down)

## Venn diagram
venn_combined_list <- list(
  AD  = AD_sig,
  PD  = PD_sig,
  ALS = ALS_sig
)

ggvenn(venn_combined_list,
       fill_alpha = 0.5,
       show_percentage = FALSE) +
  ggtitle("Shared Significant DEGs — Up & Downregulated Combined (padj < 0.05, |log2FC| > 0.5)")





##outputting everything and looking at flipped genes this might be interested



## Extract all pairwise + triple overlaps for up and downregulated genes

## === UPREGULATED MATRIX ===
up_all3        <- Reduce(intersect, venn_up_list)
up_AD_PD       <- setdiff(intersect(AD_up,  PD_up),  ALS_up)
up_AD_ALS      <- setdiff(intersect(AD_up,  ALS_up), PD_up)
up_PD_ALS      <- setdiff(intersect(PD_up,  ALS_up), AD_up)
up_AD_only     <- setdiff(AD_up,  c(PD_up,  ALS_up))
up_PD_only     <- setdiff(PD_up,  c(AD_up,  ALS_up))
up_ALS_only    <- setdiff(ALS_up, c(AD_up,  PD_up))

up_matrix <- data.frame(
  gene     = c(up_all3,   up_AD_PD, up_AD_ALS, up_PD_ALS, up_AD_only, up_PD_only, up_ALS_only),
  AD       = c(rep(1, length(up_all3)),   rep(1, length(up_AD_PD)),  rep(1, length(up_AD_ALS)),
               rep(0, length(up_PD_ALS)), rep(1, length(up_AD_only)),rep(0, length(up_PD_only)),
               rep(0, length(up_ALS_only))),
  PD       = c(rep(1, length(up_all3)),   rep(1, length(up_AD_PD)),  rep(0, length(up_AD_ALS)),
               rep(1, length(up_PD_ALS)), rep(0, length(up_AD_only)),rep(1, length(up_PD_only)),
               rep(0, length(up_ALS_only))),
  ALS      = c(rep(1, length(up_all3)),   rep(0, length(up_AD_PD)),  rep(1, length(up_AD_ALS)),
               rep(1, length(up_PD_ALS)), rep(0, length(up_AD_only)),rep(0, length(up_PD_only)),
               rep(1, length(up_ALS_only)))
)

## === DOWNREGULATED MATRIX ===
down_all3      <- Reduce(intersect, venn_down_list)
down_AD_PD     <- setdiff(intersect(AD_down,  PD_down),  ALS_down)
down_AD_ALS    <- setdiff(intersect(AD_down,  ALS_down), PD_down)
down_PD_ALS    <- setdiff(intersect(PD_down,  ALS_down), AD_down)
down_AD_only   <- setdiff(AD_down,  c(PD_down,  ALS_down))
down_PD_only   <- setdiff(PD_down,  c(AD_down,  ALS_down))
down_ALS_only  <- setdiff(ALS_down, c(AD_down,  PD_down))

down_matrix <- data.frame(
  gene     = c(down_all3,   down_AD_PD, down_AD_ALS, down_PD_ALS, down_AD_only, down_PD_only, down_ALS_only),
  AD       = c(rep(1, length(down_all3)),   rep(1, length(down_AD_PD)),  rep(1, length(down_AD_ALS)),
               rep(0, length(down_PD_ALS)), rep(1, length(down_AD_only)),rep(0, length(down_PD_only)),
               rep(0, length(down_ALS_only))),
  PD       = c(rep(1, length(down_all3)),   rep(1, length(down_AD_PD)),  rep(0, length(down_AD_ALS)),
               rep(1, length(down_PD_ALS)), rep(0, length(down_AD_only)),rep(1, length(down_PD_only)),
               rep(0, length(down_ALS_only))),
  ALS      = c(rep(1, length(down_all3)),   rep(0, length(down_AD_PD)),  rep(1, length(down_AD_ALS)),
               rep(1, length(down_PD_ALS)), rep(0, length(down_AD_only)),rep(0, length(down_PD_only)),
               rep(1, length(down_ALS_only)))
)

## === FLIPPED GENES ===
## Genes that are up in one disease and down in another
flipped_genes <- data.frame(
  gene = character(), up_in = character(), down_in = character(), stringsAsFactors = FALSE
)

all_sig_genes <- unique(c(AD_up, AD_down, PD_up, PD_down, ALS_up, ALS_down))

for (g in all_sig_genes) {
  up_diseases   <- c(
    if (g %in% AD_up)  "AD"  else NULL,
    if (g %in% PD_up)  "PD"  else NULL,
    if (g %in% ALS_up) "ALS" else NULL
  )
  down_diseases <- c(
    if (g %in% AD_down)  "AD"  else NULL,
    if (g %in% PD_down)  "PD"  else NULL,
    if (g %in% ALS_down) "ALS" else NULL
  )
  if (length(up_diseases) > 0 & length(down_diseases) > 0) {
    flipped_genes <- rbind(flipped_genes, data.frame(
      gene    = g,
      up_in   = paste(up_diseases,   collapse = ", "),
      down_in = paste(down_diseases, collapse = ", "),
      stringsAsFactors = FALSE
    ))
  }
}



## === SAVE ===
out_dir <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/pathway enrichment"

write.csv(up_matrix,     file.path(out_dir, "upregulated_overlap_matrix_allALSCluster.csv"),   row.names = FALSE)
write.csv(down_matrix,   file.path(out_dir, "downregulated_overlap_matrix_allALSCluster.csv"), row.names = FALSE)
write.csv(flipped_genes, file.path(out_dir, "flipped_genes_allALSCluster.csv"),                row.names = FALSE)

cat("\nFiles saved to:", out_dir, "\n")


## Build a merged table with logFC and padj for all 3 diseases
merged_stats <- ALSResults_filtered %>%
  dplyr::select(gene, avg_log2FC, p_val_adj) %>%
  dplyr::rename(ALS_log2FC = avg_log2FC, ALS_padj = p_val_adj) %>%
  dplyr::full_join(
    ADResults_filtered %>%
      dplyr::select(gene, avg_log2FC, p_val_adj) %>%
      dplyr::rename(AD_log2FC = avg_log2FC, AD_padj = p_val_adj),
    by = "gene"
  ) %>%
  dplyr::full_join(
    PDResults_filtered %>%
      dplyr::select(gene, avg_log2FC, p_val_adj) %>%
      dplyr::rename(PD_log2FC = avg_log2FC, PD_padj = p_val_adj),
    by = "gene"
  ) %>%
  dplyr::arrange(gene)


## Now build the up and down versions filtered by significance thresholds
up_stats <- merged_stats %>%
  dplyr::filter(
    ALS_padj < padj_cutoff & ALS_log2FC > logfc_cutoff |
      AD_padj  < padj_cutoff & AD_log2FC  > logfc_cutoff |
      PD_padj  < padj_cutoff & PD_log2FC  > logfc_cutoff
  )

down_stats <- merged_stats %>%
  dplyr::filter(
    ALS_padj < padj_cutoff & ALS_log2FC < -logfc_cutoff |
      AD_padj  < padj_cutoff & AD_log2FC  < -logfc_cutoff |
      PD_padj  < padj_cutoff & PD_log2FC  < -logfc_cutoff
  )

cat("\nUpregulated table rows (sig in at least 1 disease):", nrow(up_stats), "\n")
cat("Downregulated table rows (sig in at least 1 disease):", nrow(down_stats), "\n")

## Save
out_dir <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/pathway enrichment"

write.csv(merged_stats, file.path(out_dir, "all_genes_merged_stats_allALSCluster.csv"),  row.names = FALSE)
write.csv(up_stats,     file.path(out_dir, "upregulated_merged_stats_allALSCluster.csv"),   row.names = FALSE)
write.csv(down_stats,   file.path(out_dir, "downregulated_merged_stats_allALSCluster.csv"), row.names = FALSE)

cat("\nSaved to:", out_dir, "\n")

## ok now moving on to go plot production




## ============================================================
## GO Term Analysis - Universe = all shared common_genes
## ============================================================


onts <- c("BP", "MF", "CC")

## Build universe from all common genes (post mito/ribo filter)
universe_df <- bitr(
  ALSResults_filtered$gene,   # same genes in all 3 after common_genes filter this isn't just ALS or some such thing
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)
entrez_universe <- unique(universe_df$ENTREZID)
cat("Universe size (mapped to Entrez):", length(entrez_universe), "\n")


## helper functions embedded for ease

out_dir <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/pathway enrichment"

## ---- Helper function to run all 3 GO ontologies ----
run_GO <- function(gene_symbols, label) {
  
  gene_df <- bitr(
    gene_symbols,
    fromType = "SYMBOL",
    toType   = "ENTREZID",
    OrgDb    = org.Hs.eg.db
  )
  entrez_genes <- unique(gene_df$ENTREZID)
  cat(label, "- genes submitted:", length(gene_symbols),
      "| mapped to Entrez:", length(entrez_genes), "\n")
  
  ego <- lapply(onts, function(ont) {
    enrichGO(
      gene          = entrez_genes,
      universe      = entrez_universe,
      OrgDb         = org.Hs.eg.db,
      keyType       = "ENTREZID",
      ont           = ont,
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.05,
      readable      = TRUE
    )
  })
  names(ego) <- onts
  return(ego)
}

## ---- Helper function to plot all 3 ontologies ----
plot_GO <- function(ego_list, label) {
  
  ## Clean label for filenames
  label_clean <- gsub("[^A-Za-z0-9_]", "_", label)
  
  for (ont in onts) {
    res <- ego_list[[ont]]
    if (is.null(res) || nrow(as.data.frame(res)) == 0) {
      cat("No significant terms for", label, ont, "\n")
      next
    }
    
    ## Apply semantic simplification
    res_simp <- clusterProfiler::simplify(
      res,
      cutoff     = 0.5,
      by         = "p.adjust",
      select_fun = min
    )
    cat(label, ont, "- terms before simplify:", nrow(as.data.frame(res)),
        "| after:", nrow(as.data.frame(res_simp)), "\n")
    
    ## Dotplot
    p_dot <- dotplot(res_simp, showCategory = 15) +
      ggtitle(paste(label, "-", ont))
    print(p_dot)
    ggsave(file.path(out_dir, paste0(label_clean, "_", ont, "_dotplot.pdf")),
           plot = p_dot, width = 10, height = 8)
    
    ## Cnetplot
    p_cnet <- cnetplot(res_simp, showCategory = 10) +
      ggtitle(paste(label, "-", ont))
    print(p_cnet)
    ggsave(file.path(out_dir, paste0(label_clean, "_", ont, "_cnetplot.pdf")),
           plot = p_cnet, width = 12, height = 10)
    
    ## Save simplified results table
    write.csv(as.data.frame(res_simp),
              file.path(out_dir, paste0(label_clean, "_", ont, "_GO_results.csv")),
              row.names = FALSE)
  }
}



#ok now just calling it a bunch of times

## ============================================================
## 1. Shared upregulated (all 3 diseases)
## ============================================================
up_all3   <- Reduce(intersect, venn_up_list)   # AD_up ∩ PD_up ∩ ALS_up
ego_up_all3 <- run_GO(up_all3, "Shared Up (all 3)")
plot_GO(ego_up_all3, "Shared Up ALS AD and PD")

## ============================================================
## 2. Shared downregulated (all 3 diseases)
## ============================================================

down_all3   <- Reduce(intersect, venn_down_list)   # AD_up ∩ PD_up ∩ ALS_up
ego_down_all3 <- run_GO(down_all3, "Shared Down ALS, AD, and PD ")
plot_GO(ego_down_all3, "Shared Down ALS, AD, and PD ")

## ============================================================
## 3. All shared DEGs combined (up + down, all 3 diseases)
## ============================================================
all_shared <- Reduce(intersect, venn_combined_list)

ego_all_shared <- run_GO(all_shared, "all Shared DEGs ALS, AD, and PD")
plot_GO(ego_all_shared, "all Shared DEGs ALS, AD, and PD")

## ok now we proceed and do each disease seperately and look at overlap


## ============================================================
## 1. Upregulated ALS
## ============================================================
upALS <- run_GO(ALS_up, "ALS upregulated")
plot_GO(upALS, "ALS upregulated")
## ============================================================
## 1. Upregulated PD
## ============================================================
upPD <- run_GO(PD_up, "PD upregulated")
plot_GO(upPD, "PD upregulated")
## ============================================================
## 1. Upregulated AD
## ============================================================
upAD <- run_GO(AD_up, "AD upregulated")
plot_GO(upAD, "AD upregulated")





## ============================================================
## compareCluster Analysis - Upregulated genes across diseases
## ============================================================

## Pull Entrez IDs directly from existing enrichResult objects
## ontology choice is arbitrary here - all 3 use the same input genes
ALS_entrez <- unique(upALS[["BP"]]@gene)
AD_entrez  <- unique(upAD[["BP"]]@gene)
PD_entrez  <- unique(upPD[["BP"]]@gene)

geneList <- list(
  ALS = ALS_entrez,
  AD  = AD_entrez,
  PD  = PD_entrez
)

## ---- Run compareCluster for all 3 ontologies ----
cc_BP <- compareCluster(
  geneCluster   = geneList,
  fun           = "enrichGO",
  universe      = entrez_universe,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

cc_MF <- compareCluster(
  geneCluster   = geneList,
  fun           = "enrichGO",
  universe      = entrez_universe,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

cc_CC <- compareCluster(
  geneCluster   = geneList,
  fun           = "enrichGO",
  universe      = entrez_universe,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

## ---- Simplify each ---- I don't think it is a problem to do this up and downstream, basically just want to make sure they center on the same term
cc_BP_simp <- clusterProfiler::simplify(cc_BP, cutoff = 0.5, by = "p.adjust", select_fun = min)
cc_MF_simp <- clusterProfiler::simplify(cc_MF, cutoff = 0.5, by = "p.adjust", select_fun = min)
cc_CC_simp <- clusterProfiler::simplify(cc_CC, cutoff = 0.5, by = "p.adjust", select_fun = min)

## ---- Plot ----
p_bp <- dotplot(cc_BP_simp, showCategory = 10) +
  ggtitle("Biological Process: ALS vs AD vs PD (Upregulated)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p_bp)

p_mf <- dotplot(cc_MF_simp, showCategory = 10) +
  ggtitle("Molecular Function: ALS vs AD vs PD (Upregulated)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p_mf)

p_cc <- dotplot(cc_CC_simp, showCategory = 10) +
  ggtitle("Cellular Compartment: ALS vs AD vs PD (Upregulated)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p_cc)

## ---- Save plots and tables ----
ggsave(file.path(out_dir, "compareCluster_UP_BP.pdf"), plot = p_bp, width = 12, height = 10)
ggsave(file.path(out_dir, "compareCluster_UP_MF.pdf"), plot = p_mf, width = 12, height = 10)
ggsave(file.path(out_dir, "compareCluster_UP_CC.pdf"), plot = p_cc, width = 12, height = 10)

write.csv(as.data.frame(cc_BP_simp), file.path(out_dir, "compareCluster_UP_BP.csv"), row.names = FALSE)
write.csv(as.data.frame(cc_MF_simp), file.path(out_dir, "compareCluster_UP_MF.csv"), row.names = FALSE)
write.csv(as.data.frame(cc_CC_simp), file.path(out_dir, "compareCluster_UP_CC.csv"), row.names = FALSE)

cat("compareCluster analysis complete and saved to:", out_dir, "\n")









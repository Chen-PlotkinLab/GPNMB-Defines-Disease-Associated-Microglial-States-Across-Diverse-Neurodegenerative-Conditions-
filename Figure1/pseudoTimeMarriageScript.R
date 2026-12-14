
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




## on to frank pseudotime, woohoo!

# Convert Seurat object to Monocle3 CDS (Cell Data Set)
#removing the homeostatic 2 cluster (it messes with trajectory analysis)
microGliaOnly <- readRDS('F:/ConsensussMappingHCvsDisease/ammendedPseudotimeCombinedData.rds')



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
#add cluster grep("UCell|_score", colnames(seurat_consensus@meta.data), value = TRUE)info
list_cluster <- microGliaOnly@active.ident
cds@clusters$UMAP$clusters <-list_cluster
#add umap coordinates

cds@int_colData@listData$reducedDims$UMAP <- microGliaOnly@reductions$umap@cell.embeddings

cds<-readRDS("F:/ConsensussMappingHCvsDisease/ammendedPseudotimeCombinedData.rds")

# Learn the trajectory graph
cds <- learn_graph(
  cds,
  use_partition = FALSE,
  close_loop = FALSE,
  verbose = FALSE,
  learn_graph_control = list(
    euclidean_distance_ratio = 1,
    geodesic_distance_ratio  = 1/3,
    minimal_branch_len       = 10,
    orthogonal_proj_tip      = FALSE,
    prune_graph              = TRUE,
    scale                    = FALSE,
    ncenter                  = NULL,   # auto-computed from cell count when NULL
    nn.k        
    = 25,
    maxiter                  = 10,
    eps                      = 1e-5,
    L1.gamma                 = 0.5,
    L1.sigma                 = 0.01
  )
)





plot_cells(cds,
           color_cells_by         = "cluster",
           label_principal_points = TRUE,   # shows the Y_## node IDs
           label_groups_by_cluster = FALSE,
           label_branch_points    = FALSE,
           label_leaves           = FALSE,
           label_roots            = FALSE,
           graph_label_size       = 6,      # node label size (default 2)
           group_label_size       = 6,      # cluster label size
           cell_size              = 0.2,
           trajectory_graph_segment_size = 1) +
  theme(legend.position = "none")


cds <- order_cells(cds, root_pr_nodes = "Y_92")

# Visualize the trajectory
plot_cells(cds,
           color_cells_by ='pseudotime',
           label_groups_by_cluster = FALSE,
           label_branch_points = FALSE,
           label_roots = FALSE,
           label_leaves= FALSE)

mods <- c("brown", "yellow", "black", "turquoise", "salmon","greenyellow")

# --- scores: use UCell columns if present, otherwise the module eigengenes hdWGCNA already computed (no extra compute)
ucell_cols <- paste0(mods, "_UCell")
if (all(ucell_cols %in% colnames(seurat_consensus@meta.data))) {
  scores <- seurat_consensus@meta.data[, ucell_cols]
  colnames(scores) <- mods
  ylab <- "Module score (UCell)"
} else {
  scores <- GetMEs(seurat_consensus)[, mods]
  ylab <- "Module eigengene (hME)"
}

# --- join to pseudotime
df <- data.frame(
  cell       = colnames(cds),
  pseudotime = pseudotime(cds),
  disease    = seurat_consensus@meta.data[colnames(cds), "WGCNA_group"]
) %>%
  cbind(scores[colnames(cds), ]) %>%
  dplyr::filter(is.finite(pseudotime), !is.na(disease))

# --- bin pseudotime and average (n_bins controls smoothness)
n_bins <- 100
binned <- df %>%
  dplyr::mutate(bin = cut(pseudotime, breaks = n_bins, labels = FALSE),
                pt_mid = ave(pseudotime, bin)) %>%
  tidyr::pivot_longer(dplyr::all_of(mods), names_to = "module", values_to = "score") %>%
  dplyr::group_by(disease, module, bin, pt_mid) %>%
  dplyr::summarise(score = mean(score), n = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(n >= 20) %>%
  dplyr::mutate(module = factor(module, levels = mods))

# mean of the three disease curves per bin (equal weight per disease, not per cell)
overall <- binned %>%
  dplyr::group_by(module, bin, pt_mid) %>%
  dplyr::summarise(score = mean(score), .groups = "drop")

p_pt <- ggplot() +
  geom_smooth(data = binned, aes(pt_mid, score, color = disease),
              method = "loess", span = 0.5, se = FALSE, linewidth = 0.9) +
  geom_smooth(data = overall, aes(pt_mid, score),
              method = "loess", span = 0.5, se = FALSE, color = "black", linewidth = 1.4) +
  facet_wrap(~module, scales = "free_y", ncol = 3) +
  theme_classic(base_size = 11) +
  labs(x = "Pseudotime", y = ylab, color = NULL)

ggsave(file.path(OUT_DIR, "ModuleScores_vs_Pseudotime_byDisease.pdf"), p_pt, width = 12, height = 7)
p_pt





deg_micro <- graph_test(cds, neighbor_graph = 'principal_graph', cores=4 )



library(ggplot2)

deg_micro %>%
  arrange(q_value) %>%
  filter(status =='OK') %>%
  head(200)

# Filter for genes with Moran's I > 0.1 and rank by q-value
top_genes <- deg_micro %>%
  filter(morans_I > 0.1) %>%   # Select genes with strong spatial correlation
  arrange(q_value) %>%         # Rank by q-value (ascending order)
  head(50)                    # Select top 50 genes

# Display the table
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




library(SeuratWrappers)
microGliaOnly_seurat <- as.Seurat(microGliaOnly, assay = "RNA")
DefaultAssay(microGliaOnly_seurat)   # "RNA"





FeaturePlot(microGliaOnly, features = c("GPNMB"))

FeaturePlot(seurat_consensus, features = c("GPNMB","P2RY12","TREM2","CD74"))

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



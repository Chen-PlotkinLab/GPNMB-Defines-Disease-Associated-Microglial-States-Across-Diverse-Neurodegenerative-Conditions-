library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)

BASE_DIR       <- "D:/Single Cell/human/ALS/fornewpaper"
OUT_DIR        <- file.path(BASE_DIR, "results/figures")
OUT_DIR_TABLES <- file.path(BASE_DIR, "results/tables")
for (d in c(OUT_DIR, OUT_DIR_TABLES)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# UPDATE after running ALS_Analysis_v1.R and confirming the GPNMB-high cluster
GPNMB_CLUSTER <- "1"

make_volcano <- function(markers_df, title, fc_cut = 1, p_cut = 0.05) {

  df <- markers_df %>%
    mutate(
      neg_log10_p = -log10(p_val),
      category = case_when(
        p_val_adj < p_cut & avg_log2FC >  fc_cut ~ "Upregulated",
        p_val_adj < p_cut & avg_log2FC < -fc_cut ~ "Downregulated",
        TRUE ~ "Not Significant"
      )
    )

  max_finite <- max(df$neg_log10_p[is.finite(df$neg_log10_p)], na.rm = TRUE)
  df$neg_log10_p[is.infinite(df$neg_log10_p)] <- max_finite + 10

  top_up   <- df %>% filter(category == "Upregulated")   %>% slice_max(avg_log2FC, n = 15)
  top_down <- df %>% filter(category == "Downregulated") %>% slice_min(avg_log2FC, n = 15)
  labels   <- bind_rows(top_up, top_down)
  if (!"GPNMB" %in% labels$gene & "GPNMB" %in% df$gene)
    labels <- bind_rows(labels, df[df$gene == "GPNMB", ])

  x_lim <- max(abs(df$avg_log2FC), na.rm = TRUE) * 1.1
  y_lim <- max(df$neg_log10_p,     na.rm = TRUE) * 1.1

  n_up   <- sum(df$category == "Upregulated")
  n_down <- sum(df$category == "Downregulated")

  ggplot(df, aes(x = avg_log2FC, y = neg_log10_p, color = category)) +
    geom_point(alpha = 0.5, size = 1.5) +
    scale_color_manual(values = c(
      "Upregulated"     = "#D55E00",
      "Downregulated"   = "#0072B2",
      "Not Significant" = "grey80"
    )) +
    geom_text_repel(
      data          = labels,
      aes(label     = gene),
      color         = "black",
      size          = 3.5,
      box.padding   = 1.0,
      point.padding = 0.5,
      max.overlaps  = Inf,
      segment.color = "grey30",
      force         = 3
    ) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", color = "black", alpha = 0.5) +
    geom_hline(yintercept = -log10(p_cut),       linetype = "dashed", color = "black", alpha = 0.5) +
    coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(0, y_lim)) +
    theme_classic(base_size = 13) +
    labs(
      title    = title,
      subtitle = sprintf("Up: %d  |  Down: %d  (|log2FC| > %s, p_adj < %s)",
                         n_up, n_down, fc_cut, p_cut),
      x = "Log2 Fold Change",
      y = "-Log10 P-value",
      color = NULL
    ) +
    theme(legend.position = "bottom")
}

seu <- readRDS("D:/Single Cell/ALS Dataset/ALS_Microglia_v1.rds")
seu <- JoinLayers(seu)

seu_ALS <- subset(seu, subset = Diagnosis == "ALS")
seu_ALS <- JoinLayers(seu_ALS)
rm(seu); gc()

Idents(seu_ALS) <- "seurat_clusters"

gpnmb_vec <- GetAssayData(seu_ALS, layer = "data")["GPNMB", ]
cluster_gpnmb <- data.frame(
  cluster   = as.character(Idents(seu_ALS)),
  gpnmb_pos = gpnmb_vec > 0
) %>%
  group_by(cluster) %>%
  summarise(n_cells   = n(),
            pct_gpnmb = round(mean(gpnmb_pos) * 100, 1),
            .groups = "drop") %>%
  arrange(as.numeric(cluster))
print(cluster_gpnmb)

exclude_clusters <- as.character(cluster_gpnmb$cluster[cluster_gpnmb$n_cells < 10])
all_clusters     <- as.character(unique(Idents(seu_ALS)))

# PART A: GPNMB-high cluster vs rest
rest_A <- setdiff(all_clusters, c(GPNMB_CLUSTER, exclude_clusters))

dge_A <- FindMarkers(
  seu_ALS,
  ident.1         = GPNMB_CLUSTER,
  ident.2         = rest_A,
  min.pct         = 0.1,
  logfc.threshold = 0,
  layer           = "data"
)
dge_A$gene <- rownames(dge_A)
write.csv(dge_A,
          file.path(OUT_DIR_TABLES, sprintf("DGE_Cluster%s_vs_Rest_ALS.csv", GPNMB_CLUSTER)),
          row.names = FALSE)
ggsave(file.path(OUT_DIR, sprintf("Fig_Volcano_Cluster%s_ALS.png", GPNMB_CLUSTER)),
       make_volcano(dge_A, sprintf("ALS — Cluster %s (GPNMB-high) vs rest | ALS only", GPNMB_CLUSTER)),
       width = 10, height = 8, dpi = 300)

# PART B: Cluster 4 vs rest
rest_B <- setdiff(all_clusters, c("4", exclude_clusters))

dge_B <- FindMarkers(
  seu_ALS,
  ident.1         = "4",
  ident.2         = rest_B,
  min.pct         = 0.1,
  logfc.threshold = 0,
  layer           = "data"
)
dge_B$gene <- rownames(dge_B)
write.csv(dge_B,
          file.path(OUT_DIR_TABLES, "DGE_Cluster4_vs_Rest_ALS.csv"),
          row.names = FALSE)
ggsave(file.path(OUT_DIR, "Fig_Volcano_Cluster4_ALS.png"),
       make_volcano(dge_B, "ALS — Cluster 4 vs rest | ALS only"),
       width = 10, height = 8, dpi = 300)

# PART C: Cluster 5 vs rest
rest_C <- setdiff(all_clusters, c("5", exclude_clusters))

dge_C <- FindMarkers(
  seu_ALS,
  ident.1         = "5",
  ident.2         = rest_C,
  min.pct         = 0.1,
  logfc.threshold = 0,
  layer           = "data"
)
dge_C$gene <- rownames(dge_C)
write.csv(dge_C,
          file.path(OUT_DIR_TABLES, "DGE_Cluster5_vs_Rest_ALS.csv"),
          row.names = FALSE)
ggsave(file.path(OUT_DIR, "Fig_Volcano_Cluster5_ALS.png"),
       make_volcano(dge_C, "ALS — Cluster 5 vs rest | ALS only"),
       width = 10, height = 8, dpi = 300)

# PART D: Combined GPNMB-high clusters (1 + 4 + 5) vs rest <--- we ended up deciding to do this, 
# as clusters 4 5 and 1 seem to be part of the same super cluster
gpnmb_clusters <- c(GPNMB_CLUSTER, "4", "5")
rest_D <- setdiff(all_clusters, c(gpnmb_clusters, exclude_clusters))

Idents(seu_ALS) <- "seurat_clusters"
seu_ALS$combined_ident <- as.character(Idents(seu_ALS))
seu_ALS$combined_ident[seu_ALS$combined_ident %in% gpnmb_clusters] <- "GPNMB_high"
Idents(seu_ALS) <- "combined_ident"

dge_D <- FindMarkers(
  seu_ALS,
  ident.1         = "GPNMB_high",
  ident.2         = rest_D,
  min.pct         = 0.1,
  logfc.threshold = 0,
  layer           = "data"
)
dge_D$gene <- rownames(dge_D)
write.csv(dge_D,
          file.path(OUT_DIR_TABLES, "DGE_GPNMB_high_Combined_vs_Rest_ALS.csv"),
          row.names = FALSE)
ggsave(file.path(OUT_DIR, "Fig_Volcano_GPNMB_high_Combined_ALS.png"),
       make_volcano(dge_D, "ALS — GPNMB-high (Clusters 1+4+5) vs rest | ALS only"),
       width = 10, height = 8, dpi = 300)

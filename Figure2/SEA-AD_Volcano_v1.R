library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)

BASE_DIR       <- "D:/Single Cell/human/AD/Seattle_AD"
OUT_DIR        <- file.path(BASE_DIR, "results/figures")
OUT_DIR_TABLES <- file.path(BASE_DIR, "results/tables")
for (d in c(OUT_DIR, OUT_DIR_TABLES)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# UPDATE THIS after running SEA-AD_Analysis_v2.R and confirming the cluster
# [DIFF: ALS runs 3 comparisons (clusters 1, 4, 5 vs rest); PD/ROSMAP/SEA-AD run one]
GPNMB_CLUSTER <- "5"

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

seu <- readRDS("F:/PAPER 2026/datasets/datasets-selected/SEA-AD/R_Objects/SEA-AD_Microglia_v2.rds")
seu <- JoinLayers(seu)

seu_AD <- subset(seu, subset = diagnosis == "AD") # [DIFF: diagnosis field/value: Diagnosis=="ALS|PD", ADdiag2types=="AD" (ROSMAP), diagnosis=="AD" (SEA-AD)]
seu_AD <- JoinLayers(seu_AD)
rm(seu); gc()

Idents(seu_AD) <- "seurat_clusters"

gpnmb_vec <- GetAssayData(seu_AD, layer = "data")["GPNMB", ]
cluster_gpnmb <- data.frame(
  cluster   = as.character(Idents(seu_AD)),
  gpnmb_pos = gpnmb_vec > 0
) %>%
  group_by(cluster) %>%
  summarise(n_cells   = n(),
            pct_gpnmb = round(mean(gpnmb_pos) * 100, 1),
            .groups = "drop") %>%
  arrange(as.numeric(cluster))
print(cluster_gpnmb)

exclude_clusters <- as.character(cluster_gpnmb$cluster[cluster_gpnmb$n_cells < 10])
rest_clusters    <- setdiff(as.character(unique(Idents(seu_AD))),
                            c(GPNMB_CLUSTER, exclude_clusters))

dge <- FindMarkers(
  seu_AD,
  ident.1         = GPNMB_CLUSTER,
  ident.2         = rest_clusters,
  min.pct         = 0.1,
  logfc.threshold = 0,
  layer           = "data"
)
dge$gene <- rownames(dge)

csv_name <- sprintf("DGE_Cluster%s_vs_Rest_AD.csv", GPNMB_CLUSTER)
write.csv(dge, file.path(OUT_DIR_TABLES, csv_name), row.names = FALSE)

p_vol <- make_volcano(dge,
                      sprintf("SEA-AD — Cluster %s (GPNMB-high) vs rest | AD only",
                              GPNMB_CLUSTER))

fig_name <- sprintf("Fig_Volcano_Cluster%s_AD.png", GPNMB_CLUSTER)
ggsave(file.path(OUT_DIR, fig_name), p_vol, width = 10, height = 8, dpi = 300)

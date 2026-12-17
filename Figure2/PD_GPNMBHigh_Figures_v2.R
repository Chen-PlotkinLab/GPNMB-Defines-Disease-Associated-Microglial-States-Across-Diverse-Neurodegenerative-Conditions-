library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggrepel)

BOX_ROOT <- if (.Platform$OS.type == "windows") {
  "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active"
} else {
  "/Users/marcccor/Library/CloudStorage/Box-Box/Shared stuff CKP MCC/other figures/datasets/active"
}
RDS_PATH <- file.path(BOX_ROOT, "rds/PD/PD_Microglia_updatedHarmony_v3.rds")
OUT_DIR  <- file.path(BOX_ROOT, "figures/PD/harmonized_new/UMAP_Basics/results/figures")
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

GPNMB_CLUSTER <- "6"
gpnmb_orange  <- "#D55E00"
gray_other    <- "grey85"
nc_gray       <- "grey70"

microglia <- readRDS(RDS_PATH)
microglia <- JoinLayers(microglia)

gpnmb_vec <- GetAssayData(microglia, layer = "data")["GPNMB", ]
microglia$gpnmb_status <- factor(ifelse(gpnmb_vec > 0, "GPNMB+", "GPNMB-"),
                                 levels = c("GPNMB-", "GPNMB+"))
gpnmb_pal <- c("GPNMB-" = gray_other, "GPNMB+" = gpnmb_orange)

cluster_levels <- levels(factor(as.numeric(as.character(microglia$seurat_clusters))))

# ============================================================
# Panel A left: UMAP, all GPNMB+ cells orange, cluster numbers
# at centroids. NC and PD combined -- no split.
# ============================================================
umap_df <- as.data.frame(Embeddings(microglia, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$cluster <- as.character(microglia$seurat_clusters)

# Median (not mean) centroid so a cluster's label is not dragged off the cloud
# by the handful of cells that sit far from its body.
centroids <- umap_df %>%
  group_by(cluster) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

p_umap <- DimPlot(microglia, group.by = "gpnmb_status", reduction = "umap",
                  cols = gpnmb_pal, pt.size = 5, order = "GPNMB+",
                  raster = TRUE, raster.dpi = c(2048, 2048)) +
  geom_text_repel(data = centroids,
                  aes(x = UMAP_1, y = UMAP_2, label = cluster),
                  inherit.aes = FALSE, colour = "black",
                  fontface = "bold", size = 4,
                  box.padding = 0.15, point.padding = 0,
                  min.segment.length = 0.2, segment.colour = "grey40",
                  segment.size = 0.3, max.overlaps = Inf, seed = 1) +
  theme_classic(base_size = 12) +
  theme(legend.position = "right") +
  labs(title = "PD Dataset | All Microglia", color = NULL)

ggsave(file.path(OUT_DIR, "Fig_PanelA_UMAP_GPNMBpos_Labeled.pdf"),
       p_umap, width = 7, height = 5, device = "pdf")

# ============================================================
# Panel A right: % GPNMB+ cells per cluster, NC vs PD.
# ============================================================
bar_df <- microglia@meta.data %>%
  mutate(gpnmb_pos = gpnmb_vec[rownames(microglia@meta.data)] > 0,
         cluster   = factor(as.character(seurat_clusters), levels = cluster_levels),
         Diagnosis = factor(Diagnosis, levels = c("NC", "PD"))) %>%
  group_by(cluster, Diagnosis) %>%
  summarise(n_cells = n(), pct_gpnmb_pos = mean(gpnmb_pos) * 100, .groups = "drop")

write.csv(bar_df,
          file.path(OUT_DIR, "Table_PanelA_pctGPNMBpos_by_Cluster_Diagnosis.csv"),
          row.names = FALSE)

box_x    <- which(cluster_levels == GPNMB_CLUSTER)   # factor position of cluster 6
y_top    <- max(bar_df$pct_gpnmb_pos) * 1.15
tick_cols <- ifelse(cluster_levels == GPNMB_CLUSTER, gpnmb_orange, "black")

p_bar <- ggplot(bar_df, aes(x = cluster, y = pct_gpnmb_pos, fill = Diagnosis)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  annotate("rect", xmin = box_x - 0.5, xmax = box_x + 0.5,
           ymin = 0, ymax = y_top,
           fill = NA, colour = "grey30", linetype = "dashed", linewidth = 0.4) +
  annotate("text", x = box_x, y = y_top, label = "GPNMB-high",
           vjust = -0.4, size = 4) +
  scale_fill_manual(values = c("NC" = nc_gray, "PD" = gpnmb_orange)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  coord_cartesian(clip = "off") +
  labs(x = "Cluster", y = "% GPNMB+ cells", fill = NULL,
       title = "PD Dataset | All Microglia") +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.85, 0.95),
        legend.direction = "horizontal",
        legend.background = element_blank(),
        axis.text.x = element_text(colour = tick_cols),
        plot.margin = margin(t = 18, r = 6, b = 6, l = 6))

ggsave(file.path(OUT_DIR, "Fig_PanelA_pctGPNMBpos_by_Cluster.pdf"),
       p_bar, width = 7, height = 4.5, device = "pdf")

# ============================================================
# Assembled panel
# ============================================================
p_panel <- (p_umap + labs(title = NULL) | p_bar + labs(title = NULL)) +
  plot_layout(widths = c(1, 1.25)) +
  plot_annotation(
    tag_levels = list(c("A", "")),
    title = "PD Dataset | All Microglia",
    theme = theme(plot.title = element_text(hjust = 1, size = 12, face = "plain"))
  )

ggsave(file.path(OUT_DIR, "Fig_PanelA_GPNMB_UMAP_and_ClusterBars.pdf"),
       p_panel, width = 13, height = 5, device = "pdf")

rm(microglia); gc()

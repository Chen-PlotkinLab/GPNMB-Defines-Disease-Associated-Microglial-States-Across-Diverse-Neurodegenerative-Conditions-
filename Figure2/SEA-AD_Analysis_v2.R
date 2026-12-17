library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(rstatix)
library(ggpubr)

RDS_PATH       <- "F:/PAPER 2026/datasets/datasets-selected/SEA-AD/R_Objects/SEA-AD_Microglia_v2.rds"
BASE_DIR       <- "D:/Single Cell/human/AD/Seattle_AD"
OUT_DIR_TABLES <- file.path(BASE_DIR, "results/tables")
OUT_DIR_FIGS   <- file.path(BASE_DIR, "results/figures")
if (!dir.exists(OUT_DIR_TABLES)) dir.create(OUT_DIR_TABLES, recursive = TRUE)
if (!dir.exists(OUT_DIR_FIGS))   dir.create(OUT_DIR_FIGS,   recursive = TRUE)

# Part 1: Load object
microglia <- readRDS(RDS_PATH)
microglia <- JoinLayers(microglia)

# Part 2: Cell-level GPNMB metrics
gpnmb_vec <- GetAssayData(microglia, layer = "data")["GPNMB", ]
meta_df   <- microglia@meta.data
meta_df$gpnmb     <- gpnmb_vec[rownames(meta_df)]
meta_df$gpnmb_pos <- meta_df$gpnmb > 0

# ad_change comes from diagnosis_raw already stored in the object
meta_df$ad_change <- factor(meta_df$diagnosis_raw,
                             levels = c("Not AD", "Low", "Intermediate", "High"))

# Part 3: Donor-level summaries

# 3a: Overall — all regions averaged per donor
donor_all <- meta_df %>%
  group_by(sample_id, diagnosis, ad_change) %>%
  summarise(
    n_cells         = n(),
    pct_gpnmb_pos   = round(mean(gpnmb_pos) * 100, 2),
    mean_gpnmb_expr = round(mean(gpnmb), 4),
    .groups = "drop"
  )

# 3b: Per donor x region
donor_by_region <- meta_df %>%
  group_by(sample_id, brain_region, diagnosis, ad_change) %>%
  summarise(
    n_cells         = n(),
    pct_gpnmb_pos   = round(mean(gpnmb_pos) * 100, 2),
    mean_gpnmb_expr = round(mean(gpnmb), 4),
    .groups = "drop"
  )

# 3c: Per cluster x diagnosis
table_clusters <- meta_df %>%
  group_by(seurat_clusters, diagnosis) %>%
  summarise(
    n_cells         = n(),
    pct_gpnmb_pos   = round(mean(gpnmb_pos) * 100, 2),
    mean_gpnmb_expr = round(mean(gpnmb), 4),
    .groups = "drop"
  ) %>%
  filter(n_cells >= 10) %>%
  arrange(as.numeric(as.character(seurat_clusters))) %>%
  mutate(
    seurat_clusters = factor(seurat_clusters,
                             levels = sort(unique(as.numeric(as.character(seurat_clusters)))))
  )

write.csv(donor_all,      file.path(OUT_DIR_TABLES, "Table_Cohort_GPNMB_per_Individual.csv"),
          row.names = FALSE)
write.csv(table_clusters, file.path(OUT_DIR_TABLES, "Table_GPNMB_per_Cluster.csv"),
          row.names = FALSE)

# Part 4: Factor levels and palettes
# [DIFF: diagnosis field = 'Diagnosis' in ALS/PD, 'ADdiag2types' in ROSMAP, 'diagnosis' in SEA-AD]
donor_all$diagnosis       <- factor(donor_all$diagnosis,       levels = c("Control", "AD"))
donor_by_region$diagnosis <- factor(donor_by_region$diagnosis, levels = c("Control", "AD"))
table_clusters$diagnosis  <- factor(table_clusters$diagnosis,  levels = c("Control", "AD"))

# [DIFF: disease color differs — ALS #8da0cb, PD #fc8d62, AD #fc8d62]
pal_binary   <- c("Control" = "#66c2a5", "AD" = "#fc8d62")
pal_granular <- c("Not AD"       = "#ffffb2",
                  "Low"          = "#fecc5c",
                  "Intermediate" = "#fd8d3c",
                  "High"         = "#bd0026")

base_theme <- theme_bw(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x     = element_text(angle = 30, hjust = 1))

# Part 5: Stats for overall figure
# [DIFF: ALS/PD use Wilcoxon only; ROSMAP/SEA-AD add Dunn for granular pathology groups]
stat_bin_pct   <- wilcox_test(donor_all, pct_gpnmb_pos   ~ diagnosis) %>% add_significance()
stat_bin_expr  <- wilcox_test(donor_all, mean_gpnmb_expr ~ diagnosis) %>% add_significance()
stat_dunn_pct  <- dunn_test(donor_all, pct_gpnmb_pos   ~ ad_change,
                             p.adjust.method = "BH") %>% add_significance()
stat_dunn_expr <- dunn_test(donor_all, mean_gpnmb_expr ~ ad_change,
                             p.adjust.method = "BH") %>% add_significance()

stat_all <- bind_rows(
  stat_bin_pct   %>% mutate(metric = "pct_gpnmb_pos",   comparison = "binary"),
  stat_bin_expr  %>% mutate(metric = "mean_gpnmb_expr", comparison = "binary"),
  stat_dunn_pct  %>% mutate(metric = "pct_gpnmb_pos",   comparison = "granular"),
  stat_dunn_expr %>% mutate(metric = "mean_gpnmb_expr", comparison = "granular")
)
write.csv(stat_all, file.path(OUT_DIR_FIGS, "Stats_GPNMB_Overall.csv"), row.names = FALSE)

stat_bin_pct   <- stat_bin_pct   %>% add_xy_position(x = "diagnosis")
stat_bin_expr  <- stat_bin_expr  %>% add_xy_position(x = "diagnosis")
stat_dunn_pct  <- stat_dunn_pct  %>% add_xy_position(x = "ad_change")
stat_dunn_expr <- stat_dunn_expr %>% add_xy_position(x = "ad_change")

# Figure 1: Fig_GPNMB_Overall.png
# GPNMB averaged across ALL brain regions per donor — binary + granular + stats
pA <- ggplot(donor_all, aes(x = diagnosis, y = pct_gpnmb_pos, fill = diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  stat_pvalue_manual(stat_bin_pct, label = "p.signif", tip.length = 0.01) +
  scale_fill_manual(values = pal_binary) +
  labs(title = "% GPNMB+ Microglia", subtitle = "AD vs Control",
       x = NULL, y = "% GPNMB-positive cells") +
  base_theme

pB <- ggplot(donor_all, aes(x = diagnosis, y = mean_gpnmb_expr, fill = diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  stat_pvalue_manual(stat_bin_expr, label = "p.signif", tip.length = 0.01) +
  scale_fill_manual(values = pal_binary) +
  labs(title = "Mean GPNMB Expression", subtitle = "AD vs Control",
       x = NULL, y = "Mean GPNMB (log1p)") +
  base_theme

pC <- ggplot(donor_all, aes(x = ad_change, y = pct_gpnmb_pos, fill = ad_change)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  stat_pvalue_manual(stat_dunn_pct, label = "p.adj.signif", tip.length = 0.01,
                     hide.ns = TRUE) +
  scale_fill_manual(values = pal_granular) +
  labs(title = "% GPNMB+ Microglia", subtitle = "Pathology gradient",
       x = "AD neuropathological change", y = "% GPNMB-positive cells") +
  base_theme

pD <- ggplot(donor_all, aes(x = ad_change, y = mean_gpnmb_expr, fill = ad_change)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  stat_pvalue_manual(stat_dunn_expr, label = "p.adj.signif", tip.length = 0.01,
                     hide.ns = TRUE) +
  scale_fill_manual(values = pal_granular) +
  labs(title = "Mean GPNMB Expression", subtitle = "Pathology gradient",
       x = "AD neuropathological change", y = "Mean GPNMB (log1p)") +
  base_theme

ggsave(file.path(OUT_DIR_FIGS, "Fig_GPNMB_Overall.png"),
       (pA | pB) / (pC | pD) +
         plot_annotation(
           title    = "SEA-AD — GPNMB Metrics per Donor (All Brain Regions Averaged)",
           subtitle = "Each dot = one donor | Wilcoxon (binary) | Dunn BH-adjusted (granular) | ns hidden"
         ),
       width = 11, height = 9, dpi = 300)

# Figure 2: Fig_GPNMB_by_Cluster.png
# GPNMB per Seurat cluster — AD vs Control
gpnmb_cluster_id <- as.character(
  table_clusters$seurat_clusters[table_clusters$diagnosis == "AD"][
    which.max(table_clusters$pct_gpnmb_pos[table_clusters$diagnosis == "AD"])
  ]
)

pE <- ggplot(table_clusters, aes(x = seurat_clusters, y = pct_gpnmb_pos, fill = diagnosis)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = pal_binary) +
  annotate("text", x = gpnmb_cluster_id,
           y = max(table_clusters$pct_gpnmb_pos) * 1.05,
           label = "GPNMB-high", size = 3, color = "#D55E00", fontface = "bold") +
  labs(title = "% GPNMB+ Cells per Cluster",
       x = "Cluster", y = "% GPNMB-positive cells", fill = "Diagnosis") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

pF <- ggplot(table_clusters, aes(x = seurat_clusters, y = mean_gpnmb_expr, fill = diagnosis)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = pal_binary) +
  annotate("text", x = gpnmb_cluster_id,
           y = max(table_clusters$mean_gpnmb_expr) * 1.05,
           label = "GPNMB-high", size = 3, color = "#D55E00", fontface = "bold") +
  labs(title = "Mean GPNMB Expression per Cluster",
       x = "Cluster", y = "Mean GPNMB (log1p)", fill = "Diagnosis") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(OUT_DIR_FIGS, "Fig_GPNMB_by_Cluster.png"),
       (pE | pF) +
         plot_annotation(
           title    = "SEA-AD — GPNMB Metrics per Seurat Cluster",
           subtitle = "AD vs Control | All donors | Clusters defined on microglia-only object"
         ),
       width = 14, height = 6, dpi = 300)

# Figure 3: Fig_GPNMB_by_Region.png
# GPNMB per brain region — binary + granular, per-region stats
# Layout: 4 sub-panels (binary pct | binary expr) / (granular pct | granular expr)
#         each sub-panel faceted by brain region (ncol = 5)
# [DIFF: ALS/PD do not have a region figure]

# Keep only regions with >= 3 donors in both Control and AD
region_keep <- donor_by_region %>%
  count(brain_region, diagnosis) %>%
  group_by(brain_region) %>%
  summarise(min_n = min(n), .groups = "drop") %>%
  filter(min_n >= 3) %>%
  pull(brain_region)

dreg <- donor_by_region %>%
  filter(brain_region %in% region_keep) %>%
  mutate(brain_region = factor(brain_region, levels = sort(region_keep)))

# Binary panels
pG <- ggplot(dreg, aes(x = diagnosis, y = pct_gpnmb_pos, fill = diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
                     comparisons = list(c("Control", "AD")), size = 3.5) +
  facet_wrap(~brain_region, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = pal_binary) +
  labs(title = "% GPNMB+ per Region — AD vs Control",
       x = NULL, y = "% GPNMB-positive cells") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))

pH <- ggplot(dreg, aes(x = diagnosis, y = mean_gpnmb_expr, fill = diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
                     comparisons = list(c("Control", "AD")), size = 3.5) +
  facet_wrap(~brain_region, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = pal_binary) +
  labs(title = "Mean GPNMB Expression per Region — AD vs Control",
       x = NULL, y = "Mean GPNMB (log1p)") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))

# Granular panels
pI <- ggplot(dreg, aes(x = ad_change, y = pct_gpnmb_pos, fill = ad_change)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 3,
                     label.y.npc = 0.95) +
  facet_wrap(~brain_region, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = pal_granular) +
  labs(title = "% GPNMB+ per Region — Pathology Gradient",
       x = "AD neuropathological change", y = "% GPNMB-positive cells") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))

pJ <- ggplot(dreg, aes(x = ad_change, y = mean_gpnmb_expr, fill = ad_change)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 3,
                     label.y.npc = 0.95) +
  facet_wrap(~brain_region, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = pal_granular) +
  labs(title = "Mean GPNMB Expression per Region — Pathology Gradient",
       x = "AD neuropathological change", y = "Mean GPNMB (log1p)") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(OUT_DIR_FIGS, "Fig_GPNMB_by_Region.png"),
       (pG | pH) / (pI | pJ) +
         plot_annotation(
           title    = "SEA-AD — GPNMB Metrics per Brain Region",
           subtitle = "Top: AD vs Control (Wilcoxon) | Bottom: Pathology gradient (Kruskal-Wallis)"
         ),
       width = 22, height = 16, dpi = 200)

# Figure 4: Fig_UMAP_GPNMB_pos_ADvsCtrl.png — GPNMB+ cells highlighted
# Figure 5: Fig_UMAP_Features_ADvsCtrl.png  — Feature expression
seu_ctrl <- subset(microglia, subset = diagnosis == "Control")
seu_ad   <- subset(microglia, subset = diagnosis == "AD")

umap_coords <- Embeddings(microglia, "umap")
xlim_shared <- range(umap_coords[, 1])
ylim_shared <- range(umap_coords[, 2])

# Figure 4
seu_ctrl$gpnmb_status <- ifelse(
  GetAssayData(seu_ctrl, layer = "data")["GPNMB", ] > 0, "GPNMB+", "GPNMB-")
seu_ad$gpnmb_status <- ifelse(
  GetAssayData(seu_ad, layer = "data")["GPNMB", ] > 0, "GPNMB+", "GPNMB-")

gpnmb_pal <- c("GPNMB+" = "#B2182B", "GPNMB-" = "grey85")

p4_ctrl <- DimPlot(seu_ctrl, group.by = "gpnmb_status", reduction = "umap",
                   cols = gpnmb_pal, pt.size = 5, order = "GPNMB+",
                   raster = TRUE, raster.dpi = c(2048, 2048)) +
  theme_classic(base_size = 12) + theme(legend.position = "right") +
  labs(title = "Control", color = NULL) +
  xlim(xlim_shared) + ylim(ylim_shared)

p4_ad <- DimPlot(seu_ad, group.by = "gpnmb_status", reduction = "umap",
                 cols = gpnmb_pal, pt.size = 5, order = "GPNMB+",
                 raster = TRUE, raster.dpi = c(2048, 2048)) +
  theme_classic(base_size = 12) + theme(legend.position = "right") +
  labs(title = "AD", color = NULL) +
  xlim(xlim_shared) + ylim(ylim_shared)

ggsave(file.path(OUT_DIR_FIGS, "Fig_UMAP_GPNMB_pos_ADvsCtrl.png"),
       (p4_ctrl | p4_ad) +
         plot_annotation(title    = "SEA-AD Microglia — GPNMB+ Cells",
                         subtitle = "GPNMB-expressing cells (normalized count > 0) highlighted in red"),
       width = 12, height = 5, dpi = 300)

# Figure 5
feat_cols <- c("lightgrey", "#FDCC8A", "#FC8D59", "#E34A33", "#B30000", "#4A0000")

p5_ctrl <- FeaturePlot(seu_ctrl,
                       features   = c("GPNMB", "TREM2", "TMEM119"),
                       reduction  = "umap", ncol = 3, order = TRUE,
                       cols       = feat_cols, max.cutoff = "q95",
                       pt.size    = 5,
                       raster     = TRUE, raster.dpi = c(2048, 2048)) &
  theme_classic(base_size = 11) &
  theme(plot.title = element_text(face = "bold")) &
  xlim(xlim_shared) & ylim(ylim_shared)

p5_ad <- FeaturePlot(seu_ad,
                     features   = c("GPNMB", "TREM2", "TMEM119"),
                     reduction  = "umap", ncol = 3, order = TRUE,
                     cols       = feat_cols, max.cutoff = "q95",
                     pt.size    = 5,
                     raster     = TRUE, raster.dpi = c(2048, 2048)) &
  theme_classic(base_size = 11) &
  theme(plot.title = element_text(face = "bold")) &
  xlim(xlim_shared) & ylim(ylim_shared)

ggsave(file.path(OUT_DIR_FIGS, "Fig_UMAP_Features_ADvsCtrl.png"),
       (p5_ctrl / p5_ad) +
         plot_annotation(
           title    = "SEA-AD Microglia — Feature Expression",
           subtitle = "Top: Control | Bottom: AD | GPNMB · TREM2 · TMEM119 | capped at 95th percentile"
         ),
       width = 14, height = 10, dpi = 300)

rm(microglia, seu_ctrl, seu_ad); gc()

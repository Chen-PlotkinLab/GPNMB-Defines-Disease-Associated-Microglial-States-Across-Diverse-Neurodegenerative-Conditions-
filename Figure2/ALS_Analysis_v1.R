#### Loading ####

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(rstatix)
library(ggpubr)

RDS_PATH       <- "D:/Single Cell/ALS Dataset/ALS_Microglia_v1.rds"
BASE_DIR       <- "D:/Single Cell/human/ALS/fornewpaper"
OUT_DIR_TABLES <- file.path(BASE_DIR, "results/tables")
OUT_DIR_FIGS   <- file.path(BASE_DIR, "results/figures")
if (!dir.exists(OUT_DIR_TABLES)) dir.create(OUT_DIR_TABLES, recursive = TRUE)
if (!dir.exists(OUT_DIR_FIGS))   dir.create(OUT_DIR_FIGS,   recursive = TRUE)

#### ANALYSIS ####
# Part 1: Load object
microglia <- readRDS(RDS_PATH)
microglia <- JoinLayers(microglia)

# Part 2: Cell-level GPNMB metrics
gpnmb_vec <- GetAssayData(microglia, layer = "data")["GPNMB", ]
meta_df   <- microglia@meta.data
meta_df$gpnmb     <- gpnmb_vec[rownames(meta_df)]
meta_df$gpnmb_pos <- meta_df$gpnmb > 0

# Part 3: Donor-level summaries

# 3a: Overall — per donor
donor_all <- meta_df %>%
  group_by(ID, Diagnosis) %>%
  summarise(
    n_cells         = n(),
    pct_gpnmb_pos   = round(mean(gpnmb_pos) * 100, 2),
    mean_gpnmb_expr = round(mean(gpnmb), 4),
    .groups = "drop"
  )

# 3b: Per cluster x diagnosis
table_clusters <- meta_df %>%
  group_by(seurat_clusters, Diagnosis) %>%
  summarise(
    n_cells         = n(),
    pct_gpnmb_pos   = round(mean(gpnmb_pos) * 100, 2),
    mean_gpnmb_expr = round(mean(gpnmb), 4),
    .groups = "drop"
  ) %>%
  filter(n_cells >= 10) %>%
  arrange(as.numeric(as.character(seurat_clusters))) %>%
  mutate(seurat_clusters = factor(seurat_clusters,
                                  levels = sort(unique(as.numeric(as.character(seurat_clusters))))))

write.csv(donor_all,      file.path(OUT_DIR_TABLES, "Table_Cohort_GPNMB_per_Individual.csv"),
          row.names = FALSE)
write.csv(table_clusters, file.path(OUT_DIR_TABLES, "Table_GPNMB_per_Cluster.csv"),
          row.names = FALSE)

# Part 4: Factor levels and palettes
donor_all$Diagnosis      <- factor(donor_all$Diagnosis,      levels = c("NC", "ALS"))
table_clusters$Diagnosis <- factor(table_clusters$Diagnosis, levels = c("NC", "ALS"))

pal_binary <- c("NC" = "#66c2a5", "ALS" = "#8da0cb")

base_theme <- theme_bw(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x     = element_text(angle = 30, hjust = 1))

# Part 5: Stats — overall binary
stat_bin_pct  <- wilcox_test(donor_all, pct_gpnmb_pos   ~ Diagnosis) %>% add_significance()
stat_bin_expr <- wilcox_test(donor_all, mean_gpnmb_expr ~ Diagnosis) %>% add_significance()

stat_all <- bind_rows(
  stat_bin_pct  %>% mutate(metric = "pct_gpnmb_pos"),
  stat_bin_expr %>% mutate(metric = "mean_gpnmb_expr")
)
write.csv(stat_all, file.path(OUT_DIR_FIGS, "Stats_GPNMB_Overall.csv"), row.names = FALSE)

stat_bin_pct  <- stat_bin_pct  %>% add_xy_position(x = "Diagnosis")
stat_bin_expr <- stat_bin_expr %>% add_xy_position(x = "Diagnosis")

#### FIGURES ####
# Figure 1: Fig_GPNMB_Overall.png — per donor, NC vs ALS
pA <- ggplot(donor_all, aes(x = Diagnosis, y = pct_gpnmb_pos, fill = Diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  stat_pvalue_manual(stat_bin_pct, label = "p.signif", tip.length = 0.01) +
  scale_fill_manual(values = pal_binary) +
  labs(title = "% GPNMB+ Microglia", subtitle = "ALS vs NC",
       x = NULL, y = "% GPNMB-positive cells") +
  base_theme

pB <- ggplot(donor_all, aes(x = Diagnosis, y = mean_gpnmb_expr, fill = Diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  stat_pvalue_manual(stat_bin_expr, label = "p.signif", tip.length = 0.01) +
  scale_fill_manual(values = pal_binary) +
  labs(title = "Mean GPNMB Expression", subtitle = "ALS vs NC",
       x = NULL, y = "Mean GPNMB (log1p)") +
  base_theme

ggsave(file.path(OUT_DIR_FIGS, "Fig_GPNMB_Overall.png"),
       (pA | pB) +
         plot_annotation(
           title    = "ALS — GPNMB Metrics per Donor",
           subtitle = "Each dot = one donor | Wilcoxon test"
         ),
       width = 8, height = 5, dpi = 300)

# Figure 2: Fig_GPNMB_by_Cluster.png — per Seurat cluster, NC vs ALS
gpnmb_cluster_id <- as.character(
  table_clusters$seurat_clusters[table_clusters$Diagnosis == "ALS"][
    which.max(table_clusters$pct_gpnmb_pos[table_clusters$Diagnosis == "ALS"])
  ]
)

pC <- ggplot(table_clusters, aes(x = seurat_clusters, y = pct_gpnmb_pos, fill = Diagnosis)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = pal_binary) +
  annotate("text", x = gpnmb_cluster_id,
           y = max(table_clusters$pct_gpnmb_pos) * 1.05,
           label = "GPNMB-high", size = 3, color = "#D55E00", fontface = "bold") +
  labs(title = "% GPNMB+ Cells per Cluster",
       x = "Cluster", y = "% GPNMB-positive cells", fill = "Diagnosis") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

pD <- ggplot(table_clusters, aes(x = seurat_clusters, y = mean_gpnmb_expr, fill = Diagnosis)) +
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
       (pC | pD) +
         plot_annotation(
           title    = "ALS — GPNMB Metrics per Seurat Cluster",
           subtitle = "NC vs ALS | All donors | Clusters defined on microglia-only object"
         ),
       width = 14, height = 6, dpi = 300)

# Figure 3: Fig_UMAP_GPNMB_pos_ALSvsNC.png — GPNMB+ cells highlighted
# Figure 4: Fig_UMAP_Features_ALSvsNC.png  — Feature expression
seu_nc  <- subset(microglia, subset = Diagnosis == "NC")
seu_als <- subset(microglia, subset = Diagnosis == "ALS")

umap_coords <- Embeddings(microglia, "umap")
xlim_shared <- range(umap_coords[, 1])
ylim_shared <- range(umap_coords[, 2])

# Figure 3
seu_nc$gpnmb_status  <- ifelse(
  GetAssayData(seu_nc,  layer = "data")["GPNMB", ] > 0, "GPNMB+", "GPNMB-")
seu_als$gpnmb_status <- ifelse(
  GetAssayData(seu_als, layer = "data")["GPNMB", ] > 0, "GPNMB+", "GPNMB-")

gpnmb_pal <- c("GPNMB+" = "#B2182B", "GPNMB-" = "grey85")

p3_nc <- DimPlot(seu_nc, group.by = "gpnmb_status", reduction = "umap",
                 cols = gpnmb_pal, pt.size = 5, order = "GPNMB+",
                 raster = TRUE, raster.dpi = c(2048, 2048)) +
  theme_classic(base_size = 12) + theme(legend.position = "right") +
  labs(title = "NC", color = NULL) +
  xlim(xlim_shared) + ylim(ylim_shared)

p3_als <- DimPlot(seu_als, group.by = "gpnmb_status", reduction = "umap",
                  cols = gpnmb_pal, pt.size = 5, order = "GPNMB+",
                  raster = TRUE, raster.dpi = c(2048, 2048)) +
  theme_classic(base_size = 12) + theme(legend.position = "right") +
  labs(title = "ALS", color = NULL) +
  xlim(xlim_shared) + ylim(ylim_shared)

ggsave(file.path(OUT_DIR_FIGS, "Fig_UMAP_GPNMB_pos_ALSvsNC.png"),
       (p3_nc | p3_als) +
         plot_annotation(title    = "ALS Microglia — GPNMB+ Cells",
                         subtitle = "GPNMB-expressing cells (normalized count > 0) highlighted in red"),
       width = 12, height = 5, dpi = 300)

# Figure 4
feat_cols <- c("lightgrey", "#FDCC8A", "#FC8D59", "#E34A33", "#B30000", "#4A0000")

p4_nc <- FeaturePlot(seu_nc,
                     features   = c("GPNMB", "TREM2", "TMEM119"),
                     reduction  = "umap", ncol = 3, order = TRUE,
                     cols       = feat_cols, max.cutoff = "q95",
                     pt.size    = 5,
                     raster     = TRUE, raster.dpi = c(2048, 2048)) &
  theme_classic(base_size = 11) &
  theme(plot.title = element_text(face = "bold")) &
  xlim(xlim_shared) & ylim(ylim_shared)

p4_als <- FeaturePlot(seu_als,
                      features   = c("GPNMB", "TREM2", "TMEM119"),
                      reduction  = "umap", ncol = 3, order = TRUE,
                      cols       = feat_cols, max.cutoff = "q95",
                      pt.size    = 5,
                      raster     = TRUE, raster.dpi = c(2048, 2048)) &
  theme_classic(base_size = 11) &
  theme(plot.title = element_text(face = "bold")) &
  xlim(xlim_shared) & ylim(ylim_shared)

ggsave(file.path(OUT_DIR_FIGS, "Fig_UMAP_Features_ALSvsNC.png"),
       (p4_nc / p4_als) +
         plot_annotation(
           title    = "ALS Microglia — Feature Expression",
           subtitle = "Top: NC | Bottom: ALS | GPNMB · TREM2 · TMEM119 | capped at 95th percentile"
         ),
       width = 14, height = 10, dpi = 300)

rm(microglia, seu_nc, seu_als); gc()

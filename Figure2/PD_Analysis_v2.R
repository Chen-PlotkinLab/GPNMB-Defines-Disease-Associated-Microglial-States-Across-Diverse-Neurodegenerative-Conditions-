library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(rstatix)

# ggpubr::stat_pvalue_manual() is incompatible with this machine's ggplot2 (4.0.2)
# and errors ("object 'Diagnosis' not found") -- draw the same bracket + p.signif
# label manually instead of via ggpubr.
add_sig_bracket <- function(p, stat_row, tip_length = 0.01) {
  y_col <- as.character(p$mapping$y)[2]
  yr    <- diff(range(p$data[[y_col]], na.rm = TRUE))
  tip   <- tip_length * yr
  y     <- stat_row$y.position
  x1    <- stat_row$xmin
  x2    <- stat_row$xmax
  p +
    annotate("segment", x = x1, xend = x1, y = y - tip, yend = y) +
    annotate("segment", x = x2, xend = x2, y = y - tip, yend = y) +
    annotate("segment", x = x1, xend = x2, y = y, yend = y) +
    annotate("text", x = (x1 + x2) / 2, y = y, label = stat_row$p.signif, vjust = -0.3)
}

# v2: switched to the re-harmonized PD object (PD_Microglia_updatedHarmony_v3.rds).
# NOTE: this is NOT the same object used in PD_Volcano_v2.R
# (Patients_PDDatasets_Microglia_updatedHarmony_v3.rds) -- that one is PD-only
# (no NC), built from a broader multi-study integration, and can't support the
# NC-vs-PD comparisons this script makes. This object keeps matched NC controls.
RDS_PATH       <- "/Users/marcccor/Library/CloudStorage/Box-Box/Shared stuff CKP MCC/other figures/datasets/active/rds/PD/PD_Microglia_updatedHarmony_v3.rds"
BASE_DIR       <- "/Users/marcccor/Library/CloudStorage/Box-Box/Shared stuff CKP MCC/other figures/datasets/active/figures/PD/harmonized_new/UMAP_Basics"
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
# [DIFF: diagnosis field = 'Diagnosis' in ALS/PD, 'ADdiag2types' in ROSMAP, 'diagnosis' in SEA-AD]
donor_all$Diagnosis      <- factor(donor_all$Diagnosis,      levels = c("NC", "PD"))
table_clusters$Diagnosis <- factor(table_clusters$Diagnosis, levels = c("NC", "PD"))

# [DIFF: disease color differs — ALS #8da0cb, PD #fc8d62, AD #fc8d62]
pal_binary <- c("NC" = "#66c2a5", "PD" = "#fc8d62")

base_theme <- theme_bw(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x     = element_text(angle = 30, hjust = 1))

# Part 5: Stats — overall binary
# [DIFF: ALS/PD use Wilcoxon only; ROSMAP/SEA-AD add Dunn for granular pathology groups]
stat_bin_pct  <- wilcox_test(donor_all, pct_gpnmb_pos   ~ Diagnosis) %>% add_significance()
stat_bin_expr <- wilcox_test(donor_all, mean_gpnmb_expr ~ Diagnosis) %>% add_significance()

stat_all <- bind_rows(
  stat_bin_pct  %>% mutate(metric = "pct_gpnmb_pos"),
  stat_bin_expr %>% mutate(metric = "mean_gpnmb_expr")
)
write.csv(stat_all, file.path(OUT_DIR_FIGS, "Stats_GPNMB_Overall.csv"), row.names = FALSE)

stat_bin_pct  <- stat_bin_pct  %>% add_xy_position(x = "Diagnosis")
stat_bin_expr <- stat_bin_expr %>% add_xy_position(x = "Diagnosis")

# Figure 1: Fig_GPNMB_Overall.png — per donor, NC vs PD
pA <- ggplot(donor_all, aes(x = Diagnosis, y = pct_gpnmb_pos, fill = Diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  scale_fill_manual(values = pal_binary) +
  labs(title = "% GPNMB+ Microglia", subtitle = "PD vs NC",
       x = NULL, y = "% GPNMB-positive cells") +
  base_theme
pA <- add_sig_bracket(pA, stat_bin_pct)

pB <- ggplot(donor_all, aes(x = Diagnosis, y = mean_gpnmb_expr, fill = Diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  scale_fill_manual(values = pal_binary) +
  labs(title = "Mean GPNMB Expression", subtitle = "PD vs NC",
       x = NULL, y = "Mean GPNMB (log1p)") +
  base_theme
pB <- add_sig_bracket(pB, stat_bin_expr)

ggsave(file.path(OUT_DIR_FIGS, "Fig_GPNMB_Overall.png"),
       (pA | pB) +
         plot_annotation(
           title    = "PD - GPNMB Metrics per Donor", # ASCII hyphen: this machine's R devices drop U+2014 em-dash
           subtitle = "Each dot = one donor | Wilcoxon test"
         ),
       width = 8, height = 5, dpi = 300)

# Figure 2: Fig_GPNMB_by_Cluster.png — per Seurat cluster, NC vs PD
gpnmb_cluster_id <- as.character(
  table_clusters$seurat_clusters[table_clusters$Diagnosis == "PD"][
    which.max(table_clusters$pct_gpnmb_pos[table_clusters$Diagnosis == "PD"])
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
           title    = "PD - GPNMB Metrics per Seurat Cluster",
           subtitle = "NC vs PD | All donors | Clusters defined on microglia-only object"
         ),
       width = 14, height = 6, dpi = 300)

# Figure 3: Fig_UMAP_GPNMB_pos_PDvsNC.png — GPNMB+ cells highlighted
# Figure 4: Fig_UMAP_Features_PDvsNC.png  — Feature expression
# [DIFF: ALS/PD do not have a region figure]
seu_nc <- subset(microglia, subset = Diagnosis == "NC")
seu_pd <- subset(microglia, subset = Diagnosis == "PD")

umap_coords <- Embeddings(microglia, "umap")
xlim_shared <- range(umap_coords[, 1])
ylim_shared <- range(umap_coords[, 2])

# Figure 3
seu_nc$gpnmb_status <- ifelse(
  GetAssayData(seu_nc, layer = "data")["GPNMB", ] > 0, "GPNMB+", "GPNMB-")
seu_pd$gpnmb_status <- ifelse(
  GetAssayData(seu_pd, layer = "data")["GPNMB", ] > 0, "GPNMB+", "GPNMB-")

gpnmb_pal <- c("GPNMB+" = "#B2182B", "GPNMB-" = "grey85")

p3_nc <- DimPlot(seu_nc, group.by = "gpnmb_status", reduction = "umap",
                 cols = gpnmb_pal, pt.size = 5, order = "GPNMB+",
                 raster = TRUE, raster.dpi = c(2048, 2048)) +
  theme_classic(base_size = 12) + theme(legend.position = "right") +
  labs(title = "NC", color = NULL) +
  xlim(xlim_shared) + ylim(ylim_shared)

p3_pd <- DimPlot(seu_pd, group.by = "gpnmb_status", reduction = "umap",
                 cols = gpnmb_pal, pt.size = 5, order = "GPNMB+",
                 raster = TRUE, raster.dpi = c(2048, 2048)) +
  theme_classic(base_size = 12) + theme(legend.position = "right") +
  labs(title = "PD", color = NULL) +
  xlim(xlim_shared) + ylim(ylim_shared)

p3_combined <- (p3_nc | p3_pd) +
  plot_annotation(title    = "PD Microglia - GPNMB+ Cells",
                  subtitle = "GPNMB-expressing cells (normalized count > 0) highlighted in red")

ggsave(file.path(OUT_DIR_FIGS, "Fig_UMAP_GPNMB_pos_PDvsNC.png"),
       p3_combined, width = 12, height = 5, dpi = 300)

# Vector PDF for Illustrator (points are rasterized per DimPlot's raster=TRUE,
# but text/legend/axes stay editable vector -- base "pdf" device, no cairo/X11 here)
ggsave(file.path(OUT_DIR_FIGS, "Fig_UMAP_GPNMB_pos_PDvsNC.pdf"),
       p3_combined, width = 12, height = 5, device = "pdf")

# Figure 4
feat_cols <- c("lightgrey", "#FDCC8A", "#FC8D59", "#E34A33", "#B30000", "#4A0000")

# patchwork's `&` broadcast operator errors on this machine's patchwork/ggplot2
# combo ("Can't find method for generic `&`"). Apply the theme to each subplot
# individually (combine = FALSE) and reassemble with wrap_plots() instead.
apply_feat_theme <- function(p_list) {
  lapply(p_list, function(p) {
    p + theme_classic(base_size = 11) +
      theme(plot.title = element_text(face = "bold")) +
      xlim(xlim_shared) + ylim(ylim_shared)
  })
}

p4_nc_list <- FeaturePlot(seu_nc,
                     features   = c("GPNMB", "TREM2", "TMEM119"),
                     reduction  = "umap", ncol = 3, order = TRUE,
                     cols       = feat_cols, max.cutoff = "q95",
                     pt.size    = 5,
                     raster     = TRUE, raster.dpi = c(2048, 2048),
                     combine    = FALSE)
p4_nc <- patchwork::wrap_plots(apply_feat_theme(p4_nc_list), ncol = 3)

p4_pd_list <- FeaturePlot(seu_pd,
                     features   = c("GPNMB", "TREM2", "TMEM119"),
                     reduction  = "umap", ncol = 3, order = TRUE,
                     cols       = feat_cols, max.cutoff = "q95",
                     pt.size    = 5,
                     raster     = TRUE, raster.dpi = c(2048, 2048),
                     combine    = FALSE)
p4_pd <- patchwork::wrap_plots(apply_feat_theme(p4_pd_list), ncol = 3)

ggsave(file.path(OUT_DIR_FIGS, "Fig_UMAP_Features_PDvsNC.png"),
       (p4_nc / p4_pd) +
         plot_annotation(
           title    = "PD Microglia - Feature Expression",
           subtitle = "Top: NC | Bottom: PD | GPNMB · TREM2 · TMEM119 | capped at 95th percentile"
         ),
       width = 14, height = 10, dpi = 300)

rm(microglia, seu_nc, seu_pd); gc()

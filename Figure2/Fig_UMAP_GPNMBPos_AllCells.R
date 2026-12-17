# Three-row PD / AD / ALS UMAP stack: GPNMB+ cells (normalized count > 0) in the
# disease colour, everything else grey, clusters labelled, NC + disease combined.
# Replaces figures/Combined/Fig_UMAP_GPNMBpos_AllMicroglia_PD_AD_ALS_stacked.pdf,
# whose PD row is the old harmonization (21 clusters, GPNMB-high = 8). PD here is
# the re-harmonized object: 15 clusters, GPNMB-high = 6. AD/ALS are unchanged.
# Colours, fonts and the 360 x 336 pt panel size are taken from that original PDF.
# SEA-AD is 6.7 GB, so objects are built one at a time and dropped in between.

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
OUT_DIR <- file.path(BOX_ROOT, "combined/Supplements to figure 2/UMAP_GPNMBPos_AllCells")

MIN_CELLS <- 10          # clusters below this are unlabelled and dropped from the table
GRAY_NEG  <- "grey85"
FONT      <- "Arial"

# Local copy if present, else Box. Only ALS has a local copy: the updated-harmony
# PD object and SEA-AD live on Box only (SEA-AD's old F: location is gone).
first_existing <- function(...) { p <- c(...); p[file.exists(p)][1] }

DATASETS <- list(
  list(name = "PD",  colour = "#D55E00", diag_field = "Diagnosis", ctrl = "NC",
       rds = file.path(BOX_ROOT, "rds/PD/PD_Microglia_updatedHarmony_v3.rds")),
  list(name = "AD",  colour = "#008B8B", diag_field = "diagnosis", ctrl = "Control",
       rds = file.path(BOX_ROOT, "rds/AD/SEA-AD_Microglia_v2.rds")),
  list(name = "ALS", colour = "#762A83", diag_field = "Diagnosis", ctrl = "NC",
       rds = first_existing("D:/Single Cell/ALS Dataset/ALS_Microglia_v1.rds",
                            file.path(BOX_ROOT, "rds/ALS/ALS_Microglia_v1.rds")))
)

build_panel <- function(ds) {
  obj <- readRDS(ds$rds)
  if (length(Layers(obj, search = "data")) > 1) obj <- JoinLayers(obj)

  gpnmb <- GetAssayData(obj, layer = "data")["GPNMB", ]
  obj$gpnmb_status <- factor(ifelse(gpnmb > 0, "GPNMB+", "GPNMB-"),
                             levels = c("GPNMB-", "GPNMB+"))

  diag_vec <- as.character(obj@meta.data[[ds$diag_field]])
  diag_vec[diag_vec == ds$ctrl] <- "NC"        # AD codes its controls "Control"
  clust <- as.character(obj$seurat_clusters)

  tab <- data.frame(cluster = clust, diagnosis = diag_vec, pos = gpnmb > 0) %>%
    group_by(cluster, diagnosis) %>%
    summarise(n_cells = n(), pct_gpnmb_pos = mean(pos) * 100, .groups = "drop") %>%
    filter(n_cells >= MIN_CELLS) %>%
    mutate(dataset = ds$name) %>%
    arrange(as.numeric(cluster), diagnosis) %>%
    select(dataset, cluster, diagnosis, n_cells, pct_gpnmb_pos)

  umap <- setNames(as.data.frame(Embeddings(obj, "umap"))[, 1:2], c("x", "y"))
  umap$cluster <- clust
  # Median centroid so a label is not dragged off its cloud by stray cells.
  cent <- umap %>%
    filter(cluster %in% names(which(table(clust) >= MIN_CELLS))) %>%
    group_by(cluster) %>%
    summarise(x = median(x), y = median(y), .groups = "drop")

  p <- DimPlot(obj, group.by = "gpnmb_status", reduction = "umap",
               cols = c("GPNMB-" = GRAY_NEG, "GPNMB+" = ds$colour),
               pt.size = 5, order = "GPNMB+",
               raster = TRUE, raster.dpi = c(2048, 2048)) +
    geom_text_repel(data = cent, aes(x, y, label = cluster), inherit.aes = FALSE,
                    colour = "black", family = FONT, fontface = "bold", size = 3.2,
                    box.padding = 0.15, point.padding = 0, min.segment.length = 0.2,
                    segment.colour = "grey40", segment.size = 0.3,
                    max.overlaps = Inf, seed = 1) +
    theme_classic(base_size = 12, base_family = FONT) +
    theme(legend.position = "right",
          plot.title = element_text(face = "bold", colour = ds$colour, size = 14.4)) +
    labs(title = ds$name, color = NULL)

  rm(obj, gpnmb, umap, clust, diag_vec); gc()
  list(name = ds$name, panel = p, tab = tab)
}

# Do NOT try to cache these panels with saveRDS: a ggplot drags its build
# environment along, and serializing the three of them ran past 7.5 GB and was
# still growing before it was killed. Rebuilding from the objects is cheaper.
built <- lapply(DATASETS, build_panel)

write.csv(bind_rows(lapply(built, `[[`, "tab")),
          file.path(OUT_DIR, "UMAP_GPNMBPos_AllCells_source_data.csv"), row.names = FALSE)

# AD has a thin scatter of stray cells out at umap_1 ~ 13 that stretches its
# axis and leaves a wide empty gap; clip the view (cluster 9 ends near 7.3).
XMAX <- c(PD = NA, AD = 7.5, ALS = NA)

panels <- lapply(built, function(b) {
  xm <- XMAX[[b$name]]
  if (is.na(xm)) b$panel else b$panel + coord_cartesian(xlim = c(NA, xm))
})

p_stack <- wrap_plots(panels, ncol = 1)
ggsave(file.path(OUT_DIR, "Fig_UMAP_GPNMBPos_AllCells.pdf"), p_stack,
       width = 5, height = 14, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig_UMAP_GPNMBPos_AllCells.png"), p_stack,
       width = 5, height = 14, dpi = 400)

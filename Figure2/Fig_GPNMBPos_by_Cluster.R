# Three-row PD / AD / ALS bar stack: % GPNMB+ cells per cluster, NC vs disease.
# Replaces figures/Combined/Fig_GPNMB_by_Cluster_PD_AD_ALS_stacked.pdf, whose PD
# row is the old harmonization (21 clusters, GPNMB-high = 8).
# Reads the CSV written by Fig_UMAP_GPNMBPos_AllCells.R, so it needs no Seurat
# objects and runs in seconds. Re-run that script first if the numbers change.
# Type sizes, colours and the 330 x 170 pt panel size come from the original PDF.

library(dplyr)
library(ggplot2)
library(patchwork)

OUT_DIR <- dirname(normalizePath(sub("^--file=", "",
             grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))

FONT    <- "Arial"
NC_GRAY <- "#B3B3B3"

DATASETS <- list(
  list(name = "PD",  colour = "#D55E00", high = "6"),
  list(name = "AD",  colour = "#008B8B", high = "5"),
  list(name = "ALS", colour = "#762A83", high = c("1", "4", "5"))   # Volcano Part D
)

dat <- read.csv(file.path(OUT_DIR, "UMAP_GPNMBPos_AllCells_source_data.csv"),
                colClasses = c(cluster = "character"))

build_panel <- function(ds) {
  d <- dat %>%
    filter(dataset == ds$name) %>%
    mutate(diagnosis = factor(diagnosis, levels = c("NC", ds$name)))
  lv <- sort(unique(as.numeric(d$cluster)))
  d$cluster <- factor(d$cluster, levels = as.character(lv))

  is_high <- as.character(lv) %in% ds$high

  ggplot(d, aes(cluster, pct_gpnmb_pos, fill = diagnosis)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    scale_fill_manual(values = setNames(c(NC_GRAY, ds$colour), c("NC", ds$name))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = "Cluster", y = "% GPNMB+ cells", fill = NULL, title = ds$name) +
    theme_classic(base_family = FONT) +
    theme(plot.title  = element_text(face = "bold", colour = ds$colour, size = 9),
          axis.title  = element_text(size = 7),
          axis.text.y = element_text(size = 6.5),
          axis.text.x = element_text(size = 6.5,
                                     colour = ifelse(is_high, ds$colour, "black"),
                                     face   = ifelse(is_high, "bold", "plain")),
          legend.text = element_text(size = 6),
          legend.key.size = unit(6, "pt"),
          legend.direction = "horizontal",
          legend.background = element_blank(),
          legend.position = "inside",
          legend.position.inside = c(0.88, 1.02))
}

p_stack <- wrap_plots(lapply(DATASETS, build_panel), ncol = 1)

ggsave(file.path(OUT_DIR, "Fig_GPNMBPos_by_Cluster.pdf"), p_stack,
       width = 4.583, height = 7.083, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig_GPNMBPos_by_Cluster.png"), p_stack,
       width = 4.583, height = 7.083, dpi = 400)

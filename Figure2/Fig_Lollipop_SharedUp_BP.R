library(readr)
library(dplyr)
library(forcats)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)

B      <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/figures/"
OUTDIR <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/pathway enrichment"
FDR     <- 0.05
LFC_CUT <- 0.5
FONT    <- "Arial"
W       <- 5.0
H       <- 2.7
FACET   <- TRUE

ALS <- read_csv(paste0(B,"ALS/DGE_GPNMB_high_Combined_vs_Rest_ALS.csv"), show_col_types = FALSE)
PD  <- read_csv(paste0(B,"PD/harmonized_new/Volcano/results/tables/DGE_Cluster6_vs_Rest_PD.csv"), show_col_types = FALSE)
AD  <- read_csv(paste0(B,"AD/DGE_Cluster5_vs_Rest_AD.csv"), show_col_types = FALSE)

cg <- Reduce(intersect, list(ALS$gene, AD$gene, PD$gene))
mr <- "^MT-|^MTRNR|^RPS|^RPL|^MRPS|^MRPL"
f  <- function(x) x[x$gene %in% cg & !grepl(mr, x$gene), ]
ALS <- f(ALS); AD <- f(AD); PD <- f(PD)

up     <- function(x) x$gene[x$p_val_adj < FDR & x$avg_log2FC > LFC_CUT]
shared <- Reduce(intersect, list(up(ALS), up(AD), up(PD)))
uni <- unique(bitr(ALS$gene, "SYMBOL", "ENTREZID", org.Hs.eg.db)$ENTREZID)
g   <- unique(bitr(shared,   "SYMBOL", "ENTREZID", org.Hs.eg.db)$ENTREZID)

ego  <- enrichGO(g, universe = uni, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                 pAdjustMethod = "BH", pvalueCutoff = FDR, qvalueCutoff = FDR, readable = TRUE)
simp <- clusterProfiler::simplify(ego, cutoff = 0.5, by = "p.adjust", select_fun = min)
r    <- as.data.frame(simp)
cat("shared-up genes:", length(shared), "| simplified BP terms:", nrow(r), "\n")

theme_of <- function(d) case_when(
  grepl("lipid|cholesterol|lipoprotein|ceramide|sterol|foam cell|hydroxy compound|nutrient storage", d, TRUE) ~ "Lipid handling",
  grepl("locomotion|migration|motility|chemotax|taxis", d, TRUE)                                              ~ "Migration",
  grepl("import into cell|endocytosis|transport", d, TRUE)                                                    ~ "Uptake & transport",
  TRUE                                                                                                        ~ "Other")
PAL <- c("Lipid handling"     = "#D1495B",
         "Migration"          = "#1D7874",
         "Uptake & transport" = "#E3901E",
         "Other"              = "#8C8C8C")

d <- r |>
  mutate(theme = factor(theme_of(Description), levels = names(PAL)),
         nlp   = -log10(p.adjust),
         Description = fct_reorder(Description, nlp))

p <- ggplot(d, aes(nlp, Description, colour = theme)) +
  geom_segment(aes(x = 0, xend = nlp, yend = Description), linewidth = .4) +
  geom_point(aes(size = Count)) +
  geom_vline(xintercept = -log10(FDR), linetype = "dashed", colour = "grey55", linewidth = .3) +
  scale_colour_manual(values = PAL, guide = "none") +
  scale_size_continuous(range = c(1.1, 3.6), breaks = c(5, 10, 20)) +
  scale_x_continuous(expand = expansion(mult = c(0, .06))) +
  labs(x = expression(-log[10]~"adj. P"), y = NULL, size = "genes") +
  theme_classic(base_size = 7, base_family = FONT) +
  theme(
    text             = element_text(family = FONT),
    axis.text.y      = element_text(size = 6.2),
    axis.text.x      = element_text(size = 6),
    axis.title.x     = element_text(size = 6.5),
    axis.line        = element_line(linewidth = .25),
    axis.ticks       = element_line(linewidth = .25),
    panel.grid.major.y = element_line(colour = "grey93", linewidth = .25),
    legend.position  = "bottom",
    legend.key.height = unit(7, "pt"),
    legend.text      = element_text(size = 5.8),
    legend.title     = element_text(size = 6.2),
    legend.margin    = margin(t = -4),
    plot.margin      = margin(2, 4, 1, 1)
  )

if (FACET) {
  p <- p + facet_grid(theme ~ ., scales = "free_y", space = "free_y", switch = "y") +
    theme(strip.placement   = "outside",
          strip.background  = element_blank(),
          strip.text.y.left = element_text(angle = 0, face = "bold", size = 6.2, hjust = 0),
          panel.spacing.y   = unit(3, "pt"))
}

ggsave(file.path(OUTDIR, "Fig_Lollipop_SharedUp_BP.pdf"), p,
       width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUTDIR, "Fig_Lollipop_SharedUp_BP.png"), p,
       width = W, height = H, units = "in", dpi = 600, bg = "white", device = ragg::agg_png)
write_csv(d |> dplyr::select(ID, Description, theme, GeneRatio, p.adjust, Count, geneID),
          file.path(OUTDIR, "Lollipop_SharedUp_BP_source_data.csv"))
cat("written to:", OUTDIR, "\n")

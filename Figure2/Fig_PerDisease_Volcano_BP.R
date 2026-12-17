library(readr)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(forcats)
library(patchwork)

B      <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/figures/"
GO     <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/pathway enrichment/"
OUTDIR <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/per disease volcano and BP"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

FDR <- 0.05; LFC_CUT <- 0.5; Y_CAP <- 300
FONT <- "Arial"; NS <- "#D9D9D9"
N_TERM <- 8; N_LAB <- 10
W <- 9.5; H <- 6.0

# genes shown in Fig_PanelDAM_Modules, labelled in every volcano.
# the Homeostatic (P2RY12, CX3CR1, TMEM119) and DAM signature (CLEC7A, TREM2,
# ITGAX, SPP1, TYROBP, APOE) blocks are omitted here: none reach significance,
# so they crowd the centre of every panel without adding information.
PANEL_GENES <- c("GPNMB",
                 "FCGR2B","FGR","MSR1","CD300LF",
                 "LGALS3","CD9","VIM",
                 "ABCA1","LPL","PPARG","PLA2G7",
                 "EPHB1","TNFAIP2","FPR3","CXCR4")

COL <- c(PD = "#F89F7C", AD = "#028C8C", ALS = "#8151A1")
DIS <- c("PD","AD","ALS")

FILES <- c(PD  = paste0(B, "PD/harmonized_new/Volcano/results/tables/DGE_Cluster6_vs_Rest_PD.csv"),
           AD  = paste0(B, "AD/DGE_Cluster5_vs_Rest_AD.csv"),
           ALS = paste0(B, "ALS/DGE_GPNMB_high_Combined_vs_Rest_ALS.csv"))
GOF   <- c(PD  = paste0(GO, "PD_upregulated_BP_GO_results.csv"),
           AD  = paste0(GO, "AD_upregulated_BP_GO_results.csv"),
           ALS = paste0(GO, "ALS_upregulated_BP_GO_results.csv"))

raw <- lapply(FILES, read_csv, show_col_types = FALSE)
cg  <- Reduce(intersect, lapply(raw, function(x) x$gene))
mr  <- "^MT-|^MTRNR|^RPS|^RPL|^MRPS|^MRPL"
d   <- lapply(raw, function(x) x[x$gene %in% cg & !grepl(mr, x$gene), ])

xr <- max(sapply(d, function(x) max(abs(x$avg_log2FC), na.rm = TRUE))) * 1.05
yr <- max(sapply(d, function(x) max(pmin(-log10(pmax(x$p_val_adj, 1e-300)), Y_CAP), na.rm = TRUE)))

volcano <- function(k) {
  x <- d[[k]] |>
    mutate(nlp = pmin(-log10(pmax(p_val_adj, 1e-300)), Y_CAP),
           sig = p_val_adj < FDR & abs(avg_log2FC) > LFC_CUT)
  top <- x |> filter(sig, avg_log2FC > 0) |> slice_max(avg_log2FC, n = N_LAB) |> pull(gene)
  lab <- x |> filter(gene %in% union(top, PANEL_GENES))
  ggplot(x, aes(avg_log2FC, nlp)) +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed",
               colour = "grey65", linewidth = .25) +
    geom_hline(yintercept = -log10(FDR), linetype = "dashed",
               colour = "grey65", linewidth = .25) +
    geom_point(data = ~ filter(.x, !sig), colour = NS, size = .35, alpha = .55) +
    geom_point(data = ~ filter(.x,  sig), colour = COL[[k]], size = .7, alpha = .85) +
    geom_text_repel(data = lab, aes(label = gene), family = FONT, size = 2.15,
                    segment.size = .2, segment.colour = "grey45",
                    bg.color = "white", bg.r = .12,
                    box.padding = .3, point.padding = .12,
                    min.segment.length = 0, force = 3, force_pull = .6,
                    max.overlaps = Inf, max.iter = 30000, seed = 42) +
    scale_x_continuous(limits = c(-xr, xr)) +
    scale_y_continuous(limits = c(0, yr * 1.08), expand = expansion(mult = c(.02, .04))) +
    labs(title = k, x = "Log2FC", y = expression(-log[10]~"adj. P")) +
    theme_classic(base_size = 7, base_family = FONT) +
    theme(plot.title = element_text(face = "bold", size = 8, colour = COL[[k]], hjust = .5),
          axis.title = element_text(size = 6.5), axis.text = element_text(size = 6),
          axis.line = element_line(linewidth = .25), axis.ticks = element_line(linewidth = .25))
}

bp <- function(k) {
  r <- read_csv(GOF[[k]], show_col_types = FALSE) |>
    slice_min(p.adjust, n = N_TERM, with_ties = FALSE) |>
    mutate(nlp = -log10(p.adjust),
           Description = fct_reorder(stringr::str_wrap(Description, 34), nlp))
  ggplot(r, aes(nlp, Description)) +
    geom_segment(aes(x = 0, xend = nlp, yend = Description),
                 colour = COL[[k]], linewidth = .4) +
    geom_point(aes(size = Count), colour = COL[[k]]) +
    geom_vline(xintercept = -log10(FDR), linetype = "dashed",
               colour = "grey65", linewidth = .25) +
    scale_size_continuous(range = c(1, 3), breaks = c(5, 15, 30)) +
    scale_x_continuous(expand = expansion(mult = c(0, .08))) +
    labs(x = expression(-log[10]~"adj. P"), y = NULL, size = "genes") +
    theme_classic(base_size = 7, base_family = FONT) +
    theme(axis.text.y = element_text(size = 5.4, lineheight = .85),
          axis.text.x = element_text(size = 6), axis.title.x = element_text(size = 6.5),
          axis.line = element_line(linewidth = .25), axis.ticks = element_line(linewidth = .25),
          panel.grid.major.y = element_line(colour = "grey94", linewidth = .25),
          legend.position = "bottom", legend.key.height = unit(6, "pt"),
          legend.text = element_text(size = 5.4), legend.title = element_text(size = 6),
          legend.margin = margin(t = -4))
}

p <- (volcano("PD") | volcano("AD") | volcano("ALS")) /
     (bp("PD")      | bp("AD")      | bp("ALS")) +
  plot_layout(heights = c(1.15, 1.25)) &
  theme(plot.margin = margin(3, 4, 2, 3))

ggsave(file.path(OUTDIR, "Fig_PerDisease_Volcano_BP.pdf"), p,
       width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUTDIR, "Fig_PerDisease_Volcano_BP.png"), p,
       width = W, height = H, units = "in", dpi = 600, bg = "white", device = ragg::agg_png)

for (k in DIS) cat(sprintf("%-4s DEGs up %4d down %4d | BP terms %d\n", k,
  sum(d[[k]]$p_val_adj < FDR & d[[k]]$avg_log2FC >  LFC_CUT),
  sum(d[[k]]$p_val_adj < FDR & d[[k]]$avg_log2FC < -LFC_CUT),
  nrow(read_csv(GOF[[k]], show_col_types = FALSE))))
cat("written to:", OUTDIR, "\n")

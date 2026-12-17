library(readr)
library(dplyr)
library(forcats)
library(ggplot2)

GO     <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/pathway enrichment/"
OUTDIR <- GO
FDR    <- 0.05
FONT   <- "Arial"
COL    <- "#EC2027"          # consensus red, as in the Venn centre
N_TERM <- Inf                # Inf = all simplified terms
W      <- 3.4
H      <- 3.4

r <- read_csv(paste0(GO, "Shared_Up_ALS_AD_and_PD_BP_GO_results.csv"), show_col_types = FALSE) |>
  slice_min(p.adjust, n = min(N_TERM, 1e6), with_ties = FALSE) |>
  mutate(nlp = -log10(p.adjust),
         Description = fct_reorder(stringr::str_wrap(Description, 34), nlp))
cat("terms plotted:", nrow(r), "\n")

p <- ggplot(r, aes(nlp, Description)) +
  geom_segment(aes(x = 0, xend = nlp, yend = Description), colour = COL, linewidth = .4) +
  geom_point(aes(size = Count), colour = COL) +
  geom_vline(xintercept = -log10(FDR), linetype = "dashed", colour = "grey65", linewidth = .25) +
  scale_size_continuous(range = c(1, 3), breaks = c(5, 15, 25)) +
  scale_x_continuous(expand = expansion(mult = c(0, .08))) +
  labs(x = expression(-log[10]~"adj. P"), y = NULL, size = "genes") +
  theme_classic(base_size = 7, base_family = FONT) +
  theme(axis.text.y = element_text(size = 5.4, lineheight = .85),
        axis.text.x = element_text(size = 6), axis.title.x = element_text(size = 6.5),
        axis.line = element_line(linewidth = .25), axis.ticks = element_line(linewidth = .25),
        panel.grid.major.y = element_line(colour = "grey94", linewidth = .25),
        legend.position = "bottom", legend.key.height = unit(6, "pt"),
        legend.text = element_text(size = 5.4), legend.title = element_text(size = 6),
        legend.margin = margin(t = -4),
        plot.margin = margin(3, 4, 2, 3))

ggsave(file.path(OUTDIR, "Fig_SharedUp_BP_lollipop.pdf"), p,
       width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUTDIR, "Fig_SharedUp_BP_lollipop.png"), p,
       width = W, height = H, units = "in", dpi = 600, bg = "white", device = ragg::agg_png)
cat("written to:", OUTDIR, "\n")

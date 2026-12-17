library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

B      <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/figures/"
OUTDIR <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/DAM panel"
FONT <- "Arial"
W    <- 3.0
H    <- 1.0
FACE <- "plain"
LIM  <- 2                      # colour limits; values beyond are squished (data max +3.59)
HI   <- "#B2182B"              # RdBu endpoints sampled from PanelH_modules_DAM.pdf
LO   <- "#2166AC"
STROKE <- 0.25                 # pt, black tile outline as in PanelH

MODULES <- list(
  "GPNMB"          = c("GPNMB"),
  "Phagocytosis"   = c("FCGR2B","FGR","MSR1","CD300LF"),
  "Activation"     = c("LGALS3","CD9","VIM"),
  "Lipid handling" = c("ABCA1","LPL","PPARG","PLA2G7"),
  "Chemotaxis"     = c("EPHB1","TNFAIP2","FPR3","CXCR4"),
  "Homeostatic"    = c("P2RY12","CX3CR1","TMEM119"),
  "DAM signature"  = c("CLEC7A","TREM2","ITGAX","SPP1","TYROBP","APOE"))

ALS <- read_csv(paste0(B,"ALS/DGE_GPNMB_high_Combined_vs_Rest_ALS.csv"), show_col_types = FALSE)
PD  <- read_csv(paste0(B,"PD/harmonized_new/Volcano/results/tables/DGE_Cluster6_vs_Rest_PD.csv"), show_col_types = FALSE)
AD  <- read_csv(paste0(B,"AD/DGE_Cluster5_vs_Rest_AD.csv"), show_col_types = FALSE)
cg  <- Reduce(intersect, list(ALS$gene, AD$gene, PD$gene))
mr  <- "^MT-|^MTRNR|^RPS|^RPL|^MRPS|^MRPL"
f   <- function(x) x[x$gene %in% cg & !grepl(mr, x$gene), ]
ALS <- f(ALS); AD <- f(AD); PD <- f(PD)

lfc <- ALS |> dplyr::select(gene, ALS = avg_log2FC) |>
  inner_join(AD |> dplyr::select(gene, AD = avg_log2FC), by = "gene") |>
  inner_join(PD |> dplyr::select(gene, PD = avg_log2FC), by = "gene")

ord <- unlist(MODULES, use.names = FALSE)
map <- tibble(gene = ord, module = rep(names(MODULES), lengths(MODULES)))
miss <- setdiff(ord, lfc$gene)
if (length(miss)) cat("NOT TESTED IN ALL THREE:", paste(miss, collapse = ", "), "\n")

# one continuous axis with a blank spacer column between modules, so coord_fixed
# can force square tiles (facet space="free_x" is incompatible with coord_fixed)
lv <- c(); hdr <- tibble(module = character(), mid = numeric())
for (m in names(MODULES)) {
  if (length(lv)) lv <- c(lv, paste0("..sp", length(lv)))
  st <- length(lv) + 1
  lv <- c(lv, MODULES[[m]])
  hdr <- add_row(hdr, module = m, mid = (st + length(lv)) / 2)
}
labs_x <- ifelse(grepl("^\\.\\.sp", lv), "", lv)

dat <- lfc |> inner_join(map, by = "gene") |>
  pivot_longer(c(PD, AD, ALS), names_to = "disease", values_to = "log2FC") |>
  mutate(gene    = factor(gene, levels = lv),
         disease = factor(disease, levels = c("ALS","AD","PD")))
cat("columns:", length(ord), "| range:", round(range(dat$log2FC),2), "\n")

p <- ggplot(dat, aes(gene, disease, fill = log2FC)) +
  geom_tile(colour = "black", linewidth = STROKE / .pt) +
  geom_text(data = hdr, inherit.aes = FALSE,
            aes(x = mid, y = 3.9, label = module),
            family = FONT, fontface = "bold", size = 4.0 / .pt) +
  coord_fixed(ratio = 1, clip = "off") +
  scale_fill_gradient2(low = LO, mid = "white", high = HI, midpoint = 0,
                       limits = c(-LIM, LIM), oob = scales::squish, breaks = c(2, 0, -2),
                       labels = c("≥+2", "0", "-2"),
                       name = "Log2FC") +
  scale_x_discrete(limits = lv, labels = labs_x, expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  guides(fill = guide_colourbar(barwidth = unit(30,"pt"), barheight = unit(3.2,"pt"),
                                ticks = FALSE, reverse = TRUE,
                                title.position = "bottom", title.hjust = 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 5, base_family = FONT) +
  theme(
    text             = element_text(family = FONT),
    axis.text.x      = element_text(size = 3.8, angle = 45, hjust = 1, vjust = 1, face = FACE),
    axis.text.y      = element_text(size = 4.4, face = "bold"),
    panel.grid       = element_blank(),
    legend.position  = "bottom",
    legend.justification = "left",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 4.0),
    legend.text      = element_text(size = 3.8),
    legend.margin    = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1, "pt"),
    plot.margin      = margin(7, 2, 0, 1)
  )

ggsave(file.path(OUTDIR, "Fig_PanelDAM_Modules.pdf"), p,
       width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUTDIR, "Fig_PanelDAM_Modules.png"), p,
       width = W, height = H, units = "in", dpi = 1200, bg = "white", device = ragg::agg_png)
write_csv(dat, file.path(OUTDIR, "PanelDAM_Modules_source_data.csv"))
cat("written to:", OUTDIR, "\n")

# buildign a metavolcano for fig2
# first we pull log2FC and padj, build 2 matrices, across 3 dx
# sig_mat = per disease (to replicate Venn diagram)
# then = whatever gets a "color" -> log2FC is avg, and padj is MINIMAL (the weakest across the 3 dx)


library(readr)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(scales)

# ---- config -----------------------------------------------------------------
BASE <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/figures/"

FILES <- c(
  PD  = file.path(BASE, "PD/harmonized_new/Volcano/results/tables/DGE_Cluster6_vs_Rest_PD.csv"),
  AD  = file.path(BASE, "AD/DGE_Cluster5_vs_Rest_AD.csv"),
  ALS = file.path(BASE, "ALS/DGE_GPNMB_high_Combined_vs_Rest_ALS.csv")
)

OUTDIR    <- file.path(BASE, "Combined/MetaVolcano")
FDR       <- 0.05     
LFC_CUT   <- 0.5      
Y_METRIC  <- "min"    
Y_CAP     <- 300      
N_LABEL   <- 10
ALWAYS    <- c("GPNMB")
W         <- 3.5      # inches; 350 x 167 px at 100 dpi
H         <- 1.67
LEGEND    <- TRUE
FONT      <- "Arial"

# Venn palette (panel E)
PAL <- c("n.s."      = "#DDDDDD",
         "PD"        = "#F89F7C",
         "AD"        = "#028C8C",
         "ALS"       = "#8151A1",
         "PD + AD"   = "#80AEA4",
         "ALS + AD"  = "#6A8FC2",
         "ALS + PD"  = "#D16CAA",
         "All three" = "#EC2027")

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ---- load & merge -----------------------------------------------------------
read_one <- function(path, dis) {
  read_csv(path, show_col_types = FALSE) |>
    select(gene, avg_log2FC, p_val_adj) |>
    filter(!is.na(gene), !is.na(avg_log2FC)) |>
    group_by(gene) |>
    slice_max(abs(avg_log2FC), n = 1, with_ties = FALSE) |>
    ungroup() |>
    rename(!!paste0("lfc_",  dis) := avg_log2FC,
           !!paste0("padj_", dis) := p_val_adj)
}

dat <- Reduce(function(a, b) inner_join(a, b, by = "gene"),
              Map(read_one, FILES, names(FILES)))

# ---- per-disease significance & meta statistics -----------------------------
lfc  <- as.matrix(dat[, paste0("lfc_",  names(FILES))]) #lfc from each dx
padj <- as.matrix(dat[, paste0("padj_", names(FILES))]) # same

FLOOR <- 10^(-Y_CAP) # max padj is 300
nlp   <- pmin(-log10(pmax(padj, FLOOR)), Y_CAP)

sig_mat <- (padj < FDR) & (abs(lfc) > LFC_CUT)

meta_y <- if (Y_METRIC == "min") apply(nlp, 1, min) else rowMeans(nlp)

dat <- dat |>
  mutate(
    mean_lfc   = rowMeans(lfc), # avg of lfc across diseases
    meta_y     = meta_y,
    n_sig      = rowSums(sig_mat),
    concordant = (rowSums(lfc > 0) == 3L) | (rowSums(lfc < 0) == 3L), #all 3 up or down
    capped     = meta_y >= Y_CAP,
    pass       = abs(mean_lfc) > LFC_CUT & meta_y > -log10(FDR),
    group = case_when(                       # columns of sig_mat are PD, AD, ALS
      !pass                       ~ "n.s.",
      n_sig == 3L                 ~ "All three",
      sig_mat[, 3] & sig_mat[, 1] ~ "ALS + PD",
      sig_mat[, 3] & sig_mat[, 2] ~ "ALS + AD",
      sig_mat[, 1] & sig_mat[, 2] ~ "PD + AD",
      sig_mat[, 1]                ~ "PD",
      sig_mat[, 2]                ~ "AD",
      sig_mat[, 3]                ~ "ALS",
      TRUE                        ~ "n.s."
    ),
    group = factor(group, levels = names(PAL))
  )

n_cons <- sum(dat$group == "All three")
print(table(dat$group))

# ---- pick labels ------------------------------------------------------------
cons <- filter(dat, group == "All three")
lab_genes <- unique(c(
  ALWAYS,
  cons |> slice_max(mean_lfc, n = N_LABEL) |> pull(gene),
  cons |> slice_min(mean_lfc, n = N_LABEL) |> pull(gene)
))
lab_df <- filter(dat, gene %in% lab_genes)

# ---- plot -------------------------------------------------------------------
xr <- max(abs(dat$mean_lfc)) * 1.10

p <- ggplot(dat, aes(mean_lfc, meta_y)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = .3) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), colour = "grey60",
             linetype = "dashed", linewidth = .35) +
  geom_hline(yintercept = Y_CAP, colour = "grey60", linetype = "dotted", linewidth = .35) +

  # background first, shared genes last so they sit on top
  geom_point(data = ~ filter(.x, group == "n.s."),
             aes(colour = group), size = .55, alpha = .40, shape = 16) +
  geom_point(data = ~ filter(.x, group %in% c("PD", "AD", "ALS")),
             aes(colour = group), size = .55, alpha = .75, shape = 16) +
  geom_point(data = ~ filter(.x, group %in% c("PD + AD", "ALS + AD", "ALS + PD")),
             aes(colour = group), size = .55, alpha = .85, shape = 16) +
  geom_point(data = ~ filter(.x, group == "All three"),
             aes(colour = group), size = .55, alpha = .95, shape = 16) +

  geom_text_repel(
    data = lab_df, aes(label = gene),
    family = FONT, fontface = "plain", colour = "black",
    size = 1.75, min.segment.length = 0, segment.size = .15,
    segment.colour = "grey45", box.padding = .18, point.padding = .10,
    max.overlaps = Inf, seed = 42
  ) +

  scale_colour_manual(values = PAL, name = NULL, drop = FALSE) +
  scale_x_continuous(limits = c(-xr, xr), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(.02, .10))) +
  guides(colour = if (LEGEND)
           guide_legend(override.aes = list(size = 1.3, alpha = 1, shape = 16))
         else "none") +
  labs(
    x = "Mean log2FC",
    y = if (Y_METRIC == "min")
          expression(-log[10] ~ "adj. P (weakest)") # smallest log10 adj p across the 3 diseases
        else
          expression("mean" ~ -log[10] ~ "adj. P")
  ) +
  theme_classic(base_size = 6, base_family = FONT) +
  theme(
    text        = element_text(family = FONT),
    axis.title  = element_text(size = 6),
    axis.text   = element_text(size = 5.2),
    axis.line   = element_line(linewidth = .25),
    axis.ticks  = element_line(linewidth = .25),
    plot.margin = margin(2, 3, 1, 1),
    legend.position        = if (LEGEND) "inside" else "none",
    legend.position.inside = c(.015, .99),
    legend.justification   = c(0, 1),
    legend.key.height      = unit(6, "pt"),
    legend.text            = element_text(size = 4.6),
    legend.background      = element_blank()
  )

ggsave(file.path(OUTDIR, "Fig_MetaVolcano_GNDAM.pdf"), p,
       width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUTDIR, "Fig_MetaVolcano_GNDAM.png"), p,
       width = W, height = H, units = "in", dpi = 600, bg = "white",
       device = ragg::agg_png)

write_csv(
  dat |>
    select(gene, starts_with("lfc_"), starts_with("padj_"),
           mean_lfc, meta_y, n_sig, concordant, group) |>
    arrange(desc(group == "All three"), desc(mean_lfc)),
  file.path(OUTDIR, "MetaVolcano_source_data.csv")
)

message("Written to: ", OUTDIR)

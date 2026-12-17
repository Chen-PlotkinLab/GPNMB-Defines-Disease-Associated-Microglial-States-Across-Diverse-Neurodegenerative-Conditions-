library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(org.Hs.eg.db)
library(AnnotationDbi)

B      <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/figures/"
OUTDIR <- "C:/Users/Marc/Box/Shared stuff CKP MCC/other figures/datasets/active/combined/pathway enrichment"
FDR       <- 0.05
LFC_CUT   <- 0.5
FONT      <- "Arial"
W         <- 7.0
H         <- 1.95
HI        <- "#EC2027"

MODULES <- c(Phagocytosis = "GO:0006909",
             Chemotaxis   = "GO:0006935",
             Lysosome     = "GO:0005764")
N_KEEP  <- c(Phagocytosis = 8, Chemotaxis = 11, Lysosome = 11)

ALS <- read_csv(paste0(B,"ALS/DGE_GPNMB_high_Combined_vs_Rest_ALS.csv"), show_col_types = FALSE)
PD  <- read_csv(paste0(B,"PD/harmonized_new/Volcano/results/tables/DGE_Cluster6_vs_Rest_PD.csv"), show_col_types = FALSE)
AD  <- read_csv(paste0(B,"AD/DGE_Cluster5_vs_Rest_AD.csv"), show_col_types = FALSE)

cg <- Reduce(intersect, list(ALS$gene, AD$gene, PD$gene))
mr <- "^MT-|^MTRNR|^RPS|^RPL|^MRPS|^MRPL"
keep <- function(x) x[x$gene %in% cg & !grepl(mr, x$gene), ]
ALS <- keep(ALS); AD <- keep(AD); PD <- keep(PD)

up     <- function(x) x$gene[x$p_val_adj < FDR & x$avg_log2FC > LFC_CUT]
shared <- Reduce(intersect, list(up(ALS), up(AD), up(PD)))

lfc <- ALS |> dplyr::select(gene, ALS = avg_log2FC) |>
  inner_join(AD |> dplyr::select(gene, AD = avg_log2FC), by = "gene") |>
  inner_join(PD |> dplyr::select(gene, PD = avg_log2FC), by = "gene") |>
  mutate(mean = (ALS + AD + PD) / 3)

g2a <- as.list(org.Hs.egGO2ALLEGS)
members <- function(go) {
  if (is.null(g2a[[go]])) return(character(0))
  unique(na.omit(mapIds(org.Hs.eg.db, unique(g2a[[go]]), "SYMBOL", "ENTREZID")))
}

# assign each gene to one module only, smallest module first so it keeps its genes
assigned <- character(0); picked <- list()
for (m in names(MODULES)) {
  g <- setdiff(intersect(members(MODULES[[m]]), shared), assigned)
  g <- lfc |> filter(gene %in% g) |> arrange(desc(mean)) |> head(N_KEEP[[m]]) |> pull(gene)
  picked[[m]] <- g; assigned <- c(assigned, g)
  cat(sprintf("%-13s %2d genes\n", m, length(g)))
}

dat <- bind_rows(lapply(names(picked), function(m)
  lfc |> filter(gene %in% picked[[m]]) |> mutate(module = m))) |>
  pivot_longer(c(PD, AD, ALS), names_to = "disease", values_to = "log2FC") |>
  mutate(module  = factor(module, levels = names(MODULES)),
         disease = factor(disease, levels = c("ALS","AD","PD")),
         gene    = factor(gene, levels = unlist(lapply(names(picked), function(m) picked[[m]]))))

p <- ggplot(dat, aes(gene, disease, fill = log2FC)) +
  geom_tile(colour = "white", linewidth = .45) +
  facet_grid(~ module, scales = "free_x", space = "free_x") +
  scale_fill_gradientn(colours = c("#FFF0EE", "#FBB9AE", "#F26B5B", HI, "#8E0E17"),
                       trans = "sqrt", name = "log2FC",
                       breaks = c(0.5, 1, 2, 3)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  guides(fill = guide_colourbar(barwidth = unit(4.5,"pt"), barheight = unit(34,"pt"),
                                ticks = FALSE, frame.colour = NA)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 6, base_family = FONT) +
  theme(
    text             = element_text(family = FONT),
    axis.text.x      = element_text(size = 4.6, angle = 90, hjust = 1, vjust = .5, face = "italic"),
    axis.text.y      = element_text(size = 6, face = "bold"),
    panel.grid       = element_blank(),
    strip.text       = element_text(size = 6.2, face = "bold", margin = margin(b = 2)),
    strip.background = element_blank(),
    panel.spacing.x  = unit(5, "pt"),
    legend.position  = "right",
    legend.title     = element_text(size = 5.2, hjust = 0),
    legend.text      = element_text(size = 4.6),
    legend.key.width = unit(4.5, "pt"),
    legend.margin    = margin(0,0,0,2),
    plot.margin      = margin(2, 2, 1, 2)
  )

ggsave(file.path(OUTDIR, "Fig_PathwayModules_GNDAM.pdf"), p,
       width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUTDIR, "Fig_PathwayModules_GNDAM.png"), p,
       width = W, height = H, units = "in", dpi = 600, bg = "white", device = ragg::agg_png)

write_csv(dat, file.path(OUTDIR, "PathwayModules_source_data.csv"))
cat("written to:", OUTDIR, "\n")

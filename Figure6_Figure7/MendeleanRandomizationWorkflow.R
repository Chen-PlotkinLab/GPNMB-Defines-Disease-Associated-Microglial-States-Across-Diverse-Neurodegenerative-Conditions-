# =============================================================================
# Mendelian randomization: rs199347 -> microglial GPNMB -> CERAD
# -----------------------------------------------------------------------------
# DESIGN
#   Two-sample MR, single instrument (rs199347; effect allele A).
#     Exposure (beta_X) : SEA-AD microglial pseudobulk GPNMB, SD per A allele
#     Outcome  (beta_Y) : Penn INDD CERAD (0-3), points per A allele, Neuropath AD
#     Estimate (beta_MR): CERAD points per 1-SD genetically predicted GPNMB
#   Sensitivity: exposure re-estimated in Intermediate/High-ADNC SEA-AD donors
#  In this code I will also do one-sample MR within SEA-AD for sanity check and because there is actually some evidence of pleitropy at this locus
#insofar as we get an effect for both GPNMB and NUPR42
#
# ALLELE CODING (all betas per A allele)
#   SEA-AD WGS: REF = A, so 0/0 = 2 A alleles.  INDD: opposite strand, T = A.
#
# PART A - SEA-AD  (F:/SEAAD_Analysis/SEA-AD/SEA-AD)
#   Inputs : SEA-AD_Microglia_v2.rds (cluster 9 = BAMs removed)
#            rs199347_WGS_genotypes.csv, Cohort_Metadata.xlsx
#            SEA-AD_GSA.v3_hg38 .bed/.bim/.fam (ancestry PCs)
#   Steps  : 1  microglia counts, MTG/DFC/MEC
#            2  locus genes, GPNMB +/- 250 kb (hg38 TxDb)
#            3  pseudobulk log2 CPM per donor
#            4  genotype, covariates, ancestry PCs, donor table, PC plot
#            5  eQTL: z(expr) ~ A + age + sex + log(n_nuclei) + APOE e4 + PC1-2
#            6  genotype-group means     7  save beta_X     8  locus eQTL plot
#            9  GPNMB / NUP42 expression and genotype vs CERAD; implied-OR check
#            10 matched exposure (Int/High ADNC); one-sample MR (Wald, 2SLS)
#   Outputs: outputs_MR/  exposure_locus_eqtl_*.csv, exposure_locus_eqtl.pdf,
#              MR_exposure_GPNMB.csv, MR_exposure_GPNMB_IntHighADNC.csv,
#              ancestry_PCs_by_race.pdf, SEAAD_expression_genotype_vs_CERAD.csv,
#              SEAAD_implied_vs_observed_OR.csv, SEAAD_GPNMB_NUP42_by_CERAD.pdf,
#              MR_result_SEAAD_one_sample.csv
#            outputs_genomewide/ancestry_pcs.csv
#
# PART B - INDD  (E:/InqueryDatasets)
#   Inputs : FinalizedSets/allPathSpreadData.xlsx (CERAD, rs199347, APOE, age,
#            sex, PMI, clinical + neuropath dx); genetic PCs (pending)
#   Models : unadjusted KW + Spearman; adjusted polr (OR) and lm (beta_Y):
#            CERAD ~ A + age + sex + PMI + APOE e4 (+ genetic PCs)
#            groups: all autopsies, clinical probable AD, neuropath AD
#   Outputs: MR_outputs/  INDD_CERAD_by_genotype.csv,
#              MR_outcome_CERAD_ancestry-<none | genetic PC1-k>.csv
#
# PART C - Combine (Wald ratio, second-order delta-method SE)
#   Inputs : Part A MR_exposure_GPNMB*.csv + MR_result_SEAAD_one_sample.csv
#            Part B MR_outcome_CERAD_ancestry-*.csv
#   Outputs: MR_outputs/  MR_results_summary_ancestry-<...>.csv
# =============================================================================




# =============================================================================
# MR step 1 (exposure): rs199347 A dosage -> microglial expression at the locus
#   Pseudobulk per donor (microglia minus BAMs, main regions), log2 CPM,
#   z-scored across donors so beta = SD per A allele
# =============================================================================
library(Seurat); library(Matrix); library(dplyr); library(tidyr)
library(readxl); library(ggplot2); library(GenomicRanges)

data_dir     <- "F:/SEAAD_Analysis/SEA-AD/SEA-AD"
out_dir      <- file.path(data_dir, "outputs_MR")
dir.create(out_dir, showWarnings = FALSE)
main_regions <- c("MTG", "DFC","MEC") #for the first part of this analysis we will pseudobulk across these three regions patients who are missing one region are NOT dropped
donor_col    <- "sample_id"
region_col   <- "brain_region"
min_nuclei   <- 50
window_kb    <- 250                                   # locus = GPNMB +/- 250 kb





# ---- 1. Microglia counts ------------------------------------------------------

#just outputting counts from our previously processed microglial sn Data


if (!exists("obj")) {
  obj <- readRDS(file.path(data_dir, "SEA-AD_Microglia_v2.rds"))
  if (inherits(obj[[DefaultAssay(obj)]], "Assay5")) obj <- JoinLayers(obj)
}
obj      <- obj[, obj$seurat_clusters != "9"]          # BAMs out ((can't remember if already removed)
obj_main <- obj[, obj[[region_col, drop = TRUE]] %in% main_regions] #here we are grabbing the MTG, DFC, and MEC anyone with none of those regions is dropped 
counts   <- LayerData(obj_main, layer = "counts")

# ---- 2. Genes in the locus ----------------------------------------------------
#to begin let's do an actual formal eqtl and evaluate all genes in the locus

txdb    <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
gene_gr <- suppressMessages(GenomicFeatures::genes(txdb))
gene_gr$symbol <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, gene_gr$gene_id,
                                        column = "SYMBOL", keytype = "ENTREZID")
gpnmb_gr <- gene_gr[which(gene_gr$symbol == "GPNMB")]
locus    <- subsetByOverlaps(gene_gr, gpnmb_gr + window_kb * 1e3, ignore.strand = TRUE)
locus    <- locus[order(start(locus))]                 # genomic order for tables/plots
locus_symbols <- unique(na.omit(locus$symbol))

# The object may carry older symbols
old_names <- c(NUP42 = "NUPL2", `KLHL7-DT` = "KLHL7-AS1")
feat <- sapply(locus_symbols, function(g)
  if (g %in% rownames(counts)) g
  else if (isTRUE(old_names[g] %in% rownames(counts))) old_names[[g]] else NA)
feat <- feat[!is.na(feat)]                             # names = current symbol, values = object name

cat("Locus genes:", length(locus_symbols), "| in object:", length(feat), "\n")
print(setdiff(locus_symbols, names(feat)))                                  # annotated but absent
print(grep("^AC005082|KLHL7|NUP42|NUPL2", rownames(counts), value = TRUE))  # lncRNAs TxDb may miss

# ---- 3. Pseudobulk log2 CPM per donor -----------------------------------------
donor <- factor(obj_main[[donor_col, drop = TRUE]])
D     <- sparse.model.matrix(~ 0 + donor); colnames(D) <- levels(donor)
lib   <- as.numeric(crossprod(D, Matrix::colSums(counts)))    # all-gene library size per donor
pb    <- as.matrix(t(counts[feat, , drop = FALSE] %*% D))     # donors x genes
colnames(pb) <- names(feat)
logcpm <- log2((pb + 0.5) / (lib + 1) * 1e6)                   # voom-style offset

expr <- data.frame(donor = levels(donor), n_nuclei = colSums(D), logcpm, check.names = FALSE)



#to the best of my knowledge doing this psuedobulking is the most standard thing... previosuly we
#were using just average counts 



# ---- 4. Genotype + covariates (REF = A) --------------------
library(data.table); library(BEDMatrix)

genotype <- read.csv(file.path(data_dir, "rs199347_WGS_genotypes.csv")) %>%
  mutate(GT = gsub("|", "/", GT, fixed = TRUE)) %>%
  transmute(donor,
            A_dosage = case_when(GT == "0/0" ~ 2, GT %in% c("0/1", "1/0") ~ 1, GT == "1/1" ~ 0),
            rs199347 = factor(c("GG", "AG", "AA")[A_dosage + 1], levels = c("GG", "AG", "AA")))

metadata <- read_excel(file.path(data_dir, "Cohort_Metadata.xlsx"))


clinical <- metadata %>%
  transmute(donor   = `Donor ID`,
            age     = as.numeric(sub("90+", "90", `Age at Death`, fixed = TRUE)),
            sex     = Sex,
            pmi     = suppressWarnings(as.numeric(`PMI`)),        
            adnc_n  = match(`Overall AD neuropathological Change`,
                            c("Not AD", "Low", "Intermediate", "High")) - 1,
            apoe_e4 = stringr::str_count(`APOE Genotype`, "4"))
print(summary(clinical$pmi))                                       # check range and NAs





# ---- 4b. Ancestry PCs  -------------------
scan_out      <- file.path(data_dir, "outputs_genomewide")
pc_file       <- file.path(scan_out, "ancestry_pcs.csv")
recompute_pcs <- TRUE                                  # FALSE = reuse the saved file

if (file.exists(pc_file) && !recompute_pcs) {
  pcs <- fread(pc_file)
} else {
  bim_path <- list.files(data_dir, pattern = "SEA-AD_GSA.*\\.bim$", recursive = TRUE, full.names = TRUE)[1]
  prefix   <- sub("\\.bim$", "", bim_path)
  bim      <- fread(file = bim_path, header = FALSE, col.names = c("chr", "snp", "cm", "pos", "a1", "a2"))
  fam      <- fread(file = paste0(prefix, ".fam"), header = FALSE,
                    col.names = c("fid", "iid", "father", "mother", "sex", "pheno"))
  geno_mat <- BEDMatrix(prefix)
  
  # QC: call rate >= 98%, MAF >= 5%, HWE p > 1e-6
  autosomal <- which(bim$chr %in% 1:22)
  chunks    <- split(autosomal, ceiling(seq_along(autosomal) / 20000))
  snp_qc <- rbindlist(lapply(chunks, function(cols) {
    g  <- geno_mat[, cols]
    n0 <- colSums(g == 0, na.rm = TRUE); n1 <- colSums(g == 1, na.rm = TRUE); n2 <- colSums(g == 2, na.rm = TRUE)
    n  <- n0 + n1 + n2
    af <- (n1 + 2 * n2) / (2 * n)
    eh <- 2 * af * (1 - af) * n
    chi <- ifelse(eh > 0, (n1 - eh)^2 * (1 / eh + 1 / (n - eh)), 0)
    data.table(col = cols, call_rate = n / nrow(g), maf = pmin(af, 1 - af),
               hwe_p = pchisq(chi, df = 1, lower.tail = FALSE))
  }))
  snp_qc[, pass := call_rate >= 0.98 & maf >= 0.05 & hwe_p > 1e-6]
  
  # Drop long-range LD regions (MHC, 8p23, 17q21), thin to 1 SNP per 250 kb
  pca_set <- snp_qc[pass == TRUE][, `:=`(chr = bim$chr[col], pos = bim$pos[col])]
  pca_set <- pca_set[!(chr == 6  & pos > 25.5e6 & pos < 33.5e6) &
                       !(chr == 8  & pos > 8e6    & pos < 12e6)   &
                       !(chr == 17 & pos > 40e6   & pos < 47e6)]
  pca_set <- pca_set[, .SD[1], by = .(chr, bin = floor(pos / 2.5e5))]
  cat("SNPs used for PCA:", nrow(pca_set), "\n")
  
  G   <- geno_mat[, pca_set$col]
  G   <- apply(G, 2, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })
  pca <- prcomp(scale(G), center = FALSE)
  print(round(100 * (pca$sdev^2 / sum(pca$sdev^2))[1:10], 2))   # % variance per PC
  
  pcs <- data.table(donor = fam$iid, pca$x[, 1:10])
  fwrite(pcs, pc_file)
}
pcs <- as.data.frame(pcs)






# ---- 4c. Assemble the donor table ---------------------------------------------
dat <- expr %>%
  inner_join(genotype, by = "donor") %>%
  left_join(clinical, by = "donor") %>%
  left_join(dplyr::select(pcs, donor, PC1:PC10), by = "donor") %>%
  filter(n_nuclei >= min_nuclei, !is.na(A_dosage))

stopifnot(all(c("apoe_e4", "adnc_n", "PC1", "PC2") %in% names(dat)))
cat("Donors with expression + genotype:", nrow(dat),
    "| with PCs:", sum(!is.na(dat$PC1)), "\n")


#this step leads to the loss of 4 donors who never got full GSA data, an alternative here is to do the PC on some kind of partial data
#but I just opt to drop them, all are AGs so it's not a huge loss.

# ---- 4d. Ancestry check plot --------------------------------------------------
race_cols <- grep("^Race \\(choice=", names(metadata), value = TRUE)
race <- metadata %>%
  dplyr::select(donor = `Donor ID`, all_of(race_cols)) %>%
  pivot_longer(-donor, names_to = "race", values_to = "checked") %>%
  filter(checked == "Checked") %>%
  mutate(race = sub("Race \\(choice=(.*)\\)", "\\1", race)) %>%
  group_by(donor) %>%
  summarise(race = paste(race, collapse = " + "), .groups = "drop")

pc_plot <- pcs %>%
  left_join(race, by = "donor") %>%
  mutate(race    = coalesce(race, "Not reported"),
         in_eqtl = donor %in% dat$donor)
print(table(pc_plot$race, pc_plot$in_eqtl, dnn = c("race", "in eQTL model")))

ve <- if (exists("pca")) 100 * pca$sdev^2 / sum(pca$sdev^2) else rep(NA, 10)
ax <- function(k) if (is.na(ve[k])) paste0("PC", k) else sprintf("PC%d (%.1f%%)", k, ve[k])

pc_panel <- function(y) {
  ggplot(pc_plot, aes(PC1, .data[[paste0("PC", y)]], colour = race, shape = in_eqtl)) +
    geom_point(size = 3, alpha = 0.8) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                       labels = c(`TRUE` = "In eQTL model", `FALSE` = "Not in model"), name = NULL) +
    labs(x = ax(1), y = ax(y), colour = "Self-reported race") +
    theme_bw()
}

pc_fig <- pc_panel(2) + pc_panel(3) + patchwork::plot_layout(guides = "collect")
ggsave(file.path(out_dir, "ancestry_PCs_by_race.pdf"), pc_fig, width = 11, height = 4.5)
pc_fig

# ---- 5. Genotype model --------------------------------------------------------

n_pcs    <- 2
pc_terms <- paste0("PC", seq_len(n_pcs))
rhs      <- c("A_dosage", "age", "sex", "pmi", "log(n_nuclei)", "apoe_e4", pc_terms)
# ADNC excluded by design: downstream of the MR outcome (amyloid); adjusting for it would bias beta_X

cc_vars <- c("A_dosage", "age", "sex", "pmi", "n_nuclei", "apoe_e4", pc_terms)


z <- dat %>%
  filter(if_all(all_of(cc_vars), ~ !is.na(.x))) %>%
  mutate(across(all_of(names(feat)), ~ as.numeric(scale(.x)), .names = "z_{.col}"))
cat("Donors dropped for missing covariates:", nrow(dat) - nrow(z), "| remaining:", nrow(z), "\n")
print(count(z, rs199347))

# Detection on the model donors
detect <- data.frame(gene = names(feat),
                     pct_donors_detected = 100 * colMeans(pb[z$donor, , drop = FALSE] > 0),
                     mean_logCPM = colMeans(z[names(feat)]))

fit_one <- function(gene, d = z) {
  d$y_z <- d[[paste0("z_", gene)]]; d$y <- d[[gene]]
  fz <- lm(reformulate(rhs, "y_z"), data = d)
  fr <- lm(reformulate(rhs, "y"),   data = d)
  cz <- summary(fz)$coefficients["A_dosage", ]
  data.frame(gene = gene, model = "primary", n = nobs(fz),
             beta_SD_per_A = cz[["Estimate"]], se_SD = cz[["Std. Error"]],
             ci_low  = cz[["Estimate"]] - 1.96 * cz[["Std. Error"]],
             ci_high = cz[["Estimate"]] + 1.96 * cz[["Std. Error"]],
             p = cz[["Pr(>|t|)"]], F_stat = cz[["t value"]]^2,
             log2FC_per_A = coef(fr)[["A_dosage"]])
}

stats <- bind_rows(lapply(names(feat), fit_one)) %>%
  mutate(fdr = p.adjust(p, "BH")) %>%
  left_join(detect, by = "gene")


# ---- 6. Raw expression difference by genotype ---------------------------------
geno_means <- z %>%
  pivot_longer(all_of(names(feat)), names_to = "gene", values_to = "logCPM") %>%
  group_by(gene, rs199347) %>% summarise(mean = mean(logCPM), .groups = "drop") %>%
  pivot_wider(names_from = rs199347, values_from = mean, names_prefix = "mean_logCPM_") %>%
  mutate(AA_minus_GG_log2 = mean_logCPM_AA - mean_logCPM_GG)

locus_tab <- stats %>% filter(model == "primary") %>%
  left_join(geno_means, by = "gene") %>%
  mutate(gene = factor(gene, names(feat))) %>% arrange(gene)

print(locus_tab[, c("gene", "n", "pct_donors_detected", "beta_SD_per_A", "se_SD", "p", "fdr",
                    "log2FC_per_A", "AA_minus_GG_log2")], digits = 3)
write.csv(stats,     file.path(out_dir, "exposure_locus_eqtl_all_models.csv"), row.names = FALSE)
write.csv(locus_tab, file.path(out_dir, "exposure_locus_eqtl_primary.csv"),    row.names = FALSE)

# ---- 7. outputting our beta explicitly for our downstream MR this will be the denominator ----------------------------------------------
mr_exposure <- stats %>% filter(gene == "GPNMB") %>%
  select(model, n, beta_X = beta_SD_per_A, se_X = se_SD, F_stat, p)
print(mr_exposure, digits = 3)
write.csv(mr_exposure, file.path(out_dir, "MR_exposure_GPNMB.csv"), row.names = FALSE)

# ---- 8. Plot ------------------------------------------------------------------
lab <- locus_tab %>%
  transmute(gene, label = sprintf("\u03b2 = %.2f SD\np = %s", beta_SD_per_A, signif(p, 2)))
plot_d <- z %>%
  pivot_longer(all_of(names(feat)), names_to = "gene", values_to = "logCPM") %>%
  mutate(gene = factor(gene, names(feat)))

p <- ggplot(plot_d, aes(rs199347, logCPM)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  geom_text(data = lab, aes(x = 2, y = Inf, label = label),
            vjust = 1.2, size = 2.8, inherit.aes = FALSE) +
  facet_wrap(~ gene, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = "rs199347", y = "Microglial pseudobulk log2 CPM") +
  theme_bw()
ggsave(file.path(out_dir, "exposure_locus_eqtl.pdf"), p, width = 12, height = 8)
p
## and a little subplot to match what goes into figure 8



# ---- 8b. GPNMB only, for Figure 8 ---------------------------------------------
g_lab <- filter(locus_tab, gene == "GPNMB")
geno_colours <- c(GG = "#DEEBF7", AG = "#9ECAE1", AA = "#4F7CAC")

p_gpnmb <- ggplot(z, aes(rs199347, GPNMB, fill = rs199347)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 1) +
  geom_jitter(width = 0.3, height = 0, size = 3, alpha = 0.7) +
  scale_fill_manual(values = geno_colours, guide = "none") +
  labs(x = "rs199347 genotype", y = "Microglial GPNMB (log2 CPM)",
       subtitle = sprintf("\u03b2 = %.2f SD per A, P = %s", g_lab$beta_SD_per_A, signif(g_lab$p, 2))) +
  theme_classic(base_size = 7) +
  theme(axis.text = element_text(colour = "black", size = 6),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        plot.subtitle = element_text(hjust = 0.5, size = 6))

ggsave(file.path(out_dir, "Fig8_GPNMB_eQTL.pdf"), p_gpnmb,
       width = 45, height = 55, units = "mm", device = cairo_pdf)
p_gpnmb

#hmmm, so here we can see there is an effect on both NUP42 and GPNMB, NUP42 yhas much lower variance but a much greater effect size, it seems to just vary less from cell to cell
#anyway this isn't super surprising or anything, not included here but the values don't actually correlate very tightly, ok, so next we can just do the one sample MR to show which one drives the effect... idk


# ---- 9. Locus-gene expression and genotype vs CERAD (SEA-AD) -----------------
cerad_genes <- c("GPNMB", "NUP42", "KLHL7-DT")
stopifnot(all(cerad_genes %in% names(feat)))                       # KLHL7-DT maps from KLHL7-AS1 in step 2
zname     <- function(g) paste0("z_", gsub("[^A-Za-z0-9]", "_", g)) # KLHL7-DT -> z_KLHL7_DT (formula-safe)
term_gene <- setNames(cerad_genes, zname(cerad_genes))

# 9a. CERAD scores
cerad_col <- grep("CERAD", names(metadata), value = TRUE)
print(cerad_col)
cerad_raw <- metadata[[cerad_col[1]]]
print(table(cerad_raw, useNA = "ifany"))

cerad_map <- c(absent = 0, none = 0, sparse = 1, moderate = 2, frequent = 3)
cerad_tab <- data.frame(donor = metadata$`Donor ID`,
                        cerad = if (is.numeric(cerad_raw)) cerad_raw
                        else unname(cerad_map[tolower(trimws(cerad_raw))]))

zc2 <- z %>%
  left_join(cerad_tab, by = "donor") %>%
  filter(!is.na(cerad)) %>%
  mutate(cerad_f = factor(cerad, levels = 0:3, ordered = TRUE))
for (g in cerad_genes) zc2[[zname(g)]] <- zc2[[paste0("z_", g)]]
cat("Donors with CERAD:", nrow(zc2), "of", nrow(z), "\n")
print(table(CERAD = zc2$cerad, genotype = zc2$rs199347))

# 9b. Ordinal models (step 5 covariates minus the expression-only log(n_nuclei))
adj <- c("age", "sex", "apoe_e4", pc_terms)

ord_fit <- function(terms, label) {
  f  <- MASS::polr(reformulate(c(terms, adj), "cerad_f"), data = zc2, Hess = TRUE)
  co <- coef(summary(f))[terms, , drop = FALSE]
  data.frame(model = label, term = terms, gene = unname(term_gene[terms]),
             OR = exp(co[, "Value"]),
             OR_lo = exp(co[, "Value"] - 1.96 * co[, "Std. Error"]),
             OR_hi = exp(co[, "Value"] + 1.96 * co[, "Std. Error"]),
             p = 2 * pnorm(-abs(co[, "t value"])), row.names = NULL)
}

cerad_res <- bind_rows(c(
  lapply(cerad_genes, function(g) ord_fit(zname(g), sprintf("(a) %s alone", g))),
  list(ord_fit(zname(cerad_genes), "(b) all three genes jointly"),
       ord_fit("A_dosage",         "(c) genotype"))
))
print(cerad_res, digits = 3)

# 9c. Unadjusted view + linear genotype model
for (g in cerad_genes) {
  ct <- cor.test(zc2[[g]], zc2$cerad, method = "spearman", exact = FALSE)
  cat(sprintf("%s vs CERAD: Spearman rho = %.2f, p = %.2g\n", g, ct$estimate, ct$p.value))
}
lin_g <- summary(lm(reformulate(c("A_dosage", adj), "cerad"), data = zc2))$coefficients["A_dosage", ]
cat("Linear genotype -> CERAD (points per A allele):\n"); print(round(lin_g, 3))

# 9d. Could each gene account for the genotype -> CERAD association?
#     OR per SD a gene would need = exp(genotype log-odds / that gene's eQTL beta), same donors
logOR_A <- log(cerad_res$OR[cerad_res$term == "A_dosage"])
implied <- bind_rows(lapply(cerad_genes, function(g) {
  bx <- summary(lm(reformulate(rhs, zname(g)), data = zc2))$coefficients["A_dosage", ]
  ob <- filter(cerad_res, term == zname(g), grepl("^\\(a\\)", model))
  data.frame(gene = g, n = nrow(zc2), beta_X = bx[[1]], F_X = (bx[[1]] / bx[[2]])^2, p_X = bx[[4]],
             OR_needed = exp(logOR_A / bx[[1]]),
             OR_observed = ob$OR, OR_obs_lo = ob$OR_lo, OR_obs_hi = ob$OR_hi)
})) %>%
  mutate(needed_within_CI = OR_needed >= OR_obs_lo & OR_needed <= OR_obs_hi,
         interpretable    = F_X >= 10)                             # weak eQTL -> OR_needed unstable
print(implied, digits = 3)

# 9e. Save + plot
write.csv(cerad_res, file.path(out_dir, "SEAAD_expression_genotype_vs_CERAD.csv"), row.names = FALSE)
write.csv(implied,   file.path(out_dir, "SEAAD_implied_vs_observed_OR.csv"),        row.names = FALSE)

p_cerad <- zc2 %>%
  pivot_longer(all_of(cerad_genes), names_to = "gene", values_to = "logCPM") %>%
  mutate(gene = factor(gene, cerad_genes)) %>%
  ggplot(aes(factor(cerad, 0:3, c("None", "Sparse", "Moderate", "Frequent")), logCPM)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(colour = rs199347), width = 0.15, size = 1.6, alpha = 0.85) +
  scale_colour_manual(values = c(GG = "#DEEBF7", AG = "#9ECAE1", AA = "#4F7CAC")) +
  facet_wrap(~ gene, scales = "free_y") +
  labs(x = "CERAD", y = "Microglial log2 CPM", colour = "rs199347") +
  theme_bw()
ggsave(file.path(out_dir, "SEAAD_locus_genes_by_CERAD.pdf"), p_cerad, width = 11, height = 4)
p_cerad




# ---- 10. Outcome model: rs199347 -> CERAD (ordinal), SEA-AD -------------------
out_rhs <- c("A_dosage", "age", "sex", "log(n_nuclei)", "apoe_e4", pc_terms)
# PMI omitted: not in the INDD outcome model, and prob not a plausible genotype -> CERAD confounder

fy <- MASS::polr(reformulate(out_rhs, "cerad_f"), data = zc2, Hess = TRUE)

co <- coef(summary(fy))[names(coef(fy)), , drop = FALSE]      # covariates only (cut-points below)
or_tab <- data.frame(term  = rownames(co),
                     logOR = co[, "Value"], se = co[, "Std. Error"],
                     OR    = exp(co[, "Value"]),
                     OR_lo = exp(co[, "Value"] - 1.96 * co[, "Std. Error"]),
                     OR_hi = exp(co[, "Value"] + 1.96 * co[, "Std. Error"]),
                     p     = 2 * pnorm(-abs(co[, "t value"])), row.names = NULL)

cat("Donors:", nrow(zc2), "\n")
print(table(CERAD = zc2$cerad_f, rs199347 = zc2$rs199347))
print(or_tab, digits = 3)
cat("Cut-points (log-odds scale):\n"); print(round(fy$zeta, 2))


# ---- 11. One-sample MR (Wald ratio), SEA-AD -----------------------------------
# Exposure: rs199347 -> microglial GPNMB (SD per A allele), same donors + covariates as fy
fx <- lm(reformulate(out_rhs, "z_GPNMB"), data = zc2)
stopifnot(nobs(fx) == nrow(zc2))

beta_X <- coef(summary(fx))["A_dosage", "Estimate"]
se_X   <- coef(summary(fx))["A_dosage", "Std. Error"]
beta_Y <- co["A_dosage", "Value"]                         # log-OR per A allele, from fy
se_Y   <- co["A_dosage", "Std. Error"]

# Wald ratio: log-OR of a higher CERAD category per 1 SD microglial GPNMB
b_mr  <- beta_Y / beta_X
se_mr <- sqrt(se_Y^2 / beta_X^2 + beta_Y^2 * se_X^2 / beta_X^4)   # second-order delta method

# Fieller CI: accounts for uncertainty in the denominator directly
zq <- qnorm(0.975)
a  <- beta_X^2 - zq^2 * se_X^2
d  <- (beta_Y * beta_X)^2 - a * (beta_Y^2 - zq^2 * se_Y^2)
fl <- if (a > 0) (beta_Y * beta_X + c(-1, 1) * sqrt(d)) / a else c(-Inf, Inf)

mr_one <- data.frame(n = nrow(zc2),
                     beta_X, se_X, F_X = (beta_X / se_X)^2,
                     beta_Y, se_Y, OR_per_A = exp(beta_Y),
                     OR_MR         = exp(b_mr),
                     OR_lo_delta   = exp(b_mr - zq * se_mr), OR_hi_delta   = exp(b_mr + zq * se_mr),
                     OR_lo_fieller = exp(fl[1]),             OR_hi_fieller = exp(fl[2]),
                     p_MR = 2 * pnorm(-abs(b_mr / se_mr)))
print(t(mr_one), digits = 3)
write.csv(mr_one, file.path(out_dir, "MR_result_SEAAD_one_sample.csv"), row.names = FALSE)

#so using the one arm model we get p=.1 we are pretty underpowered as expected. 


#finally let's output a new Figure 8C using this updated cohort, the big difference here is including the ancestry PCs in the OR model and excluding ADNC I believe this is correct



# ---- 12. Figure: CERAD distribution by rs199347 genotype (analysis donors) ----
cerad_lab <- c("Absent", "Sparse", "Moderate", "Frequent")

fig_d <- zc2 %>%
  mutate(cerad_cat = factor(cerad, 0:3, cerad_lab)) %>%
  count(rs199347, cerad_cat, .drop = FALSE) %>%
  group_by(rs199347) %>% mutate(pct = n / sum(n), n_geno = sum(n)) %>% ungroup()
print(fig_d, n = Inf)                                    # check counts per cell

x_lab <- distinct(fig_d, rs199347, n_geno)
x_lab <- setNames(sprintf("%s\n(n = %d)", x_lab$rs199347, x_lab$n_geno), x_lab$rs199347)

a_row    <- filter(or_tab, term == "A_dosage")           # from step 10 (ordinal, n = 80)
subtitle <- sprintf("OR %.2f per A allele\n(P = %s)", a_row$OR, format(signif(a_row$p, 2)))

p_fig <- ggplot(fig_d, aes(rs199347, pct, fill = cerad_cat)) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.6, colour = "black", linewidth = 0.6) +
  scale_fill_manual(values = c(Absent = "#F1F7EC", Sparse = "#A8CDA8",
                               Moderate = "#5E9E6E", Frequent = "#2E6B40"), breaks = cerad_lab) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_x_discrete(labels = x_lab) +
  labs(title = "CERAD score", subtitle = subtitle, x = NULL, y = "Donors (%) in SEA-AD", fill = NULL) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_classic(base_size = 12, base_family = "Arial") +
  theme(plot.title    = element_text(hjust = 0.5, size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 13),
        axis.line     = element_line(linewidth = 1),
        axis.ticks    = element_line(linewidth = 1),
        axis.text     = element_text(colour = "black"),
        legend.position = "bottom")

ggsave(file.path(out_dir, "Fig8C_CERAD_by_rs199347_n80.pdf"), p_fig,
       width = 2.8, height = 4.8, device = cairo_pdf)
p_fig







# =============================================================================
# PART B - INDD: rs199347 vs CERAD (outcome, beta_Y)
# =============================================================================
library(readxl); library(dplyr); library(ggplot2)

out_dir <- "F:/SEAAD_Analysis/SEA-AD/SEA-AD/outputs_MR"
misplaced <- list.files("E:/InqueryDatasets/MR_outputs", pattern = "SEAAD|IntHigh", full.names = TRUE)
file.copy(misplaced, out_dir, overwrite = TRUE)

indd_file <- "G:/InqueryDatasets/FinalizedSets/allPathSpreadData.xlsx"
indd_out  <- "G:/InqueryDatasets/MR_outputs"
dir.create(indd_out, recursive = TRUE, showWarnings = FALSE)

spreadTable <- read_excel(indd_file, .name_repair = "universal")

 pc_file  <- "F:/SEAAD_Analysis/SEA-AD/SEA-AD/INDD_AD_PC_All.csv"
 pcs_indd <- read.csv(pc_file, check.names = TRUE)
 pcs_indd <- pcs_indd %>% rename_with(toupper, matches("^pc\\d+$"))   # pc1 -> PC1, etc.

# ---- B1. Helpers --------------------------------------------------------------
has        <- function(x, pattern) grepl(pattern, x, fixed = TRUE)
isUnknown  <- function(x) is.na(x) | trimws(x) == "" | grepl("unknown", x, ignore.case = TRUE)
cleanScore <- function(x) { x[isUnknown(x)] <- NA; as.numeric(x) }
num        <- function(v) suppressWarnings(as.numeric(as.character(v)))

clinDx <- spreadTable$ClinicalDx1
npDx   <- spreadTable$NPDx1

# ---- B2. Genotype, CERAD, covariates ------------------------------------------
indd_geno <- factor(ifelse(has(spreadTable$rs199347, "TT"), "TT",
                           ifelse(has(spreadTable$rs199347, "CT"), "CT",
                                  ifelse(has(spreadTable$rs199347, "CC"), "CC", NA))),
                    levels = c("TT", "CT", "CC"))
indd_cerad <- cleanScore(spreadTable$CERAD)
print(table(CERAD = indd_cerad, indd_geno, useNA = "ifany"))

apoe <- gsub(" ", "", spreadTable$APOE)
indd_covs <- data.frame(
  y       = indd_cerad,
  A       = unname(c(TT = 2, CT = 1, CC = 0)[as.character(indd_geno)]),   # T = A allele
  age     = num(spreadTable$AgeatDeath),
  sex     = spreadTable$Sex,
  pmi     = num(spreadTable$PMI),
  apoe_e4 = ifelse(grepl("^E[234]/E[234]$", apoe), lengths(regmatches(apoe, gregexpr("4", apoe))), NA)
)

# ---- B3. Genetic ancestry PCs -------------------------------------------------
#id_col  <- "INDDID"                                    # change if the PC file uses another name (e.g. IID)
#pc_cols <- grep("^PC\\d+$", names(pcs_indd), value = TRUE)
#stopifnot(length(pc_cols) > 0, !anyDuplicated(pcs_indd[[id_col]]))

#idx <- match(as.character(spreadTable$INDDID), as.character(pcs_indd[[id_col]]))
#indd_covs <- cbind(indd_covs, pcs_indd[idx, pc_cols])  # match() keeps spreadTable row order

#indd_n_pcs <- 0   # PC1-2, matching the SEA-AD exposure model
#indd_pc_terms <- paste0("PC", seq_len(indd_n_pcs))
#indd_adj      <- c("age", "sex", "pmi", "apoe_e4", indd_pc_terms)
#indd_ancestry <- paste0("genetic PC1-", indd_n_pcs)


# ---- B3. Genetic ancestry PCs: SKIPPED for now -------------------------------
indd_pc_terms <- character(0)                        # no PC terms
indd_adj      <- c("age", "sex", "pmi", "apoe_e4")   # covariates for the outcome model
indd_ancestry <- "none"                              # label used in output tables



# ---- B4. Groups ---------------------------------------------------------------
indd_groups <- list(
  "All autopsies"        = !is.na(indd_cerad),
  "Clinical Probable AD" = has(clinDx, "Probable Alzheimer's Disease"),
  "Neuropath AD"         = has(npDx, "Alzheimer")
)
sapply(indd_groups, sum, na.rm = TRUE)


pass   <- indd_groups[["Neuropath AD"]] & complete.cases(indd_covs[, c("y", "A", indd_adj)]) &
  indd_covs$sex %in% c("Male", "Female")
passed <- data.frame(INDDID = spreadTable$INDDID, NPDx1 = npDx)[pass, ]
cat("n =", nrow(passed), "\n")                                     # should be 619 or 350 if including ancestry PCs
print(table(passed$NPDx1))
write.csv(passed, file.path(indd_out, "MR_outcome_INDD_cases.csv"), row.names = FALSE)









## let's output a simple table with an overview of all patients



# ---- B5. Primary outcome model: ordinal CERAD, Neuropath AD ------------------
d <- indd_covs[which(indd_groups[["Neuropath AD"]] &
                       complete.cases(indd_covs[, c("y", "A", indd_adj)]) &
                       indd_covs$sex %in% c("Male", "Female")), ]
d[indd_pc_terms] <- scale(d[indd_pc_terms])             # per-SD PCs; raw scale (~0.005) distorts polr's Hessian SEs
d$yf <- factor(d$y, ordered = TRUE)                     # only CERAD levels present in this group
cat("Neuropath AD cases in model:", nrow(d), "| ancestry:", indd_ancestry, "\n")
print(table(CERAD = d$yf, A_dosage = d$A))

fit_ord <- MASS::polr(reformulate(c("A", indd_adj), "yf"), data = d, Hess = TRUE)
co_ord  <- coef(summary(fit_ord))[names(coef(fit_ord)), , drop = FALSE]
or_indd <- data.frame(term  = rownames(co_ord),
                      logOR = co_ord[, "Value"], se = co_ord[, "Std. Error"],
                      OR    = exp(co_ord[, "Value"]),
                      OR_lo = exp(co_ord[, "Value"] - 1.96 * co_ord[, "Std. Error"]),
                      OR_hi = exp(co_ord[, "Value"] + 1.96 * co_ord[, "Std. Error"]),
                      p     = 2 * pnorm(-abs(co_ord[, "t value"])), row.names = NULL)
print(or_indd, digits = 3)
cat("Cut-points:\n"); print(round(fit_ord$zeta, 2))
if (requireNamespace("brant", quietly = TRUE)) print(brant::brant(fit_ord))

# ---- B6. Sensitivity: linear CERAD (same cases, same covariates) --------------
fit_lin <- lm(reformulate(c("A", indd_adj), "y"), data = d)
print(coef(summary(fit_lin))["A", ], digits = 3)          # CERAD points per A allele





# ---- B7. Save beta_Y for the MR (ordinal, Neuropath AD) -----------------------
mr_outcome <- data.frame(cohort = "INDD", group = "Neuropath AD", model = "ordinal",
                         n = nrow(d), beta_Y = co_ord["A", "Value"], se_Y = co_ord["A", "Std. Error"],
                         p = or_indd$p[or_indd$term == "A"], ancestry_adjustment = indd_ancestry)
print(mr_outcome, digits = 3)
write.csv(mr_outcome, file.path(indd_out, "MR_outcome_CERAD_INDD.csv"), row.names = FALSE)


# ---- B7b. Comparison: same ordinal model without PCs ie is this just a power issue...  -------------------------
fit_row <- function(fit, label, n) {
  co <- coef(summary(fit))["A", ]
  data.frame(model = label, n = n, beta_Y = co[["Value"]], se_Y = co[["Std. Error"]],
             OR    = exp(co[["Value"]]),
             OR_lo = exp(co[["Value"]] - 1.96 * co[["Std. Error"]]),
             OR_hi = exp(co[["Value"]] + 1.96 * co[["Std. Error"]]),
             p     = 2 * pnorm(-abs(co[["t value"]])))
}
base_adj <- setdiff(indd_adj, indd_pc_terms)            # age, sex, pmi, apoe_e4

# Same cases as B5: the difference from B5 is due to the PCs alone
fit_sub <- MASS::polr(reformulate(c("A", base_adj), "yf"), data = d, Hess = TRUE)

# All Neuropath AD with base covariates (previous primary)
d_full <- indd_covs[which(indd_groups[["Neuropath AD"]] &
                            complete.cases(indd_covs[, c("y", "A", base_adj)]) &
                            indd_covs$sex %in% c("Male", "Female")), ]
d_full$yf <- factor(d_full$y, ordered = TRUE)
fit_full  <- MASS::polr(reformulate(c("A", base_adj), "yf"), data = d_full, Hess = TRUE)

pc_compare <- rbind(
  fit_row(fit_full, "All Neuropath AD, no PCs",          nrow(d_full)),
  fit_row(fit_sub,  "PC subset, no PCs",                 nrow(d)),
  fit_row(fit_ord,  paste0("PC subset, ", indd_ancestry), nrow(d)))
print(pc_compare, digits = 3)
write.csv(pc_compare, file.path(indd_out, "MR_outcome_CERAD_INDD_PCcompare.csv"), row.names = FALSE)



# ---- B8. Ancestry PCs by rs199347 dosage --------------------------------------
geno_cols <- c(GG = "#fcae91", AG = "#ef3b2c", AA = "#67000d")
d$geno <- factor(c("GG", "AG", "AA")[d$A + 1], levels = names(geno_cols))   # A = T(=A) allele dosage

ct  <- cor.test(d$A, d$PC1)
sub <- sprintf("PC1 vs A dosage: r = %.2f, p = %.1e (n = %d)", ct$estimate, ct$p.value, nrow(d))

p_scatter <- ggplot(d, aes(PC1, PC2, colour = geno)) +
  geom_point(size = 1.2, alpha = 0.8) +
  scale_colour_manual(values = geno_cols, name = "rs199347") +
  labs(x = "PC1 (SD)", y = "PC2 (SD)") +
  theme_bw(base_size = 9)



print(p_scatter)
ggsave(file.path(indd_out, "INDD_PC_by_rs199347.pdf"), p_pc, width = 180, height = 80, units = "mm")












# ---- B7c. Two-sample MR from the live outcome fit  --------
expo <- read.csv(file.path(out_dir, "MR_exposure_GPNMB.csv"))   # SEA-AD exposure, n = 80
stopifnot(nrow(expo) == 1, expo$n == 80)

bx <- expo$beta_X;            sx <- expo$se_X                   # SNP -> GPNMB (SD per A allele)
by <- co_ord["A", "Value"];   sy <- co_ord["A", "Std. Error"]   # SNP -> CERAD (log-odds per A allele), from B5
zq <- qnorm(0.975)

theta <- by / bx                                                # causal log-OR per SD GPNMB
se_d1 <- sy / abs(bx)                                           # first-order delta: beta_X treated as fixed (TwoSampleMR default)
se_d2 <- sqrt(sy^2 / bx^2 + by^2 * sx^2 / bx^4)                 # second-order delta: adds beta_X uncertainty
a     <- bx^2 - zq^2 * sx^2                                     # Fieller; bounded only if F > 3.84
disc  <- (by * bx)^2 - a * (by^2 - zq^2 * sy^2)
fl    <- if (a > 0) (by * bx + c(-1, 1) * sqrt(disc)) / a else c(-Inf, Inf)

mr_live <- data.frame(
  method = c("Delta, first-order", "Delta, second-order", "Fieller"),
  n_X = expo$n, n_Y = nrow(d), ancestry_INDD = indd_ancestry,
  OR    = exp(theta),
  OR_lo = exp(c(theta - zq * se_d1, theta - zq * se_d2, fl[1])),
  OR_hi = exp(c(theta + zq * se_d1, theta + zq * se_d2, fl[2])),
  p     = c(2 * pnorm(-abs(theta / se_d1)),                     # equals the SNP-outcome p
            2 * pnorm(-abs(theta / se_d2)),
            2 * pnorm(-abs(by / sy))),                          # Fieller-consistent p (= SNP-outcome test)
  F_exposure = (bx / sx)^2)
print(mr_live, digits = 3)











#ok nice, overall this is shows a significant effect at p=.0362.
# ==============================================================================
# ---- B8. Figure: Braak (B score), Thal (A score), CERAD by rs199347 ----------
#          INDD, Neuropath AD donors
# ==============================================================================
# Builds three stacked proportion bar plots (one per pathology measure) by
# rs199347 genotype (GG / AG / AA), fits the same adjusted ordinal regression
# for each measure, and writes the stats table plus the combined Fig 8B PDF.
# ------------------------------------------------------------------------------
library(patchwork)

# ---- B8a. Donor set ----------------------------------------------------------
# ad_mask = which INDD rows go into the plots and models.
# Default: all Neuropath AD donors (NPDx1 contains "Alzheimer"). Bars then show
#   every donor with a genotype + that score; ORs drop incomplete covariates.
# Alternative: uncomment the second line (after running B9) to restrict the
#   bars to the 619 model donors, so figure n's match the supplementary table.
ad_mask <- indd_groups[["Neuropath AD"]]
# ad_mask <- keep

# Sanity check: partial match ("Alzheimer") vs exact match should give the same n.
# If they differ, another NPDx1 value contains "Alzheimer" and needs a look.
cat("has('Alzheimer'):", sum(ad_mask, na.rm = TRUE),
    "| exact NPDx1 match:", sum(npDx == "Alzheimer's disease", na.rm = TRUE), "\n")

# ---- B8b. Genotype labels ----------------------------------------------------
# INDD reports rs199347 on the opposite strand to SEA-AD (T/C vs A/G).
# T = A and C = G, so relabel INDD genotypes to SEA-AD's A/G for the figure.
geno_AG <- factor(c(CC = "GG", CT = "AG", TT = "AA")[as.character(indd_geno)],
                  levels = c("GG", "AG", "AA"))

# ---- B8c. Braak: convert full stage (0-VI) to NIA-AA B score (0-3) -----------
# Braak06 = full Braak stage (0-VI). Braak03 = NIA-AA B score (0-3), recorded
# for some donors without full staging. They can't be mixed as-is, so collapse
# Braak06 onto the B scale and fill remaining gaps from Braak03:
#   B0 = stage 0 | B1 = I-II | B2 = III-IV | B3 = V-VI
b06 <- cleanScore(spreadTable$Braak06)
b03 <- cleanScore(spreadTable$Braak03)
b06[!b06 %in% 0:6] <- NA                      # guard: out-of-range values -> NA
b03[!b03 %in% 0:3] <- NA

bscore <- c(0, 1, 1, 2, 2, 3, 3)[b06 + 1]     # lookup: stage 0..6 -> B 0..3


cat("\nAgreement where both recorded (rows = collapsed Braak06, cols = Braak03):\n")
print(table(from_Braak06 = bscore, Braak03 = b03))

bscore <- ifelse(is.na(bscore), b03, bscore)  # fill gaps from the recorded B score

# How many Neuropath AD donors the conversion recovers
cat("\nNeuropath AD with B score:", sum(!is.na(bscore[ad_mask %in% TRUE])),
    "| from Braak06:", sum(!is.na(b06[ad_mask %in% TRUE])),
    "| added from Braak03:", sum(is.na(b06[ad_mask %in% TRUE]) & !is.na(b03[ad_mask %in% TRUE])), "\n")

# ---- B8d. Pathology measures -------------------------------------------------
# One entry per panel: column, allowed levels, axis labels, fill colors.
#   Braak : NIA-AA B score from B8c (B0-B3)
#   Thal  : ABeta column = NIA-AA A score (A0-A3), i.e. grouped Thal phase
#   CERAD : neuritic plaque score (0-3)
measures <- list(
  Braak = list(title = "Braak (B score)", score = bscore, levels = 0:3,
               labels = c("B0", "B1", "B2", "B3"),
               colors = c("#FFFFFF", "#A9B7D3", "#5C6F9A", "#22335F")),
  Thal  = list(title = "Grouped Thal", score = cleanScore(spreadTable$ABeta), levels = 0:3,
               labels = c("A0", "A1", "A2", "A3"),
               colors = c("#FFFFFF", "#D49A94", "#B04E4E", "#8C2523")),
  CERAD = list(title = "CERAD score", score = indd_cerad, levels = 0:3,
               labels = c("Absent", "Sparse", "Moderate", "Frequent"),
               colors = c("#F1F7EC", "#A8CDA8", "#5E9E6E", "#2E6B40"))
)

# Print the raw distribution of each score in the donor set (NA = not recorded)
for (m in names(measures)) {
  cat("\n", m, "in Neuropath AD:\n")
  print(table(measures[[m]]$score[ad_mask], useNA = "ifany"))
}

# ---- B8e. Ordinal regression per measure (same model as B5) ------------------
# score ~ A-allele dosage + age + sex + PMI + APOE e4 (indd_adj), proportional
# odds (MASS::polr). Complete cases only, sex restricted to Male/Female.
# Returns the OR per A allele with Wald 95% CI and p.
fit_measure <- function(m) {
  d <- data.frame(indd_covs[, c("A", indd_adj)], y = m$score)[ad_mask, ]
  d <- d[complete.cases(d) & d$sex %in% c("Male", "Female"), ]
  d$yf <- factor(d$y, ordered = TRUE)
  co <- coef(summary(MASS::polr(reformulate(c("A", indd_adj), "yf"), data = d, Hess = TRUE)))["A", ]
  data.frame(n_model = nrow(d), logOR = co[[1]], se = co[[2]], OR = exp(co[[1]]),
             OR_lo = exp(co[[1]] - 1.96 * co[[2]]), OR_hi = exp(co[[1]] + 1.96 * co[[2]]),
             p = 2 * pnorm(-abs(co[[3]])))
}
fig_stats <- bind_rows(lapply(measures, fit_measure), .id = "measure")
print(fig_stats, digits = 3)
write.csv(fig_stats, file.path(indd_out, "INDD_NeuropathAD_pathology_by_genotype_ordinal.csv"), row.names = FALSE)

# ---- B8f. Panels -------------------------------------------------------------
# Significance label for the subtitle
p_label <- function(p) if (p < 0.001) "(***)" else if (p < 0.01) "(**)" else if (p < 0.05) "(*)" else sprintf("(P = %.2g)", p)

# One stacked bar panel: proportion of donors in each score level, by genotype.
# Bar n's = donors with a genotype and this score (NOT the model n, see B9b).
# show_y = TRUE only for the leftmost panel, so the y-axis title appears once.
make_panel <- function(m, st, show_y) {
  d <- data.frame(g = geno_AG, y = m$score)[ad_mask & !is.na(geno_AG) & !is.na(m$score), ]
  d$y <- factor(d$y, m$levels, m$labels)
  n   <- table(d$g)
  ggplot(d, aes(g, fill = y)) +
    geom_bar(position = position_fill(reverse = TRUE), width = 0.6, colour = "black", linewidth = 0.6) +
    scale_fill_manual(values = setNames(m$colors, m$labels), breaks = levels(droplevels(d$y))) +
    scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
    scale_x_discrete(labels = function(b) sprintf("%s\n(n = %d)", b, as.integer(n[b]))) +
    labs(title = m$title, subtitle = sprintf("OR %.2f per A allele %s", st$OR, p_label(st$p)),
         x = NULL, y = if (show_y) "AD donors (%) in INDD" else NULL, fill = NULL) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_classic(base_size = 12, base_family = "Arial") +
    theme(plot.title    = element_text(hjust = 0.5, size = 15),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          axis.line     = element_line(linewidth = 1),
          axis.ticks    = element_line(linewidth = 1),
          axis.text     = element_text(colour = "black"),
          legend.position = "bottom")
}

# ---- B8g. Assemble and save Fig 8B -------------------------------------------
# Pair each measure with its row of fig_stats, then lay the panels out side by side.
panels <- Map(make_panel, measures, split(fig_stats, fig_stats$measure)[names(measures)],
              seq_along(measures) == 1)
fig8b  <- wrap_plots(panels, nrow = 1)
ggsave(file.path(indd_out, "Fig8B_INDD_NeuropathAD_by_rs199347.pdf"), fig8b,
       width = 10, height = 5.5, device = cairo_pdf)
fig8b




# ---- B9d-1. Filtered cohort: donors in the CERAD (MR outcome) model ----------
cc <- d[d$CERAD_status == "Included", ]          # should be 619
n  <- nrow(cc)
cat("Filtered cohort n =", n, "\n")

# Helpers: one row = Section | Characteristic | Value
npct <- function(x, lv) sprintf("%d (%.1f%%)", sum(x %in% lv), 100 * mean(x %in% lv))
msd  <- function(x) sprintf("%.1f (%.1f)", mean(x), sd(x))
row  <- function(sec, item, val) data.frame(Section = sec, Characteristic = item, Value = val)
cats <- function(sec, x, lv, lab) row(sec, lab, sapply(lv, function(v) npct(x, v)))

a_dosage <- c(GG = 0, AG = 1, AA = 2)[as.character(cc$rs199347)]   # A alleles per donor

# ---- B9d-2. Overview sheet ---------------------------------------------------
# Percentages are out of the filtered cohort n. NA in a score = not recorded.
overview <- rbind(
  row("Cohort", "N", as.character(n)),
  
  # Instrument
  cats("rs199347, n (%)", cc$rs199347, c("GG", "AG", "AA"), c("GG", "AG", "AA")),
  row("rs199347, n (%)", "A allele frequency", sprintf("%.2f", mean(a_dosage) / 2)),
  
  # Covariates
  row("Demographics", "Age at death, mean (SD)", msd(cc$age)),
  row("Demographics", "Male, n (%)",   npct(cc$sex, "Male")),
  row("Demographics", "Female, n (%)", npct(cc$sex, "Female")),
  row("Demographics", "Male:Female ratio",
      sprintf("%.2f", sum(cc$sex == "Male") / sum(cc$sex == "Female"))),
  row("Demographics", "PMI, mean (SD)", msd(cc$pmi)),
  cats("APOE e4 alleles, n (%)", cc$apoe_e4, 0:2, c("0", "1", "2")),
  row("APOE e4 alleles, n (%)", "e4 carriers (1 or 2)", npct(cc$apoe_e4, 1:2)),
  
  # Outcome
  cats("CERAD, n (%)", cc$CERAD, 0:3, c("Absent", "Sparse", "Moderate", "Frequent")),
  
  # Other pathology (descriptive, not in the MR)
  cats("Braak B score, n (%)", cc$B_score, c(0:3, NA), c("B0", "B1", "B2", "B3", "Not available")),
  cats("Braak B score source, n (%)", cc$B_source, c("Braak06", "Braak03 only", "None"),
       c("From Braak06 (collapsed)", "From Braak03 only", "None")),
  cats("Thal A score, n (%)", cc$A_score, c(0:3, NA), c("A0", "A1", "A2", "A3", "Not available")),
  
  row("Note", "Model",
      "Ordinal regression: CERAD ~ A dosage + age + sex + PMI + APOE e4; not ancestry-adjusted (PCs pending)")
)
print(overview, row.names = FALSE)



# ---- B9d-4. Donor sheet ------------------------------------------------------
donor_sheet <- data.frame(
  INDDID          = d$INDDID,
  NPDx1           = d$NPDx1,
  rs199347        = as.character(d$rs199347),   # A/G labels (INDD T = A)
  A_dosage        = indd_covs$A[ad],            # instrument as entered in the model (0/1/2)
  Age_at_death    = d$age,
  Sex             = d$sex,
  PMI             = d$pmi,
  APOE_e4_alleles = d$apoe_e4,
  CERAD           = d$CERAD,
  Braak06         = d$Braak06,                  # raw, 0-6
  Braak03         = d$Braak03,                  # raw, 0-3
  B_score_used    = d$B_score,                  # collapsed Braak06, else Braak03
  B_score_source  = d$B_source,
  A_score         = d$A_score,                  # grouped Thal, 0-3
  CERAD_model     = d$CERAD_status,             # "Included" or first reason dropped
  Braak_model     = d$Braak_status,
  Thal_model      = d$Thal_status
)

# ---- B9d-5. Write workbook ---------------------------------------------------
sheets <- list(Overview = overview, Donors = donor_sheet)
wb  <- createWorkbook()
hdr <- createStyle(textDecoration = "bold")
for (s in names(sheets)) {
  addWorksheet(wb, s)
  writeData(wb, s, sheets[[s]], headerStyle = hdr)
  freezePane(wb, s, firstRow = TRUE)                       # header stays visible when scrolling
  setColWidths(wb, s, cols = seq_along(sheets[[s]]), widths = "auto")
}
saveWorkbook(wb, file.path(indd_out, "MR_outcome_INDD_cohort.xlsx"), overwrite = TRUE)
print(overview, row.names = FALSE)





# =============================================================================
# PART C - Two-sample MR: SEA-AD exposure (beta_X) + INDD outcome (beta_Y)
# =============================================================================
expo <- read.csv(file.path(out_dir,  "MR_exposure_GPNMB.csv"))     # from SEA-AD step 7
outc <- read.csv(file.path(indd_out, "MR_outcome_CERAD_INDD.csv"))  # from B7 above
stopifnot(nrow(expo) == 1, nrow(outc) == 1)
print(expo, digits = 3); print(outc, digits = 3)                    # expo n should be 80

wald_mr <- function(bx, sx, by, sy, zq = qnorm(0.975)) {
  b  <- by / bx
  se <- sqrt(sy^2 / bx^2 + by^2 * sx^2 / bx^4)                      # second-order delta method
  a  <- bx^2 - zq^2 * sx^2                                          # Fieller
  d  <- (by * bx)^2 - a * (by^2 - zq^2 * sy^2)
  fl <- if (a > 0) (by * bx + c(-1, 1) * sqrt(d)) / a else c(-Inf, Inf)
  data.frame(logOR_MR = b, se_logOR_MR = se, OR_MR = exp(b),
             OR_lo_delta   = exp(b - zq * se), OR_hi_delta   = exp(b + zq * se),
             OR_lo_fieller = exp(fl[1]),       OR_hi_fieller = exp(fl[2]),
             p_MR = 2 * pnorm(-abs(b / se)), F_exposure = (bx / sx)^2)
}

mr_two <- data.frame(n_X = expo$n, n_Y = outc$n,
                     beta_X = expo$beta_X, se_X = expo$se_X,
                     beta_Y = outc$beta_Y, se_Y = outc$se_Y,
                     ancestry_INDD = outc$ancestry_adjustment,
                     wald_mr(expo$beta_X, expo$se_X, outc$beta_Y, outc$se_Y))
print(t(mr_two), digits = 3)
write.csv(mr_two, file.path(out_dir, "MR_result_two_sample.csv"), row.names = FALSE)







## ok at the tail end here let's regenerate figure 8A with the new OR models




# =============================================================================
# 13. Fig 8A - left: microglial GPNMB eQTL (step 5 data, 80 donors)
# =============================================================================
library(patchwork)
g_row <- filter(stats, gene == "GPNMB")
stars <- function(p) as.character(cut(p, c(-Inf, 1e-4, 1e-3, 0.01, 0.05, Inf),
                                      c("****", "***", "**", "*", "ns")))
y_top <- max(z$z_GPNMB) + 0.4-

p_eqtl <- ggplot(z, aes(rs199347, z_GPNMB, fill = rs199347)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.8) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.8) +
  annotate("segment", x = 1, xend = 3, y = y_top, yend = y_top, linewidth = 0.8) +
  annotate("text", x = 2, y = y_top + 0.15, vjust = 0, size = 4.5,
           label = sprintf("\u03b2 per A allele = %.2f (%s)", g_row$beta_SD_per_A, stars(g_row$p))) +
  scale_fill_manual(values = c(GG = "#DEEBF7", AG = "#9ECAE1", AA = "#4F7CAC"), guide = "none") +
  labs(x = "rs199347 genotype", y = "Microglial GPNMB (z-score) in SEA-AD") +
  theme_classic(base_size = 12) +
  theme(axis.line = element_line(linewidth = 1), axis.text = element_text(colour = "black"))
p_eqtl

# =============================================================================
# 14. Fig 8A - right: % GPNMB+ microglia within each state
# =============================================================================
library(UCell)

# 14a. Module signatures: top 20 genes per module, grey excluded
mods <- read.csv("F:/ConsensussMappingHCvsDisease/Consensus_modules_top50_long.csv")
print(head(mods)); print(names(mods))                   # confirm the column names below
gene_col <- "gene_name"; mod_col <- "module"
sigs <- mods %>%
  filter(.data[[mod_col]] != "grey") %>%
  group_by(.data[[mod_col]]) %>%
  { if ("kME" %in% names(mods)) slice_max(., kME, n = 20, with_ties = FALSE) else slice_head(., n = 20) } %>%
  { split(.[[gene_col]], .[[mod_col]]) }
sigs <- lapply(sigs, intersect, rownames(obj_main))
print(sapply(sigs, length))                             # each should be ~20

# 14b. Score every main-region nucleus (all donors, so module calls don't depend on the analysis set)
obj_main <- AddModuleScore_UCell(obj_main, features = sigs, ncores = 4)
ucols    <- paste0(names(sigs), "_UCell")

# 14c. State per nucleus: top module if its z >= 1, else unassigned
sc     <- scale(as.matrix(obj_main@meta.data[, ucols]))
top    <- sub("_UCell$", "", colnames(sc)[max.col(sc, ties.method = "first")])
call   <- ifelse(apply(sc, 1, max) >= 1, top, "unassigned")
state  <- case_when(call == "brown"                ~ "GNDAM",
                    call %in% c("yellow", "black") ~ "Homeostatic",
                    TRUE                           ~ "Other modules")
cells <- data.frame(donor     = obj_main[[donor_col, drop = TRUE]],
                    state     = state,
                    GPNMB_pos = counts["GPNMB", ] > 0)
print(round(100 * prop.table(table(call)), 1))          # module call distribution
print(round(100 * prop.table(table(state)), 1))

# 14d. Per donor x state: GPNMB+ out of total, analysis donors only
pos <- cells %>%
  filter(donor %in% z$donor) %>%
  group_by(donor, state) %>%
  summarise(n_pos = sum(GPNMB_pos), n = n(), .groups = "drop") %>%
  mutate(pct = 100 * n_pos / n) %>%
  inner_join(select(z, donor, rs199347, A_dosage, age, sex, n_nuclei, apoe_e4, all_of(pc_terms)), by = "donor")

# 14e. Model per state: quasibinomial, step 5 covariates
f_pos <- as.formula(paste("cbind(n_pos, n - n_pos) ~", paste(rhs, collapse = " + ")))
state_stats <- bind_rows(lapply(c("GNDAM", "Homeostatic", "Other modules"), function(s) {
  d  <- filter(pos, state == s)
  co <- coef(summary(glm(f_pos, family = quasibinomial, data = d)))["A_dosage", ]
  m  <- tapply(d$pct, d$rs199347, mean)
  data.frame(state = s, n_donors = nrow(d), OR_per_A = exp(co[[1]]), p = co[[4]],
             fold_AA_GG = m[["AA"]] / m[["GG"]])
}))
print(state_stats, digits = 3)
write.csv(state_stats, file.path(out_dir, "GPNMBpos_by_state_genotype.csv"), row.names = FALSE)

# 14f. Plot: donor mean +/- SEM per genotype
summ <- pos %>% group_by(state, rs199347) %>%
  summarise(mean = mean(pct), sem = sd(pct) / sqrt(n()), .groups = "drop")
state_cols <- c(GNDAM = "#7D5A33", Homeostatic = "#E2B84A", `Other modules` = "#9E9E9E")
lab <- state_stats %>%
  mutate(label = sprintf("%s  \u00d7%.1f, P %s", state, fold_AA_GG, format(signif(p, 1), scientific = TRUE))) %>%
  left_join(filter(summ, rs199347 == "AG"), by = "state") %>%
  mutate(y = mean + c(GNDAM = -7, Homeostatic = -4.5, `Other modules` = 6)[state])   # nudge as needed

p_pos <- ggplot(summ, aes(rs199347, mean, colour = state, group = state)) +
  geom_line(linewidth = 1.6) +
  geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem), width = 0.12, linewidth = 1) +
  geom_text(data = lab, aes(x = 2, y = y, label = label), fontface = "bold", size = 4.5, show.legend = FALSE) +
  scale_colour_manual(values = state_cols, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "rs199347 genotype", y = "GPNMB+ microglia (%) in SEA-AD") +
  theme_classic(base_size = 12) +
  theme(axis.line = element_line(linewidth = 1), axis.text = element_text(colour = "black"))

fig8a <- p_eqtl | p_pos
ggsave(file.path(out_dir, "Fig8A_eQTL_and_GPNMBpos_n80.pdf"), fig8a, width = 11, height = 5)
fig8a






# ==============================================================================
# ---- B11. Regional Abeta ratings, filtered cohort: Excel export --------------
# ==============================================================================
# Sheet 1 "Overview": brain region | Abeta rating mean (SD) across the cohort
# Sheet 2 "Donors"  : one row per donor (no INDDID), one column per region
# Cohort = cc from B9d (619 donors in the CERAD model).
# ------------------------------------------------------------------------------
library(openxlsx)

pathTotTable <- as.data.frame(readxl::read_excel("G:/InqueryDatasets/FinalizedSets/allPathData_Cerad_Ammended.xlsx",
                                                 guess_max = 1e5))
dim(pathTotTable)
head(grep("AntibodyPlaques", names(pathTotTable), value = TRUE))   # expect AmygAntibodyPlaques, DGAntibodyPlaques, ...

# ---- B11a. Rating conversion (same mapping as the regional pathology script) --
# CNDR semi-quantitative ratings -> numeric; "rare" = 0.5; anything else -> NA
scorePath <- function(x) {
  map <- c("0" = 0, "none" = 0, "rare" = 0.5,
           "1" = 1, "1+" = 1, "mild" = 1,
           "2" = 2, "2+" = 2, "moderate" = 2,
           "3" = 3, "3+" = 3, "severe" = 3)
  unname(map[tolower(trimws(as.character(x)))])
}

# ---- B11b. Regions: pathTotTable abbreviation -> full name -------------------
region_names <- c(
  Amyg = "Amygdala",              DG   = "Dentate gyrus",        CS  = "Hippocampus",
  EC   = "Entorhinal cortex",     MF   = "Middle frontal cortex", Ang = "Angular gyrus",
  SMT  = "Superior/middle temporal cortex", TS = "Temporal sulcus", Cing = "Cingulate cortex",
  OC   = "Occipital cortex",      MC   = "Motor cortex",         OFC = "Orbitofrontal cortex",
  CP   = "Caudate/putamen",       GP   = "Globus pallidus",      MB  = "Mammillary bodies",
  SN   = "Substantia nigra",      Pons = "Pons",                 LC  = "Locus coeruleus",
  Med  = "Medulla",               CB   = "Cerebellum",           SC  = "Spinal cord"
)
ab_col  <- paste0(names(region_names), "AntibodyPlaques")       # Abeta column per region
present <- names(region_names)[ab_col %in% names(pathTotTable)]
cat("Regions without an Abeta column:", setdiff(names(region_names), present), "\n")

# ---- B11c. Match filtered cohort to pathTotTable -----------------------------
cat("Duplicated INDDIDs in pathTotTable:", sum(duplicated(pathTotTable$INDDID)), "\n")  # should be 0
idx <- match(as.character(cc$INDDID), as.character(pathTotTable$INDDID))
cat("Cohort donors not found in pathTotTable:", sum(is.na(idx)), "of", nrow(cc), "\n")

# QC: raw values that scorePath() doesn't recognize (should be empty or only "unknown"-type)
raw <- tolower(trimws(unlist(pathTotTable[idx[!is.na(idx)], paste0(present, "AntibodyPlaques")])))
cat("Unmapped raw ratings:", unique(raw[!is.na(raw) & is.na(scorePath(raw))]), "\n")

# ---- B11d. Donor x region matrix (numeric ratings) ---------------------------
ab <- sapply(present, function(r) scorePath(pathTotTable[[paste0(r, "AntibodyPlaques")]])[idx])
colnames(ab) <- paste0(region_names[present], " (", present, ")")
donor_regions <- as.data.frame(ab, check.names = FALSE)         # no INDDID, per request

# ---- B11e. Overview: mean (SD) per region ------------------------------------
msd2 <- function(x) if (all(is.na(x))) NA else
  sprintf("%.2f (%.2f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
region_overview <- data.frame(
  `Brain region`                 = colnames(ab),
  `Abeta plaque rating, mean (SD)` = apply(ab, 2, msd2),
  check.names = FALSE, row.names = NULL
)
print(region_overview, row.names = FALSE)

# ---- B11f. Write workbook ----------------------------------------------------
sheets <- list(Overview = region_overview, Donors = donor_regions)
wb  <- createWorkbook()
hdr <- createStyle(textDecoration = "bold")
for (s in names(sheets)) {
  addWorksheet(wb, s)
  writeData(wb, s, sheets[[s]], headerStyle = hdr)
  freezePane(wb, s, firstRow = TRUE)
  setColWidths(wb, s, cols = seq_along(sheets[[s]]), widths = "auto")
}
saveWorkbook(wb, file.path(indd_out, "MR_outcome_INDD_regional_Abeta.xlsx"), overwrite = TRUE)



# ok now I would like to output a table that has all of the pathological ratings listed





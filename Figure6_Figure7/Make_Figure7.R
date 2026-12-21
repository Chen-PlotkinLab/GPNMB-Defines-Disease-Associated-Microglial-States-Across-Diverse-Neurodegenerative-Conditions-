# =====================================================================================================================
# Make_Figure7.R
#
# Produces Figure 7: rs199347 (GPNMB) genotype vs. microglial GPNMB expression (SEA-AD, AMP-PD) and vs. neuropathology
# (INDD autopsy cohort), SEA-AD CERAD by genotype, and the two-sample Mendelian randomization (SEA-AD -> INDD CERAD).
#
# Run order: run SEAAD_Clinical_Build.R and AMPPD_Clinical_Build.R first; they write the donor- and cell-level
# tables this script reads from outputs/. Make_Figure7_tables.R is not needed for this figure.
# Also run Make_SEAAD_pseudobulk.R once: it writes SEAAD_microglia_pseudobulk.csv (microglial pseudobulk GPNMB per donor,
# MTG/DFC/MEC, BAMs removed; MendelianRandomizationWorkflow.R steps 1-3), used for the eQTL (Fig. 7a left), Fig. 7c and the MR.
#
# Outputs (written to out7 unless noted):
#   Genotype_Expression_SEAAD.pdf, Genotype_Expression_AMPPD.pdf, Genotype_Expression_stats.csv
#   AD_Pathology_INDD.pdf, AD_pathology_stats.csv, AD_Pathology_SEAAD.pdf (Fig. 7c = CERAD panel)
#   MR_exposure_GPNMB.csv, MR_result_two_sample.csv
#   Cartoon_Abeta_beta_per_allele_{AD,LBD,merged}.pdf, ThalPhases_{phase,region}_betas.csv, ThalPhases_stacked_all_phases.pdf
#   Forest_aSyn_brainstem.pdf, Forest_stats_aSyn_brainstem.csv
# =====================================================================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readxl); library(ggplot2); library(patchwork)
  library(MASS); library(lme4); library(lmerTest); library(ggseg); library(ggnewscale); library(data.table)
})
select <- dplyr::select

# ---------------------------------------------------------- CONFIG ------------------------------------------------------------
# Set GPNMB_INPUT_ROOT to the folder holding the inputs, or edit the default below.
root     <- Sys.getenv("GPNMB_INPUT_ROOT", "inputs-selected")
in_indd  <- file.path(root, "INDD")                 # INDD autopsy + regional pathology workbooks
out_root <- file.path(root, "outputs")              # every output goes under here
built    <- out_root                                # SEAAD/AMPPD_dataset.xlsx and *_cells.csv.gz from the two *_Clinical_Build.R scripts
out7     <- file.path(out_root, "Figure7")          # Figure 7 panels and stats
outS     <- file.path(out_root, "Supplement")       # supplementary panel
for (d in c(out7, outS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# required inputs; a part whose inputs are missing is skipped with a message
inputs <- list(
  fig7_microglia = file.path(built, c("SEAAD_dataset.xlsx", "AMPPD_dataset.xlsx", "SEAAD_cells.csv.gz", "AMPPD_cells.csv.gz", "SEAAD_microglia_pseudobulk.csv")),
  fig7_indd      = file.path(in_indd, c("allPathSpreadData.xlsx", "allPathData_Cerad_Ammended.xlsx")))
missing <- lapply(inputs, function(f) f[!file.exists(f)])
for (k in names(missing)) if (length(missing[[k]])) message("MISSING inputs (", k, " will be skipped):\n  ", paste(missing[[k]], collapse = "\n  "))
has <- sapply(missing, length) == 0

# -------------------------------------------------------- SHARED HELPERS ------------------------------------------------------
num <- function(v) suppressWarnings(as.numeric(as.character(v)))
inddid <- function(v) sub("\\.?0+$", "", sprintf("%.2f", as.numeric(v)))       # INDD ID; the decimal suffix marks different people
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), signif(p, 2))

# rs199347: INDD codes the genotype as C/T; dose_of() returns the number of T alleles, which is counted as the A allele (TT = AA)
to_dose <- c(TT = 2, CT = 1, CC = 0)
dose_of <- function(x) unname(to_dose[sub(".*(TT|CT|CC).*", "\\1", x)])
geno_levels <- c("GG", "AG", "AA")                                               # indexed by A-allele dose + 1
geno_colours <- c(GG = "#DEEBF7", AG = "#9ECAE1", AA = "#4F7CAC")

# semi-quantitative regional pathology grades -> numeric (0, rare = 0.5, 1+ / mild = 1, 2+ / moderate = 2, 3+ / severe = 3)
score_map <- c("0" = 0, "none" = 0, "rare" = 0.5, "1" = 1, "1+" = 1, "mild" = 1, "2" = 2, "2+" = 2, "moderate" = 2, "3" = 3, "3+" = 3, "severe" = 3)
score_path <- function(x) unname(score_map[tolower(trimws(as.character(x)))])

panel_theme <- function(base = 7.5) theme_classic(base_size = base) +
  theme(axis.text = element_text(colour = "black", size = base - 1), axis.title = element_text(size = base - 0.5),
        plot.title = element_text(hjust = 0.5, size = base, face = "bold"), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), strip.background = element_blank(), strip.text = element_text(face = "bold", size = base))

save_pdf <- function(plot, file, w, h) { ggsave(file, plot, width = w, height = h, units = "mm", device = cairo_pdf); print(plot); invisible(plot) }   # w, h in mm

# =====================================================================================================================
# FIGURE 7
# =====================================================================================================================
# ---- data shared by the INDD panels ----
load_indd <- function() {
  spread <- read_excel(file.path(in_indd, "allPathSpreadData.xlsx"), guess_max = 5000) %>%
    mutate(INDDID = inddid(INDDID)) %>% distinct(INDDID, .keep_all = TRUE)
  wide <- read_excel(file.path(in_indd, "allPathData_Cerad_Ammended.xlsx"), guess_max = 5000)
  list(spread = spread, wide = wide)
}

# ---- Genotype_Expression_SEAAD / Genotype_Expression_AMPPD ---------------------------------------------------------------
# left: microglial GPNMB (z) by genotype (donors with >= 10 nuclei);  right: % GPNMB+ nuclei by cell state (GNDAM = brown module; Homeostatic = yellow + black)
fig7_expression <- function() {
  read_donors <- function(f) read_excel(file.path(built, f), sheet = "donor") %>% filter(!is.na(rs199347), n_nuclei >= 10) %>%
    mutate(sex = factor(sex), GPNMB_z = as.numeric(scale(GPNMB)))
  cohorts <- list("SEA-AD" = read_donors("SEAAD_dataset.xlsx"), "AMP-PD" = read_donors("AMPPD_dataset.xlsx"))
  covariates <- c("SEA-AD" = "age + sex + pmi + apoe_e4", "AMP-PD" = "age + sex + PD")
  # SEA-AD left panel = the MR exposure (MendelianRandomizationWorkflow.R step 5): pseudobulk GPNMB, donors with >= 50 nuclei,
  # z(expr) ~ A + age + sex + PMI + log(n_nuclei) + APOE e4 dose (no ancestry PCs: keeps all 84 donors)
  pseudobulk <- read.csv(file.path(built, "SEAAD_microglia_pseudobulk.csv"))
  eqtl_donors <- cohorts[["SEA-AD"]] %>% select(-GPNMB_z) %>% inner_join(pseudobulk, by = "donor", suffix = c("", "_pb")) %>%
    filter(n_nuclei_pb >= 50) %>% mutate(GPNMB_z = as.numeric(scale(GPNMB_logCPM)))
  left_data <- list("SEA-AD" = eqtl_donors, "AMP-PD" = cohorts[["AMP-PD"]])
  left_covariates <- c("SEA-AD" = "age + sex + pmi + log(n_nuclei_pb) + apoe_e4_dose", "AMP-PD" = "age + sex + PD")
  # per-nucleus module assignment (all regions) and GPNMB expression from the build outputs
  read_cells <- function(f, module_col) fread(file.path(built, f), select = c("donor", "region", module_col, "GPNMB")) %>% as.data.frame() %>% rename(module = all_of(module_col))
  cells <- bind_rows(read_cells("SEAAD_cells.csv.gz", "module_allregions") %>% mutate(cohort = "SEA-AD"),
                     read_cells("AMPPD_cells.csv.gz", "module") %>% mutate(cohort = "AMP-PD"))
  cells$state <- ifelse(cells$module == "brown", "GNDAM", ifelse(cells$module %in% c("yellow", "black"), "Homeostatic", "Other"))
  state_colours <- c(GNDAM = "#8B5A2B", Homeostatic = "#E8B83A", Other = "#9E9E9E")
  files <- c("SEA-AD" = "Genotype_Expression_SEAAD", "AMP-PD" = "Genotype_Expression_AMPPD")
  theme_e <- panel_theme(7) + theme(plot.subtitle = element_text(hjust = 0.5, size = 6), legend.key.size = unit(2.5, "mm"),
                                    legend.text = element_text(size = 5.5), legend.title = element_blank())
  stats_out <- data.frame()
  for (cohort in names(cohorts)) {
    d <- cohorts[[cohort]]
    dl <- left_data[[cohort]]; dl$genotype <- factor(dl$rs199347, geno_levels)
    fit <- summary(lm(as.formula(paste("GPNMB_z ~ rs199347_A_dosage +", left_covariates[[cohort]])), data = dl))$coefficients["rs199347_A_dosage", ]
    if (cohort == "SEA-AD") write.csv(data.frame(n = nrow(dl), beta_X = fit[[1]], se_X = fit[[2]], F_stat = fit[[3]]^2, p = fit[[4]]),
                                      file.path(out7, "MR_exposure_GPNMB.csv"), row.names = FALSE)   # denominator of the MR
    d$genotype <- factor(d$rs199347, geno_levels)
    stats_out <- rbind(stats_out, data.frame(cohort = cohort, measure = "GPNMB z-score", state = "All microglia", beta = fit[[1]], fold_AA_vs_GG = NA, p = fit[[4]]))
    left <- ggplot(dl, aes(genotype, GPNMB_z, fill = genotype)) + geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) +
      geom_jitter(width = 0.15, height = 0, size = 0.7, alpha = 0.7) + scale_fill_manual(values = geno_colours, guide = "none") +
      labs(x = "rs199347 genotype", y = "Microglial GPNMB (z-score)", title = cohort, subtitle = paste0("\u03b2 = ", sprintf("%.2f", fit[[1]]), " per A, P = ", fmt_p(fit[[4]]))) + theme_e
    pos <- cells %>% filter(cohort == !!cohort, !is.na(GPNMB)) %>% group_by(donor, state) %>% summarise(pct = 100 * mean(GPNMB > 0), n = n(), .groups = "drop") %>%
      filter(n >= 20) %>% inner_join(d %>% select(donor, rs199347, rs199347_A_dosage, age, sex, any_of(c("pmi", "apoe_e4", "PD"))), by = "donor") %>%
      mutate(genotype = factor(rs199347, geno_levels))
    labels <- c()
    for (s in names(state_colours)) {
      ds <- filter(pos, state == s)
      f <- summary(lm(as.formula(paste("pct ~ rs199347_A_dosage +", covariates[[cohort]])), data = ds))$coefficients["rs199347_A_dosage", ]
      fold <- mean(ds$pct[ds$genotype == "AA"]) / mean(ds$pct[ds$genotype == "GG"])
      stats_out <- rbind(stats_out, data.frame(cohort = cohort, measure = "GPNMB+ microglia (%)", state = s, beta = f[[1]], fold_AA_vs_GG = fold, p = f[[4]]))
      labels[s] <- sprintf("%s  \u00d7%.1f, P %s", s, fold, fmt_p(f[[4]]))
    }
    means <- pos %>% group_by(state, genotype) %>% summarise(mean = mean(pct), se = sd(pct) / sqrt(n()), .groups = "drop")
    right <- ggplot(means, aes(genotype, mean, colour = state, group = state)) +
      geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.12, linewidth = 0.35) + geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
      scale_colour_manual(values = state_colours, labels = labels) + labs(x = "rs199347 genotype", y = "GPNMB+ microglia (%)", title = cohort) +
      theme_e + theme(legend.position = "bottom", legend.direction = "vertical")
    save_pdf(left | right, file.path(out7, paste0(files[[cohort]], ".pdf")), 180, 90)
  }
  write.csv(stats_out, file.path(out7, "Genotype_Expression_stats.csv"), row.names = FALSE)
}

# ---- AD pathology by genotype: INDD primary AD (Figure 7b) and SEA-AD eQTL donors (Figure 7c, CERAD) ---------------------
# ordinal logistic regression, stage ~ A + age + sex + PMI + APOE e4 (number of alleles); amyloid = A score grouped from Thal (0 | 1-2 | 3 | 4-5)
# SEA-AD: same donors as the eQTL, stage ~ A + age + sex + log(n_nuclei) + APOE e4 (MendelianRandomizationWorkflow.R step 10)
fig7_ad_pathology <- function(indd) {
  outcomes <- list(
    Braak   = list(title = "Tau Progression\n(Braak Stage)", labels = c("0", "I", "II", "III", "IV", "V", "VI"), pal = c("#EAF1F8", "#08306B")),
    Amyloid = list(title = "Amyloid\n(A score, grouped Thal)", labels = c("A0", "A1", "A2", "A3"), pal = c("#FCE3D6", "#99000D")),
    Plaques = list(title = "Plaque Density\n(CERAD Score)", labels = c("Absent", "Sparse", "Moderate", "Frequent"), pal = c("#EDF8E9", "#006D2C")))
  pseudobulk <- read.csv(file.path(built, "SEAAD_microglia_pseudobulk.csv"))
  seaad <- read_excel(file.path(built, "SEAAD_dataset.xlsx"), sheet = "donor") %>% filter(!is.na(rs199347)) %>%
    inner_join(pseudobulk, by = "donor", suffix = c("", "_pb")) %>% filter(n_nuclei_pb >= 50) %>%
    mutate(genotype = factor(rs199347, geno_levels), A = rs199347_A_dosage, sex = factor(sex), apoe = apoe_e4_dose,
           Braak = match(as.character(braak), c("0", "I", "II", "III", "IV", "V", "VI")) - 1, Amyloid = c(0, 1, 1, 2, 3, 3)[num(thal) + 1],
           Plaques = match(cerad, c("Absent", "Sparse", "Moderate", "Frequent")) - 1)
  indd_ad <- indd$spread %>% mutate(A = dose_of(rs199347)) %>% filter(!is.na(A), NPDx1 == "Alzheimer's disease") %>%
    mutate(genotype = factor(geno_levels[A + 1], geno_levels), age = num(AgeatDeath), sex = factor(Sex), pmi = num(PMI), apoe_c = gsub(" ", "", APOE),
           apoe = ifelse(grepl("^E[234]/E[234]$", apoe_c), lengths(regmatches(apoe_c, gregexpr("4", apoe_c))), NA),
           Braak = num(Braak06), Amyloid = num(ABeta), Plaques = num(CERAD))
  ordinal <- function(data, o, cohort) {
    d <- data %>% filter(!is.na(.data[[o]]), !is.na(age), !is.na(sex), !is.na(pmi), !is.na(apoe)) %>% mutate(y = factor(.data[[o]], ordered = TRUE))
    model <- c("INDD" = "y ~ A + age + sex + pmi + apoe", "SEA-AD" = "y ~ A + age + sex + log(n_nuclei_pb) + apoe")[[cohort]]
    s <- coef(summary(polr(as.formula(model), data = d, Hess = TRUE)))["A", ]
    data.frame(cohort = cohort, outcome = o, logOR = s[[1]], se = s[[2]], OR = exp(s[[1]]), lo = exp(s[[1]] - 1.96 * s[[2]]), hi = exp(s[[1]] + 1.96 * s[[2]]), p = 2 * pnorm(-abs(s[[3]])), n = nrow(d))
  }
  cohorts <- list("INDD" = indd_ad, "SEA-AD" = seaad)
  stats <- do.call(rbind, lapply(names(cohorts), function(k) do.call(rbind, lapply(names(outcomes), function(o) ordinal(cohorts[[k]], o, k)))))
  stats$p_BH <- ave(stats$p, stats$cohort, FUN = function(p) p.adjust(p, "BH"))
  write.csv(stats, file.path(out7, "AD_pathology_stats.csv"), row.names = FALSE)
  theme_p <- theme_classic(base_size = 9.5) + theme(axis.text = element_text(colour = "black", size = 8.5), axis.text.x = element_text(size = 8), axis.title = element_text(size = 9.5),
                                                    plot.title = element_text(hjust = 0.5, size = 10, lineheight = 0.95), plot.subtitle = element_text(hjust = 0.5, size = 9, lineheight = 1.05), axis.line = element_line(linewidth = 0.35),
                                                    axis.ticks = element_line(linewidth = 0.35), legend.position = "bottom", legend.key.size = unit(3.5, "mm"), legend.text = element_text(size = 8.5),
                                                    legend.title = element_blank(), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"), plot.margin = margin(2, 3, 2, 2))
  header <- function(text) ggplot() + annotate("text", x = 0, y = 0, label = text, fontface = "bold", size = 3.2) + ylim(-1, 1) + theme_void() + theme(plot.margin = margin(1, 0, 1, 0))
  draw <- function(data, cohort, label, file) {
    panels <- list()
    for (i in seq_along(outcomes)) {
      o <- names(outcomes)[i]; lab <- outcomes[[o]]$labels
      d <- data %>% filter(!is.na(.data[[o]])); present <- lab[sort(unique(d[[o]])) + 1]
      cols <- setNames(colorRampPalette(outcomes[[o]]$pal)(length(lab)), lab)[present]
      d$stage <- factor(lab[d[[o]] + 1], rev(present)); counts <- table(d$genotype); s <- stats[stats$cohort == cohort & stats$outcome == o, ]
      panels[[o]] <- ggplot(d, aes(genotype, fill = stage)) + geom_bar(position = "fill", colour = "black", linewidth = 0.2, width = 0.63) +
        scale_fill_manual(values = cols, breaks = present) + scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
        scale_x_discrete(labels = paste0(names(counts), "\n(n = ", counts, ")")) +
        labs(x = "rs199347 genotype", y = if (i == 1) "Donors (%)" else NULL, title = outcomes[[o]]$title, subtitle = sprintf("OR %.2f per A allele\nP = %s", s$OR, fmt_p(s$p))) +
        guides(fill = guide_legend(nrow = 2, byrow = TRUE)) + theme_p
    }
    save_pdf(wrap_plots(panels, nrow = 1) & theme(plot.margin = margin(2, 5, 2, 2)), file, 178, 110)
  }
  draw(indd_ad, "INDD", "INDD: primary AD autopsies", file.path(out7, "AD_Pathology_INDD.pdf"))
  draw(seaad, "SEA-AD", "SEA-AD: eQTL donors", file.path(out7, "AD_Pathology_SEAAD.pdf"))
}

# ---- regional amyloid: brain cartoons (beta per A allele) and Thal-phase panel -------------------------------------------------------------
# Model (adapted from GlobalAveragePathPerRegionRework.R): score ~ A:region + region + age + sex + APOE e4 + (1 | donor), regions with >= 100 patients
# TS = thalamus/subthalamus (Phase III), MB = midbrain (Phase IV)
thal_phase <- c(MF = 1, SMT = 1, Ang = 1, OC = 1, Cing = 1, MC = 1, OFC = 1, Amyg = 2, CS = 2, DG = 2, EC = 2, CP = 3, GP = 3, TS = 3, MB = 4, Med = 4, SN = 4, Pons = 5, LC = 5, CB = 5)
build_regional_long <- function(wide, grp_pattern, regions, suffix, min_patients = 100) {
  apoe <- gsub(" ", "", wide$APOE)
  info <- data.frame(donor = wide$INDDID, A = dose_of(wide$rs199347), age = num(wide$AgeatDeath), sex = wide$Sex,
                     e4 = ifelse(grepl("^E[234]/E[234]$", apoe), lengths(regmatches(apoe, gregexpr("4", apoe))), NA))
  long <- do.call(rbind, lapply(regions, function(r) data.frame(info, region = r, score = score_path(wide[[paste0(r, suffix)]]), in_group = grepl(grp_pattern, wide$NPDx, fixed = TRUE))))
  long <- long[long$in_group & complete.cases(long) & long$sex %in% c("Male", "Female"), ]
  n_patients <- tapply(long$donor, long$region, function(x) length(unique(x)))
  long <- long[long$region %in% names(n_patients)[n_patients >= min_patients], ]
  long$phase <- paste("Phase", thal_phase[long$region])
  long
}

fig7_regional_amyloid <- function(indd) {
  wide <- indd$wide; regions <- names(thal_phase)
  groups <- c(LBD = "Lewy", AD = "Alzheimer")
  data_by_disease <- lapply(groups, function(p) build_regional_long(wide, p, regions, "AntibodyPlaques"))
  # betas per region and per phase
  region_stats <- data.frame(); phase_stats <- data.frame(); interaction_p <- c()
  for (g in names(groups)) {
    long <- data_by_disease[[g]]
    fit_common <- lmer(score ~ A + region + age + sex + e4 + (1 | donor), data = long)
    fit_phase  <- lmer(score ~ A:phase + region + age + sex + e4 + (1 | donor), data = long)
    fit_region <- lmer(score ~ A:region + region + age + sex + e4 + (1 | donor), data = long)
    cf <- summary(fit_phase)$coefficients; cf <- cf[grep("^A:phase", rownames(cf)), , drop = FALSE]
    phase_stats <- rbind(phase_stats, data.frame(disease = g, phase = sub("^A:phase", "", rownames(cf)), beta = cf[, "Estimate"], p = cf[, "Pr(>|t|)"], row.names = NULL))
    interaction_p[g] <- anova(fit_common, fit_phase)$`Pr(>Chisq)`[2]
    cf <- summary(fit_region)$coefficients; cf <- cf[grep("^A:region", rownames(cf)), , drop = FALSE]; reg <- sub("^A:region", "", rownames(cf))
    region_stats <- rbind(region_stats, data.frame(disease = g, region = reg, phase = paste("Phase", thal_phase[reg]), beta = cf[, "Estimate"], p = cf[, "Pr(>|t|)"],
                                                   n_patients = sapply(reg, function(r) length(unique(long$donor[long$region == r]))), row.names = NULL))
  }
  phase_stats$FDR <- ave(phase_stats$p, phase_stats$disease, FUN = function(p) p.adjust(p, "BH"))   # BH over the 5 phases, per disease
  write.csv(phase_stats,  file.path(out7, "ThalPhases_phase_betas.csv"), row.names = FALSE)
  write.csv(region_stats, file.path(out7, "ThalPhases_region_betas.csv"), row.names = FALSE)

  # ---- brain cartoons: LBD (orange) and AD (teal), beta per A allele per region ----
  dk_map <- list(MF = c("rostral middle frontal", "caudal middle frontal"), SMT = c("superior temporal", "middle temporal"),
                 Ang = "inferior parietal", OFC = c("lateral orbitofrontal", "medial orbitofrontal"), MC = "precentral",
                 OC = c("lateral occipital", "cuneus", "pericalcarine", "lingual"),
                 Cing = c("rostral anterior cingulate", "caudal anterior cingulate", "posterior cingulate", "isthmus cingulate"), EC = "entorhinal")
  aseg_map <- list(CS = "Hippocampus", DG = "Hippocampus", Amyg = "Amygdala", CP = c("Caudate", "Putamen"), GP = "Pallidum", TS = c("Thalamus", "Thalamus Proper"), MB = "ventraldc",
                   SN = "Brain Stem", Med = "Brain Stem", Pons = "Brain Stem", LC = "Brain Stem", CB = "Cerebellum")
  key_colours <- c("Frontal" = "#8DD3C7", "Temporal" = "#FFD92F", "Parietal (angular)" = "#BEBADA", "Occipital" = "#FB8072", "Limbic" = "#80B1D3",
                   "Brainstem" = "#B3DE69", "Cerebellum" = "#FCCDE5", "Basal ganglia / thalamus" = "#BC80BD")
  key_cortex <- c("superior frontal" = "Frontal", "rostral middle frontal" = "Frontal", "caudal middle frontal" = "Frontal", "pars opercularis" = "Frontal", "pars triangularis" = "Frontal",
                  "pars orbitalis" = "Frontal", "lateral orbitofrontal" = "Frontal", "medial orbitofrontal" = "Frontal", "frontal pole" = "Frontal", "superior temporal" = "Temporal",
                  "middle temporal" = "Temporal", "inferior temporal" = "Temporal", "banks of superior temporal sulcus" = "Temporal", "transverse temporal" = "Temporal",
                  "temporal pole" = "Temporal", "fusiform" = "Temporal", "inferior parietal" = "Parietal (angular)", "supramarginal" = "Parietal (angular)",
                  "superior parietal" = "Parietal (angular)", "precuneus" = "Parietal (angular)", "lateral occipital" = "Occipital", "lingual" = "Occipital", "cuneus" = "Occipital",
                  "pericalcarine" = "Occipital", "entorhinal" = "Limbic", "parahippocampal" = "Limbic", "caudal anterior cingulate" = "Limbic", "rostral anterior cingulate" = "Limbic",
                  "posterior cingulate" = "Limbic", "isthmus cingulate" = "Limbic")
  key_subcortex <- c("Brain Stem" = "Brainstem", "Cerebellum" = "Cerebellum", "Thalamus" = "Basal ganglia / thalamus", "Thalamus Proper" = "Basal ganglia / thalamus",
                     "Caudate" = "Basal ganglia / thalamus", "Putamen" = "Basal ganglia / thalamus", "Pallidum" = "Basal ganglia / thalamus", "Hippocampus" = "Limbic", "Amygdala" = "Limbic")
  dk_atlas <- dk(); aseg_atlas <- aseg()
  all_cortex <- unique(dk_atlas$core$region); all_subcort <- setdiff(unique(aseg_atlas$core$region), c("vessel", "choroid plexus", "Optic Chiasm"))
  cortex_values <- function(b) { d <- do.call(rbind, lapply(intersect(b$region, names(dk_map)), function(r) data.frame(region = dk_map[[r]], beta = b$beta[b$region == r])))
  merge(data.frame(region = all_cortex), d, by = "region", all.x = TRUE) }
  subcortex_values <- function(b) { d <- do.call(rbind, lapply(intersect(b$region, names(aseg_map)), function(r) data.frame(region = aseg_map[[r]], beta = b$beta[b$region == r])))
  merge(data.frame(region = all_subcort), aggregate(beta ~ region, d, mean), by = "region", all.x = TRUE) }
  brain_theme <- theme_void(base_size = 8) + theme(legend.position = "bottom", legend.title = element_text(size = 8), legend.text = element_text(size = 7),
                                                   legend.key.height = unit(3, "mm"), plot.margin = margin(0, 2, 0, 2))
  cortex_layer <- function(d, aes_fill) geom_brain(atlas = dk_atlas, data = d, hemi = "left", view = c("lateral", "medial"), position = position_brain(hemi ~ view), mapping = aes_fill, colour = "grey40", linewidth = 0.15)
  sagittal_layer <- function(d, aes_fill) geom_brain(atlas = aseg_atlas, data = d, view = "sagittal", mapping = aes_fill, colour = "grey40", linewidth = 0.15)
  kc <- data.frame(region = all_cortex, area = key_cortex[all_cortex]); ks <- data.frame(region = all_subcort, area = key_subcortex[all_subcort])
  key_scale <- scale_fill_manual(values = key_colours, na.value = "white", breaks = names(key_colours), name = NULL, drop = FALSE, guide = guide_legend(nrow = 2, byrow = TRUE))
  key_block <- wrap_plots(ggplot() + cortex_layer(kc, aes(fill = area)) + key_scale + brain_theme, ggplot() + sagittal_layer(ks, aes(fill = area)) + key_scale + brain_theme, widths = c(2.2, 1)) /
    guide_area() + plot_layout(guides = "collect", heights = c(1, 0.3))
  scales_by_disease <- list(LBD = list(colours = c("#FFF5EB", "#FDD0A2", "#FD8D3C", "#D94801", "#7F2704"), limits = c(0, 0.35), breaks = c(0, 0.1, 0.2, 0.3)),
                            AD  = list(colours = c("#EAF6F5", "#B4DEDB", "#5FB6B2", "#028C8C", "#015757"), limits = c(0, 0.20), breaks = c(0, 0.05, 0.10, 0.15, 0.20)))
  for (g in names(groups)) {
    b <- region_stats[region_stats$disease == g, ]; sc <- scales_by_disease[[g]]
    value_scale <- scale_fill_gradientn(colours = sc$colours, limits = sc$limits, breaks = sc$breaks, oob = scales::squish, na.value = "white",
                                        name = "Change in mean A\u03b2 plaque grade per A allele (\u03b2)", guide = guide_colourbar(title.position = "top", title.hjust = 0.5, barwidth = 10, barheight = 0.8))
    value_block <- wrap_plots(ggplot() + cortex_layer(cortex_values(b), aes(fill = beta)) + value_scale + brain_theme,
                              ggplot() + sagittal_layer(subcortex_values(b), aes(fill = beta)) + value_scale + brain_theme, widths = c(2.2, 1)) /
      guide_area() + plot_layout(guides = "collect", heights = c(1, 0.3))
    figure <- wrap_plots(key_block, value_block, ncol = 1) + plot_annotation(title = paste0("Neuropath ", g, ": A\u03b2 plaques"), theme = theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5)))
    save_pdf(figure, file.path(out7, paste0("Cartoon_Abeta_beta_per_allele_", g, ".pdf")), 115, 125)
  }
  # ---- merged cartoon: region key, AD, and LBD rows; lateral, medial, and sagittal views ----
  merged_theme <- theme_void(base_size = 6.5) + theme(legend.position = "right", legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
                                                      legend.key.size = unit(2.6, "mm"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(0, 0, 0, 0))
  row_colour <- c(LBD = "#eb6834", AD = "#028C8C")   # same as disease_colour of the Thal-phase panel
  row_label <- function(text, colour) ggplot() + annotate("text", x = 0, y = 0, label = text, fontface = "bold", size = 7.5 / .pt, angle = 90, colour = colour) + theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0))
  view_layer <- function(d, aes_fill, view) if (view == "sagittal") sagittal_layer(d, aes_fill) else
    geom_brain(atlas = dk_atlas, data = d, hemi = "left", view = view, mapping = aes_fill, colour = "grey40", linewidth = 0.15)
  views <- c("lateral", "medial", "sagittal")
  # a single view keeps the canvas of the full atlas, so crop each view to its own drawing and use its width / height for the column widths
  view_box <- lapply(setNames(views, views), function(v) { ld <- layer_data(ggplot() + view_layer(if (v == "sagittal") ks else kc, aes(fill = area), v)); list(x = range(ld$x), y = range(ld$y)) })
  aspect <- sapply(view_box, function(b) diff(b$x) / diff(b$y))
  crop <- function(v) coord_fixed(xlim = view_box[[v]]$x, ylim = view_box[[v]]$y, expand = TRUE, clip = "off")
  brain_row <- function(d_cortex, d_sub, fill_scale, label = NULL) {
    plots <- lapply(views, function(v) ggplot() + view_layer(if (v == "sagittal") d_sub else d_cortex, aes(fill = .data[[if ("area" %in% names(d_cortex)) "area" else "beta"]]), v) +
                      crop(v) + fill_scale + merged_theme + theme(legend.position = "none"))
    legend_src <- if ("area" %in% names(d_cortex)) data.frame(v = factor(names(key_colours), names(key_colours))) else data.frame(v = range(fill_scale$limits))   # every category / full range
    legend <- cowplot::get_plot_component(ggplot(legend_src, aes(0, 0, fill = v)) + geom_tile() + fill_scale + merged_theme, "guide-box-right")
    list(if (is.null(label)) plot_spacer() else row_label(label, row_colour[[label]]), plots[[1]], plot_spacer(), plots[[2]], plot_spacer(), plots[[3]], plot_spacer(), wrap_elements(full = legend))
  }
  key_scale_col <- scale_fill_manual(values = key_colours, na.value = "white", breaks = names(key_colours), name = NULL, drop = FALSE, guide = guide_legend(ncol = 1))
  beta_scale <- function(g) { sc <- scales_by_disease[[g]]
  scale_fill_gradientn(colours = sc$colours, limits = sc$limits, breaks = sc$breaks, oob = scales::squish, na.value = "white", name = "\u03b2 per\nA allele",
                       guide = guide_colourbar(title.position = "top", barwidth = unit(2.2, "mm"), barheight = unit(16, "mm"))) }
  gap <- 0.08
  cells <- c(brain_row(kc, ks, key_scale_col),
             brain_row(cortex_values(region_stats[region_stats$disease == "AD", ]), subcortex_values(region_stats[region_stats$disease == "AD", ]), beta_scale("AD"), "AD"),
             brain_row(cortex_values(region_stats[region_stats$disease == "LBD", ]), subcortex_values(region_stats[region_stats$disease == "LBD", ]), beta_scale("LBD"), "LBD"))
  merged <- wrap_plots(cells, ncol = 8, widths = c(0.12, aspect[["lateral"]], gap, aspect[["medial"]], gap, aspect[["sagittal"]], gap, 1.2), heights = c(1, 1, 1))
  save_pdf(merged, file.path(out7, "Cartoon_Abeta_beta_per_allele_merged.pdf"), 138, 80)

  # ---- Thal-phase panel: share of regional plaque grades by genotype, one column per Thal phase (AD top, LBD bottom) ----
  roman <- c("I", "II", "III", "IV", "V"); grades <- c("0", "Rare", "1+", "2+", "3+")
  disease_colour <- c(LBD = "#eb6834", AD = "#028C8C")
  for (g in names(data_by_disease)) {
    x <- data_by_disease[[g]]; x$genotype <- factor(geno_levels[x$A + 1], geno_levels); x$grade <- factor(grades[match(x$score, c(0, 0.5, 1, 2, 3))], grades); data_by_disease[[g]] <- x
  }
  theme_h <- theme_classic(base_size = 5.5) + theme(axis.text = element_text(colour = "black", size = 5), axis.title = element_text(size = 5.5), axis.line = element_line(linewidth = 0.25),
                                                    axis.ticks = element_line(linewidth = 0.25), axis.ticks.length = unit(0.6, "mm"), plot.title = element_text(face = "bold", hjust = 0.5, size = 5.5, margin = margin(0, 0, 0.6, 0)),
                                                    plot.margin = margin(1, 1, 1, 1), legend.title = element_blank(), legend.text = element_text(size = 5), legend.key.size = unit(2.2, "mm"),
                                                    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"), legend.spacing.y = unit(0.4, "mm"))
  stack_panel <- function(g, phase, show_y) {
    d <- data_by_disease[[g]] %>% filter(phase == !!phase)
    fills <- setNames(colorRampPalette(c("#f3f2ef", disease_colour[[g]]))(5), grades)
    shares <- d %>% count(genotype, grade, .drop = FALSE) %>% group_by(genotype) %>% mutate(share = n / sum(n)) %>% ungroup() %>% filter(n > 0)
    st <- phase_stats[phase_stats$disease == g & phase_stats$phase == phase, ]
    ggplot(shares, aes(genotype, share, fill = grade)) + geom_col(position = "stack", width = 0.72, colour = "white", linewidth = 0.15) +
      scale_fill_manual(values = fills, breaks = rev(grades), drop = FALSE) +
      scale_y_continuous(labels = c("0", "50", "100"), breaks = c(0, 0.5, 1), expand = c(0, 0)) + coord_cartesian(ylim = c(0, 1), clip = "off") +
      labs(x = NULL, y = if (show_y) "Regional scores (%)" else NULL) +
      labs(title = paste0("Phase ", roman[as.integer(sub("Phase ", "", phase))]),
           subtitle = paste0("\u03b2 ", sprintf("%.2f", st$beta), ", FDR ", sub("e-0", "e-", fmt_p(st$FDR)))) + theme_h +
      theme(plot.subtitle = element_text(hjust = 0.5, size = 4.6, margin = margin(0, 0, 1.2, 0))) +
      theme(axis.text.y = if (show_y) element_text(size = 5) else element_blank(), axis.ticks.y = if (show_y) element_line(linewidth = 0.25) else element_blank())
  }
  label_row <- function(g) wrap_elements(full = (ggplot() + annotate("text", x = 0, y = 0, label = g, fontface = "bold", size = 6.5 / .pt, angle = 90, colour = disease_colour[[g]]) + theme_void()))
  rows <- lapply(c("AD", "LBD"), function(g) wrap_plots(lapply(1:5, function(i) stack_panel(g, paste("Phase", i), i == 1)), nrow = 1, guides = "collect") & theme(legend.position = "right"))
  v1 <- wrap_plots(label_row("AD"), rows[[1]], label_row("LBD"), rows[[2]], ncol = 2, widths = c(0.035, 1))   # AD on top
  message(sprintf("Thal phases: genotype x phase interaction LBD P = %s, AD P = %s", fmt_p(interaction_p[["LBD"]]), fmt_p(interaction_p[["AD"]])))
  save_pdf(v1, file.path(out7, "ThalPhases_stacked_all_phases.pdf"), 300 * 25.4 / 72, 155 * 25.4 / 72)
}

# ---- three-disease forest plot (alpha-synuclein: brainstem regions only) --------------------------------------------------
# one mixed model per disease x pathology: z ~ A + age + sex + APOE e4 + region + (1 | donor), z = regional score z-scored inside each region
fig7_forest <- function(indd) {
  wide <- indd$wide; apoe <- gsub(" ", "", wide$APOE)
  donor_info <- data.frame(donor = wide$INDDID, A = dose_of(wide$rs199347), age = num(wide$AgeatDeath), sex = wide$Sex,
                           e4 = ifelse(grepl("^E[234]/E[234]$", apoe), lengths(regmatches(apoe, gregexpr("4", apoe))), NA))
  suffix <- c(Abeta = "AntibodyPlaques", Tau = "Tau", aSyn = "aSyn", TDP43 = "TDP43")
  pathology_label <- c(Abeta = "A\u03b2 plaques", Tau = "Tau", aSyn = "\u03b1-synuclein", TDP43 = "pTDP-43")
  pathology_colour <- setNames(c("#eb6834", "#2a78d6", "#4a3aa7", "#2e8b57"), pathology_label)
  diseases <- c("Neuropath AD" = "Alzheimer", "Neuropath LBD" = "Lewy", "Neuropath ALS" = "Amyotrophic")
  abeta_regions <- c("MF", "SMT", "TS", "Ang", "OC", "Cing"); tau_regions <- c("EC", "CS", "Amyg"); brainstem <- c("Med", "LC", "SN"); motor_brainstem <- c("Pons", "Med", "MC", "SC")
  make_sets <- function(asyn) list("Neuropath AD" = list(Abeta = abeta_regions, Tau = tau_regions, aSyn = asyn, TDP43 = NULL),
                                   "Neuropath LBD" = list(Abeta = abeta_regions, Tau = tau_regions, aSyn = asyn, TDP43 = NULL),
                                   "Neuropath ALS" = list(Abeta = abeta_regions, Tau = tau_regions, aSyn = NULL, TDP43 = motor_brainstem))   # NULL = not tested (pathology absent)
  forest_row <- function(disease, p, regs) {
    if (is.null(regs)) return(NULL)
    long <- do.call(rbind, lapply(regs, function(r) data.frame(donor_info, region = r, score = score_path(wide[[paste0(r, suffix[[p]])]]), in_group = grepl(diseases[[disease]], wide$NPDx, fixed = TRUE))))
    long <- long[long$in_group & complete.cases(long) & long$sex %in% c("Male", "Female"), ]
    long$z <- ave(long$score, long$region, FUN = function(x) (x - mean(x)) / sd(x)); long <- long[is.finite(long$z), ]
    if (length(unique(long$donor)) < 30) return(NULL)
    f <- if (length(unique(long$region)) > 1) z ~ A + age + sex + e4 + region + (1 | donor) else z ~ A + age + sex + e4 + (1 | donor)
    s <- summary(lmer(f, data = long))$coefficients["A", ]
    data.frame(disease = disease, pathology = p, beta = s[["Estimate"]], lo = s[["Estimate"]] - 1.96 * s[["Std. Error"]], hi = s[["Estimate"]] + 1.96 * s[["Std. Error"]],
               p = s[["Pr(>|t|)"]], n = length(unique(long$donor)), regions = paste(unique(long$region), collapse = ","))
  }
  run_forest <- function(sets) { f <- do.call(rbind, lapply(names(diseases), function(d) do.call(rbind, lapply(names(suffix), function(p) forest_row(d, p, sets[[d]][[p]])))))
  f$p_BH <- ave(f$p, f$disease, FUN = function(p) p.adjust(p, "BH")); f }      # BH within each disease (csv only; the plot shows nominal P)
  draw_forest <- function(forest, sets, file) {
    plot_data <- forest %>% mutate(pathology = factor(pathology_label[pathology], rev(unname(pathology_label))), disease = factor(disease, names(diseases)),
                                   p_label = paste0("P = ", signif(p, 2)), p_face = ifelse(p < 0.05, "bold", "plain"), n_label = paste0("n = ", n))
    skipped <- do.call(rbind, lapply(names(diseases), function(d) { m <- names(suffix)[sapply(names(suffix), function(p) is.null(sets[[d]][[p]]))]
    if (length(m)) data.frame(disease = factor(d, names(diseases)), pathology = factor(pathology_label[m], rev(unname(pathology_label)))) }))
    figure <- ggplot(plot_data, aes(beta, pathology, colour = pathology)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey60", linewidth = 0.25) +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y", linewidth = 0.4) + geom_point(size = 1.6) +
      geom_text(aes(x = 0.45, label = p_label, fontface = p_face), hjust = 0, nudge_y = 0.15, size = 2.1, colour = "black") +
      geom_text(aes(x = 0.45, label = n_label), hjust = 0, nudge_y = -0.2, size = 1.8, colour = "grey35") +
      facet_wrap(~ disease, nrow = 1) + scale_colour_manual(values = pathology_colour, guide = "none") + scale_y_discrete(drop = FALSE) +
      scale_x_continuous(limits = c(-0.3, 0.8), breaks = c(-0.2, 0, 0.2, 0.4)) + labs(x = "SD per A allele (95% CI)", y = NULL) + panel_theme(8) + theme(panel.spacing = unit(4, "mm"))
    if (!is.null(skipped)) figure <- figure + geom_text(data = skipped, aes(x = 0.1, y = pathology, label = "not tested"), inherit.aes = FALSE, colour = "grey45", size = 2, fontface = "italic")
    save_pdf(figure, file, 185, 62)
  }
  fa <- run_forest(make_sets(brainstem)); write.csv(fa, file.path(out7, "Forest_stats_aSyn_brainstem.csv"), row.names = FALSE)
  draw_forest(fa, make_sets(brainstem), file.path(out7, "Forest_aSyn_brainstem.pdf"))
}

# ---- two-sample MR: SEA-AD exposure (beta_X) + INDD outcome (beta_Y) ------------------------------------------------------
# (MendelianRandomizationWorkflow.R part C) Wald ratio; CI from the first-order delta method, as in Methods
fig7_mr <- function() {
  expo <- read.csv(file.path(out7, "MR_exposure_GPNMB.csv"))                                         # SEA-AD eQTL (Fig. 7a left), n = 84
  outc <- read.csv(file.path(out7, "AD_pathology_stats.csv")) %>% filter(cohort == "INDD", outcome == "Plaques")   # INDD CERAD (Fig. 7b), n = 619
  bx <- expo$beta_X;  sx <- expo$se_X                   # SNP -> GPNMB (SD per A allele)
  by <- outc$logOR;   sy <- outc$se                     # SNP -> CERAD (log-odds per A allele)
  zq <- qnorm(0.975)
  theta <- by / bx                                      # causal log-OR per SD GPNMB
  se_d1 <- sy / abs(bx)                                 # first-order delta: beta_X treated as fixed (TwoSampleMR default)
  mr <- data.frame(n_X = expo$n, n_Y = outc$n, beta_X = bx, se_X = sx, F_exposure = (bx / sx)^2, beta_Y = by, se_Y = sy,
                   OR_MR = exp(theta), OR_lo = exp(theta - zq * se_d1), OR_hi = exp(theta + zq * se_d1), p = 2 * pnorm(-abs(theta / se_d1)))
  write.csv(mr, file.path(out7, "MR_result_two_sample.csv"), row.names = FALSE)
  print(mr, digits = 3)
}

# ---------------------------------------------------------- RUN ---------------------------------------------------------------
make_figure7 <- function() {
  if (has[["fig7_microglia"]]) fig7_expression()
  if (has[["fig7_indd"]]) {
    indd <- load_indd()
    if (has[["fig7_microglia"]]) fig7_ad_pathology(indd)   # also needs SEAAD_dataset.xlsx (Fig. 7c)
    if (has[["fig7_microglia"]]) fig7_mr()
    fig7_regional_amyloid(indd)
    fig7_forest(indd)
  }
  message("Figure 7 done -> ", out7, " and ", outS)
}

make_figure7()

library(dplyr)
library(readxl)
library(ggplot2)
library(patchwork)
library(lme4)
library(lmerTest)
library(ggseg)

clinical_dir <- "C:/Users/Marc/Box/Cooper + Marc/GPNMB microglia paper/Data/Clinical" # this needs to be changed to whatever directory we're working from
out_dir <- file.path(clinical_dir, "outputs", "Figure7")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

wide <- read_excel(file.path(clinical_dir, "inputs", "INDD", "allPathData_Cerad_Ammended.xlsx"), guess_max = 5000)

regions <- data.frame(
  code = c("MF", "SMT", "Ang", "OC", "Cing", "MC", "OFC", "Amyg", "CS", "DG", "EC", "CP", "GP", "TS", "MB", "Med", "SN", "Pons", "LC", "CB"),
  name = c("Middle frontal cortex", "Superior/middle temporal cortex", "Angular gyrus", "Occipital cortex", "Cingulate cortex",
           "Motor cortex", "Orbitofrontal cortex", "Amygdala", "Hippocampus", "Dentate gyrus", "Entorhinal cortex",
           "Caudate/putamen", "Globus pallidus", "Thalamus/subthalamus", "Midbrain", "Medulla", "Substantia nigra",
           "Pons", "Locus coeruleus", "Cerebellum"),
  phase = c("I", "I", "I", "I", "I", "I", "I", "II", "II", "II", "II", "III", "III", "III", "IV", "IV", "IV", "V", "V", "V"))

score_map <- c("0" = 0, "none" = 0, "rare" = 0.5, "1" = 1, "1+" = 1, "mild" = 1, "2" = 2, "2+" = 2, "moderate" = 2,
               "3" = 3, "3+" = 3, "severe" = 3)
dose_map <- c(TT = 2, CT = 1, CC = 0)

apoe <- gsub(" ", "", wide$APOE)
donors <- data.frame(
  donor = wide$INDDID,
  A = unname(dose_map[sub(".*(TT|CT|CC).*", "\\1", wide$rs199347)]),
  age = suppressWarnings(as.numeric(wide$AgeatDeath)),
  sex = wide$Sex,
  e4 = ifelse(grepl("^E[234]/E[234]$", apoe), nchar(gsub("[^4]", "", apoe)), NA),
  ad = grepl("Alzheimer", wide$NPDx, fixed = TRUE))

long <- data.frame()
for (r in regions$code) {
  score <- unname(score_map[tolower(trimws(wide[[paste0(r, "AntibodyPlaques")]]))])
  long <- rbind(long, data.frame(donors, region = r, score = score))
}
long <- long[long$ad & complete.cases(long) & long$sex %in% c("Male", "Female"), ]
n_rated <- table(long$region)
long <- long[long$region %in% names(n_rated)[n_rated >= 100], ]
long$phase <- regions$phase[match(long$region, regions$code)]
long$genotype <- factor(c("GG", "AG", "AA")[long$A + 1], c("GG", "AG", "AA"))
long$grade <- factor(c("0", "Rare", "1+", "2+", "3+")[match(long$score, c(0, 0.5, 1, 2, 3))], c("0", "Rare", "1+", "2+", "3+"))

fit_phase <- lmer(score ~ A:phase + region + age + sex + e4 + (1 | donor), data = long)
phase_coef <- summary(fit_phase)$coefficients[paste0("A:phase", c("I", "II", "III", "IV", "V")), ]
phase_stats <- data.frame(phase = c("I", "II", "III", "IV", "V"), beta = phase_coef[, "Estimate"], p = phase_coef[, "Pr(>|t|)"], row.names = NULL)
phase_stats$FDR <- p.adjust(phase_stats$p, "BH")
phase_stats$stars <- ifelse(phase_stats$FDR < 0.001, "***", ifelse(phase_stats$FDR < 0.01, "**", ifelse(phase_stats$FDR < 0.05, "*", "ns")))

fit_region <- lmer(score ~ A:region + region + age + sex + e4 + (1 | donor), data = long)
region_coef <- summary(fit_region)$coefficients
region_coef <- region_coef[grep("^A:region", rownames(region_coef)), ]
region_stats <- data.frame(code = sub("A:region", "", rownames(region_coef)), beta = region_coef[, "Estimate"], p = region_coef[, "Pr(>|t|)"], row.names = NULL)
region_stats <- merge(regions, region_stats, by = "code")
region_stats$n_donors <- as.integer(n_rated[region_stats$code])

write.csv(phase_stats, file.path(out_dir, "Figure7E_phase_betas.csv"), row.names = FALSE)
write.csv(region_stats, file.path(out_dir, "Figure7D_region_betas.csv"), row.names = FALSE)
cat("Donors:", length(unique(long$donor)), "| Regions:", length(unique(long$region)), "\n")
print(phase_stats)

phase_colour <- c(I = "#1B9E77", II = "#E6AB02", III = "#D95F02", IV = "#7570B3", V = "#E7298A")
phase_label <- c(I = "Neocortex", II = "Limbic", III = "Basal ganglia, thalamus", IV = "Brainstem", V = "Pons, cerebellum")

panels <- list()
for (ph in names(phase_colour)) {
  shares <- long %>%
    filter(phase == ph) %>%
    count(genotype, grade, .drop = FALSE) %>%
    group_by(genotype) %>%
    mutate(share = n / sum(n)) %>%
    filter(n > 0)
  st <- phase_stats[phase_stats$phase == ph, ]
  panels[[ph]] <- ggplot(shares, aes(genotype, share, fill = grade)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = setNames(colorRampPalette(c("#F3F2EF", phase_colour[[ph]]))(5), c("0", "Rare", "1+", "2+", "3+")), guide = "none") +
    scale_y_continuous(breaks = seq(0, 1, 0.25), labels = c("0", "25", "50", "75", "100"), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1), clip = "off") +
    labs(x = NULL, y = if (ph == "I") "Regional Aβ plaque scores (%)" else NULL, title = paste("Phase", ph),
         subtitle = sprintf("%s\nβ = %.2f (%s)", phase_label[[ph]], st$beta, st$stars)) +
    theme_classic(base_size = 6, base_family = "Arial") +
    theme(axis.text = element_text(colour = "black", size = 5.5), axis.line = element_line(linewidth = 0.25),
          axis.ticks = element_line(linewidth = 0.25), axis.ticks.length = unit(0.6, "mm"),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 6, margin = margin(0, 0, 0.6, 0)),
          plot.subtitle = element_text(hjust = 0.5, size = 5, margin = margin(0, 0, 1.5, 0)), plot.margin = margin(1, 2, 1, 2))
  if (ph != "I") panels[[ph]] <- panels[[ph]] + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}
grade_key <- ggplot(data.frame(grade = factor(c("0", "Rare", "1+", "2+", "3+"), c("0", "Rare", "1+", "2+", "3+"))), aes(1, 1, fill = grade)) +
  geom_tile(alpha = 0) +
  scale_fill_manual(values = setNames(colorRampPalette(c("#F3F2EF", "#4D4D4D"))(5), c("0", "Rare", "1+", "2+", "3+")), breaks = c("3+", "2+", "1+", "Rare", "0"), name = "Grade",
                    guide = guide_legend(override.aes = list(alpha = 1, colour = "white"))) +
  theme_void(base_size = 6, base_family = "Arial") +
  theme(legend.position = "inside", legend.position.inside = c(0.55, 0.5), legend.title = element_text(size = 5.5, face = "bold"),
        legend.text = element_text(size = 5.5), legend.key.size = unit(2.6, "mm"))
fig_e <- wrap_plots(c(panels, list(grade_key)), nrow = 1, widths = c(1, 1, 1, 1, 1, 0.42))
ggsave(file.path(out_dir, "Figure7E_ThalPhase_bars.pdf"), fig_e, width = 300 / 72, height = 155 / 72, units = "in", device = cairo_pdf)

beta <- setNames(region_stats$beta, region_stats$code)
cortex <- data.frame(
  region = c("rostral middle frontal", "caudal middle frontal", "superior temporal", "middle temporal", "inferior parietal",
             "lateral occipital", "cuneus", "pericalcarine", "lingual", "rostral anterior cingulate", "caudal anterior cingulate",
             "posterior cingulate", "isthmus cingulate", "entorhinal"),
  beta = beta[c("MF", "MF", "SMT", "SMT", "Ang", "OC", "OC", "OC", "OC", "Cing", "Cing", "Cing", "Cing", "EC")],
  phase = c("I", "I", "I", "I", "I", "I", "I", "I", "I", "I", "I", "I", "I", "II"))
deep <- data.frame(
  region = c("Hippocampus", "Amygdala", "Caudate", "Putamen", "Pallidum", "Thalamus", "Thalamus Proper", "Brain Stem", "Cerebellum"),
  beta = c(mean(beta[c("CS", "DG")]), beta["Amyg"], beta["CP"], beta["CP"], beta["GP"], beta["TS"], beta["TS"],
           mean(beta[c("MB", "SN", "Med", "Pons", "LC")]), beta["CB"]),
  phase = c("II", "II", "III", "III", "III", "III", "III", "IV", "V"))

shade <- function(phase, b) {
  ramp <- colorRampPalette(c("#F7F7F7", phase_colour[[phase]]))(101)
  ramp[round(100 * min(max(b, 0), 0.2) / 0.2) + 1]
}
cortex$colour <- mapply(shade, cortex$phase, cortex$beta)
deep$colour <- mapply(shade, deep$phase, deep$beta)

views <- list()
for (v in c("Lateral", "Medial", "Sagittal", "Coronal")) {
  if (v %in% c("Lateral", "Medial")) {
    layer <- geom_brain(atlas = dk(), data = cortex, hemi = "left", view = tolower(v), aes(fill = colour), colour = "grey40", linewidth = 0.15)
  } else {
    layer <- geom_brain(atlas = aseg(), data = deep, view = if (v == "Sagittal") "sagittal" else "coronal_2",
                        aes(fill = colour), colour = "grey40", linewidth = 0.15)
  }
  p <- ggplot() + layer + scale_fill_identity(na.value = "white") + theme_void(base_family = "Arial")
  xy <- layer_data(p)
  views[[v]] <- p + coord_fixed(xlim = range(xy$x), ylim = range(xy$y)) + labs(title = v) +
    theme(plot.margin = margin(1, 1, 1, 1), plot.title = element_text(size = 6, colour = "grey30", hjust = 0.5, margin = margin(0, 0, 1, 0)))
}

key <- expand.grid(x = seq(0, 0.2, length.out = 60), phase = names(phase_colour))
key$colour <- mapply(shade, as.character(key$phase), key$x)
key$phase <- factor(key$phase, rev(names(phase_colour)))
key_plot <- ggplot(key, aes(x, phase, fill = colour)) +
  geom_tile(height = 0.7) +
  scale_fill_identity() +
  scale_y_discrete(labels = c(I = "I  Neocortex", II = "II  Limbic", III = "III  Basal ganglia,\n      thalamus",
                              IV = "IV  Brainstem", V = "V  Pons,\n     cerebellum")) +
  scale_x_continuous(breaks = c(0, 0.1, 0.2), labels = c("0", "0.1", "≥ 0.2"), expand = c(0, 0)) +
  labs(x = "β per A allele", y = NULL, title = "Thal phase") +
  theme_minimal(base_size = 6, base_family = "Arial") +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 5, colour = "black"), axis.text.y = element_text(hjust = 0),
        axis.title.x = element_text(size = 5.5), plot.title = element_text(size = 5.5, face = "bold"), plot.margin = margin(45, 4, 45, 2))

fig_d <- wrap_plots(wrap_elements(full = wrap_plots(views, ncol = 2, heights = c(1, 1))), wrap_elements(full = key_plot), nrow = 1, widths = c(1.95, 1.05))
ggsave(file.path(out_dir, "Figure7D_cartoon.pdf"), fig_d, width = 255 / 72, height = 170 / 72, units = "in", device = cairo_pdf)

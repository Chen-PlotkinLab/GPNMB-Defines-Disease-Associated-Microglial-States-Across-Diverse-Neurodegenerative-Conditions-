
## =============================================================================
## GPNMB (DAB) enrichment at Abeta plaques vs non-plaque gray matter
## -----------------------------------------------------------------------------
## Inputs (in results_dir, one pair per sample):
##   perplaque_<sample>.csv : one row per plaque
##       image, plaque_id, core_area_um2, zone_area_um2,
##       dab_core_um2, dab_zone_um2, dab_pct_core, dab_pct_zone
##   summary_<sample>.csv   : one row per sample
##       image, n_plaques, gm_area_um2, zone_area_um2, dab_zone_um2,
##       dab_pct_zone, nonplaque_area_um2, dab_nonplaque_um2, dab_pct_nonplaque
##
## Approach: the SAMPLE/PATIENT is the unit of analysis
##   1. Drop plaques whose zone (core + 5 um) is < 25 um in equivalent diameter
##      (likely small artifacts; see plot F)
##   2. Per sample, pool the kept plaques: % GPNMB+ zone = sum(dab_zone) / sum(zone_area)
##      Non-plaque % comes from the summary file (unaffected by the cutoff)
##   3. Enrichment = log2(% zone / % non-plaque), one value per sample
##   4. Wilcoxon signed-rank of those values vs 0 (primary), plus a t-test on the
##      log2 values for a geometric-mean fold enrichment with a 95% CI
##   5. Diagnosis (AD / AD_LBD / LBD_AD) is a colour, and a Kruskal-Wallis test
##      that is exploratory only (~4 samples per group)
## =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(ggplot2)
})

## ---- 0. Settings ------------------------------------------------------------
results_dir <- "/Users/pennerc/Documents/Documents - BGS-STU23-138/gpnmb_results"
out_dir     <- file.path(results_dir, "enrichment_analysis")
dir.create(out_dir, showWarnings = FALSE)

min_zone_diam_um <- 25   # keep plaques whose zone equivalent diameter is >= this (um)
min_pos_um2      <- 5    # a plaque is GPNMB+ if its zone DAB area is > this (raise to ignore specks)

dx_levels <- c("AD", "AD_LBD", "LBD_AD")
dx_colors <- c(AD = "#257de0", AD_LBD = "#f47230", LBD_AD = "#00b894")

## ---- 1. Helpers --------------------------------------------------------------

# List "<prefix>_*.csv" files; key = file name without prefix/extension
list_prefixed <- function(prefix) {
  files <- list.files(results_dir, full.names = TRUE, ignore.case = TRUE,
                      pattern = paste0("^", prefix, "_.*\\.csv$"))
  stem  <- str_remove_all(basename(files),
                          regex(paste0("^", prefix, "_|\\.csv$"), ignore_case = TRUE))
  tibble(file = files, stem = stem, key = tolower(stem),
         case_id = str_extract(stem, "\\d{4}-\\d{3}"))
}

# Read a csv OR tab-delimited file (delimiter is guessed)
read_any <- function(f) {
  read_delim(f, delim = NULL, show_col_types = FALSE, trim_ws = TRUE)
}

check_cols <- function(df, needed, f) {
  missing <- setdiff(needed, names(df))
  if (length(missing)) stop(basename(f), " is missing: ", paste(missing, collapse = ", "))
  df
}

# Diagnosis = AD_LBD / LBD_AD / AD / LBD token between underscores ("+" treated
# as "_"); trailing tags such as "_train" are allowed after it
get_dx <- function(x) {
  x <- str_replace_all(x, fixed("+"), "_")
  toupper(str_extract(x, regex("(?<=_)(AD_LBD|LBD_AD|AD|LBD)(?=_|$)", ignore_case = TRUE)))
}

# Equivalent circular diameter from an area
eq_diam <- function(area_um2) 2 * sqrt(area_um2 / pi)

# One-sample tests of log2 enrichment against 0
test_enrichment <- function(l2) {
  w  <- wilcox.test(l2, mu = 0)
  tt <- t.test(l2, mu = 0)
  tibble(n              = length(l2),
         n_enriched     = sum(l2 > 0),
         median_fold    = 2^median(l2),
         wilcox_V       = unname(w$statistic),
         wilcox_p       = w$p.value,
         geomean_fold   = 2^unname(tt$estimate),
         fold_CI95_low  = 2^tt$conf.int[1],
         fold_CI95_high = 2^tt$conf.int[2],
         ttest_p        = tt$p.value)
}

fmt_p <- function(p) {
  ifelse(p < 0.001,
         paste0("p = ", formatC(p, format = "e", digits = 1)),   # e.g. p = 4.9e-04
         paste0("p = ", signif(p, 2)))
}

spearman_label <- function(x, y) {
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
  paste0("Spearman rho = ", round(ct$estimate, 2), ", ", fmt_p(ct$p.value))
}

## ---- 2. Find and pair the files ------------------------------------------------
pp <- list_prefixed("perplaque")
sm <- list_prefixed("summary")
if (!nrow(pp) || !nrow(sm)) stop("No perplaque_/summary_ files found in ", results_dir)

# Pair on the full name first ...
pairs <- inner_join(pp, sm, by = "key", suffix = c("_pp", "_sm")) |>
  transmute(stem = stem_sm, file_pp, file_sm, matched_on = "file name")

# ... then fall back to the case ID (e.g. 2002-221) for anything left over,
# but only where that case ID is unique on both sides
left_pp <- filter(pp, !file %in% pairs$file_pp)
left_sm <- filter(sm, !file %in% pairs$file_sm)
if (nrow(left_pp) && nrow(left_sm)) {
  by_id <- inner_join(left_pp, left_sm, by = "case_id", suffix = c("_pp", "_sm"),
                      relationship = "many-to-many") |>
    filter(!is.na(case_id)) |>
    add_count(case_id) |>
    filter(n == 1) |>
    transmute(stem = stem_sm, file_pp, file_sm, matched_on = "case ID")
  pairs <- bind_rows(pairs, by_id)
}

unpaired <- c(setdiff(pp$file, pairs$file_pp), setdiff(sm$file, pairs$file_sm))
if (length(unpaired)) {
  warning("These files have no partner and are skipped:\n  ",
          paste(basename(unpaired), collapse = "\n  "), call. = FALSE)
}

pairs <- pairs |>
  mutate(case_id   = str_extract(stem, "\\d{4}-\\d{3}"),
         diagnosis = get_dx(stem))

cat("\n== Paired files ==\n")
print(as.data.frame(transmute(pairs, perplaque = basename(file_pp),
                              summary = basename(file_sm), matched_on, diagnosis)),
      right = FALSE)

## ---- 3. Read the data ------------------------------------------------------------
pp_cols <- c("plaque_id", "core_area_um2", "zone_area_um2", "dab_core_um2", "dab_zone_um2")
sm_cols <- c("image", "n_plaques", "gm_area_um2", "zone_area_um2", "dab_zone_um2",
             "dab_pct_zone", "nonplaque_area_um2", "dab_nonplaque_um2", "dab_pct_nonplaque")

plaques_all <- pairs |>
  select(stem, file_pp) |>
  mutate(data = map(file_pp, \(f) check_cols(read_any(f), pp_cols, f))) |>
  select(-file_pp) |>
  unnest(data) |>
  mutate(zone_diam_um = eq_diam(zone_area_um2),
         positive     = dab_zone_um2 > min_pos_um2)

summ <- pairs |>
  select(stem, file_sm, case_id, diagnosis) |>
  mutate(data = map(file_sm, \(f) check_cols(read_any(f), sm_cols, f) |> slice(1))) |>
  select(-file_sm) |>
  unnest(data) |>
  # if the file name had no diagnosis token, try the summary's image column
  mutate(diagnosis = coalesce(diagnosis, get_dx(image)))

if (anyNA(summ$diagnosis)) {
  stop("No diagnosis found for: ", paste(summ$stem[is.na(summ$diagnosis)], collapse = ", "))
}

# Short plot label: case ID, unless one case has several samples (e.g. two regions)
summ <- summ |>
  add_count(case_id, name = "n_per_case") |>
  mutate(label     = if_else(n_per_case > 1 | is.na(case_id), stem, case_id),
         diagnosis = factor(diagnosis, levels = union(dx_levels, sort(unique(diagnosis)))))

extra_dx <- setdiff(levels(summ$diagnosis), names(dx_colors))
dx_colors <- c(dx_colors, setNames(rep("grey50", length(extra_dx)), extra_dx))

# Short labels for plots: AD_1, AD_2, ... numbered within diagnosis by case ID
label_key <- summ |>
  arrange(diagnosis, label) |>
  group_by(diagnosis) |>
  mutate(short_label = paste0(diagnosis, "_", row_number())) |>
  ungroup() |>
  select(stem, case = label, diagnosis, short_label)
write_csv(label_key, file.path(out_dir, "sample_label_key.csv"))   # AD_1 -> case ID lookup
label_order <- label_key$short_label

## ---- 3b. Plaque size cutoff ------------------------------------------------------
plaques <- filter(plaques_all, zone_diam_um >= min_zone_diam_um)

cutoff_tab <- plaques_all |>
  group_by(stem) |>
  summarise(n_all       = n(),
            n_kept      = sum(zone_diam_um >= min_zone_diam_um),
            pct_removed = 100 * (1 - n_kept / n_all),
            .groups = "drop") |>
  left_join(select(label_key, stem, short_label), by = "stem") |>
  arrange(factor(short_label, levels = label_order)) |>
  select(short_label, n_all, n_kept, pct_removed)

cat("\n== Size cutoff: zone diameter >= ", min_zone_diam_um, " um ==\n", sep = "")
print(as.data.frame(mutate(cutoff_tab, pct_removed = round(pct_removed, 1))))
write_csv(cutoff_tab, file.path(out_dir, "size_cutoff_counts.csv"))

## ---- 4. QC checks (all plaques, so they can be compared with the summary files) --
qc_plaque <- plaques_all |>
  group_by(stem) |>
  summarise(n_plaque_rows   = n(),
            pooled_pct_zone = 100 * sum(dab_zone_um2) / sum(zone_area_um2),
            sum_zone_area   = sum(zone_area_um2),
            .groups = "drop")

qc <- summ |>
  select(stem, label, diagnosis, n_plaques, gm_area_um2, zone_area_um2,
         nonplaque_area_um2, dab_pct_zone) |>
  left_join(qc_plaque, by = "stem") |>
  mutate(
    # does gray matter = zone + non-plaque? (i.e. zone includes the core)
    gm_partition_err_pct          = 100 * (zone_area_um2 + nonplaque_area_um2 - gm_area_um2) / gm_area_um2,
    plaque_count_matches          = n_plaque_rows == n_plaques,
    # > 1 means per-plaque zones overlap (neighbouring plaques), < 1 means plaques are missing
    zone_area_sum_vs_summary      = sum_zone_area / zone_area_um2,
    pct_zone_perplaque_vs_summary = pooled_pct_zone / dab_pct_zone
  ) |>
  select(label, diagnosis, n_plaques, n_plaque_rows, plaque_count_matches,
         gm_partition_err_pct, zone_area_sum_vs_summary, pct_zone_perplaque_vs_summary)

cat("\n== QC (one row per sample, all plaques) ==\n")
print(as.data.frame(mutate(qc, across(where(is.double), \(x) round(x, 3)))))
write_csv(qc, file.path(out_dir, "QC_checks.csv"))

## ---- 5. Per-sample zone % (cutoff applied) and enrichment -------------------------
per_sample <- plaques |>
  group_by(stem) |>
  summarise(n_plaques = n(),
            zone_area = sum(zone_area_um2),
            zone_dab  = sum(dab_zone_um2),
            .groups = "drop") |>
  left_join(select(summ, stem, diagnosis, gm_area_um2,
                   np_area = nonplaque_area_um2, np_dab = dab_nonplaque_um2,
                   pct_zone_summary_allplaques = dab_pct_zone),
            by = "stem") |>
  left_join(select(label_key, stem, short_label), by = "stem") |>
  mutate(short_label     = factor(short_label, levels = label_order),
         plaques_per_mm2 = n_plaques / (gm_area_um2 / 1e6),
         pct_zone        = 100 * zone_dab / zone_area,
         pct_nonplaque   = 100 * np_dab / np_area,
         log2_enrich     = log2(pct_zone / pct_nonplaque))

if (any(per_sample$zone_dab == 0 | per_sample$np_dab == 0)) {
  stop("A sample has 0 GPNMB+ area in its zone or non-plaque region; log2 enrichment is undefined.")
}

write_csv(select(per_sample, short_label, diagnosis, n_plaques, pct_zone, pct_nonplaque,
                 log2_enrich, pct_zone_summary_allplaques),
          file.path(out_dir, "per_sample_enrichment.csv"))

## ---- 6. Statistics -------------------------------------------------------------------
# (a) Is the zone enriched vs non-plaque? (paired, sample = unit)
zone_stats <- test_enrichment(per_sample$log2_enrich)
cat("\n== Zone enrichment vs non-plaque, plaques >= ", min_zone_diam_um, " um ==\n", sep = "")
print(as.data.frame(mutate(zone_stats, across(where(is.double), \(x) signif(x, 3)))))
write_csv(zone_stats, file.path(out_dir, "zone_enrichment_stats.csv"))

# Sensitivity: same test with no cutoff (summary-file zone %, all plaques)
nocut_stats <- test_enrichment(log2(per_sample$pct_zone_summary_allplaques / per_sample$pct_nonplaque))
cat("\n== Same test without the size cutoff (summary files) ==\n")
print(as.data.frame(mutate(nocut_stats, across(where(is.double), \(x) signif(x, 3)))))

# (b) Does enrichment differ by diagnosis? Exploratory only
dx_n <- table(droplevels(per_sample$diagnosis))
if (sum(dx_n >= 2) >= 2) {
  kw_p <- kruskal.test(log2_enrich ~ droplevels(diagnosis), data = per_sample)$p.value
  cat("\n== Diagnosis comparison (Kruskal-Wallis, exploratory; n per group: ",
      paste(names(dx_n), dx_n, sep = "=", collapse = ", "), "): ", fmt_p(kw_p), "\n", sep = "")
}

## ---- 7. Plots ---------------------------------------------------------------------------
theme_set(theme_classic(base_size = 11) +
            theme(strip.background = element_blank(),
                  strip.text = element_text(face = "bold"),
                  legend.position = "top"))
dx_scale   <- scale_colour_manual(values = dx_colors, name = "Diagnosis", drop = TRUE)
dx_fill    <- scale_fill_manual(values = dx_colors, name = "Diagnosis", drop = TRUE)
cutoff_txt <- paste0("Plaques with zone diameter >= ", min_zone_diam_um, " \u00b5m")

save_plot <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}

## ---- 7A. Zone vs non-plaque, one line per sample ----------------------------------
zone_long <- per_sample |>
  select(short_label, diagnosis, Zone = pct_zone, `Non-plaque` = pct_nonplaque) |>
  pivot_longer(c(`Non-plaque`, Zone), names_to = "region", values_to = "pct") |>
  mutate(region = factor(region, levels = c("Non-plaque", "Zone")))

pA <- ggplot(zone_long, aes(region, pct, group = short_label)) +
  geom_line(aes(colour = diagnosis), linewidth = 0.6, alpha = 0.7) +
  geom_point(aes(fill = diagnosis), shape = 21, size = 3, stroke = 0.6, colour = "white") +
  annotate("text", x = 1.5, y = Inf, vjust = 1.3, size = 3.2,
           label = paste("Wilcoxon signed-rank", fmt_p(zone_stats$wilcox_p))) +
  scale_x_discrete(labels = c(`Non-plaque` = "Non-plaque", Zone = "Plaque")) +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.25))) +
  dx_scale + dx_fill +
  labs(x = NULL, y = "% area GPNMB+, log scale",
       title = "GPNMB at plaques vs non-plaque gray matter")
save_plot(pA, "A_zone_vs_nonplaque", w = 4.8, h = 5)
print(pA)




## ---- 7A2. Same as 7A on a linear y-axis ---------------------------------------------
pA2 <- ggplot(zone_long, aes(region, pct, group = short_label)) +
  geom_line(aes(colour = diagnosis), linewidth = 0.6, alpha = 0.7) +
  geom_point(aes(fill = diagnosis), shape = 21, size = 3, stroke = 0.6, colour = "white") +
  annotate("text", x = 1.5, y = Inf, vjust = 1.3, size = 3.2,
           label = paste("Wilcoxon signed-rank", fmt_p(zone_stats$wilcox_p))) +
  scale_x_discrete(labels = c(`Non-plaque` = "Non-plaque", Zone = "Plaque")) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.15))) +
  dx_scale + dx_fill +
  labs(x = NULL, y = "% area GPNMB+",
       title = "GPNMB at plaques vs non-plaque gray matter")
save_plot(pA2, "A2_zone_vs_nonplaque_linear", w = 4.8, h = 5)
print(pA2)



## ---- 7B. log2 enrichment per sample, median bar ------------------------------------
pB <- ggplot(per_sample, aes(x = "Plaque", y = log2_enrich)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  stat_summary(fun = median, fun.min = median, fun.max = median,
               geom = "crossbar", width = 0.45, linewidth = 0.4, colour = "black") +
  geom_point(aes(fill = diagnosis), shape = 21, size = 3, stroke = 0.6, colour = "white",
             position = position_jitter(width = 0.08, height = 0, seed = 1)) +
  expand_limits(y = 0) +                       # always show the 0 line, never drop points
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  dx_fill +
  labs(x = NULL, y = "log2( % GPNMB+ plaque / % GPNMB+ non-plaque )",
       title = "GPNMB enrichment at plaques",
       subtitle = paste0("Wilcoxon signed-rank ", fmt_p(zone_stats$wilcox_p)))
save_plot(pB, "B_log2_enrichment", w = 4.2, h = 5)
print(pB)

## ---- 7C. Per-plaque zone %, mean +/- SEM, non-plaque % as a grey dash -------------
zone_plaque <- plaques |>
  transmute(stem, positive, pct = 100 * dab_zone_um2 / zone_area_um2) |>
  filter(is.finite(pct)) |>
  left_join(label_key, by = "stem") |>
  mutate(short_label = factor(short_label, levels = label_order))

# Mean and SEM computed on the % values themselves, before the axis transform
# (stat_summary would average the pseudo-log values instead)
zone_mean <- zone_plaque |>
  group_by(short_label, diagnosis) |>
  summarise(mean = mean(pct), sem = sd(pct) / sqrt(n()), .groups = "drop")

np_line <- per_sample |> select(short_label, pct_nonplaque)

pC <- ggplot(zone_plaque, aes(short_label, pct)) +
  geom_jitter(aes(colour = diagnosis), width = 0.25, height = 0, size = 0.4, alpha = 0.15) +
  geom_errorbar(data = zone_mean, aes(y = NULL, ymin = mean - sem, ymax = mean + sem),
                width = 0.2, linewidth = 0.5) +
  geom_crossbar(data = zone_mean, aes(y = mean, ymin = mean, ymax = mean),
                width = 0.55, linewidth = 0.4) +
  geom_point(data = np_line, aes(short_label, pct_nonplaque),
             shape = 95, size = 9, colour = "grey30") +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.5, base = 10),
                     breaks = c(0, 1, 3, 10, 30, 100)) +
  dx_scale +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(x = NULL, y = "% area GPNMB+ per plaque zone (pseudo-log scale)",
       title = "Per-plaque GPNMB") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(pC, "C_per_plaque_zone", w = max(6, 0.6 * nrow(summ) + 2), h = 5)
print(pC)

## ---- 7D. Fraction of GPNMB+ plaques per sample ------------------------------------
pos_frac <- zone_plaque |>
  group_by(short_label, diagnosis) |>
  summarise(n_plaques = n(), n_pos = sum(positive), .groups = "drop") |>
  mutate(pct_pos = 100 * n_pos / n_plaques)
write_csv(pos_frac, file.path(out_dir, "gpnmb_positive_plaques.csv"))

pD <- ggplot(pos_frac, aes(short_label, pct_pos, fill = diagnosis)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = paste0(n_pos, "/", n_plaques)), vjust = -0.4, size = 2.8) +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25),
                     labels = \(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.02))) +
  dx_fill +
  labs(x = NULL, y = "Plaques with any GPNMB+ area in zone",
       title = "GPNMB+ plaques per sample") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(pD, "D_gpnmb_positive_plaques", w = max(6, 0.6 * nrow(summ) + 2), h = 5)
print(pD)

## ---- 7E. Plaque number vs % GPNMB+ area inside (zone) and outside plaques -------
plaque_x     <- "n_plaques"             # or "plaques_per_mm2" to correct for section size
plaque_x_lab <- c(n_plaques = "Plaques (after size cutoff)",
                  plaques_per_mm2 = "Plaques per mm\u00b2 gray matter (after size cutoff)")

region_df <- per_sample |>
  select(short_label, diagnosis, n_plaques, plaques_per_mm2,
         `Plaque zone` = pct_zone, `Non-plaque` = pct_nonplaque) |>
  pivot_longer(c(`Plaque zone`, `Non-plaque`), names_to = "region", values_to = "pct")

# Spearman per region, written into the panel title
rho_lab <- region_df |>
  group_by(region) |>
  summarise(lab = spearman_label(.data[[plaque_x]], pct), .groups = "drop") |>
  mutate(panel = paste0(region, "\n", lab))
region_df <- region_df |>
  left_join(select(rho_lab, region, panel), by = "region") |>
  mutate(panel = factor(panel, levels = rho_lab$panel[match(c("Plaque zone", "Non-plaque"), rho_lab$region)]))

pE <- ggplot(region_df, aes(.data[[plaque_x]], pct)) +
  geom_point(aes(fill = diagnosis), shape = 21, size = 3.2, stroke = 0.6, colour = "white") +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  scale_x_log10(expand = expansion(mult = 0.12)) +
  scale_y_log10(expand = expansion(mult = 0.12), labels = \(x) paste0(x, "%")) +
  dx_fill +
  labs(x = plaque_x_lab[[plaque_x]], y = "% area GPNMB+ (log scale)",
       title = "Plaque number vs GPNMB+ area inside and outside plaques")
pE <- if (requireNamespace("ggrepel", quietly = TRUE)) {
  pE + ggrepel::geom_text_repel(aes(label = short_label), size = 2.5, colour = "grey30", seed = 1)
} else {
  pE + geom_text(aes(label = short_label), size = 2.5, colour = "grey30", vjust = -1.1)
}
save_plot(pE, "E_plaques_vs_pct_gpnmb", w = 9, h = 4.8)
print(pE)

## ---- 7F. GPNMB positivity by plaque size (ALL plaques, shows the cutoff) -----------
bin_width_um <- 5      # bin width for the observed points
min_bin_n    <- 20     # bins with fewer plaques are not plotted (too noisy)

size_df <- plaques_all |>
  select(diam_um = zone_diam_um, positive) |>
  filter(is.finite(diam_um), diam_um > 0)

# Logistic fit, only if there are both GPNMB+ and GPNMB- plaques to fit
grid <- tibble(diam_um = seq(quantile(size_df$diam_um, 0.01),
                             quantile(size_df$diam_um, 0.99), length.out = 200))
if (n_distinct(size_df$positive) == 2) {
  fit <- glm(positive ~ splines::ns(diam_um, df = 3), family = binomial, data = size_df)
  pr  <- predict(fit, newdata = grid, type = "link", se.fit = TRUE)
  grid <- mutate(grid, p  = plogis(pr$fit),
                 lo = plogis(pr$fit - 1.96 * pr$se.fit),
                 hi = plogis(pr$fit + 1.96 * pr$se.fit))
} else {
  message("All plaques are GPNMB+ (or all GPNMB-); skipping the logistic fit in plot F.")
  grid <- mutate(grid, p = NA_real_, lo = NA_real_, hi = NA_real_)
}

# Observed rate per 5 um bin, plotted at the bin centre; point size = plaques in bin
binned <- size_df |>
  mutate(bin_mid = (floor(diam_um / bin_width_um) + 0.5) * bin_width_um) |>
  group_by(bin_mid) |>
  summarise(n = n(), p = mean(positive), .groups = "drop") |>
  filter(n >= min_bin_n)

pF <- ggplot(grid, aes(diam_um, p)) +
  annotate("rect", xmin = -Inf, xmax = min_zone_diam_um, ymin = -Inf, ymax = Inf,
           fill = "grey85", alpha = 0.5) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#257de0", alpha = 0.15) +
  geom_line(colour = "#257de0", linewidth = 0.8) +
  geom_point(data = binned, aes(bin_mid, p, size = n), colour = "grey20") +
  geom_vline(xintercept = min_zone_diam_um, linetype = "dashed", colour = "grey40") +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  scale_size_area(max_size = 4, name = "Plaques in bin") +
  labs(x = "Plaque zone diameter (\u00b5m)", y = "P(plaque is GPNMB+)",
       title = "GPNMB positivity by plaque size",
       subtitle = paste0("All plaques pooled (n = ", nrow(size_df), "); grey = excluded (< ",
                         min_zone_diam_um, " \u00b5m)\nLine = logistic fit \u00b1 95% CI; points = observed rate per ",
                         bin_width_um, " \u00b5m bin"))
save_plot(pF, "F_gpnmb_positivity_by_size", w = 6.5, h = 4.5)
print(pF)

cat("\nDone. Tables and plots written to:\n  ", out_dir, "\n")



## ---- 8. Does plaque enrichment differ between diagnoses? (exploratory) -----------
# Unit = sample; outcome = log2(% zone / % non-plaque) from section 5
dx_df <- per_sample |>
  mutate(diagnosis = droplevels(diagnosis),
         region    = tolower(str_extract(stem, regex("post_temp|sup_temp|hipp|temp", ignore_case = TRUE))),
         region    = if_else(region == "hipp", "Hippocampus", "Temporal"),
         l2_zone   = log2(pct_zone),
         l2_np     = log2(pct_nonplaque))

# (a) Group summaries
dx_summary <- dx_df |>
  group_by(diagnosis) |>
  summarise(n                    = n(),
            median_fold          = 2^median(log2_enrich),
            geomean_fold         = 2^mean(log2_enrich),
            median_pct_zone      = median(pct_zone),
            median_pct_nonplaque = median(pct_nonplaque),
            .groups = "drop")
cat("\n== Enrichment by diagnosis ==\n")
print(as.data.frame(mutate(dx_summary, across(where(is.double), \(x) signif(x, 3)))))

# (b) Omnibus Kruskal-Wallis: on the enrichment, and on each side of the ratio,
#     to see whether any difference comes from the plaque or the background
kw <- tibble(outcome = c("log2 enrichment (zone / non-plaque)", "% GPNMB+ zone", "% GPNMB+ non-plaque"),
             var     = c("log2_enrich", "l2_zone", "l2_np")) |>
  mutate(kruskal_p = map_dbl(var, \(v) kruskal.test(dx_df[[v]], dx_df$diagnosis)$p.value)) |>
  select(-var)
cat("\n== Kruskal-Wallis across diagnoses ==\n")
print(as.data.frame(kw))

# (c) Pairwise: fold ratio between diagnoses (Welch CI on log2) + rank-sum p, Holm-adjusted
dx_pairs <- combn(levels(dx_df$diagnosis), 2, simplify = FALSE)
pair_tab <- map_dfr(dx_pairs, \(pr) {
  a  <- dx_df$log2_enrich[dx_df$diagnosis == pr[1]]
  b  <- dx_df$log2_enrich[dx_df$diagnosis == pr[2]]
  tt <- t.test(a, b)
  tibble(comparison      = paste(pr[1], "vs", pr[2]),
         n1 = length(a), n2 = length(b),
         fold_ratio      = 2^(mean(a) - mean(b)),     # >1 = first group more enriched
         ratio_CI95_low  = 2^tt$conf.int[1],
         ratio_CI95_high = 2^tt$conf.int[2],
         wilcox_p        = wilcox.test(a, b)$p.value)
}) |>
  mutate(wilcox_p_holm = p.adjust(wilcox_p, method = "holm"))
cat("\n== Pairwise comparisons of enrichment ==\n")
print(as.data.frame(mutate(pair_tab, across(where(is.double), \(x) signif(x, 3)))))

# (d) Sensitivity: does diagnosis still matter once brain region is accounted for?
if (n_distinct(dx_df$region) > 1) {
  fit_dx <- lm(log2_enrich ~ diagnosis + region, data = dx_df)
  cat("\n== Linear model: log2 enrichment ~ diagnosis + region (F-tests) ==\n")
  print(drop1(fit_dx, test = "F"))
  print(table(dx_df$diagnosis, dx_df$region))
}





write_csv(dx_summary, file.path(out_dir, "dx_enrichment_summary.csv"))
write_csv(kw,         file.path(out_dir, "dx_kruskal.csv"))
write_csv(pair_tab,   file.path(out_dir, "dx_pairwise.csv"))

# (d) Plot: enrichment by diagnosis
pDx <- ggplot(dx_df, aes(diagnosis, log2_enrich)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  stat_summary(fun = median, fun.min = median, fun.max = median,
               geom = "crossbar", width = 0.45, linewidth = 0.4, colour = "black") +
  geom_point(aes(fill = diagnosis), shape = 21, size = 3, stroke = 0.6, colour = "white",
             position = position_jitter(width = 0.08, height = 0, seed = 1)) +
  expand_limits(y = 0) +
  dx_fill +
  guides(fill = "none") +
  labs(x = NULL, y = "log2( % GPNMB+ plaque / % GPNMB+ non-plaque )",
       title = "GPNMB plaque enrichment by diagnosis",
       subtitle = paste0("Kruskal-Wallis ", fmt_p(kw$kruskal_p[1]), "; bar = median"))
save_plot(pDx, "H_enrichment_by_diagnosis", w = 4.8, h = 5)
print(pDx)











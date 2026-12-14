# =====================================================================
# Brown module robustness: (1) hub-depth sweep, (2) leave-one-out,
# (3) permutation null of 100 expression-matched random 20-gene modules
# Donor-level pseudobulk UCell, HC vs disease Wilcoxon, per disease.
# Assumes seurat_consensus, ALSData, PDData, ADData are loaded.
# =====================================================================

library(hdWGCNA); library(UCell); library(dplyr); library(tidyr); library(rstatix)



seurat_consensus=readRDS("F:/ConsensussMappingHCvsDisease/concensusForHDWGCNAMarriage_PD_AD_ALS_Final.rds")


#ok let's see how our modules are enriched in each of our diseases vs HC


ALSData<- readRDS("F:/ConsensussMappingHCvsDisease/ALS_Microglia_v1.rds")
PDData<- readRDS("F:/ConsensussMappingHCvsDisease/PD_Microglia_updatedHarmony_v3.rds")
ADData<- readRDS("F:/ConsensussMappingHCvsDisease/SEA-AD_Microglia-Only-AllDonors.rds")


# kME-ranked genes per module from the consensus object
hub_df <- GetHubGenes(seurat_consensus, n_hubs = 20)   # module, gene_name, kME
# -> named list of gene vectors, one per module
module_lists <- split(hub_df$gene_name, hub_df$module)



out_dir <- "F:/ConsensussMappingHCvsDisease"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# dataset metadata: donor col, group col, control label
ds <- list(
  ALS = list(obj = "ALSData", donor = "donor_id",  group = "Diagnosis", ctrl = "NC"),
  PD  = list(obj = "PDData",  donor = "ID",        group = "Diagnosis", ctrl = "NC"),
  AD  = list(obj = "ADData",  donor = "sample_id", group = "diagnosis", ctrl = "Control")
)

# ---- shared core: pseudobulk + Wilcoxon for every column matching `pattern` ----
# `label_fn` turns a UCell column name into the row label; returns a matrix.
pseudobulk_test <- function(obj, donor_col, group_col, control_label,
                            pattern, label_fn, row_levels = NULL) {
  sc <- grep(pattern, colnames(obj@meta.data), value = TRUE)
  d <- obj@meta.data %>%
    dplyr::select(donor = dplyr::all_of(donor_col),
                  group = dplyr::all_of(group_col), dplyr::all_of(sc)) %>%
    dplyr::group_by(donor, group) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(sc), mean), .groups = "drop") %>%
    tidyr::pivot_longer(dplyr::all_of(sc), names_to = "set", values_to = "score") %>%
    dplyr::mutate(set   = label_fn(set),
                  group = relevel(factor(group), ref = control_label)) %>%
    dplyr::group_by(set)
  
  stats <- rstatix::wilcox_test(d, score ~ group)
  eff   <- rstatix::wilcox_effsize(d, score ~ group)
  delta <- d %>% dplyr::summarise(
    delta = mean(score[group != control_label]) - mean(score[group == control_label]),
    .groups = "drop")
  
  res <- stats %>%
    dplyr::left_join(dplyr::select(eff, set, effsize), by = "set") %>%
    dplyr::left_join(delta, by = "set") %>%
    dplyr::select(set, delta, effsize, p)
  if (!is.null(row_levels)) res <- res %>%
    dplyr::mutate(set = factor(set, levels = row_levels)) %>% dplyr::arrange(set)
  res %>% tibble::column_to_rownames("set") %>% as.matrix()
}

score_all <- function(sets) {
  ALSData <<- AddModuleScore_UCell(ALSData, features = sets)
  PDData  <<- AddModuleScore_UCell(PDData,  features = sets)
  ADData  <<- AddModuleScore_UCell(ADData,  features = sets, chunk.size = 500, ncores = 3)
}

run_all <- function(pattern, label_fn, row_levels = NULL) {
  lapply(ds, function(m) pseudobulk_test(get(m$obj), m$donor, m$group, m$ctrl,
                                         pattern, label_fn, row_levels))
}

# =====================================================================
# 1. Hub-depth sweep: top 5/10/15/20/25/50 kME genes
# =====================================================================
n_levels <- c(5, 10, 15, 20, 25, 50)

brown_ranked <- GetHubGenes(seurat_consensus, n_hubs = max(n_levels)) %>%
  dplyr::filter(module == "brown") %>%
  dplyr::arrange(dplyr::desc(kME)) %>%
  dplyr::pull(gene_name)

brown_sets <- setNames(lapply(n_levels, function(n) head(brown_ranked, n)),
                       paste0("brown_top", n_levels))
score_all(brown_sets)

sweep <- run_all("^brown_top\\d+_UCell$",
                 function(x) sub("brown_top(\\d+)_UCell", "\\1", x),
                 row_levels = as.character(n_levels))

for (dz in names(sweep)) {
  cat("\n==", dz, "hub-depth sweep ==\n"); print(signif(sweep[[dz]], 3))
  write.csv(sweep[[dz]], file.path(out_dir, paste0("Brown_hubdepth_", dz, ".csv")))
}

# =====================================================================
# 2. Leave-one-out on the top-20 module
# =====================================================================
brown20  <- head(brown_ranked, 20)
loo_sets <- setNames(lapply(brown20, function(g) setdiff(brown20, g)),
                     paste0("brown_LOO_", brown20))
score_all(loo_sets)

loo <- run_all("^brown_LOO_.*_UCell$",
               function(x) sub("^brown_LOO_(.*)_UCell$", "\\1", x),
               row_levels = brown20)

# effect-size change vs full top-20 (LOO - full; negative = gene carries signal)
loo_change <- sapply(names(loo), function(dz) loo[[dz]][, "effsize"] - sweep[[dz]]["20", "effsize"])

for (dz in names(loo)) {
  cat("\n==", dz, "leave-one-out ==\n"); print(signif(loo[[dz]], 3))
  write.csv(loo[[dz]], file.path(out_dir, paste0("Brown_LOO_", dz, ".csv")))
}
print(round(loo_change, 3))
write.csv(loo_change, file.path(out_dir, "Brown_LOO_effsize_change.csv"))

# =====================================================================
# 3. Permutation test: 1000 random 20-gene modules per disease
#    Null sets are matched to brown20 on mean-expression bins within each
#    dataset (uniform random draws would understate the null).
# =====================================================================


library(hdWGCNA); library(UCell); library(dplyr); library(tidyr); library(rstatix)

seurat_consensus <- readRDS("F:/ConsensussMappingHCvsDisease/concensusForHDWGCNAMarriage_PD_AD_ALS_Final.rds")
ALSData <- readRDS("F:/ConsensussMappingHCvsDisease/ALS_Microglia_v1.rds")
PDData  <- readRDS("F:/ConsensussMappingHCvsDisease/PD_Microglia_updatedHarmony_v3.rds")
ADData  <- readRDS("F:/ConsensussMappingHCvsDisease/SEA-AD_Microglia-Only-AllDonors.rds")

out_dir <- "F:/ConsensussMappingHCvsDisease"

# ---- ALS donor_id rebuild (fixed guard) ----
if (!"donor_id" %in% colnames(ALSData@meta.data)) {
  masrori <- ALSData$orig.ident == "ALS_Masrori"
  ALSData$donor_id <- ifelse(masrori,
                             paste0("Masrori_", ALSData$Patient),
                             paste0("Zelic_",   ALSData$orig.ident))
}

# ---- brown top-20 (kME order) ----
hub_df       <- GetHubGenes(seurat_consensus, n_hubs = 20)
module_lists <- split(hub_df$gene_name, hub_df$module)
brown20 <- hub_df %>% dplyr::filter(module == "brown") %>%
  dplyr::arrange(dplyr::desc(kME)) %>% dplyr::pull(gene_name)

ds <- list(
  ALS = list(obj = "ALSData", donor = "donor_id",  group = "Diagnosis", ctrl = "NC"),
  PD  = list(obj = "PDData",  donor = "ID",        group = "Diagnosis", ctrl = "NC"),
  AD  = list(obj = "ADData",  donor = "sample_id", group = "diagnosis", ctrl = "Control")
)

# ---- pseudobulk + Wilcoxon core ----
pseudobulk_test <- function(obj, donor_col, group_col, control_label,
                            pattern, label_fn, row_levels = NULL) {
  sc <- grep(pattern, colnames(obj@meta.data), value = TRUE)
  d <- obj@meta.data %>%
    dplyr::select(donor = dplyr::all_of(donor_col),
                  group = dplyr::all_of(group_col), dplyr::all_of(sc)) %>%
    dplyr::group_by(donor, group) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(sc), mean), .groups = "drop") %>%
    tidyr::pivot_longer(dplyr::all_of(sc), names_to = "set", values_to = "score") %>%
    dplyr::mutate(set   = label_fn(set),
                  group = relevel(factor(group), ref = control_label)) %>%
    dplyr::group_by(set)
  stats <- rstatix::wilcox_test(d, score ~ group)
  eff   <- rstatix::wilcox_effsize(d, score ~ group)
  delta <- d %>% dplyr::summarise(
    delta = mean(score[group != control_label]) - mean(score[group == control_label]),
    .groups = "drop")
  res <- stats %>%
    dplyr::left_join(dplyr::select(eff, set, effsize), by = "set") %>%
    dplyr::left_join(delta, by = "set") %>%
    dplyr::select(set, delta, effsize, p)
  if (!is.null(row_levels)) res <- res %>%
    dplyr::mutate(set = factor(set, levels = row_levels)) %>% dplyr::arrange(set)
  res %>% tibble::column_to_rownames("set") %>% as.matrix()
}

run_all <- function(pattern, label_fn, row_levels = NULL) {
  lapply(ds, function(m) pseudobulk_test(get(m$obj), m$donor, m$group, m$ctrl,
                                         pattern, label_fn, row_levels))
}

# ---- expression-matched null sets ----
n_perm <- 1000
make_null_sets <- function(obj, target, n_perm, n_bins = 25, seed = 1) {
  set.seed(seed)
  mat  <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
  expr <- Matrix::rowMeans(mat); expr <- expr[expr > 0]
  bins <- setNames(cut(rank(expr, ties.method = "first"), n_bins, labels = FALSE), names(expr))
  pool <- setdiff(names(expr), target)
  tb   <- bins[intersect(target, names(bins))]
  if (length(tb) < length(target))
    warning(length(target) - length(tb), " target gene(s) absent; null sets sized to ", length(tb))
  need <- table(tb)
  lapply(seq_len(n_perm), function(i) unname(unlist(lapply(names(need), function(b) {
    pb <- pool[bins[pool] == as.integer(b)]
    pb[sample.int(length(pb), need[[b]])]
  }))))
}

# ---- score observed top-20 + 100 nulls in one UCell pass per dataset ----
perm_names <- sprintf("brown_perm%03d", seq_len(n_perm))
sets_for <- function(obj) c(list(brown_obs = brown20),
                            setNames(make_null_sets(obj, brown20, n_perm), perm_names))

ALSData <- AddModuleScore_UCell(ALSData, features = sets_for(ALSData))
PDData  <- AddModuleScore_UCell(PDData,  features = sets_for(PDData))
ADData  <- AddModuleScore_UCell(ADData,  features = sets_for(ADData), chunk.size = 500, ncores = 3)

obs  <- run_all("^brown_obs_UCell$",     function(x) "obs")
perm <- run_all("^brown_perm\\d+_UCell$", function(x) sub("brown_perm(\\d+)_UCell", "\\1", x),
                row_levels = sprintf("%03d", seq_len(n_perm)))

# ---- observed vs null ----
perm_summary <- dplyr::bind_rows(lapply(names(perm), function(dz) {
  o <- obs[[dz]]["obs", ]; null <- perm[[dz]]
  tibble::tibble(
    disease         = dz,
    obs_delta       = o["delta"],
    obs_effsize     = o["effsize"],
    obs_p           = o["p"],
    null_delta_mean = mean(null[, "delta"]),
    null_delta_sd   = sd(null[, "delta"]),
    z_delta         = (o["delta"] - mean(null[, "delta"])) / sd(null[, "delta"]),
    emp_p_delta     = (1 + sum(abs(null[, "delta"]) >= abs(o["delta"]))) / (n_perm + 1),
    emp_p_effsize   = (1 + sum(null[, "effsize"]    >= o["effsize"]))    / (n_perm + 1),
    null_frac_p05   = mean(null[, "p"] < 0.05)
  )
}))

for (dz in names(perm))
  write.csv(perm[[dz]], file.path(out_dir, paste0("Brown_perm_", dz, ".csv")))
print(perm_summary, width = Inf)
write.csv(perm_summary, file.path(out_dir, "Brown_perm_summary.csv"), row.names = FALSE)







library(dplyr); library(ggplot2)
out_dir <- "F:/ConsensussMappingHCvsDisease"
summ    <- read.csv(file.path(out_dir, "Brown_perm_summary.csv"))
null_df <- dplyr::bind_rows(lapply(c("ALS", "PD", "AD"), function(dz)
  read.csv(file.path(out_dir, paste0("Brown_perm_", dz, ".csv"))) %>%
    dplyr::mutate(disease = dz)))
n_perm <- sum(null_df$disease == "ALS")

lab_df <- null_df %>%
  dplyr::group_by(disease) %>%
  dplyr::summarise(n_hits = sum(p <= summ$obs_p[summ$disease == dplyr::first(disease)]),
                   .groups = "drop") %>%
  dplyr::left_join(dplyr::select(summ, disease, obs_p), by = "disease") %>%
  dplyr::mutate(emp_p = (1 + n_hits) / (n_perm + 1),
                label = sprintf("observed p = %.3g\nnull \u2264 obs: %d/%d\nempirical p = %.3f",
                                obs_p, n_hits, n_perm, emp_p),
                disease = factor(disease, levels = c("ALS", "PD", "AD")))
null_df$disease <- factor(null_df$disease, levels = c("ALS", "PD", "AD"))

dz_cols <- c(ALS = "#8856A7", PD = "#E69F00", AD = "#009E73")

p <- ggplot(null_df, aes(p, fill = disease)) +
  geom_histogram(breaks = seq(0, 1, 0.1), colour = "grey30") +
  geom_vline(data = lab_df, aes(xintercept = obs_p), colour = "#c0392b", linewidth = 1) +
  geom_text(data = lab_df, aes(x = 0.98, y = Inf, label = label),
            hjust = 1, vjust = 1.3, size = 3.2, lineheight = 0.95, inherit.aes = FALSE) +
  facet_wrap(~ disease, ncol = 3) +
  scale_fill_manual(values = dz_cols, guide = "none") +
  theme_bw(base_size = 12) +
  labs(x = paste0("Wilcoxon p (HC vs disease), ", n_perm,
                  " expression-matched random 20-gene modules"),
       y = "Number of null modules",
       title = "Brown module Test Statistic vs permutation null")

ggsave(file.path(out_dir, "Brown_perm_pvalue_histogramsUpdated.pdf"), p, width = 11, height = 4)
print(p)
write.csv(dplyr::select(lab_df, disease, obs_p, n_hits, emp_p),
          file.path(out_dir, "Brown_perm_empirical_p.csv"), row.names = FALSE)



library(dplyr); library(ggplot2)

out_dir <- "F:/ConsensussMappingHCvsDisease"
sweep <- read.csv(file.path(out_dir, "Brown_module_hubdepth_sweep.csv"))

# BH within disease if the file predates the p.adj column
if (!"p.adj" %in% colnames(sweep))
  sweep <- sweep %>% dplyr::group_by(disease) %>%
  dplyr::mutate(p.adj = p.adjust(p, "BH")) %>% dplyr::ungroup()

hm <- sweep %>%
  dplyr::mutate(disease = factor(disease, levels = c("ALS", "PD", "AD")),
                n_hubs  = factor(n_hubs, levels = sort(unique(n_hubs))),
                neglog  = -log10(p.adj),
                label   = sprintf("%.3f", p.adj),
                sig     = p.adj < 0.05)

p <- ggplot(hm, aes(disease, n_hubs, fill = neglog)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = label, fontface = ifelse(sig, "bold", "plain")), size = 3.6) +
  scale_fill_gradient(low = "white", high = "#c0392b", name = expression(-log[10]~p[adj])) +
  scale_y_discrete(limits = rev) +
  coord_equal() +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.title.x = element_blank()) +
  labs(y = "Brown module size (top-n kME hub genes)",
       title = "Brown module HC vs disease across module sizes")

ggsave(file.path(out_dir, "Brown_hubdepth_heatmap_updater.pdf"), p, width = 5, height = 5)
print(p)





library(dplyr); library(ggplot2)
out_dir <- "F:/ConsensussMappingHCvsDisease"

# =====================================================================
# 1. Brown hub-depth heatmap (raw p)
# =====================================================================
sweep <- read.csv(file.path(out_dir, "Brown_module_hubdepth_sweep.csv"))

hm1 <- sweep %>%
  dplyr::mutate(disease = factor(disease, levels = c("ALS", "PD", "AD")),
                n_hubs  = factor(n_hubs, levels = sort(unique(n_hubs))),
                neglog  = -log10(p),
                label   = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)),
                sig     = p < 0.05)

p1 <- ggplot(hm1, aes(disease, n_hubs, fill = neglog)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = label, fontface = ifelse(sig, "bold", "plain")), size = 3.6) +
  scale_fill_gradient(low = "white", high = "#c0392b", name = expression(-log[10]~p)) +
  scale_y_discrete(limits = rev) +
  coord_equal() +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.title.x = element_blank()) +
  labs(y = "Brown module size (top-n kME hub genes)",
       title = "Brown module HC vs disease across module sizes",
       subtitle = "Wilcoxon p, donor-level pseudobulk; bold = p < 0.05")

ggsave(file.path(out_dir, "Brown_hubdepth_heatmap.pdf"), p1, width = 5, height = 5)
print(p1)

# =====================================================================
# 2. All-modules heatmap (raw p, signed by direction)
# =====================================================================
res <- read.csv(file.path(out_dir, "AllDiseases_module_enrichment.csv"))
signed <- "delta" %in% names(res)

hm2 <- res %>%
  dplyr::filter(module != "grey") %>%
  dplyr::mutate(disease = factor(disease, levels = c("ALS", "PD", "AD")),
                neglog  = -log10(p),
                fillval = if (signed) sign(delta) * neglog else neglog,
                label   = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)),
                sig     = p < 0.05)

mod_order <- hm2 %>%
  dplyr::group_by(module) %>%
  dplyr::summarise(m = mean(fillval), .groups = "drop") %>%
  dplyr::arrange(m) %>%
  dplyr::pull(module)
hm2$module <- factor(hm2$module, levels = mod_order)

if (signed) {
  fill_scale <- scale_fill_gradient2(low = "#2980b9", mid = "white", high = "#c0392b",
                                     midpoint = 0, name = expression(signed~-log[10]~p))
  sub_txt    <- "Wilcoxon p, red = up in disease, blue = down; bold = p < 0.05"
} else {
  fill_scale <- scale_fill_gradient(low = "white", high = "#c0392b",
                                    name = expression(-log[10]~p))
  sub_txt    <- "Wilcoxon p; bold = p < 0.05"
}

p2 <- ggplot(hm2, aes(disease, module, fill = fillval)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = label, fontface = ifelse(sig, "bold", "plain")), size = 3.2) +
  fill_scale +
  coord_equal() +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.title = element_blank()) +
  labs(title = "Consensus modules: HC vs disease", subtitle = sub_txt)

ggsave(file.path(out_dir, "AllModules_HCvsDisease_heatmap.pdf"), p2,
       width = 5, height = 0.45 * length(mod_order) + 1.5)
print(p2)









## ok now let's see if any of htese modules are explained by variable sequencing depth and whtnot



library(UCell); library(dplyr); library(tidyr); library(ggplot2)

seurat_consensus <- AddModuleScore_UCell(seurat_consensus, features = module_lists,
                                         chunk.size = 500, ncores = 4)

# =====================================================================
# Depth check on consensus: UCell vs nCount / nFeature (/ %mito if present)
# =====================================================================
md <- seurat_consensus@meta.data
mc <- grep("_UCell$", colnames(md), value = TRUE)
mt_col <- grep("^percent.*mt$|^pct.*mt$|mito", colnames(md), value = TRUE, ignore.case = TRUE)[1]
cat("mito column:", mt_col, "\n")   # NA if none — then only nCount/nFeature are used

cell <- md %>%
  dplyr::select(disease = WGCNA_group, nCount_RNA, nFeature_RNA,
                dplyr::any_of(mt_col), dplyr::all_of(mc)) %>%
  tidyr::pivot_longer(dplyr::all_of(mc), names_to = "module", values_to = "score") %>%
  dplyr::mutate(module = sub("_UCell$", "", module)) %>%
  dplyr::filter(module != "grey")

# Spearman with each technical covariate, overall and per disease
cor_fun <- function(d) tibble::tibble(
  rho_nCount   = cor(d$score, d$nCount_RNA,   method = "spearman"),
  rho_nFeature = cor(d$score, d$nFeature_RNA, method = "spearman"),
  rho_mito     = if (!is.na(mt_col)) cor(d$score, d[[mt_col]], method = "spearman") else NA_real_)

cors <- bind_rows(
  cell %>% group_by(module) %>% group_modify(~ cor_fun(.x)) %>% mutate(disease = "all"),
  cell %>% group_by(module, disease) %>% group_modify(~ cor_fun(.x))
) %>% ungroup() %>% arrange(module, disease)

print(cors, n = Inf)
write.csv(cors, "Consensus_UCell_depth_correlations.csv", row.names = FALSE)

# binned curves: mean score across 30 log-depth bins, coloured by disease
binned <- cell %>%
  mutate(bin = cut(log10(nCount_RNA), breaks = 30, labels = FALSE)) %>%
  group_by(module, disease, bin) %>%
  summarise(log_nCount = mean(log10(nCount_RNA)), score = mean(score), n = n(), .groups = "drop") %>%
  dplyr::filter(n >= 50)

p_depth <- ggplot(binned, aes(log_nCount, score, colour = disease)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ module, scales = "free_y") +
  theme_bw(base_size = 11) +
  labs(x = "log10(nCount_RNA)", y = "UCell score", colour = NULL)
ggsave("Consensus_UCell_vs_nCount_byModule.pdf", p_depth, width = 12, height = 8)
print(p_depth)

# quick summary: which modules are most depth-bound
cors %>% dplyr::filter(disease == "all") %>% arrange(desc(abs(rho_nCount)))
# ==============================================================================
# INDD Neuropath AD (rs199347): donor counts for every analysis + Supp Tables 8/9
# ==============================================================================
# Every count comes from ONE per-donor flag table built from the two input files,
# so all analyses use the same definitions and the overlaps can be checked.
#
#   Base        = NPDx contains "Alzheimer" + rs199347 genotype + age at death
#                 + Male/Female + APOE genotype
#   Models      = Base + complete cases on score + age, sex, PMI, APOE e4
#   Figure 7    = Base + >= 1 usable regional Abeta rating ("Not Avail" doesn't count)
#   Figure 8B   = models restricted to Figure 7 donors
#   Supp tables = every analysed donor: in >= 1 of the CERAD / Braak 0-VI / Thal
#                 models or Figure 7. Blank cells = not available.
#
# Runs standalone. Doesn't overwrite your session objects (cc, fig_stats,
# pathTotTable, ...); if cc / fig_stats exist it compares against them (section 6).
# ------------------------------------------------------------------------------
library(readxl)
library(openxlsx)

path_file   <- "/Volumes/PC60/InqueryDatasets/FinalizedSets/allPathData_Cerad_Ammended.xlsx"
spread_file <- "/Volumes/PC60/InqueryDatasets/FinalizedSets/allPathSpreadData.xlsx"
out_dir     <- "/Volumes/PC60/InqueryDatasets/MR_outputs"

P <- as.data.frame(read_excel(path_file,   guess_max = 1e5))
S <- as.data.frame(read_excel(spread_file, guess_max = 1e5))
cat("Duplicated INDDIDs  amended:", sum(duplicated(P$INDDID)), "| spread:", sum(duplicated(S$INDDID)), "\n")  # both 0

num <- function(x) suppressWarnings(as.numeric(x))
scorePath <- function(x) {                      # CNDR rating -> number; Not Avail / Unknown -> NA
  map <- c("0" = 0, "none" = 0, "rare" = 0.5, "1" = 1, "1+" = 1, "mild" = 1,
           "2" = 2, "2+" = 2, "moderate" = 2, "3" = 3, "3+" = 3, "severe" = 3)
  unname(map[tolower(trimws(as.character(x)))])
}

# ---- 1. Donor variables (one row per donor in the amended file) --------------
dose <- unname(c(TT = 2, CT = 1, CC = 0)[sub(".*(TT|CT|CC).*", "\\1", P$rs199347)])  # INDD T/C; TT = AA
apoe <- gsub(" ", "", P$APOE)
e4   <- ifelse(grepl("^E[234]/E[234]$", apoe), nchar(gsub("[^4]", "", apoe)), NA)
age  <- num(P$AgeatDeath)

s <- S[match(as.character(P$INDDID), as.character(S$INDDID)), ]   # PMI + global scores live here
pmi    <- num(s$PMI)
cerad  <- num(s$CERAD);   cerad[!cerad   %in% 0:3] <- NA
braak6 <- num(s$Braak06); braak6[!braak6 %in% 0:6] <- NA
braak3 <- num(s$Braak03); braak3[!braak3 %in% 0:3] <- NA
thal   <- num(s$ABeta);   thal[!thal     %in% 0:3] <- NA
for (v in c("PMI", "CERAD", "Braak06", "Braak03", "ABeta")) {      # should list only "Unknown"-type text
  raw <- trimws(as.character(s[[v]]))
  cat(v, "non-numeric values:", unique(raw[!is.na(raw) & raw != "" & is.na(num(raw))]), "\n")
}

# ---- 2. Regional Abeta ratings -----------------------------------------------
region_names <- c(   # the 18 regions shown in Table 9
  Amyg = "Amygdala",              DG   = "Dentate gyrus",         CS  = "Hippocampus",
  EC   = "Entorhinal cortex",     MF   = "Middle frontal cortex", Ang = "Angular gyrus",
  SMT  = "Superior/middle temporal cortex", TS = "Thalamus/subthalamus", Cing = "Cingulate cortex",
  OC   = "Occipital cortex",      CP   = "Caudate/putamen",       GP  = "Globus pallidus",
  MB   = "Midbrain",              SN   = "Substantia nigra",      Pons = "Pons",
  LC   = "Locus coeruleus",       Med  = "Medulla",               CB  = "Cerebellum")
fig7_regions <- c(names(region_names), "MC", "OFC")   # Fig 7 candidates; kept if >= 100 usable (below)

cols <- paste0(fig7_regions, "AntibodyPlaques")
stopifnot(all(cols %in% names(P)))
rate <- sapply(fig7_regions, function(r) scorePath(P[[paste0(r, "AntibodyPlaques")]]))
raw  <- tolower(trimws(unlist(lapply(cols, function(cl) as.character(P[[cl]])))))
cat("Regional values not mapped (-> NA):", unique(raw[!is.na(raw) & raw != "" & is.na(scorePath(raw))]), "\n")

# ---- 3. Per-donor flags --------------------------------------------------------
base   <- grepl("Alzheimer", P$NPDx, fixed = TRUE) & !is.na(dose) & !is.na(age) &
  P$Sex %in% c("Male", "Female") & !is.na(e4)
cov_ok <- base & !is.na(pmi)                                          # all model covariates present

usable    <- !is.na(rate) & base
fig7_used <- colnames(usable)[colSums(usable) >= 100]
cat("Figure 7 regions used:", fig7_used, "\n")
fig7   <- base & rowSums(usable[, fig7_used, drop = FALSE]) > 0
tables <- (cov_ok & (!is.na(cerad) | !is.na(braak6) | !is.na(thal))) | fig7   # union of all analyses

an <- list(
  "Base: Neuropath AD + genotype + age + M/F + APOE" = base,
  "CERAD model (+ PMI)"                              = cov_ok & !is.na(cerad),
  "Braak 0-VI model (+ PMI)"                         = cov_ok & !is.na(braak6),
  "Thal A score model (+ PMI)"                       = cov_ok & !is.na(thal),
  "Figure 7: regional Abeta"                         = fig7,
  "Figure 8B CERAD (Fig 7 donors)"                   = fig7 & cov_ok & !is.na(cerad),
  "Figure 8B Braak 0-VI (Fig 7 donors)"              = fig7 & cov_ok & !is.na(braak6),
  "Figure 8B Thal A score (Fig 7 donors)"            = fig7 & cov_ok & !is.na(thal),
  "Supplementary Tables 8/9"                         = tables)

# ---- 4. Counts per analysis, with genotype split -----------------------------
counts <- data.frame(Analysis = names(an),
                     n  = sapply(an, sum),
                     AA = sapply(an, function(k) sum(k & dose == 2, na.rm = TRUE)),
                     AG = sapply(an, function(k) sum(k & dose == 1, na.rm = TRUE)),
                     GG = sapply(an, function(k) sum(k & dose == 0, na.rm = TRUE)),
                     row.names = NULL)
cat("\n==== Donors per analysis ====\n"); print(counts, right = FALSE)

# ---- 5. Who drops out where (INDDIDs) -------------------------------------------
show <- function(label, k) {
  ids <- P$INDDID[k]
  cat(sprintf("%-42s %4d  %s%s\n", label, length(ids), paste(head(ids, 15), collapse = ", "),
              if (length(ids) > 15) ", ..." else ""))
}
cat("\n==== Base donors excluded, by reason ====\n")
show("No PMI",                             base & is.na(pmi))
show("No CERAD",                           base & is.na(cerad))
show("No Braak 0-VI",                      base & is.na(braak6))
show("No Thal A score",                    base & is.na(thal))
show("No usable regional rating (Fig 7)",  base & !fig7)
show("Not in Supp Tables 8/9",             base & !tables)
cat("\n==== Overlap checks ====\n")
show("In Figure 7, not in tables",         fig7 & !tables)
show("In CERAD model, not in tables",      an[[2]] & !tables)
show("In tables, not in CERAD model",      tables & !an[[2]])

# ---- 6. Compare with objects from your analysis session (if loaded) -----------
if (exists("cc"))
  cat("\nB9 cc:", nrow(cc), "rows | same donors as 'CERAD model' here:",
      setequal(as.character(cc$INDDID), as.character(P$INDDID[an[[2]]])), "\n")
if (exists("fig_stats")) { cat("\nfig_stats n_model:\n"); print(fig_stats[, c("measure", "n_model")]) }

# ---- 7. Supplementary Tables 8 and 9 (no INDDIDs; AA, AG, GG; file order within) ----
idx <- which(tables)[order(-dose[tables], method = "radix")]   # radix = stable
supp8 <- data.frame(
  `Primary neuropathological diagnosis` = P$NPDx[idx],
  `rs199347 genotype`                   = c("GG", "AG", "AA")[dose[idx] + 1],
  `rs199347 A-allele dosage`            = dose[idx],
  `Age at death (years)`                = ifelse(age[idx] >= 90, "90+", as.character(age[idx])),
  `Sex`                                 = P$Sex[idx],
  `PMI (h)`                             = pmi[idx],
  `APOE e4 alleles (n)`                 = e4[idx],
  `CERAD score (0-3)`                   = cerad[idx],
  `Braak NFT stage (0-6)`               = braak6[idx],
  `Braak NFT stage (0-3)`               = braak3[idx],
  `Thal phase, A score (0-3)`           = thal[idx],
  check.names = FALSE, row.names = NULL)
ab <- rate[idx, names(region_names), drop = FALSE]
colnames(ab) <- region_names
supp9 <- data.frame(Donor = seq_along(idx), ab, check.names = FALSE, row.names = NULL)
in9   <- fig7[idx]                          # Figure 7 donors (>= 1 regional rating)
supp9 <- supp9[in9, ]                       # Donor n still = Table 8 row n
cat("Dropped from Table 9 (no regional rating): Donor", setdiff(seq_along(idx), supp9$Donor), "\n")   # expect 4
cat("Rows in Table 9:", nrow(supp9), "\n")   # expect 619

stopifnot(nrow(supp9) == sum(in9),
          all(rowSums(!is.na(supp9[, -1])) > 0),   # no blank regional rows
          !any(Reduce(`|`, an[2:8]) & !tables))      # every analysed donor is in the tables
cat("\nRows in Supp Table 8:", nrow(supp8), "| Supp Table 9:", nrow(supp9),
    "| ages shown as 90+:", sum(supp8$`Age at death (years)` == "90+"), "\n")
cat("Rows with no CERAD/Braak/Thal (Fig 7 only):", sum(rowSums(!is.na(supp8[, 8:11])) == 0),
    "| rows with no regional rating (models only):", sum(rowSums(!is.na(supp9[, -1])) == 0), "\n")

# ---- 8. Write -----------------------------------------------------------------
write_book <- function(sheets, file) {
  wb <- createWorkbook()
  for (nm in names(sheets)) {
    addWorksheet(wb, nm)
    writeData(wb, nm, sheets[[nm]], headerStyle = createStyle(textDecoration = "bold"))  # NA -> blank
    freezePane(wb, nm, firstRow = TRUE)
    setColWidths(wb, nm, cols = seq_along(sheets[[nm]]), widths = "auto")
  }
  saveWorkbook(wb, file.path(out_dir, file), overwrite = TRUE)
  cat("Saved:", file.path(out_dir, file), "\n")
}
write_book(list(`Supplementary Table 8` = supp8), "Supplementary_Table_8.xlsx")
write_book(list(`Supplementary Table 9` = supp9), "Supplementary_Table_9.xlsx")

# Internal only (has INDDIDs): counts + which donor is in which analysis
flags <- data.frame(INDDID = P$INDDID, genotype = c("GG", "AG", "AA")[dose + 1],
                    as.data.frame(an, check.names = FALSE), check.names = FALSE)[base, ]
write_book(list(Counts = counts, `Donor flags` = flags), "INDD_cohort_counts_INTERNAL.xlsx")
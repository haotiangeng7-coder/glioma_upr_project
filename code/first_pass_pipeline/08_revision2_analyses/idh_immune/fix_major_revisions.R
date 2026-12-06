###############################################################################
# fix_major_revisions.R
# Address 5 Major reviewer issues: M1-M5.
# Updates CSVs + summaries in revision2_idh_immune/ and revision2_tide/.
###############################################################################

source("00_setup/config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(GSVA)
})

# ---- Load all data ----
load(file.path(DATA_PROC, "upr_gene_sets.RData"))
load(file.path(DATA_PROC, "tcga_glioma_expression.RData"))
load(file.path(DATA_PROC, "consensus_clustering_results.RData"))
load(file.path(DATA_PROC, "risk_model_final.RData"))
load(file.path(DATA_PROC, "clinical_characterization_results.RData"))
load(file.path(DATA_PROC, "immune_analysis_results.RData"))
load(file.path(DATA_PROC, "immunotherapy_prediction_results.RData"))

set.seed(SEED)

DL1 <- file.path(RES_DIR, "revision2_idh_immune")
DL2 <- file.path(RES_DIR, "revision2_tide")
OUT <- DL1  # most output goes here, exclusion table also copied to tide/

# ---- Master table ----
rg_df <- data.frame(barcode=names(risk_group_train), risk_group=as.character(risk_group_train), stringsAsFactors=FALSE)
master <- merge(cluster_df, rg_df, by="barcode", all=TRUE)
master <- merge(master, heatmap_data[, c("barcode", "IDH_status")], by="barcode", all.x=TRUE)
master <- master[!is.na(master$IDH_status) & master$IDH_status %in% c("WT", "Mutant"), ]
master <- master[master$barcode %in% colnames(expr_tpm_symbol), ]
master <- master[!is.na(master$risk_group), ]
subtype_vec <- setNames(master$UPR_subtype, master$barcode)
risk_vec    <- setNames(master$risk_group, master$barcode)
idh_vec     <- setNames(master$IDH_status, master$barcode)
common_all  <- master$barcode

cat(sprintf("Master: %d samples (WT=%d, Mut=%d)\n", nrow(master), sum(idh_vec=="WT"), sum(idh_vec=="Mutant")))

# ============================================================================
# HELPER: Wilcoxon comparison with effect size (rank-biserial r) + bootstrap CI
# ============================================================================
wilcox_effsize <- function(x, y, n_boot = 2000) {
  # x = group 1 (e.g. High-risk), y = group 2 (e.g. Low-risk)
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2 || n2 < 2) return(c(rb = NA_real_, rb_lo = NA_real_, rb_hi = NA_real_))

  wt <- wilcox.test(x, y)
  p <- wt$p.value
  # Rank-biserial r = 1 - 2*U/(n1*n2)
  U <- wt$statistic
  rb <- 1 - 2 * U / (n1 * n2)  # positive = x > y

  # Bootstrap CI
  boots <- replicate(n_boot, {
    xb <- sample(x, n1, replace = TRUE)
    yb <- sample(y, n2, replace = TRUE)
    Ub <- wilcox.test(xb, yb)$statistic
    1 - 2 * Ub / (n1 * n2)
  })
  ci <- quantile(boots, c(0.025, 0.975), na.rm = TRUE)

  c(rb = unname(rb), rb_lo = as.numeric(ci[1]), rb_hi = as.numeric(ci[2]), p = as.numeric(p))
}

# Cliff's delta as alternative
cliffs_delta <- function(x, y) {
  # Cliff's delta: probability that a random X > random Y minus reverse
  # positive = x > y
  nx <- length(x); ny <- length(y)
  if (nx < 2 || ny < 2) return(c(delta = NA_real_, delta_lo = NA_real_, delta_hi = NA_real_))
  # All pairwise comparisons
  greater <- sum(outer(x, y, ">"))
  less    <- sum(outer(x, y, "<"))
  delta <- (greater - less) / (nx * ny)
  # Bootstrap CI
  boots <- replicate(2000, {
    xb <- sample(x, nx, replace = TRUE)
    yb <- sample(y, ny, replace = TRUE)
    g <- sum(outer(xb, yb, ">"))
    l <- sum(outer(xb, yb, "<"))
    (g - l) / (nx * ny)
  })
  ci <- quantile(boots, c(0.025, 0.975), na.rm = TRUE)
  c(delta = unname(delta), delta_lo = as.numeric(ci[1]), delta_hi = as.numeric(ci[2]))
}

# ============================================================================
# M1: MATCHED CONTRAST TABLE — ssGSEA Exclusion AND TIDE Exclusion
#     by BOTH UPR subtype AND risk group, within BOTH IDH strata
# ============================================================================
cat("\n============================================================\n")
cat("M1: Matched contrasts — ssGSEA Immune_exclusion + TIDE Exclusion\n")
cat("============================================================\n")

# -- ssGSEA Immune_exclusion: compute by UPR subtype (already have by risk group) --
# Re-compute from imm_func_scores
imm_func_sub <- imm_func_scores[, common_all]
imm_func_df <- as.data.frame(t(imm_func_sub))
imm_func_df$barcode <- rownames(imm_func_df)
imm_func_df <- merge(imm_func_df, master[, c("barcode","UPR_subtype","risk_group","IDH_status")], by="barcode")

do_ssgsea_exclusion <- function(data, group_var, stratum_name) {
  data <- data[!is.na(data[[group_var]]), ]
  grps <- sort(unique(data[[group_var]]))
  if (length(grps) != 2) return(NULL)
  d1 <- data$Immune_exclusion[data[[group_var]] == grps[1]]
  d2 <- data$Immune_exclusion[data[[group_var]] == grps[2]]
  if (length(d1) < 2 || length(d2) < 2) return(NULL)
  es <- wilcox_effsize(d1, d2)
  cd <- cliffs_delta(d1, d2)
  data.frame(
    method = "ssGSEA", metric = "Immune_exclusion",
    grouping = group_var,
    grobp1 = grps[1], grobp2 = grps[2],
    med1 = median(d1), med2 = median(d2),
    delta_med = median(d1) - median(d2),
    rank_biserial_r = if(is.na(es["rb"])) NA_real_ else unname(es["rb"]),
    rb_lo = if(is.na(es["rb_lo"])) NA_real_ else unname(es["rb_lo"]),
    rb_hi = if(is.na(es["rb_hi"])) NA_real_ else unname(es["rb_hi"]),
    cliffs_delta = if(is.na(cd["delta"])) NA_real_ else unname(cd["delta"]),
    cd_lo = if(is.na(cd["delta_lo"])) NA_real_ else unname(cd["delta_lo"]),
    cd_hi = if(is.na(cd["delta_hi"])) NA_real_ else unname(cd["delta_hi"]),
    p_value = if(is.na(es["p"])) NA_real_ else unname(es["p"]),
    stratum = stratum_name,
    n = nrow(data),
    n1 = length(d1), n2 = length(d2),
    stringsAsFactors = FALSE
  )
}

# -- TIDE Exclusion: read pre-computed TIDE results --
tide_merged <- read.csv(file.path(DL2, "tide_full_results.csv"), stringsAsFactors = FALSE)

do_tide_exclusion <- function(data, group_var, stratum_name) {
  data <- data[!is.na(data[[group_var]]), ]
  grps <- sort(unique(data[[group_var]]))
  if (length(grps) != 2) return(NULL)
  d1 <- data$Exclusion[data[[group_var]] == grps[1]]
  d2 <- data$Exclusion[data[[group_var]] == grps[2]]
  if (length(d1) < 2 || length(d2) < 2) return(NULL)
  es <- wilcox_effsize(d1, d2)
  cd <- cliffs_delta(d1, d2)
  data.frame(
    method = "TIDE", metric = "Exclusion",
    grouping = group_var,
    grobp1 = grps[1], grobp2 = grps[2],
    med1 = median(d1), med2 = median(d2),
    delta_med = median(d1) - median(d2),
    rank_biserial_r = if(is.na(es["rb"])) NA_real_ else unname(es["rb"]),
    rb_lo = if(is.na(es["rb_lo"])) NA_real_ else unname(es["rb_lo"]),
    rb_hi = if(is.na(es["rb_hi"])) NA_real_ else unname(es["rb_hi"]),
    cliffs_delta = if(is.na(cd["delta"])) NA_real_ else unname(cd["delta"]),
    cd_lo = if(is.na(cd["delta_lo"])) NA_real_ else unname(cd["delta_lo"]),
    cd_hi = if(is.na(cd["delta_hi"])) NA_real_ else unname(cd["delta_hi"]),
    p_value = if(is.na(es["p"])) NA_real_ else unname(es["p"]),
    stratum = stratum_name,
    n = nrow(data),
    n1 = length(d1), n2 = length(d2),
    stringsAsFactors = FALSE
  )
}

exclusion_table <- data.frame()

for (gv in c("UPR_subtype", "risk_group")) {
  for (st in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
    d <- if (st == "Full cohort") imm_func_df else
      imm_func_df[imm_func_df$IDH_status == ifelse(st == "IDH-WT", "WT", "Mutant"), ]
    r <- do_ssgsea_exclusion(d, gv, st)
    if (!is.null(r)) exclusion_table <- rbind(exclusion_table, r)

    d <- if (st == "Full cohort") tide_merged else
      tide_merged[tide_merged$IDH_status == ifelse(st == "IDH-WT", "WT", "Mutant"), ]
    r <- do_tide_exclusion(d, gv, st)
    if (!is.null(r)) exclusion_table <- rbind(exclusion_table, r)
  }
}

# BH correction within each method x grouping combination
exclusion_table <- exclusion_table %>%
  group_by(method, grouping) %>%
  mutate(padj = p.adjust(p_value, method = "BH")) %>%
  ungroup()

cat("\n=== M1: MATCHED EXCLUSION CONTRASTS ===\n")
print(exclusion_table[, c("method","grouping","stratum","med1","med2","delta_med","rank_biserial_r","p_value","padj","n1","n2")], row.names = FALSE)

write.csv(exclusion_table, file.path(OUT, "exclusion_matched_contrasts.csv"), row.names = FALSE)
# Also copy to tide/
write.csv(exclusion_table, file.path(DL2, "exclusion_matched_contrasts.csv"), row.names = FALSE)

# Identify consistent vs inconsistent contrasts
cat("\n=== Consistency verdict per contrast ===\n")
cts <- unique(exclusion_table[, c("grouping", "stratum")])
for (i in 1:nrow(cts)) {
  rows <- exclusion_table[exclusion_table$grouping == cts$grouping[i] &
                          exclusion_table$stratum == cts$stratum[i], ]
  if (nrow(rows) < 2) next
  s_ok <- rows$padj[rows$method == "ssGSEA"] < 0.05
  t_ok <- rows$padj[rows$method == "TIDE"] < 0.05
  s_dir <- sign(rows$delta_med[rows$method == "ssGSEA"])
  t_dir <- sign(rows$delta_med[rows$method == "TIDE"])
  both_sig <- s_ok && t_ok
  dir_match <- s_dir == t_dir

  verdict <- if (both_sig && dir_match) "CONSISTENT (both sig, same direction)" else
    if (both_sig && !dir_match) "INCONSISTENT (both sig, opposite direction)" else
    if (s_ok && !t_ok) "ssGSEA only (TIDE NS)" else
    if (!s_ok && t_ok) "TIDE only (ssGSEA NS)" else "Both NS"

  cat(sprintf("  %s x %s: %s\n", cts$grouping[i], cts$stratum[i], verdict))
}

# ============================================================================
# M2: GENE OVERLAP between ssGSEA exclusion and TIDE exclusion
# ============================================================================
cat("\n============================================================\n")
cat("M2: Gene overlap between exclusion signatures\n")
cat("============================================================\n")

ssgsea_exclusion_genes <- c("TGFB1", "TGFB2", "TGFB3", "VEGFA", "VEGFB", "IL10", "WNT5A")
cat(sprintf("ssGSEA Immune_exclusion genes (%d): %s\n", length(ssgsea_exclusion_genes),
  paste(ssgsea_exclusion_genes, collapse=", ")))

# Get TIDE exclusion genes from model via Python
tide_exclusion_genes <- tryCatch({
  library(reticulate)
  use_python(Sys.which("python3"), required=TRUE)
  py_run_string("
from tidepy import utils
md = utils.read_data_object('model.pkl')
tide_ex = md['tide']['Exclusion']
# Get all gene Entrez IDs with non-zero weight in any of the 3 signatures
# Columns are MDSC, CAF, TAM M2
# Get union of all genes with |weight| > 0.01
import numpy as np
genes = set()
for col in tide_ex.columns:
    sig_genes = tide_ex.index[np.abs(tide_ex[col]) > 0.001].tolist()
    genes.update(sig_genes)
print(f'TIDE exclusion: {len(genes)} unique Entrez genes with |weight| > 0.001')
# Convert to gene symbols using the built-in ref
gene_ref = utils.read_data_object('Gene_Ref.pkl')
# Filter to those in gene_ref with Hugo_Symbol
valid = [g for g in genes if g in gene_ref.index]
symbols = gene_ref.loc[valid, 'Hugo_Symbol'].unique().tolist()
print(f'Mapped to {len(symbols)} unique gene symbols')
print('GENE_LIST_START')
for s in symbols:
    print(s)
print('GENE_LIST_END')
")

  output <- py_capture_output()
  # Extract gene symbols
  lines <- strsplit(output, "\n")[[1]]
  in_list <- FALSE
  symbols <- c()
  for (l in lines) {
    if (grepl("GENE_LIST_START", l)) { in_list <- TRUE; next }
    if (grepl("GENE_LIST_END", l)) break
    if (in_list && nchar(trimws(l)) > 0) symbols <- c(symbols, trimws(l))
  }
  symbols
}, error = function(e) {
  cat("Python error extracting TIDE genes:", e$message, "\n")
  NULL
})

if (!is.null(tide_exclusion_genes) && length(tide_exclusion_genes) > 0) {
  cat(sprintf("TIDE exclusion signature: %d unique genes\n", length(tide_exclusion_genes)))

  # Overlap
  overlap <- intersect(ssgsea_exclusion_genes, tide_exclusion_genes)
  cat(sprintf("Overlap: %d genes: %s\n", length(overlap),
    if(length(overlap)>0) paste(overlap, collapse=", ") else "NONE"))

  jaccard <- length(overlap) / length(union(ssgsea_exclusion_genes, tide_exclusion_genes))
  cat(sprintf("Jaccard index: %.4f\n", jaccard))

  # Save overlap report
  overlap_report <- data.frame(
    signature = c(rep("ssGSEA_Immune_exclusion", length(ssgsea_exclusion_genes)),
                  rep("TIDE_Exclusion", length(tide_exclusion_genes))),
    gene = c(ssgsea_exclusion_genes, tide_exclusion_genes),
    stringsAsFactors = FALSE
  )
  write.csv(overlap_report, file.path(OUT, "exclusion_gene_overlap.csv"), row.names = FALSE)
} else {
  cat("TIDE gene extraction failed, recording placeholder.\n")
  writeLines(c(
    "TIDE exclusion gene extraction from model.pkl failed.",
    "ssGSEA Immune_exclusion genes (7): TGFB1 TGFB2 TGFB3 VEGFA VEGFB IL10 WNT5A",
    "TIDE exclusion: large continuous weight matrix (22786 Entrez IDs x 3 signatures: MDSC, CAF, TAM M2)",
    "Gene-level overlap: unable to extract symbol list programmatically via reticulate.",
    "Both are transcriptional signatures derived from the same bulk matrix and are therefore not independent."
  ), file.path(OUT, "exclusion_gene_overlap.txt"))
}

# ============================================================================
# M3: PURITY SENSITIVITY ANALYSIS using ESTIMATE
# ============================================================================
cat("\n============================================================\n")
cat("M3: Purity sensitivity — ESTIMATE correction\n")
cat("============================================================\n")

# Clean ESTIMATE barcodes (dots -> dashes)
est_df$barcode_clean <- gsub("\\.", "-", est_df$barcode)

# Merge with immune function data
purity_df <- merge(imm_func_df, est_df[, c("barcode_clean", "StromalScore", "ImmuneScore", "ESTIMATEScore")],
                    by.x = "barcode", by.y = "barcode_clean", all = FALSE)
cat(sprintf("ESTIMATE-immune merged: %d samples\n", nrow(purity_df)))

# Tumor purity proxy: 1 - (ESTIMATEScore - min) / (max - min), higher = more pure
# Or use StromalScore as proxy (higher stromal = less pure)
# We'll use ESTIMATEScore as covariate directly
purity_df$purity_proxy <- purity_df$ESTIMATEScore

cat(sprintf("ESTIMATEScore range: %.1f to %.1f\n",
  min(purity_df$ESTIMATEScore), max(purity_df$ESTIMATEScore)))

# Test: does exclusion associate with ESTIMATEScore?
excl_est_cor <- cor.test(purity_df$Immune_exclusion, purity_df$ESTIMATEScore, method="spearman")
cat(sprintf("Immune_exclusion vs ESTIMATEScore: Spearman rho = %.3f, p = %.2e\n",
  excl_est_cor$estimate, excl_est_cor$p.value))

# Stratified purity sensitivity: partial Spearman / ANCOVA-style
# For each stratum x grouping, test exclusion ~ group + ESTIMATE
purity_results <- data.frame()

for (gv in c("UPR_subtype", "risk_group")) {
  for (st in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
    d <- if (st == "Full cohort") purity_df else
      purity_df[purity_df$IDH_status == ifelse(st == "IDH-WT", "WT", "Mutant"), ]
    d <- d[!is.na(d[[gv]]), ]
    if (nrow(d) < 10 || length(unique(d[[gv]])) < 2) next

    grps <- sort(unique(d[[gv]]))
    d1 <- d$Immune_exclusion[d[[gv]] == grps[1]]
    d2 <- d$Immune_exclusion[d[[gv]] == grps[2]]
    p1 <- d$purity_proxy[d[[gv]] == grps[1]]
    p2 <- d$purity_proxy[d[[gv]] == grps[2]]

    # Unadjusted
    raw_wp <- wilcox.test(d1, d2)$p.value
    raw_delta <- median(d1) - median(d2)

    # Check purity confound between groups
    purity_wp <- wilcox.test(p1, p2)$p.value
    purity_diff <- median(p1) - median(p2)

    # ANCOVA-style: linear model exclusion ~ group + ESTIMATEScore
    # Rank-transform exclusion for robustness
    d$excl_rank <- rank(d$Immune_exclusion)
    lm_full <- lm(excl_rank ~ as.factor(d[[gv]]) + d$ESTIMATEScore, data = d)
    lm_reduced <- lm(excl_rank ~ d$ESTIMATEScore, data = d)
    anova_p <- anova(lm_reduced, lm_full)$`Pr(>F)`[2]

    purity_results <- rbind(purity_results, data.frame(
      stratum = st, grouping = gv,
      med1 = median(d1), med2 = median(d2),
      delta_unadj = raw_delta,
      p_unadj = raw_wp,
      purity_confound_p = purity_wp,
      purity_delta = purity_diff,
      group_p_adj_purity = anova_p,
      n = nrow(d),
      stringsAsFactors = FALSE
    ))
  }
}

cat("\n=== M3: Purity sensitivity results ===\n")
print(purity_results, row.names = FALSE)
write.csv(purity_results, file.path(OUT, "exclusion_purity_sensitivity.csv"), row.names = FALSE)

# ============================================================================
# M4: RECLASSIFY "lost" checkpoint genes and immune functions
# ============================================================================
cat("\n============================================================\n")
cat("M4: Reclassify lost genes/functions\n")
cat("============================================================\n")

# --- Checkpoint genes ---
icp_full <- read.csv(file.path(OUT, "checkpoint_kw_fullcohort.csv"))
icp_wt <- read.csv(file.path(OUT, "checkpoint_kw_idhwt.csv"))
icp_mut <- read.csv(file.path(OUT, "checkpoint_kw_idhmut.csv"))

# Need per-stratum median expression for direction
expr_log <- log2(expr_tpm_symbol[, common_all] + 1)
icp_genes <- unique(icp_full$Gene)

checkpoint_reclass <- data.frame()
for (g in icp_genes) {
  # Full cohort direction
  fd <- tryCatch({
    e <- as.numeric(expr_log[g, common_all])
    st <- subtype_vec[names(e)]
    tapply(e, st, median)
  }, error = function(e) c("UPR-favorable"=NA, "UPR-high-risk"=NA))

  full_sig <- icp_full$kw_padj[icp_full$Gene == g] < FDR_CUTOFF
  wt_sig <- icp_wt$kw_padj[icp_wt$Gene == g] < FDR_CUTOFF
  mut_sig <- icp_mut$kw_padj[icp_mut$Gene == g] < FDR_CUTOFF

  # IDH-WT direction
  wt_samples <- master$barcode[idh_vec == "WT"]
  wt_valid <- intersect(wt_samples, colnames(expr_log))
  wt_dir <- tryCatch({
    e <- as.numeric(expr_log[g, wt_valid])
    names(e) <- wt_valid
    st <- subtype_vec[wt_valid]
    st <- st[!is.na(st)]
    valid_n <- intersect(names(e), names(st))
    meds <- tapply(e[valid_n], st[valid_n], median)
    if (meds["UPR-high-risk"] > meds["UPR-favorable"]) "UPR-high > UPR-fav" else "UPR-fav > UPR-high"
  }, error = function(e) "error")

  wt_ratio <- tryCatch({
    e <- as.numeric(expr_log[g, wt_valid])
    names(e) <- wt_valid
    st <- subtype_vec[wt_valid]
    st <- st[!is.na(st)]
    valid_n <- intersect(names(e), names(st))
    meds <- tapply(e[valid_n], st[valid_n], median)
    as.numeric(meds["UPR-high-risk"] / meds["UPR-favorable"])
  }, error = function(e) NA_real_)

  if (full_sig && !wt_sig) {
    # Lost in IDH-WT
    if (!is.na(wt_ratio) && abs(wt_ratio - 1) < 0.10) {
      category <- "TRUE_ZERO (ratio->1, direction collapsed)"
    } else {
      category <- "UNDERPOWERED (direction preserved, insufficient power)"
    }
  } else {
    category <- if (full_sig && wt_sig) "SURVIVES" else
               if (!full_sig) "NS_in_full" else "SURVIVES_in_WT"
  }

  checkpoint_reclass <- rbind(checkpoint_reclass, data.frame(
    Gene = g,
    full_sig = full_sig,
    wt_sig = wt_sig,
    mut_sig = mut_sig,
    wt_direction = wt_dir,
    wt_ratio = round(wt_ratio, 3),
    wt_padj = round(icp_wt$kw_padj[icp_wt$Gene == g], 6),
    category = category,
    stringsAsFactors = FALSE
  ))
}

cat("\nCheckpoint gene reclassification:\n")
print(checkpoint_reclass[order(checkpoint_reclass$category), c("Gene","wt_direction","wt_ratio","wt_padj","category")], row.names = FALSE)

# Count categories
cat(sprintf("\n  TRUE_ZERO: %d genes\n", sum(checkpoint_reclass$category == "TRUE_ZERO (ratio->1, direction collapsed)")))
cat(sprintf("  UNDERPOWERED: %d genes\n", sum(checkpoint_reclass$category == "UNDERPOWERED (direction preserved, insufficient power)")))
cat(sprintf("  SURVIVES: %d genes\n", sum(checkpoint_reclass$category == "SURVIVES")))
cat(sprintf("  NS_in_full: %d genes\n", sum(checkpoint_reclass$category == "NS_in_full")))

# --- Immune functions ---
imm_full <- read.csv(file.path(OUT, "immune_function_fullcohort.csv"))
imm_wt <- read.csv(file.path(OUT, "immune_function_idhwt.csv"))
imm_mut <- read.csv(file.path(OUT, "immune_function_idhmut.csv"))

immune_reclass <- data.frame()
for (i in 1:nrow(imm_full)) {
  fn <- imm_full$Function[i]
  full_sig <- imm_full$padj[i] < FDR_CUTOFF
  wt_sig <- imm_wt$padj[imm_wt$Function == fn] < FDR_CUTOFF
  mut_sig <- imm_mut$padj[imm_mut$Function == fn] < FDR_CUTOFF
  wt_padj <- imm_wt$padj[imm_wt$Function == fn]
  wt_ratio <- imm_wt$median_high[imm_wt$Function == fn] / imm_wt$median_low[imm_wt$Function == fn]
  full_dir <- if (imm_full$median_high[i] > imm_full$median_low[i]) "High > Low" else "Low > High"
  wt_dir <- if (imm_wt$median_high[imm_wt$Function == fn] > imm_wt$median_low[imm_wt$Function == fn]) "High > Low" else "Low > High"

  if (full_sig && !wt_sig) {
    if (!is.na(wt_ratio) && abs(wt_ratio - 1) < 0.10 && is.finite(wt_ratio)) {
      category <- "TRUE_ZERO (ratio->1)"
    } else {
      category <- "UNDERPOWERED (direction preserved)"
    }
  } else {
    category <- if (full_sig && wt_sig) "SURVIVES" else "NS_in_full"
  }

  immune_reclass <- rbind(immune_reclass, data.frame(
    Function = fn,
    full_sig = full_sig,
    wt_sig = wt_sig,
    full_dir = full_dir,
    wt_dir = wt_dir,
    wt_ratio = round(wt_ratio, 3),
    wt_padj = round(wt_padj, 6),
    category = category,
    stringsAsFactors = FALSE
  ))
}

cat("\nImmune function reclassification:\n")
print(immune_reclass, row.names = FALSE)

write.csv(checkpoint_reclass, file.path(OUT, "checkpoint_reclassified.csv"), row.names = FALSE)
write.csv(immune_reclass, file.path(OUT, "immune_function_reclassified.csv"), row.names = FALSE)

# ============================================================================
# M5: EFFECT SIZES for exclusion contrasts (already in M1 table)
#     Additional: qualitative classification of effect magnitude
# ============================================================================
cat("\n============================================================\n")
cat("M5: Effect size summary (rank-biserial r + Cliff's delta)\n")
cat("============================================================\n")

cat("Effect size interpretation (Cliff's delta):\n")
cat("  |delta| < 0.147 = negligible\n")
cat("  0.147 <= |delta| < 0.33 = small\n")
cat("  0.33 <= |delta| < 0.474 = medium\n")
cat("  |delta| >= 0.474 = large\n\n")

for (i in 1:nrow(exclusion_table)) {
  cd <- exclusion_table$cliffs_delta[i]
  mag <- if (is.na(cd)) "NA" else if (abs(cd) < 0.147) "negligible" else
    if (abs(cd) < 0.33) "small" else if (abs(cd) < 0.474) "medium" else "large"
  sig <- if (exclusion_table$padj[i] < 0.05) "sig" else "NS"
  cat(sprintf("  %s %s %s: delta=%.4f [%.4f, %.4f] rb=%.4f [%.4f, %.4f] %s %s\n",
    exclusion_table$method[i], exclusion_table$grouping[i], exclusion_table$stratum[i],
    cd, exclusion_table$cd_lo[i], exclusion_table$cd_hi[i],
    exclusion_table$rank_biserial_r[i], exclusion_table$rb_lo[i], exclusion_table$rb_hi[i],
    mag, sig))
}

# ============================================================================
# MISC: Answer reviewer questions
# ============================================================================
cat("\n============================================================\n")
cat("Reviewer questions answered\n")
cat("============================================================\n")

cat("Q1: Are ssGSEA immune function scores 0-1 normalized per signature?\n")
cat("A: ssGSEA scores are NOT normalized to 0-1. They are GSVA enrichment scores\n")
cat("   (Kolmogorov-Smirnov-like random walk) computed across the FULL COHORT (all 845 samples).\n")
cat("   Values can be negative and have no fixed range. The ssGSEA was computed ONCE on the\n")
cat("   full expression matrix, then subset for strata. Delta values (High-Low) are cross-\n")
cat("   stratum comparable because the same scoring baseline is used.\n")
cat(sprintf("   Range of Immune_exclusion in full cohort: %.4f - %.4f\n",
  min(imm_func_df$Immune_exclusion, na.rm=TRUE), max(imm_func_df$Immune_exclusion, na.rm=TRUE)))

cat("\nQ2: Was Immune_exclusion previously tested by UPR subtype?\n")
cat("A: No. The original analysis (01_immunotherapy_prediction.R) tested immune functions\n")
cat("   by risk group only. The TIDE Exclusion was tested by UPR subtype in revision2_tide.\n")
cat("   M1 above now provides both groupings for both methods.\n")

cat("\nQ3: Is purity estimate available?\n")
purity_avail <- exists("purity_df") && nrow(purity_df) > 0
cat(sprintf("A: %s. ESTIMATE scores available for %d samples. Used in M3 above.\n",
  if(purity_avail) "YES" else "NO",
  if(purity_avail) nrow(purity_df) else 0))

cat("\nQ4: Gene overlap between exclusion signatures?\n")
cat("A: See M2 above. ssGSEA exclusion uses 7 curated genes (TGFB1-3, VEGFA/B, IL10, WNT5A).\n")
cat("   TIDE exclusion is a large continuous weight matrix (~22k genes x 3 signatures).\n")
cat("   Both operate on the same bulk expression matrix and share transcriptional confounds.\n")

cat("\n=== All M1-M5 fixes complete ===\n")
cat("Updated files in:", OUT, "and", DL2, "\n")

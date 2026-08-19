###############################################################################
# idh_stratified_immune_reanalysis.R
# IDH-stratified re-analysis of three immune analyses.
# This script is method-IDENTICAL to the originals for each analysis,
# except that it runs within IDH-WT and IDH-mutant strata separately.
# Produces one CSV per analysis per stratum + SURVIVAL_SUMMARY.md.
###############################################################################

# ---- Load config ----
source("00_setup/config.R")

# ---- Load data ----
suppressPackageStartupMessages({
  library(GSVA)
  library(dplyr)
  library(tidyr)
})

load(file.path(DATA_PROC, "upr_gene_sets.RData"))
load(file.path(DATA_PROC, "tcga_glioma_expression.RData"))
load(file.path(DATA_PROC, "consensus_clustering_results.RData"))
load(file.path(DATA_PROC, "risk_model_final.RData"))
load(file.path(DATA_PROC, "clinical_characterization_results.RData"))
load(file.path(DATA_PROC, "immune_analysis_results.RData"))
load(file.path(DATA_PROC, "immunotherapy_prediction_results.RData"))

set.seed(SEED)

OUT_DIR <- file.path(RES_DIR, "revision2_idh_immune")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 0. Build master sample table with all metadata
# =============================================================================
cat("\n============================================================\n")
cat("0. Building master sample table\n")
cat("============================================================\n")

# Merge all per-sample metadata
rg_df <- data.frame(
  barcode = names(risk_group_train),
  risk_group = as.character(risk_group_train),
  stringsAsFactors = FALSE
)

master <- merge(cluster_df, rg_df, by = "barcode", all = TRUE)
master <- merge(master, heatmap_data[, c("barcode", "IDH_status")], by = "barcode", all.x = TRUE)

# Keep only samples with IDH status
master <- master[!is.na(master$IDH_status) & master$IDH_status %in% c("WT", "Mutant"), ]
# Ensure expression matrix compatibility
master <- master[master$barcode %in% colnames(expr_tpm_symbol), ]
# Ensure risk group present
master <- master[!is.na(master$risk_group), ]

cat(sprintf("Total samples with complete data: %d\n", nrow(master)))
cat(sprintf("  IDH-WT: %d (UPR-fav=%d UPR-high=%d, risk-High=%d risk-Low=%d)\n",
  sum(master$IDH_status == "WT"),
  sum(master$IDH_status == "WT" & master$UPR_subtype == "UPR-favorable"),
  sum(master$IDH_status == "WT" & master$UPR_subtype == "UPR-high-risk"),
  sum(master$IDH_status == "WT" & master$risk_group == "High"),
  sum(master$IDH_status == "WT" & master$risk_group == "Low")
))
cat(sprintf("  IDH-Mutant: %d (UPR-fav=%d UPR-high=%d, risk-High=%d risk-Low=%d)\n",
  sum(master$IDH_status == "Mutant"),
  sum(master$IDH_status == "Mutant" & master$UPR_subtype == "UPR-favorable"),
  sum(master$IDH_status == "Mutant" & master$UPR_subtype == "UPR-high-risk"),
  sum(master$IDH_status == "Mutant" & master$risk_group == "High"),
  sum(master$IDH_status == "Mutant" & master$risk_group == "Low")
))

# Build look-up vectors
idh_vec <- setNames(master$IDH_status, master$barcode)
subtype_vec <- setNames(master$UPR_subtype, master$barcode)
risk_vec <- setNames(master$risk_group, master$barcode)

# =============================================================================
# 1. Checkpoint differential (24-gene Kruskal-Wallis by UPR subtype)
#    Original: 04_bulk_subtyping/04_immune_analysis.R lines 400-444
#    METHOD: Kruskal-Wallis per gene across UPR subtypes, BH correction
# =============================================================================
cat("\n============================================================\n")
cat("1. Checkpoint differential (Kruskal-Wallis by UPR subtype)\n")
cat("============================================================\n")

icp_genes <- immune_checkpoint_genes
common_samples_all <- master$barcode
expr_log <- log2(expr_tpm_symbol[, common_samples_all] + 1)

icp_valid <- icp_genes[icp_genes %in% rownames(expr_log)]
cat(sprintf("Checkpoint genes available: %d/%d\n", length(icp_valid), length(icp_genes)))

do_checkpoint_kw <- function(samples, stratum_name) {
  if (length(samples) < 10) {
    cat(sprintf("  %s: too few samples (%d), skipping\n", stratum_name, length(samples)))
    return(NULL)
  }

  subtypes_s <- subtype_vec[samples]
  subtypes_s <- subtypes_s[!is.na(subtypes_s)]
  valid_samples <- names(subtypes_s)

  n_groups <- length(unique(subtypes_s))
  if (n_groups < 2) {
    cat(sprintf("  %s: only %d subtype group(s), skipping KW\n", stratum_name, n_groups))
    return(NULL)
  }

  cat(sprintf("  %s: n=%d, subtypes=%s\n", stratum_name, length(valid_samples),
    paste(names(table(subtypes_s)), table(subtypes_s), sep="=", collapse=", ")))

  icp_expr <- expr_log[icp_valid, valid_samples]

  icp_long <- as.data.frame(t(icp_expr)) %>%
    mutate(barcode = rownames(.), UPR_subtype = subtypes_s[rownames(.)]) %>%
    pivot_longer(cols = -c(barcode, UPR_subtype),
                 names_to = "Gene", values_to = "Expression")

  icp_kw <- icp_long %>%
    group_by(Gene) %>%
    summarise(
      kw_pvalue = tryCatch(kruskal.test(Expression ~ as.factor(UPR_subtype))$p.value,
                           error = function(e) NA_real_),
      .groups = "drop"
    ) %>%
    mutate(kw_padj = p.adjust(kw_pvalue, method = "BH"))

  icp_sig <- icp_kw %>% filter(kw_padj < FDR_CUTOFF) %>% pull(Gene)
  cat(sprintf("    Significant genes: %d/%d (FDR < %.2f)\n",
    length(icp_sig), nrow(icp_kw), FDR_CUTOFF))

  return(icp_kw)
}

# Full cohort (for reference comparison)
icp_full <- do_checkpoint_kw(common_samples_all, "Full cohort")
# IDH-WT
icp_idhwt <- do_checkpoint_kw(master$barcode[master$IDH_status == "WT"], "IDH-WT")
# IDH-Mutant
icp_idhmut <- do_checkpoint_kw(master$barcode[master$IDH_status == "Mutant"], "IDH-Mutant")

# Save
write.csv(icp_full, file.path(OUT_DIR, "checkpoint_kw_fullcohort.csv"), row.names = FALSE)
write.csv(icp_idhwt, file.path(OUT_DIR, "checkpoint_kw_idhwt.csv"), row.names = FALSE)
write.csv(icp_idhmut, file.path(OUT_DIR, "checkpoint_kw_idhmut.csv"), row.names = FALSE)

# =============================================================================
# 2. Immune-function / exclusion comparison (7 functions by risk group)
#    Original: 06_clinical_translation/01_immunotherapy_prediction.R lines 302-378
#    METHOD: Wilcoxon rank-sum High vs Low risk, BH correction
#    Uses PRE-COMPUTED ssGSEA scores (imm_func_scores)
# =============================================================================
cat("\n============================================================\n")
cat("2. Immune function comparison (Wilcoxon High vs Low risk)\n")
cat("============================================================\n")

do_imm_func_wilcox <- function(samples, stratum_name) {
  if (length(samples) < 10) {
    cat(sprintf("  %s: too few samples (%d), skipping\n", stratum_name, length(samples)))
    return(NULL)
  }

  risk_s <- risk_vec[samples]
  risk_s <- risk_s[!is.na(risk_s)]
  valid_samples <- names(risk_s)

  n_high <- sum(risk_s == "High")
  n_low  <- sum(risk_s == "Low")
  if (n_high < 2 || n_low < 2) {
    cat(sprintf("  %s: insufficient group sizes (High=%d, Low=%d), skipping\n",
      stratum_name, n_high, n_low))
    return(NULL)
  }

  cat(sprintf("  %s: n=%d (High=%d, Low=%d)\n",
    stratum_name, length(valid_samples), n_high, n_low))

  # Use pre-computed imm_func_scores
  common_s <- intersect(valid_samples, colnames(imm_func_scores))
  if (length(common_s) < length(valid_samples) * 0.5) {
    cat(sprintf("  %s: only %d/%d samples have pre-computed scores, skipping\n",
      stratum_name, length(common_s), length(valid_samples)))
    return(NULL)
  }

  imm_func_sub <- imm_func_scores[, common_s, drop = FALSE]
  risk_sub <- risk_s[common_s]

  imm_func_df <- as.data.frame(t(imm_func_sub))
  imm_func_df$barcode <- rownames(imm_func_df)
  imm_func_df$risk_group <- factor(risk_sub, levels = c("Low", "High"))

  imm_func_long <- imm_func_df %>%
    pivot_longer(cols = -c(barcode, risk_group),
                 names_to = "Function", values_to = "Score")

  imm_func_stats <- imm_func_long %>%
    group_by(Function) %>%
    summarise(
      median_high = median(Score[risk_group == "High"]),
      median_low  = median(Score[risk_group == "Low"]),
      p_value = tryCatch(wilcox.test(Score ~ risk_group)$p.value,
                         error = function(e) NA_real_),
      .groups = "drop"
    ) %>%
    mutate(padj = p.adjust(p_value, method = "BH"))

  cat(sprintf("    Significant functions: %d/%d\n",
    sum(imm_func_stats$padj < FDR_CUTOFF, na.rm = TRUE), nrow(imm_func_stats)))
  print(imm_func_stats)

  return(imm_func_stats)
}

imm_full <- do_imm_func_wilcox(common_samples_all, "Full cohort")
imm_idhwt <- do_imm_func_wilcox(master$barcode[master$IDH_status == "WT"], "IDH-WT")
imm_idhmut <- do_imm_func_wilcox(master$barcode[master$IDH_status == "Mutant"], "IDH-Mutant")

write.csv(imm_full, file.path(OUT_DIR, "immune_function_fullcohort.csv"), row.names = FALSE)
write.csv(imm_idhwt, file.path(OUT_DIR, "immune_function_idhwt.csv"), row.names = FALSE)
write.csv(imm_idhmut, file.path(OUT_DIR, "immune_function_idhmut.csv"), row.names = FALSE)

# =============================================================================
# 3. CASP4-immune & CASP4-checkpoint Spearman correlations
#    Original: 06_clinical_translation/04_hub_gene_analysis.R lines 195-452
#    METHOD: Spearman correlation, BH correction per gene-set
# =============================================================================
cat("\n============================================================\n")
cat("3. CASP4-immune & CASP4-checkpoint Spearman correlations\n")
cat("============================================================\n")

# Build expression matrix (log2 TPM+1)
expr_hub <- log2(expr_tpm_symbol[, common_samples_all] + 1)

do_casp4_corrs <- function(samples, stratum_name) {
  if (length(samples) < 20) {
    cat(sprintf("  %s: too few samples (%d) for correlation, skipping\n", stratum_name, length(samples)))
    return(list(immune = NULL, checkpoint = NULL))
  }

  valid_s <- intersect(samples, colnames(expr_hub))
  valid_s <- intersect(valid_s, colnames(immune_ssgsea))
  if (length(valid_s) < 20) {
    cat(sprintf("  %s: only %d samples with complete data, skipping\n", stratum_name, length(valid_s)))
    return(list(immune = NULL, checkpoint = NULL))
  }

  cat(sprintf("  %s: n=%d for correlation\n", stratum_name, length(valid_s)))

  casp4_expr <- as.numeric(expr_hub["CASP4", valid_s])

  # --- 3a. CASP4 vs 27 immune cell types ---
  cor_immune <- data.frame()
  for (immune_cell in rownames(immune_ssgsea)) {
    immune_score <- as.numeric(immune_ssgsea[immune_cell, valid_s])
    ct <- cor.test(casp4_expr, immune_score, method = "spearman")
    cor_immune <- rbind(cor_immune, data.frame(
      Gene = "CASP4",
      ImmuneCell = immune_cell,
      r = as.numeric(ct$estimate),
      p_value = ct$p.value,
      stringsAsFactors = FALSE
    ))
  }
  cor_immune$padj <- p.adjust(cor_immune$p_value, method = "BH")
  cor_immune$biologically_meaningful <- abs(cor_immune$r) >= CORR_EFFECT_THRESHOLD

  # --- 3b. CASP4 vs checkpoint genes ---
  checkpoint_genes_24 <- c(
    "PDCD1", "CD274", "PDCD1LG2", "CTLA4",
    "HAVCR2", "LAG3", "TIGIT", "VSIR",
    "IDO1", "CD276", "VTCN1",
    "TNFRSF9", "ICOS", "TNFRSF4", "TNFRSF18",
    "CD40", "CD40LG", "CD80", "CD86",
    "TNFSF4", "TNFSF9", "ADORA2A", "BTLA", "SIGLEC15"
  )
  icp_valid_s <- checkpoint_genes_24[checkpoint_genes_24 %in% rownames(expr_hub)]
  expr_icp <- expr_hub[icp_valid_s, valid_s, drop = FALSE]

  cor_icp <- data.frame()
  icp_expr_list <- as.numeric(casp4_expr)
  for (icp in icp_valid_s) {
    icp_expr_vec <- as.numeric(expr_icp[icp, ])
    ct <- cor.test(icp_expr_list, icp_expr_vec, method = "spearman")
    cor_icp <- rbind(cor_icp, data.frame(
      Hub_Gene = "CASP4",
      Checkpoint = icp,
      r = as.numeric(ct$estimate),
      p_value = ct$p.value,
      stringsAsFactors = FALSE
    ))
  }
  cor_icp$padj <- p.adjust(cor_icp$p_value, method = "BH")
  cor_icp$biologically_meaningful <- abs(cor_icp$r) >= CORR_EFFECT_THRESHOLD

  n_imm_strong <- sum(cor_immune$biologically_meaningful & cor_immune$padj < FDR_CUTOFF, na.rm = TRUE)
  n_icp_strong <- sum(cor_icp$biologically_meaningful & cor_icp$padj < FDR_CUTOFF, na.rm = TRUE)
  cat(sprintf("    Immune correlations |r|>=%.1f & padj<0.05: %d/%d\n",
    CORR_EFFECT_THRESHOLD, n_imm_strong, nrow(cor_immune)))
  cat(sprintf("    Checkpoint correlations |r|>=%.1f & padj<0.05: %d/%d\n",
    CORR_EFFECT_THRESHOLD, n_icp_strong, nrow(cor_icp)))

  return(list(immune = cor_immune, checkpoint = cor_icp))
}

casp4_full <- do_casp4_corrs(common_samples_all, "Full cohort")
casp4_idhwt <- do_casp4_corrs(master$barcode[master$IDH_status == "WT"], "IDH-WT")
casp4_idhmut <- do_casp4_corrs(master$barcode[master$IDH_status == "Mutant"], "IDH-Mutant")

# Save correlation results
for (d in list(
  list(name = "fullcohort", res = casp4_full),
  list(name = "idhwt", res = casp4_idhwt),
  list(name = "idhmut", res = casp4_idhmut)
)) {
  if (!is.null(d$res$immune)) {
    write.csv(d$res$immune,
      file.path(OUT_DIR, paste0("casp4_immune_correlation_", d$name, ".csv")),
      row.names = FALSE)
  }
  if (!is.null(d$res$checkpoint)) {
    write.csv(d$res$checkpoint,
      file.path(OUT_DIR, paste0("casp4_checkpoint_correlation_", d$name, ".csv")),
      row.names = FALSE)
  }
}

# =============================================================================
# 4. CD274 (PD-L1) expression direction verification
# =============================================================================
cat("\n============================================================\n")
cat("4. CD274 (PD-L1) expression direction by UPR subtype\n")
cat("============================================================\n")

cd274_expr <- as.numeric(expr_log["CD274", common_samples_all])
names(cd274_expr) <- common_samples_all

for (stratum in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
  if (stratum == "Full cohort") {
    s <- common_samples_all
  } else if (stratum == "IDH-WT") {
    s <- master$barcode[master$IDH_status == "WT"]
  } else {
    s <- master$barcode[master$IDH_status == "Mutant"]
  }

  st <- subtype_vec[s]
  st <- st[!is.na(st)]
  valid_s <- intersect(names(cd274_expr), names(st))

  med_high <- median(cd274_expr[valid_s[st[valid_s] == "UPR-high-risk"]])
  med_fav  <- median(cd274_expr[valid_s[st[valid_s] == "UPR-favorable"]])
  ratio <- med_high / med_fav
  wp <- wilcox.test(cd274_expr[valid_s[st[valid_s] == "UPR-high-risk"]],
                    cd274_expr[valid_s[st[valid_s] == "UPR-favorable"]])$p.value

  cat(sprintf("%s (n=%d): CD274 median UPR-high=%.4f, UPR-favorable=%.4f, ratio=%.2f, Wilcoxon p=%.2e\n",
    stratum, length(valid_s), med_high, med_fav, ratio, wp))
}

# Also check by risk group (since the CellChat uses UPR-low vs UPR-high)
cat("\nCD274 by risk group:\n")
for (stratum in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
  if (stratum == "Full cohort") {
    s <- common_samples_all
  } else if (stratum == "IDH-WT") {
    s <- master$barcode[master$IDH_status == "WT"]
  } else {
    s <- master$barcode[master$IDH_status == "Mutant"]
  }

  rg <- risk_vec[s]
  rg <- rg[!is.na(rg)]
  valid_s <- intersect(names(cd274_expr), names(rg))

  med_high <- median(cd274_expr[valid_s[rg[valid_s] == "High"]])
  med_low  <- median(cd274_expr[valid_s[rg[valid_s] == "Low"]])
  ratio <- med_high / med_low
  wp <- wilcox.test(cd274_expr[valid_s[rg[valid_s] == "High"]],
                    cd274_expr[valid_s[rg[valid_s] == "Low"]])$p.value

  cat(sprintf("%s (n=%d): CD274 median Risk-High=%.4f, Risk-Low=%.4f, ratio=%.2f, Wilcoxon p=%.2e\n",
    stratum, length(valid_s), med_high, med_low, ratio, wp))
}

# =============================================================================
# 5. Additional cross-check: CASP4 expression by UPR subtype per stratum
# =============================================================================
cat("\n============================================================\n")
cat("5. CASP4 expression direction by UPR subtype (sanity check)\n")
cat("============================================================\n")

casp4_log <- as.numeric(expr_log["CASP4", common_samples_all])
names(casp4_log) <- common_samples_all

for (stratum in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
  if (stratum == "Full cohort") {
    s <- common_samples_all
  } else if (stratum == "IDH-WT") {
    s <- master$barcode[master$IDH_status == "WT"]
  } else {
    s <- master$barcode[master$IDH_status == "Mutant"]
  }

  st <- subtype_vec[s]
  st <- st[!is.na(st)]
  valid_s <- intersect(names(casp4_log), names(st))

  med_high <- median(casp4_log[valid_s[st[valid_s] == "UPR-high-risk"]])
  med_fav  <- median(casp4_log[valid_s[st[valid_s] == "UPR-favorable"]])
  ratio <- med_high / med_fav
  wp <- wilcox.test(casp4_log[valid_s[st[valid_s] == "UPR-high-risk"]],
                    casp4_log[valid_s[st[valid_s] == "UPR-favorable"]])$p.value

  cat(sprintf("%s: CASP4 median UPR-high=%.4f, UPR-favorable=%.4f, ratio=%.2f, p=%.2e\n",
    stratum, med_high, med_fav, ratio, wp))
}

# =============================================================================
# 6. Build per-stratum sample sizes for the summary
# =============================================================================
cat("\n============================================================\n")
cat("Summary: sample sizes per stratum\n")
cat("============================================================\n")

for (st in c("WT", "Mutant")) {
  s <- master$barcode[master$IDH_status == st]
  cat(sprintf("\nIDH-%s: n=%d\n", st, length(s)))
  cat(sprintf("  UPR-favorable: %d\n", sum(subtype_vec[s] == "UPR-favorable", na.rm = TRUE)))
  cat(sprintf("  UPR-high-risk: %d\n", sum(subtype_vec[s] == "UPR-high-risk", na.rm = TRUE)))
  cat(sprintf("  Risk-High: %d\n", sum(risk_vec[s] == "High", na.rm = TRUE)))
  cat(sprintf("  Risk-Low: %d\n", sum(risk_vec[s] == "Low", na.rm = TRUE)))
}

cat("\n=== Re-analysis complete. Results saved to:", OUT_DIR, "===\n")

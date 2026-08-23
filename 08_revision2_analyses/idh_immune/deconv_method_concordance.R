###############################################################################
# deconv_method_concordance.R
# Method concordance: MCP-counter versus ssGSEA (Charoentong), both computed on
# the same TCGA bulk expression matrix. These are two scoring methods applied to
# one data source, not independent measurements, so agreement here tests whether
# the UPR-subtype immune differences are specific to ssGSEA; it is not independent
# validation.
# Also: CASP4 correlation with MCP-counter scores (IDH-stratified).
###############################################################################

source("00_setup/config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

load(file.path(DATA_PROC, "upr_gene_sets.RData"))
load(file.path(DATA_PROC, "tcga_glioma_expression.RData"))
load(file.path(DATA_PROC, "consensus_clustering_results.RData"))
load(file.path(DATA_PROC, "risk_model_final.RData"))
load(file.path(DATA_PROC, "clinical_characterization_results.RData"))
load(file.path(DATA_PROC, "immune_analysis_results.RData"))

set.seed(SEED)

OUT_DIR <- file.path(RES_DIR, "revision2_idh_immune")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 0. Build master sample table (same as previous script)
# ============================================================================

rg_df <- data.frame(
  barcode = names(risk_group_train),
  risk_group = as.character(risk_group_train),
  stringsAsFactors = FALSE
)
master <- merge(cluster_df, rg_df, by = "barcode", all = TRUE)
master <- merge(master, heatmap_data[, c("barcode", "IDH_status")], by = "barcode", all.x = TRUE)
master <- master[!is.na(master$IDH_status) & master$IDH_status %in% c("WT", "Mutant"), ]
master <- master[master$barcode %in% colnames(expr_tpm_symbol), ]
master <- master[!is.na(master$risk_group), ]

common_samples_all <- master$barcode
subtype_vec <- setNames(master$UPR_subtype, master$barcode)
risk_vec <- setNames(master$risk_group, master$barcode)
idh_vec <- setNames(master$IDH_status, master$barcode)

cat(sprintf("Master table: %d samples (IDH-WT=%d, IDH-Mut=%d)\n",
  nrow(master), sum(master$IDH_status=="WT"), sum(master$IDH_status=="Mutant")))

# ============================================================================
# 1. Align MCP-counter and ssGSEA to common samples
# ============================================================================

common_mcp <- intersect(common_samples_all, colnames(mcp_results))
common_ssgsea <- intersect(common_samples_all, colnames(immune_ssgsea))
common_both <- intersect(common_mcp, common_ssgsea)

cat(sprintf("Common samples (MCP+ssGSEA): %d\n", length(common_both)))

mcp_sub <- mcp_results[, common_both]
ssgsea_sub <- immune_ssgsea[, common_both]

# MCPcounter cell types to ssGSEA mapping (from original script)
mcp_to_ssgsea_map <- c(
  "CD8 T cells"             = "Activated CD8 T cell",
  "B lineage"               = "Activated B cell",
  "NK cells"                = "Natural killer cell",
  "Monocytic lineage"       = "Monocyte",
  "Myeloid dendritic cells" = "Activated dendritic cell",
  "Neutrophils"             = "Neutrophil"
)

cat("\n=== MCP-counter cell types ===\n")
cat(paste(rownames(mcp_sub), collapse=", "), "\n")
cat("\n=== Cell type mapping (MCP -> ssGSEA) ===\n")
for (mcp_name in names(mcp_to_ssgsea_map)) {
  cat(sprintf("  %-25s -> %s\n", mcp_name, mcp_to_ssgsea_map[mcp_name]))
}

# ============================================================================
# 2. MCP-counter vs ssGSEA Spearman correlation (per mapped cell type)
# ============================================================================
cat("\n============================================================\n")
cat("2. MCP-counter vs ssGSEA Spearman correlation\n")
cat("============================================================\n")

corr_results <- data.frame()
for (mcp_name in names(mcp_to_ssgsea_map)) {
  ssgsea_name <- mcp_to_ssgsea_map[mcp_name]
  if (!ssgsea_name %in% rownames(ssgsea_sub)) next

  mcp_scores <- as.numeric(mcp_sub[mcp_name, ])
  ssgsea_scores <- as.numeric(ssgsea_sub[ssgsea_name, ])
  ct <- cor.test(mcp_scores, ssgsea_scores, method = "spearman")

  corr_results <- rbind(corr_results, data.frame(
    MCP_celltype = mcp_name,
    ssGSEA_celltype = ssgsea_name,
    Spearman_rho = as.numeric(ct$estimate),
    p_value = ct$p.value,
    stringsAsFactors = FALSE
  ))
}

# Also correlate MCP T cells with closest ssGSEA types (exploratory)
for (ssgsea_ct in c("Activated CD4 T cell", "Activated CD8 T cell",
                     "Effector memory CD4 T cell", "Effector memory CD8 T cell")) {
  if (!ssgsea_ct %in% rownames(ssgsea_sub)) next
  mcp_scores <- as.numeric(mcp_sub["T cells", ])
  ssgsea_scores <- as.numeric(ssgsea_sub[ssgsea_ct, ])
  ct <- cor.test(mcp_scores, ssgsea_scores, method = "spearman")
  corr_results <- rbind(corr_results, data.frame(
    MCP_celltype = "T cells",
    ssGSEA_celltype = ssgsea_ct,
    Spearman_rho = as.numeric(ct$estimate),
    p_value = ct$p.value,
    stringsAsFactors = FALSE
  ))
}

corr_results <- corr_results[order(-abs(corr_results$Spearman_rho)), ]
print(corr_results, row.names = FALSE)

write.csv(corr_results, file.path(OUT_DIR, "mcp_ssgsea_correlation.csv"), row.names = FALSE)

# ============================================================================
# 3. MCP-counter: UPR subtype comparison (overall + IDH-stratified)
# ============================================================================
cat("\n============================================================\n")
cat("3. MCP-counter scores by UPR subtype (IDH-stratified)\n")
cat("============================================================\n")

do_mcp_kw <- function(samples, stratum_name) {
  if (length(samples) < 10) return(NULL)

  st <- subtype_vec[samples]
  st <- st[!is.na(st)]
  valid_s <- intersect(names(st), colnames(mcp_sub))
  if (length(valid_s) < 10) return(NULL)

  st <- st[valid_s]
  groups <- unique(st)
  if (length(groups) < 2) return(NULL)

  cat(sprintf("\n  %s: n=%d, subtypes=%s\n", stratum_name, length(valid_s),
    paste(names(table(st)), table(st), sep="=", collapse=", ")))

  res <- data.frame()
  for (ct in rownames(mcp_sub)) {
    scores <- as.numeric(mcp_sub[ct, valid_s])
    pv <- tryCatch(kruskal.test(scores ~ as.factor(st))$p.value,
                   error = function(e) NA_real_)
    meds <- tapply(scores, st, median)
    res <- rbind(res, data.frame(
      CellType = ct,
      median_high = ifelse("UPR-high-risk" %in% names(meds),
        meds["UPR-high-risk"], NA_real_),
      median_fav = ifelse("UPR-favorable" %in% names(meds),
        meds["UPR-favorable"], NA_real_),
      kw_pvalue = pv,
      stringsAsFactors = FALSE
    ))
  }
  res$kw_padj <- p.adjust(res$kw_pvalue, method = "BH")
  res$significant <- res$kw_padj < FDR_CUTOFF

  n_sig <- sum(res$significant, na.rm = TRUE)
  cat(sprintf("    Significant (FDR<0.05): %d/%d\n", n_sig, nrow(res)))
  return(res)
}

mcp_full <- do_mcp_kw(common_samples_all, "Full cohort")
mcp_idhwt <- do_mcp_kw(master$barcode[master$IDH_status == "WT"], "IDH-WT")
mcp_idhmut <- do_mcp_kw(master$barcode[master$IDH_status == "Mutant"], "IDH-Mutant")

write.csv(mcp_full, file.path(OUT_DIR, "mcp_kw_fullcohort.csv"), row.names = FALSE)
write.csv(mcp_idhwt, file.path(OUT_DIR, "mcp_kw_idhwt.csv"), row.names = FALSE)
write.csv(mcp_idhmut, file.path(OUT_DIR, "mcp_kw_idhmut.csv"), row.names = FALSE)

# Summarize: which MCP cell types survive in both IDH strata?
if (!is.null(mcp_idhwt) && !is.null(mcp_idhmut)) {
  full_sig <- mcp_full$CellType[mcp_full$significant]
  wt_sig <- mcp_idhwt$CellType[mcp_idhwt$significant]
  mut_sig <- mcp_idhmut$CellType[mcp_idhmut$significant]
  both_sig <- intersect(wt_sig, mut_sig)

  cat(sprintf("\n  Full cohort significant: %d (%s)\n",
    length(full_sig), paste(full_sig, collapse=", ")))
  cat(sprintf("  IDH-WT significant: %d (%s)\n",
    length(wt_sig), paste(wt_sig, collapse=", ")))
  cat(sprintf("  IDH-Mutant significant: %d (%s)\n",
    length(mut_sig), paste(mut_sig, collapse=", ")))
  cat(sprintf("  Survive in BOTH strata: %d (%s)\n",
    length(both_sig), paste(both_sig, collapse=", ")))
}

# ============================================================================
# 4. MCP-counter immune exclusion pattern: Monocytic lineage by risk group
# ============================================================================
cat("\n============================================================\n")
cat("4. Key MCP cell types by risk group (IDH-stratified)\n")
cat("============================================================\n")

do_mcp_wilcox <- function(samples, stratum_name, celltype) {
  if (length(samples) < 10) return(NULL)

  rg <- risk_vec[samples]
  rg <- rg[!is.na(rg)]
  valid_s <- intersect(names(rg), colnames(mcp_sub))
  if (length(valid_s) < 10) return(NULL)

  rg <- rg[valid_s]
  if (sum(rg == "High") < 2 || sum(rg == "Low") < 2) return(NULL)

  scores <- as.numeric(mcp_sub[celltype, valid_s])
  med_high <- median(scores[rg == "High"])
  med_low  <- median(scores[rg == "Low"])
  wp <- wilcox.test(scores[rg == "High"], scores[rg == "Low"])$p.value

  cat(sprintf("  %s: %s median High=%.1f Low=%.1f ratio=%.2f p=%.2e\n",
    stratum_name, celltype, med_high, med_low, med_high/med_low, wp))
  return(data.frame(stratum=stratum_name, celltype=celltype,
    med_high=med_high, med_low=med_low, p=wp, stringsAsFactors=FALSE))
}

key_mcp_types <- c("Monocytic lineage", "T cells", "CD8 T cells",
                    "NK cells", "Neutrophils", "Myeloid dendritic cells")

mcp_wilcox_all <- data.frame()
for (ct in key_mcp_types) {
  cat(sprintf("\n--- %s ---\n", ct))
  r <- do_mcp_wilcox(common_samples_all, "Full", ct)
  if (!is.null(r)) mcp_wilcox_all <- rbind(mcp_wilcox_all, r)
  r <- do_mcp_wilcox(master$barcode[master$IDH_status == "WT"], "IDH-WT", ct)
  if (!is.null(r)) mcp_wilcox_all <- rbind(mcp_wilcox_all, r)
  r <- do_mcp_wilcox(master$barcode[master$IDH_status == "Mutant"], "IDH-Mutant", ct)
  if (!is.null(r)) mcp_wilcox_all <- rbind(mcp_wilcox_all, r)
}

write.csv(mcp_wilcox_all, file.path(OUT_DIR, "mcp_riskgroup_wilcox.csv"), row.names = FALSE)

# ============================================================================
# 5. CASP4 vs MCP-counter key cell types (IDH-stratified)
# ============================================================================
cat("\n============================================================\n")
cat("5. CASP4 vs MCP-counter Spearman correlations (IDH-stratified)\n")
cat("============================================================\n")

expr_log <- log2(expr_tpm_symbol[, common_samples_all] + 1)

do_casp4_mcp <- function(samples, stratum_name) {
  if (length(samples) < 20) return(NULL)

  valid_s <- intersect(samples, intersect(colnames(mcp_sub), colnames(expr_log)))
  if (length(valid_s) < 20) return(NULL)

  casp4_expr <- as.numeric(expr_log["CASP4", valid_s])

  res <- data.frame()
  for (ct in rownames(mcp_sub)) {
    mcp_scores <- as.numeric(mcp_sub[ct, valid_s])
    r <- cor(casp4_expr, mcp_scores, method = "spearman")
    res <- rbind(res, data.frame(
      Gene = "CASP4",
      MCP_CellType = ct,
      Spearman_r = r,
      stringsAsFactors = FALSE
    ))
  }

  cat(sprintf("\n  %s: n=%d\n", stratum_name, length(valid_s)))
  res <- res[order(-abs(res$Spearman_r)), ]
  for (i in 1:nrow(res)) {
    flag <- if(abs(res$Spearman_r[i]) >= CORR_EFFECT_THRESHOLD) " ***" else ""
    cat(sprintf("    %-25s r=%.3f%s\n",
      res$MCP_CellType[i], res$Spearman_r[i], flag))
  }
  return(res)
}

casp4_mcp_full <- do_casp4_mcp(common_samples_all, "Full cohort")
casp4_mcp_idhwt <- do_casp4_mcp(master$barcode[master$IDH_status == "WT"], "IDH-WT")
casp4_mcp_idhmut <- do_casp4_mcp(master$barcode[master$IDH_status == "Mutant"], "IDH-Mutant")

write.csv(casp4_mcp_full, file.path(OUT_DIR, "casp4_mcp_correlation_fullcohort.csv"), row.names = FALSE)
write.csv(casp4_mcp_idhwt, file.path(OUT_DIR, "casp4_mcp_correlation_idhwt.csv"), row.names = FALSE)
write.csv(casp4_mcp_idhmut, file.path(OUT_DIR, "casp4_mcp_correlation_idhmut.csv"), row.names = FALSE)

# ============================================================================
# 6. Summary — do the two scoring methods agree on the core findings?
# ============================================================================
cat("\n============================================================\n")
cat("6. BOTTOM LINE: method concordance summary\n")
cat("============================================================\n")

# Check: is Monocytic lineage (MCP) significantly different by UPR subtype in both IDH strata?
cat("\nMCP Monocytic lineage by UPR subtype:\n")
for (st in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
  df <- if(st == "Full cohort") mcp_full else if(st == "IDH-WT") mcp_idhwt else mcp_idhmut
  row <- df[df$CellType == "Monocytic lineage", ]
  cat(sprintf("  %s: median UPR-high=%.1f, UPR-fav=%.1f, padj=%.2e\n",
    st, row$median_high, row$median_fav, row$kw_padj))
}

cat("\nDone. All results saved to:", OUT_DIR, "\n")

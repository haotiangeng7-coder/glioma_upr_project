###############################################################################
# 01_cox_meta_analysis.R
# Multi-cohort RNA prognosis meta-analysis for BLOC1S1, CASP4, SLC7A5
# Cohorts: TCGA, CGGA-b1, CGGA-b2, GSE16011, GSE43378
# Method: Univariate Cox (continuous expression) per cohort, random-effects meta
###############################################################################

set.seed(42)

library(survival)
library(metafor)
library(dplyr)
library(GEOquery)
library(org.Hs.eg.db)

OUT_DIR <- "results/revision2_bloc1s1_genomic"
DATA_DIR <- "data/processed"

target_genes <- c("BLOC1S1", "CASP4", "SLC7A5")

# ============================================================================
# 1. Data preparation
# ============================================================================

# --- TCGA ---
message("Loading TCGA...")
load(file.path(DATA_DIR, "tcga_glioma_expression.RData"))
tcga_expr <- expr_tpm_symbol  # log2(TPM+1), genes x samples
tcga_clin <- clinical_valid

# Match expression samples to clinical by patient ID (first 12 chars of barcode)
expr_patients <- substr(colnames(tcga_expr), 1, 12)
# Find primary tumor samples (only -01A) and keep one per patient
tcga_clin$patient_id <- tcga_clin$patient
# For each patient, keep the primary tumor expression sample
keep_idx <- which(expr_patients %in% tcga_clin$patient_id)
tcga_expr <- tcga_expr[, keep_idx, drop = FALSE]
expr_patients <- expr_patients[keep_idx]

# Handle multiple aliquots per patient (take mean)
pat_uniq <- unique(expr_patients)
tcga_expr_dedup <- matrix(NA, nrow = nrow(tcga_expr), ncol = length(pat_uniq))
rownames(tcga_expr_dedup) <- rownames(tcga_expr)
colnames(tcga_expr_dedup) <- pat_uniq
for (p in pat_uniq) {
  cols <- which(expr_patients == p)
  if (length(cols) == 1) {
    tcga_expr_dedup[, p] <- tcga_expr[, cols]
  } else {
    tcga_expr_dedup[, p] <- rowMeans(tcga_expr[, cols, drop = FALSE], na.rm = TRUE)
  }
}

# Build TCGA survival data
tcga_dat <- data.frame(
  sample = pat_uniq,
  OS_time = tcga_clin$OS.time[match(pat_uniq, tcga_clin$patient_id)],
  OS_event = tcga_clin$OS[match(pat_uniq, tcga_clin$patient_id)],
  stringsAsFactors = FALSE
)
tcga_dat <- tcga_dat[!is.na(tcga_dat$OS_time) & !is.na(tcga_dat$OS_event), ]
tcga_dat <- tcga_dat[tcga_dat$OS_time > 0, ]
message(sprintf("  TCGA: %d samples, %d events", nrow(tcga_dat), sum(tcga_dat$OS_event)))

# --- CGGA batch1 ---
message("Loading CGGA...")
load(file.path(DATA_DIR, "cgga_data.RData"))
# NOTE: CGGA expression is raw RSEM counts. log2(x+1) transform for
# cross-platform comparability with TCGA (log2 TPM) and GEO (log2 microarray).
# b1
cgga_b1_expr <- log2(cgga_b1$expr + 1)
cgga_b1_clin <- cgga_b1$clinical
overlap_b1 <- intersect(colnames(cgga_b1_expr), cgga_b1_clin$Sample_ID)
cgga_b1_expr <- cgga_b1_expr[, overlap_b1, drop = FALSE]
cgga_b1_clin <- cgga_b1_clin[match(overlap_b1, cgga_b1_clin$Sample_ID), ]
cgga_b1_dat <- data.frame(
  sample = overlap_b1,
  OS_time = as.numeric(cgga_b1_clin$OS.time),
  OS_event = as.numeric(cgga_b1_clin$OS_status),
  stringsAsFactors = FALSE
)
cgga_b1_dat <- cgga_b1_dat[!is.na(cgga_b1_dat$OS_time) & !is.na(cgga_b1_dat$OS_event), ]
cgga_b1_dat <- cgga_b1_dat[cgga_b1_dat$OS_time > 0, ]
message(sprintf("  CGGA-b1: %d samples, %d events", nrow(cgga_b1_dat), sum(cgga_b1_dat$OS_event)))

# --- CGGA batch2 ---
cgga_b2_expr <- log2(cgga_b2$expr + 1)
cgga_b2_clin <- cgga_b2$clinical
overlap_b2 <- intersect(colnames(cgga_b2_expr), cgga_b2_clin$Sample_ID)
cgga_b2_expr <- cgga_b2_expr[, overlap_b2, drop = FALSE]
cgga_b2_clin <- cgga_b2_clin[match(overlap_b2, cgga_b2_clin$Sample_ID), ]
cgga_b2_dat <- data.frame(
  sample = overlap_b2,
  OS_time = as.numeric(cgga_b2_clin$OS.time),
  OS_event = as.numeric(cgga_b2_clin$OS_status),
  stringsAsFactors = FALSE
)
cgga_b2_dat <- cgga_b2_dat[!is.na(cgga_b2_dat$OS_time) & !is.na(cgga_b2_dat$OS_event), ]
cgga_b2_dat <- cgga_b2_dat[cgga_b2_dat$OS_time > 0, ]
message(sprintf("  CGGA-b2: %d samples, %d events", nrow(cgga_b2_dat), sum(cgga_b2_dat$OS_event)))

# --- GSE43378 ---
message("Loading GSE43378...")
load(file.path(DATA_DIR, "gse43378_data.RData"))
gse43378_expr <- expr_43378_gene
gse43378_clin <- clin_43378
gse43378_dat <- data.frame(
  sample = colnames(gse43378_expr),
  OS_time = as.numeric(gse43378_clin[colnames(gse43378_expr), "survival time (days):ch1"]),
  OS_event = ifelse(gse43378_clin[colnames(gse43378_expr), "outcome:ch1"] == "DEAD", 1, 0),
  stringsAsFactors = FALSE
)
gse43378_dat <- gse43378_dat[!is.na(gse43378_dat$OS_time) & !is.na(gse43378_dat$OS_event), ]
gse43378_dat <- gse43378_dat[gse43378_dat$OS_time > 0, ]
message(sprintf("  GSE43378: %d samples, %d events", nrow(gse43378_dat), sum(gse43378_dat$OS_event)))

# --- GSE16011 ---
message("Loading GSE16011...")
load(file.path(DATA_DIR, "gse16011_data.RData"))
surv_16011 <- read.csv(file.path(DATA_DIR, "gse16011_survival_from_supp.csv"),
                        check.names = FALSE, stringsAsFactors = FALSE)

# Map probes to genes via GPL8542 → ORF → SYMBOL
message("  Mapping GSE16011 probes to gene symbols via GPL8542...")
gpl <- getGEO("GPL8542", destdir = "/tmp")
gpl_tbl <- Table(gpl)

# GPL8542: ID ("1_at") → ORF (Entrez Gene ID) → SYMBOL
gpl_tbl$probe_no_suffix <- gsub("_at$", "", gpl_tbl$ID)
expr_probes <- rownames(expr_16011_gene)
matched <- match(expr_probes, gpl_tbl$probe_no_suffix)
orf_map <- gpl_tbl$ORF[matched]
names(orf_map) <- expr_probes

orf_ids <- as.character(unique(na.omit(orf_map)))
entrez_keys <- keys(org.Hs.eg.db, keytype = "ENTREZID")
valid_orf <- intersect(orf_ids, entrez_keys)
symbol_map <- AnnotationDbi::select(org.Hs.eg.db, keys = valid_orf,
                                     columns = "SYMBOL", keytype = "ENTREZID")

probe_orf_df <- data.frame(probe = expr_probes, ORF = orf_map, stringsAsFactors = FALSE)
probe_orf_df <- probe_orf_df[!is.na(probe_orf_df$ORF) & probe_orf_df$ORF %in% valid_orf, ]
probe_orf_df$SYMBOL <- symbol_map$SYMBOL[match(probe_orf_df$ORF, symbol_map$ENTREZID)]
probe_orf_df <- probe_orf_df[!is.na(probe_orf_df$SYMBOL), ]

# Max-IQR probe per gene
expr_valid <- expr_16011_gene[probe_orf_df$probe, ]
iqr_vals <- apply(expr_valid, 1, IQR, na.rm = TRUE)
probe_orf_df$iqr <- iqr_vals
probe_df <- probe_orf_df %>%
  dplyr::group_by(SYMBOL) %>%
  dplyr::slice_max(iqr, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

gse16011_expr_symbol <- expr_valid[probe_df$probe, ]
rownames(gse16011_expr_symbol) <- probe_df$SYMBOL
message(sprintf("  GSE16011 gene-level: %d genes x %d samples",
                nrow(gse16011_expr_symbol), ncol(gse16011_expr_symbol)))

# Build survival data: filter to glioma only, match GSM IDs
surv_16011 <- surv_16011[surv_16011$kind == "glioma", ]
surv_16011 <- surv_16011[!is.na(surv_16011$OS_event) & !is.na(surv_16011$OS_days), ]
surv_16011 <- surv_16011[surv_16011$OS_days > 0, ]

gse16011_expr_symbol <- gse16011_expr_symbol[, surv_16011$gsm, drop = FALSE]
gse16011_dat <- data.frame(
  sample = surv_16011$gsm,
  OS_time = surv_16011$OS_days,
  OS_event = surv_16011$OS_event,
  stringsAsFactors = FALSE
)
rownames(gse16011_dat) <- gse16011_dat$sample
message(sprintf("  GSE16011: %d samples, %d events", nrow(gse16011_dat), sum(gse16011_dat$OS_event)))

# Verify target genes present
for (g in target_genes) {
  in_tcga <- g %in% rownames(tcga_expr_dedup)
  in_cgga_b1 <- g %in% rownames(cgga_b1_expr)
  in_cgga_b2 <- g %in% rownames(cgga_b2_expr)
  in_gse43378 <- g %in% rownames(gse43378_expr)
  in_gse16011 <- g %in% rownames(gse16011_expr_symbol)
  cat(sprintf("  %s: TCGA=%s CGGA-b1=%s CGGA-b2=%s GSE43378=%s GSE16011=%s\n",
              g, in_tcga, in_cgga_b1, in_cgga_b2, in_gse43378, in_gse16011))
}

# ============================================================================
# 2. Univariate Cox regression per cohort per gene
# ============================================================================

cohorts <- list(
  TCGA      = list(expr = tcga_expr_dedup,      clin = tcga_dat,      expr_samples = tcga_dat$sample),
  CGGA_b1   = list(expr = cgga_b1_expr,         clin = cgga_b1_dat,   expr_samples = colnames(cgga_b1_expr)),
  CGGA_b2   = list(expr = cgga_b2_expr,         clin = cgga_b2_dat,   expr_samples = colnames(cgga_b2_expr)),
  GSE43378  = list(expr = gse43378_expr,        clin = gse43378_dat,  expr_samples = gse43378_dat$sample),
  GSE16011  = list(expr = gse16011_expr_symbol, clin = gse16011_dat,  expr_samples = gse16011_dat$sample)
)

cox_results <- data.frame(
  cohort = character(), gene = character(),
  n = integer(), n_events = integer(),
  coef = numeric(), HR = numeric(), HR_lower = numeric(), HR_upper = numeric(),
  se = numeric(), z = numeric(), p = numeric(),
  stringsAsFactors = FALSE
)

# Also compute median-split KM HRs for reference
km_results <- data.frame(
  cohort = character(), gene = character(),
  n = integer(), n_events = integer(),
  HR = numeric(), HR_lower = numeric(), HR_upper = numeric(),
  logrank_p = numeric(),
  stringsAsFactors = FALSE
)

for (cohort_name in names(cohorts)) {
  coh <- cohorts[[cohort_name]]
  message(sprintf("\n=== %s ===", cohort_name))

  for (gene in target_genes) {
    # Check gene present
    if (!(gene %in% rownames(coh$expr))) {
      message(sprintf("  %s: NOT FOUND in expression matrix", gene))
      next
    }

    # Extract gene expression for matched samples
    expr_vec <- coh$expr[gene, coh$expr_samples, drop = TRUE]

    # Merge with clinical
    clin_sub <- coh$clin
    clin_sub$expr_raw <- as.numeric(expr_vec[match(clin_sub$sample, coh$expr_samples)])

    # Remove samples with NA expression
    clin_sub <- clin_sub[!is.na(clin_sub$expr_raw) & !is.na(clin_sub$OS_time) & !is.na(clin_sub$OS_event), ]

    # Z-score expression within cohort (cross-platform standardization)
    # HR = "per 1-SD increase in gene expression"
    clin_sub$expr <- as.numeric(scale(clin_sub$expr_raw))
    if (nrow(clin_sub) < 10) {
      message(sprintf("  %s: insufficient samples (%d)", gene, nrow(clin_sub)))
      next
    }

    # --- Continuous Cox ---
    fit <- tryCatch(
      coxph(Surv(OS_time, OS_event) ~ expr, data = clin_sub),
      error = function(e) NULL
    )

    if (!is.null(fit)) {
      s <- summary(fit)
      ci <- confint(fit, level = 0.95)
      cox_results <- rbind(cox_results, data.frame(
        cohort = cohort_name, gene = gene,
        n = nrow(clin_sub), n_events = sum(clin_sub$OS_event),
        coef = coef(fit)[1],
        HR = exp(coef(fit)[1]),
        HR_lower = exp(ci[1, 1]),
        HR_upper = exp(ci[1, 2]),
        se = sqrt(diag(vcov(fit)))[1],
        z = coef(fit)[1] / sqrt(diag(vcov(fit)))[1],
        p = s$coefficients[1, "Pr(>|z|)"],
        stringsAsFactors = FALSE
      ))
    }

    # --- Median-split KM ---
    med_expr <- median(clin_sub$expr, na.rm = TRUE)
    clin_sub$group <- ifelse(clin_sub$expr > med_expr, "High", "Low")
    clin_sub$group <- factor(clin_sub$group, levels = c("Low", "High"))

    if (length(table(clin_sub$group)) == 2) {
      km_fit <- survdiff(Surv(OS_time, OS_event) ~ group, data = clin_sub)
      km_p <- 1 - pchisq(km_fit$chisq, df = 1)

      # Cox on median-split for HR
      km_cox <- tryCatch(
        coxph(Surv(OS_time, OS_event) ~ group, data = clin_sub),
        error = function(e) NULL
      )
      if (!is.null(km_cox)) {
        s2 <- summary(km_cox)
        ci2 <- confint(km_cox, level = 0.95)
        km_results <- rbind(km_results, data.frame(
          cohort = cohort_name, gene = gene,
          n = nrow(clin_sub), n_events = sum(clin_sub$OS_event),
          HR = exp(coef(km_cox)[1]),
          HR_lower = exp(ci2[1, 1]),
          HR_upper = exp(ci2[1, 2]),
          logrank_p = km_p,
          stringsAsFactors = FALSE
        ))
      }
    }

    message(sprintf("  %s: HR=%.3f [%.3f-%.3f] p=%.2e (cont), HR=%.3f p=%.2e (median-split)",
                    gene,
                    tail(cox_results$HR, 1),
                    tail(cox_results$HR_lower, 1),
                    tail(cox_results$HR_upper, 1),
                    tail(cox_results$p, 1),
                    tail(km_results$HR, 1),
                    tail(km_results$logrank_p, 1)))
  }
}

# ============================================================================
# 3. Random-effects meta-analysis (metafor)
# ============================================================================

message("\n=== Meta-analysis (random-effects, REML) ===\n")

meta_results <- data.frame(
  gene = character(),
  n_cohorts = integer(),
  n_total = integer(),
  n_events = integer(),
  pooled_HR = numeric(), pooled_HR_lower = numeric(), pooled_HR_upper = numeric(),
  pooled_p = numeric(),
  I2 = numeric(), I2_p = numeric(),
  tau2 = numeric(), se_tau2 = numeric(),
  Q = numeric(), Q_p = numeric(),
  H2 = numeric(),
  stringsAsFactors = FALSE
)

meta_details <- list()

for (gene in target_genes) {
  gdat <- cox_results[cox_results$gene == gene, ]
  if (nrow(gdat) < 2) {
    message(sprintf("  %s: <2 cohorts with results, skipping meta", gene))
    next
  }

  message(sprintf("\n  %s: %d cohorts, total N=%d, events=%d",
                  gene, nrow(gdat), sum(gdat$n), sum(gdat$n_events)))

  # Random-effects meta with REML
  ma <- rma(yi = gdat$coef, sei = gdat$se, method = "REML", slab = gdat$cohort)
  message(sprintf("    Pooled HR = %.3f [%.3f-%.3f] p = %.3e",
                  exp(ma$b), exp(ma$ci.lb), exp(ma$ci.ub), ma$pval))
  message(sprintf("    I2 = %.1f%% (p = %.3f), tau2 = %.4f, Q = %.2f (p = %.3f)",
                  ma$I2, ma$QEp, ma$tau2, ma$QE, ma$QEp))

  meta_results <- rbind(meta_results, data.frame(
    gene = gene,
    n_cohorts = nrow(gdat),
    n_total = sum(gdat$n),
    n_events = sum(gdat$n_events),
    pooled_HR = exp(ma$b),
    pooled_HR_lower = exp(ma$ci.lb),
    pooled_HR_upper = exp(ma$ci.ub),
    pooled_p = ma$pval,
    I2 = ma$I2,
    I2_p = ma$QEp,
    tau2 = ma$tau2,
    se_tau2 = ma$se.tau2,
    Q = ma$QE,
    Q_p = ma$QEp,
    H2 = ma$H2,
    stringsAsFactors = FALSE
  ))

  meta_details[[gene]] <- ma
}

# ============================================================================
# 4. Save results
# ============================================================================

write.csv(cox_results,
          file.path(OUT_DIR, "cox_continuous_per_cohort.csv"),
          row.names = FALSE)
write.csv(km_results,
          file.path(OUT_DIR, "cox_mediansplit_per_cohort.csv"),
          row.names = FALSE)
write.csv(meta_results,
          file.path(OUT_DIR, "meta_analysis_summary.csv"),
          row.names = FALSE)

# Save full meta objects for forest plot
save(cox_results, km_results, meta_results, meta_details,
     file = file.path(OUT_DIR, "meta_analysis_objects.RData"))

message(sprintf("\n=== Results saved to %s ===", OUT_DIR))
message("Files: cox_continuous_per_cohort.csv, cox_mediansplit_per_cohort.csv, meta_analysis_summary.csv, meta_analysis_objects.RData")

# Print final summary
cat("\n========== FINAL META-ANALYSIS SUMMARY ==========\n")
for (i in seq_len(nrow(meta_results))) {
  r <- meta_results[i, ]
  cat(sprintf("\n%s:\n", r$gene))
  cat(sprintf("  Cohorts: %d, Total N: %d, Events: %d\n", r$n_cohorts, r$n_total, r$n_events))
  cat(sprintf("  Pooled HR = %.3f [%.3f - %.3f]\n", r$pooled_HR, r$pooled_HR_lower, r$pooled_HR_upper))
  cat(sprintf("  p = %.3e, I2 = %.1f%% (p_het = %.3f)\n", r$pooled_p, r$I2, r$I2_p))
}

cat("\n========== PER-COHORT CONTINUOUS COX ==========\n")
print(cox_results[, c("cohort", "gene", "n", "n_events", "HR", "HR_lower", "HR_upper", "p")],
      row.names = FALSE)

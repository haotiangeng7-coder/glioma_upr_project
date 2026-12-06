###############################################################################
# 01_idh_stratified_cox_meta.R
# IDH-stratified meta-analysis for BLOC1S1 & CASP4
# Cohorts with IDH: TCGA, CGGA-b1, CGGA-b2
# (GSE16011 & GSE43378 excluded — no IDH annotation)
#
# Method: Per-cohort univariate Cox (continuous Z-scored expr, per 1-SD)
#         within each IDH stratum → random-effects meta per stratum
###############################################################################

set.seed(42)

library(survival)
library(metafor)

OUT_DIR <- "results/revision2_bloc1s1_genomic/idh_stratified"
DATA_DIR <- "data/processed"

target_genes <- c("BLOC1S1", "CASP4")

# ============================================================================
# 1. Data preparation (reusing preprocessing from pooled analysis)
# ============================================================================

# --- TCGA ---
message("Loading TCGA...")
load(file.path(DATA_DIR, "tcga_glioma_expression.RData"))
tcga_expr <- expr_tpm_symbol
tcga_clin <- clinical_valid

expr_patients <- substr(colnames(tcga_expr), 1, 12)
tcga_clin$patient_id <- tcga_clin$patient
keep_idx <- which(expr_patients %in% tcga_clin$patient_id)
tcga_expr <- tcga_expr[, keep_idx, drop = FALSE]
expr_patients <- expr_patients[keep_idx]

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

tcga_dat <- data.frame(
  sample = pat_uniq,
  OS_time = tcga_clin$OS.time[match(pat_uniq, tcga_clin$patient_id)],
  OS_event = tcga_clin$OS[match(pat_uniq, tcga_clin$patient_id)],
  IDH_status = tcga_clin$IDH_status[match(pat_uniq, tcga_clin$patient_id)],
  stringsAsFactors = FALSE
)
tcga_dat <- tcga_dat[!is.na(tcga_dat$OS_time) & !is.na(tcga_dat$OS_event), ]
tcga_dat <- tcga_dat[tcga_dat$OS_time > 0, ]
# Harmonize IDH labels
tcga_dat$IDH_status <- as.character(tcga_dat$IDH_status)
tcga_dat$IDH_status <- ifelse(tcga_dat$IDH_status == "WT", "Wildtype", tcga_dat$IDH_status)
message(sprintf("  TCGA: %d samples, %d events", nrow(tcga_dat), sum(tcga_dat$OS_event)))
message(sprintf("    IDH-Mutant: %d, IDH-Wildtype: %d, NA: %d",
                sum(tcga_dat$IDH_status == "Mutant", na.rm = TRUE),
                sum(tcga_dat$IDH_status == "Wildtype", na.rm = TRUE),
                sum(is.na(tcga_dat$IDH_status))))

# --- CGGA batch1 ---
message("Loading CGGA...")
load(file.path(DATA_DIR, "cgga_data.RData"))
cgga_b1_expr <- log2(cgga_b1$expr + 1)
cgga_b1_clin <- cgga_b1$clinical
overlap_b1 <- intersect(colnames(cgga_b1_expr), cgga_b1_clin$Sample_ID)
cgga_b1_expr <- cgga_b1_expr[, overlap_b1, drop = FALSE]
cgga_b1_clin <- cgga_b1_clin[match(overlap_b1, cgga_b1_clin$Sample_ID), ]
cgga_b1_dat <- data.frame(
  sample = overlap_b1,
  OS_time = as.numeric(cgga_b1_clin$OS.time),
  OS_event = as.numeric(cgga_b1_clin$OS_status),
  IDH_status = cgga_b1_clin$IDH_status,
  stringsAsFactors = FALSE
)
cgga_b1_dat <- cgga_b1_dat[!is.na(cgga_b1_dat$OS_time) & !is.na(cgga_b1_dat$OS_event), ]
cgga_b1_dat <- cgga_b1_dat[cgga_b1_dat$OS_time > 0, ]
message(sprintf("  CGGA-b1: %d samples, %d events", nrow(cgga_b1_dat), sum(cgga_b1_dat$OS_event)))
message(sprintf("    IDH-Mutant: %d, IDH-Wildtype: %d, NA: %d",
                sum(cgga_b1_dat$IDH_status == "Mutant", na.rm = TRUE),
                sum(cgga_b1_dat$IDH_status == "Wildtype", na.rm = TRUE),
                sum(is.na(cgga_b1_dat$IDH_status))))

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
  IDH_status = cgga_b2_clin$IDH_status,
  stringsAsFactors = FALSE
)
cgga_b2_dat <- cgga_b2_dat[!is.na(cgga_b2_dat$OS_time) & !is.na(cgga_b2_dat$OS_event), ]
cgga_b2_dat <- cgga_b2_dat[cgga_b2_dat$OS_time > 0, ]
message(sprintf("  CGGA-b2: %d samples, %d events", nrow(cgga_b2_dat), sum(cgga_b2_dat$OS_event)))
message(sprintf("    IDH-Mutant: %d, IDH-Wildtype: %d, NA: %d",
                sum(cgga_b2_dat$IDH_status == "Mutant", na.rm = TRUE),
                sum(cgga_b2_dat$IDH_status == "Wildtype", na.rm = TRUE),
                sum(is.na(cgga_b2_dat$IDH_status))))

# ============================================================================
# 2. Per-cohort, per-IDH-stratum Cox regression
# ============================================================================

cohorts <- list(
  TCGA    = list(expr = tcga_expr_dedup,  clin = tcga_dat,    expr_samples = tcga_dat$sample),
  CGGA_b1 = list(expr = cgga_b1_expr,    clin = cgga_b1_dat,  expr_samples = colnames(cgga_b1_expr)),
  CGGA_b2 = list(expr = cgga_b2_expr,    clin = cgga_b2_dat,  expr_samples = colnames(cgga_b2_expr))
)

idh_strata <- c("Mutant", "Wildtype")

strat_cox <- data.frame(
  cohort = character(), gene = character(), idh = character(),
  n = integer(), n_events = integer(),
  coef = numeric(), HR = numeric(), HR_lower = numeric(), HR_upper = numeric(),
  se = numeric(), z = numeric(), p = numeric(),
  stringsAsFactors = FALSE
)

for (cohort_name in names(cohorts)) {
  coh <- cohorts[[cohort_name]]
  message(sprintf("\n=== %s ===", cohort_name))

  for (idh in idh_strata) {
    # Subset to this IDH stratum
    clin_idh <- coh$clin[!is.na(coh$clin$IDH_status) & coh$clin$IDH_status == idh, , drop = FALSE]
    if (nrow(clin_idh) < 10) {
      message(sprintf("  IDH-%s: %d samples (too few), skipping", idh, nrow(clin_idh)))
      next
    }
    message(sprintf("  IDH-%s: %d samples, %d events", idh, nrow(clin_idh), sum(clin_idh$OS_event)))

    for (gene in target_genes) {
      if (!(gene %in% rownames(coh$expr))) {
        message(sprintf("    %s: NOT FOUND", gene))
        next
      }

      expr_vec <- coh$expr[gene, clin_idh$sample, drop = TRUE]
      clin_idh$expr_raw <- as.numeric(expr_vec)

      # Remove NA expression
      clin_sub <- clin_idh[!is.na(clin_idh$expr_raw), , drop = FALSE]
      if (nrow(clin_sub) < 10) {
        message(sprintf("    %s: %d with expression (too few), skipping", gene, nrow(clin_sub)))
        next
      }

      # Z-score within THIS stratum (expression distribution differs by IDH)
      clin_sub$expr <- as.numeric(scale(clin_sub$expr_raw))

      fit <- tryCatch(
        coxph(Surv(OS_time, OS_event) ~ expr, data = clin_sub),
        error = function(e) NULL
      )

      if (!is.null(fit)) {
        s <- summary(fit)
        ci <- confint(fit, level = 0.95)
        strat_cox <- rbind(strat_cox, data.frame(
          cohort = cohort_name, gene = gene, idh = idh,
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
        message(sprintf("    %s: HR=%.3f [%.3f-%.3f] p=%.2e (n=%d, ev=%d)",
                        gene,
                        tail(strat_cox$HR, 1),
                        tail(strat_cox$HR_lower, 1),
                        tail(strat_cox$HR_upper, 1),
                        tail(strat_cox$p, 1),
                        tail(strat_cox$n, 1),
                        tail(strat_cox$n_events, 1)))
      } else {
        message(sprintf("    %s: Cox model failed", gene))
      }
    }
  }
}

# ============================================================================
# 3. Meta-analysis per gene per IDH stratum
# ============================================================================

message("\n=== IDH-Stratified Meta-Analysis (REML) ===\n")

strat_meta <- data.frame(
  gene = character(), idh = character(),
  n_cohorts = integer(), n_total = integer(), n_events = integer(),
  pooled_HR = numeric(), pooled_HR_lower = numeric(), pooled_HR_upper = numeric(),
  pooled_p = numeric(),
  I2 = numeric(), I2_p = numeric(),
  tau2 = numeric(), se_tau2 = numeric(),
  Q = numeric(), Q_p = numeric(), H2 = numeric(),
  stringsAsFactors = FALSE
)

strat_meta_objects <- list()

for (gene in target_genes) {
  for (idh in idh_strata) {
    gdat <- strat_cox[strat_cox$gene == gene & strat_cox$idh == idh, ]
    tag <- paste0(gene, "_", idh)
    if (nrow(gdat) < 2) {
      message(sprintf("  %s: %d cohorts, skipping meta", tag, nrow(gdat)))
      next
    }

    message(sprintf("\n  %s: %d cohorts, total N=%d, events=%d",
                    tag, nrow(gdat), sum(gdat$n), sum(gdat$n_events)))

    ma <- rma(yi = gdat$coef, sei = gdat$se, method = "REML", slab = gdat$cohort)
    message(sprintf("    Pooled HR = %.3f [%.3f-%.3f] p = %.3e",
                    exp(ma$b), exp(ma$ci.lb), exp(ma$ci.ub), ma$pval))
    message(sprintf("    I2 = %.1f%% (p = %.3f), tau2 = %.4f, Q = %.2f",
                    ma$I2, ma$QEp, ma$tau2, ma$QE))

    strat_meta <- rbind(strat_meta, data.frame(
      gene = gene, idh = idh,
      n_cohorts = nrow(gdat),
      n_total = sum(gdat$n),
      n_events = sum(gdat$n_events),
      pooled_HR = exp(ma$b),
      pooled_HR_lower = exp(ma$ci.lb),
      pooled_HR_upper = exp(ma$ci.ub),
      pooled_p = ma$pval,
      I2 = ma$I2, I2_p = ma$QEp,
      tau2 = ma$tau2, se_tau2 = ma$se.tau2,
      Q = ma$QE, Q_p = ma$QEp, H2 = ma$H2,
      stringsAsFactors = FALSE
    ))

    strat_meta_objects[[tag]] <- ma
  }
}

# ============================================================================
# 4. Save results
# ============================================================================

# Format per-cohort table for easy reading
per_cohort_out <- strat_cox[order(strat_cox$gene, strat_cox$idh, strat_cox$cohort), ]
rownames(per_cohort_out) <- NULL

write.csv(per_cohort_out,
          file.path(OUT_DIR, "idh_stratified_cox_per_cohort.csv"),
          row.names = FALSE)

write.csv(strat_meta,
          file.path(OUT_DIR, "idh_stratified_meta_summary.csv"),
          row.names = FALSE)

save(per_cohort_out, strat_meta, strat_meta_objects,
     file = file.path(OUT_DIR, "idh_stratified_meta_objects.RData"))

# ============================================================================
# 5. Print final summary
# ============================================================================

cat("\n\n")
cat("############################################################\n")
cat("##  IDH-STRATIFIED META-ANALYSIS — FINAL SUMMARY\n")
cat("############################################################\n\n")

cat("--- Per-Cohort, Per-Stratum Cox HRs ---\n")
print(per_cohort_out[, c("cohort","gene","idh","n","n_events","HR","HR_lower","HR_upper","p")],
      row.names = FALSE)

cat("\n--- Stratified Meta-Analysis Summary ---\n")
print(strat_meta[, c("gene","idh","n_cohorts","n_total","n_events",
                      "pooled_HR","pooled_HR_lower","pooled_HR_upper",
                      "pooled_p","I2","I2_p")],
      row.names = FALSE)

# ============================================================================
# 6. Contrast with pooled (unstratified) results for BLOC1S1
# ============================================================================

cat("\n--- BLOC1S1: I2 Comparison (Pooled vs IDH-Stratified) ---\n")
cat("Pooled (5 cohorts): I2 = 90.7%, HR = 1.26 [1.05-1.50], p = 0.012\n")

bloc_idh_mut <- strat_meta[strat_meta$gene == "BLOC1S1" & strat_meta$idh == "Mutant", ]
bloc_idh_wt  <- strat_meta[strat_meta$gene == "BLOC1S1" & strat_meta$idh == "Wildtype", ]

if (nrow(bloc_idh_mut) > 0) {
  cat(sprintf("BLOC1S1 IDH-Mutant: I2 = %.1f%%, HR = %.3f [%.3f-%.3f], p = %.3e (n=%d, ev=%d, k=%d)\n",
              bloc_idh_mut$I2, bloc_idh_mut$pooled_HR, bloc_idh_mut$pooled_HR_lower,
              bloc_idh_mut$pooled_HR_upper, bloc_idh_mut$pooled_p,
              bloc_idh_mut$n_total, bloc_idh_mut$n_events, bloc_idh_mut$n_cohorts))
}
if (nrow(bloc_idh_wt) > 0) {
  cat(sprintf("BLOC1S1 IDH-Wildtype: I2 = %.1f%%, HR = %.3f [%.3f-%.3f], p = %.3e (n=%d, ev=%d, k=%d)\n",
              bloc_idh_wt$I2, bloc_idh_wt$pooled_HR, bloc_idh_wt$pooled_HR_lower,
              bloc_idh_wt$pooled_HR_upper, bloc_idh_wt$pooled_p,
              bloc_idh_wt$n_total, bloc_idh_wt$n_events, bloc_idh_wt$n_cohorts))
}

cat("\n--- CASP4: IDH-Stratified Stability ---\n")
casp4_idh_mut <- strat_meta[strat_meta$gene == "CASP4" & strat_meta$idh == "Mutant", ]
casp4_idh_wt  <- strat_meta[strat_meta$gene == "CASP4" & strat_meta$idh == "Wildtype", ]

if (nrow(casp4_idh_mut) > 0) {
  cat(sprintf("CASP4 IDH-Mutant: I2 = %.1f%%, HR = %.3f [%.3f-%.3f], p = %.3e (n=%d, ev=%d, k=%d)\n",
              casp4_idh_mut$I2, casp4_idh_mut$pooled_HR, casp4_idh_mut$pooled_HR_lower,
              casp4_idh_mut$pooled_HR_upper, casp4_idh_mut$pooled_p,
              casp4_idh_mut$n_total, casp4_idh_mut$n_events, casp4_idh_mut$n_cohorts))
}
if (nrow(casp4_idh_wt) > 0) {
  cat(sprintf("CASP4 IDH-Wildtype: I2 = %.1f%%, HR = %.3f [%.3f-%.3f], p = %.3e (n=%d, ev=%d, k=%d)\n",
              casp4_idh_wt$I2, casp4_idh_wt$pooled_HR, casp4_idh_wt$pooled_HR_lower,
              casp4_idh_wt$pooled_HR_upper, casp4_idh_wt$pooled_p,
              casp4_idh_wt$n_total, casp4_idh_wt$n_events, casp4_idh_wt$n_cohorts))
}

message("\nDone. Results saved to ", OUT_DIR)

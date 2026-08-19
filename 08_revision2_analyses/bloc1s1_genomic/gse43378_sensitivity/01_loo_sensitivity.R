# GSE43378 LOO sensitivity analysis for CASP4 and BLOC1S1
# Re-computes meta-analysis removing GSE43378; compares to full 5-cohort meta
# Computes prediction intervals for LOO scenario

library(metafor)

# Load existing meta objects (per-cohort logHR and variances)
load("results/revision2_bloc1s1_genomic/meta_analysis_objects.RData")

# ---- Build per-cohort tables from meta_details ----
# BLOC1S1
b1_meta <- meta_details[["BLOC1S1"]]
b1_yi  <- b1_meta$yi        # logHR per cohort
b1_vi  <- b1_meta$vi        # variance per cohort
b1_slab <- attr(b1_meta$yi, "slab")
# Convert to data.frame
b1_cohorts <- data.frame(
  cohort = b1_slab,
  yi = as.numeric(b1_yi),
  vi = as.numeric(b1_vi),
  stringsAsFactors = FALSE
)

# CASP4
c4_meta <- meta_details[["CASP4"]]
c4_yi  <- c4_meta$yi
c4_vi  <- c4_meta$vi
c4_slab <- attr(c4_meta$yi, "slab")
c4_cohorts <- data.frame(
  cohort = c4_slab,
  yi = as.numeric(c4_yi),
  vi = as.numeric(c4_vi),
  stringsAsFactors = FALSE
)

cat("=== Per-cohort logHR (yi) and variance (vi) ===\n")
cat("\nBLOC1S1:\n")
print(b1_cohorts)
cat("\nCASP4:\n")
print(c4_cohorts)

# ---- LOO: remove GSE43378, re-fit meta on 4 cohorts ----
do_loo <- function(dat, gene_name, omitted_cohort) {
  sub <- subset(dat, cohort != omitted_cohort)
  # use REML, consistent with full meta
  fit <- rma(yi = sub$yi, vi = sub$vi, slab = sub$cohort, method = "REML")

  # Prediction interval
  if (fit$k >= 3) {
    # PI: estimate ± t_{k-2, 0.975} * sqrt(tau^2 + SE^2)
    pi_lo <- fit$b - qt(0.975, df = max(1, fit$k - 2)) * sqrt(fit$tau2 + fit$se^2)
    pi_hi <- fit$b + qt(0.975, df = max(1, fit$k - 2)) * sqrt(fit$tau2 + fit$se^2)
  } else {
    pi_lo <- NA; pi_hi <- NA
  }

  out <- data.frame(
    gene = gene_name,
    omitted_cohort = omitted_cohort,
    k = fit$k,
    pooled_logHR  = as.numeric(fit$b),
    pooled_logHR_se = fit$se,
    pooled_HR     = exp(as.numeric(fit$b)),
    pooled_HR_lo  = exp(fit$ci.lb),
    pooled_HR_hi  = exp(fit$ci.ub),
    pooled_p      = fit$pval,
    I2            = fit$I2,
    tau2          = fit$tau2,
    Q             = fit$QE,
    Q_p           = fit$QEp,
    pi_HR_lo      = exp(pi_lo),
    pi_HR_hi      = exp(pi_hi),
    stringsAsFactors = FALSE
  )

  cat(sprintf("\n=== %s without %s ===\n", gene_name, omitted_cohort))
  cat(sprintf("  k=%d, pooled_HR=%.3f [%.3f, %.3f], p=%.2e, I²=%.1f%%, tau²=%.4f\n",
              fit$k, exp(fit$b), exp(fit$ci.lb), exp(fit$ci.ub),
              fit$pval, fit$I2, fit$tau2))
  cat(sprintf("  PI: [%.3f, %.3f], Q=%.3f (p=%.2e)\n",
              exp(pi_lo), exp(pi_hi), fit$QE, fit$QEp))

  return(list(fit = fit, summary = out))
}

# Full meta reference (already in meta_details)
full_b1 <- meta_details[["BLOC1S1"]]
full_c4 <- meta_details[["CASP4"]]

# LOO removing GSE43378
loo_b1 <- do_loo(b1_cohorts, "BLOC1S1", "GSE43378")
loo_c4 <- do_loo(c4_cohorts, "CASP4", "GSE43378")

# ---- LOO for ALL cohorts (full LOO table) ----
all_cohorts <- unique(b1_cohorts$cohort)
loo_all <- list()
for (cc in all_cohorts) {
  b1_loo <- do_loo(b1_cohorts, "BLOC1S1", cc)
  c4_loo <- do_loo(c4_cohorts, "CASP4", cc)
  loo_all[[cc]] <- list(BLOC1S1 = b1_loo, CASP4 = c4_loo)
}

# ---- Comparison table: Full vs LOO-GSE43378 ----
make_comparison <- function(full_meta, loo_summary) {
  data.frame(
    scenario = c("Full (5 cohorts)", "LOO-GSE43378 (4 cohorts)"),
    k = c(full_meta$k, loo_summary$k),
    pooled_HR = c(exp(as.numeric(full_meta$b)), loo_summary$pooled_HR),
    HR_lo = c(exp(full_meta$ci.lb), loo_summary$pooled_HR_lo),
    HR_hi = c(exp(full_meta$ci.ub), loo_summary$pooled_HR_hi),
    p_value = c(full_meta$pval, loo_summary$pooled_p),
    I2 = c(full_meta$I2, loo_summary$I2),
    tau2 = c(full_meta$tau2, loo_summary$tau2),
    stringsAsFactors = FALSE
  )
}

comp_b1 <- make_comparison(full_b1, loo_b1$summary)
comp_c4 <- make_comparison(full_c4, loo_c4$summary)

cat("\n\n========== BLOC1S1: Full vs LOO-GSE43378 ==========\n")
print(comp_b1)
cat("\n  HR change: ", sprintf("%+.3f", comp_b1$pooled_HR[2] - comp_b1$pooled_HR[1]), "\n")
cat("  I² change: ", sprintf("%+.1f", comp_b1$I2[2] - comp_b1$I2[1]), " percentage points\n")

cat("\n========== CASP4: Full vs LOO-GSE43378 ==========\n")
print(comp_c4)
cat("\n  HR change: ", sprintf("%+.3f", comp_c4$pooled_HR[2] - comp_c4$pooled_HR[1]), "\n")
cat("  I² change: ", sprintf("%+.1f", comp_c4$I2[2] - comp_c4$I2[1]), " percentage points\n")

# ---- Per-cohort HRs for context ----
cat("\n========== Per-cohort HRs ==========\n")
b1_cohorts$HR <- exp(b1_cohorts$yi)
b1_cohorts$HR_lo <- exp(b1_cohorts$yi - 1.96 * sqrt(b1_cohorts$vi))
b1_cohorts$HR_hi <- exp(b1_cohorts$yi + 1.96 * sqrt(b1_cohorts$vi))
cat("\nBLOC1S1:\n")
print(b1_cohorts[, c("cohort", "HR", "HR_lo", "HR_hi")])

c4_cohorts$HR <- exp(c4_cohorts$yi)
c4_cohorts$HR_lo <- exp(c4_cohorts$yi - 1.96 * sqrt(c4_cohorts$vi))
c4_cohorts$HR_hi <- exp(c4_cohorts$yi + 1.96 * sqrt(c4_cohorts$vi))
cat("\nCASP4:\n")
print(c4_cohorts[, c("cohort", "HR", "HR_lo", "HR_hi")])

# ---- Save objects ----
saveRDS(comp_b1,  "results/revision2_bloc1s1_genomic/gse43378_sensitivity/bloc1s1_full_vs_loo.rds")
saveRDS(comp_c4,  "results/revision2_bloc1s1_genomic/gse43378_sensitivity/casp4_full_vs_loo.rds")
saveRDS(loo_b1,   "results/revision2_bloc1s1_genomic/gse43378_sensitivity/loo_casp4_fit.rds")
saveRDS(loo_c4,   "results/revision2_bloc1s1_genomic/gse43378_sensitivity/loo_bloc1s1_fit.rds")
saveRDS(loo_all,  "results/revision2_bloc1s1_genomic/gse43378_sensitivity/full_loo_table.rds")

# Write summary CSV
write.csv(comp_b1, "results/revision2_bloc1s1_genomic/gse43378_sensitivity/bloc1s1_loo_gse43378_comparison.csv", row.names = FALSE)
write.csv(comp_c4, "results/revision2_bloc1s1_genomic/gse43378_sensitivity/casp4_loo_gse43378_comparison.csv", row.names = FALSE)

cat("\nDone. Outputs saved to gse43378_sensitivity/\n")

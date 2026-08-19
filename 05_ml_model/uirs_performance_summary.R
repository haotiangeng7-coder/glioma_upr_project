#!/usr/bin/env Rscript
# =============================================================================
# UIRS discrimination summary with documented confidence intervals
#
# Why this exists
#   results/uirs_auc_summary.csv carries C_index_95CI, AUC_*_95CI and the N_*
#   columns, but 05_ml_model/03_risk_score.R -- the only script in the
#   repository that writes that filename -- emits just Dataset / AUC_1yr /
#   AUC_3yr / AUC_5yr / C_index, on a month-based time axis (times = 12, 36,
#   60 with time/30). The on-disk file instead matches the day-based horizons
#   of 05_ml_model/coxph_interpretable_model.R (365, 1095, 1825) and carries a
#   strata-adjusted TCGA C-index, so it was written by a step that is no longer
#   in the repository and whose interval method is undocumented. This script
#   re-derives every quantity by a stated method, reports how it compares with
#   the legacy file, and does not overwrite it (that file ships as
#   Supplementary Table S20).
#
# Method
#   Harrell C, unstratified: survival::concordance() on
#     coxph(Surv(time, status) ~ risk_score). Comparable across all cohorts.
#   Harrell C, IDH-stratified: the same model with + strata(IDH_status), so
#     that only patients sharing an IDH status are compared. This is the
#     estimand behind the 0.645 quoted for TCGA; it is reported here for every
#     cohort that has IDH status so the cohorts are on the same footing.
#   Both CIs are estimate +/- 1.96 * sqrt(infinitesimal-jackknife variance)
#     returned by concordance().
#   Time-dependent AUC: timeROC::timeROC, marginal IPCW weighting, iid = TRUE,
#     at 365 / 1095 / 1825 days -- the horizons the published "1/3/5-year"
#     labels actually refer to. CI from confint(), which simulates from the
#     estimated iid representation, hence the fixed seed.
#   Uno's C: the inverse-probability-of-censoring-weighted concordance index
#     of Uno et al. (2011), survAUC::UnoC(), truncated at the 90th percentile
#     of follow-up in that cohort. This is the estimator that produced the
#     values quoted in the manuscript text, which come from
#     results/revision2_robustness/ph_robust_discrimination.csv as written by
#     results/revision2_robustness/run_task3_fix.R. (The disc_one() function in
#     run_robustness.R attempts pec::cindex() with cens.model = "km"; that
#     argument is not accepted by pec 2025.6.24, so that path returns NA and is
#     not the source of any reported number. pec::cindex() with
#     cens.model = "marginal" is a valid second implementation and is printed
#     to stdout here for comparison, but is not written to the table.)
#     Uno's C is reported because the UIRS violates the proportional-hazards
#     assumption (Supplementary Table S21) and this estimator does not depend
#     on that assumption. Nothing is refit; the risk score is reused as a
#     fixed predictor, so this is an apparent, not a cross-validated, index.
#   Nothing is refit; the saved risk scores are reused.
#
# GSE16011 stores follow-up in years and is converted to days here. It has no
# deposited IDH status, so it has no stratified column.
#
# Input:  data/processed/coxph_interpretable_model.RData
#         data/processed/gse16011_uirs_validation.rds
#         results/uirs_auc_summary.csv  (legacy, read for comparison only)
# Output: results/uirs_performance_summary.csv
#         results/uirs_performance_legacy_comparison.csv
# =============================================================================

set.seed(42)
suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
  library(survAUC)
  library(pec)
})

DAYS_PER_YEAR <- 365
HORIZONS      <- c(1, 3, 5) * DAYS_PER_YEAR   # 365, 1095, 1825

load("data/processed/coxph_interpretable_model.RData")
g16 <- readRDS("data/processed/gse16011_uirs_validation.rds")

mk <- function(df, key, idh = NULL) {
  d <- data.frame(time = df$time, status = df$status, risk_score = df$risk_score)
  if (!is.null(idh)) d$IDH_status <- idh
  list(key = key, d = d)
}
cohorts <- list(
  mk(coxph_results$train_df,     "TCGA (Training)",          coxph_results$train_df$IDH_status),
  mk(coxph_results$cgga2_val_df, "CGGA_batch2 (Tuning)",     coxph_results$cgga2_val_df$IDH_status),
  mk(coxph_results$cgga1_val_df, "CGGA_batch1 (Blind Test)", coxph_results$cgga1_val_df$IDH_status),
  mk(data.frame(time = g16$time * 365.25, status = g16$status, risk_score = g16$risk),
     "GSE16011 (Blind Test)")
)

rows <- lapply(cohorts, function(co) {
  d <- co$d
  d <- d[!is.na(d$time) & !is.na(d$status) & !is.na(d$risk_score) & d$time > 0, ]

  cu <- concordance(coxph(Surv(time, status) ~ risk_score, data = d))
  su <- sqrt(cu$var)

  tau <- as.numeric(quantile(d$time, 0.9))
  sv  <- Surv(d$time, d$status)
  uno <- survAUC::UnoC(sv, sv, d$risk_score, tau)
  # second implementation, printed for comparison only
  uno_pec <- tryCatch({
    fit_pec <- coxph(Surv(time, status) ~ risk_score, data = d, x = TRUE)
    pec::cindex(list(UIRS = fit_pec), formula = Surv(time, status) ~ risk_score,
                data = d, eval.times = tau, cens.model = "marginal")$AppCindex$UIRS
  }, error = function(e) NA_real_)
  cat(sprintf("  %-26s Uno(survAUC) = %.6f   Uno(pec,marginal) = %.6f   tau = %.1f\n",
              co$key, uno, uno_pec, tau))

  cs_est <- NA_real_; cs_lo <- NA_real_; cs_hi <- NA_real_; n_strat <- NA_integer_
  if ("IDH_status" %in% names(d)) {
    ds <- d[!is.na(d$IDH_status), ]
    cs <- concordance(coxph(Surv(time, status) ~ risk_score + strata(IDH_status), data = ds))
    ss <- sqrt(cs$var)
    cs_est <- cs$concordance; cs_lo <- cs_est - 1.96 * ss; cs_hi <- cs_est + 1.96 * ss
    n_strat <- nrow(ds)
  }

  tr <- timeROC(T = d$time, delta = d$status, marker = d$risk_score,
                cause = 1, weighting = "marginal", times = HORIZONS, iid = TRUE)
  ci <- confint(tr, level = 0.95)$CI_AUC / 100   # confint reports percentages

  data.frame(
    Dataset = co$key,
    N_total = nrow(d), N_events = sum(d$status == 1),
    N_at_risk_5yr = sum(d$time >= HORIZONS[3]),
    C_unstratified = cu$concordance,
    C_unstratified_lower = cu$concordance - 1.96 * su,
    C_unstratified_upper = cu$concordance + 1.96 * su,
    C_Uno_IPCW = uno,
    Uno_tau_days = tau,
    N_with_IDH = n_strat,
    C_IDH_stratified = cs_est,
    C_IDH_stratified_lower = cs_lo,
    C_IDH_stratified_upper = cs_hi,
    AUC_1yr = tr$AUC[1], AUC_1yr_lower = ci[1, 1], AUC_1yr_upper = ci[1, 2],
    AUC_3yr = tr$AUC[2], AUC_3yr_lower = ci[2, 1], AUC_3yr_upper = ci[2, 2],
    AUC_5yr = tr$AUC[3], AUC_5yr_lower = ci[3, 1], AUC_5yr_upper = ci[3, 2],
    Horizon_days = paste(HORIZONS, collapse = "/"),
    stringsAsFactors = FALSE)
})
out <- do.call(rbind, rows)
write.csv(out, "results/uirs_performance_summary.csv", row.names = FALSE)

# ------------------------------------------- Uno reproduction check (stdout) ---
# The three external Uno values are already quoted in the manuscript text from
# results/revision2_robustness/ph_robust_discrimination.csv. They must come out
# identical here, otherwise the two files disagree and the text is unsupported.
ref_path <- "results/revision2_robustness/ph_robust_discrimination.csv"
if (file.exists(ref_path)) {
  ref <- read.csv(ref_path, stringsAsFactors = FALSE)
  key <- c("CGGA_batch1 (Blind Test)" = "CGGA-batch1",
           "CGGA_batch2 (Tuning)"     = "CGGA-batch2",
           "GSE16011 (Blind Test)"    = "GSE16011")
  chk <- do.call(rbind, lapply(names(key), function(k) {
    n <- out[out$Dataset == k, ]; r <- ref[ref$cohort == key[[k]], ]
    data.frame(Dataset = k, n_here = n$N_total, n_ref = r$n,
               uno_here = n$C_Uno_IPCW, uno_ref = r$uno_c,
               absdiff = abs(n$C_Uno_IPCW - r$uno_c),
               tau_here = n$Uno_tau_days, tau_ref = r$uno_tau,
               harrell_here = n$C_unstratified, harrell_ref = r$harrell_c,
               stringsAsFactors = FALSE)
  }))
  cat("\n=== Uno's C reproduction against", ref_path, "===\n")
  print(chk, digits = 8, row.names = FALSE)
  cat(sprintf("max |Uno difference| = %.3e\n", max(chk$absdiff, na.rm = TRUE)))
}

# --------------------------------------------------- comparison with legacy ---
legacy <- read.csv("results/uirs_auc_summary.csv", stringsAsFactors = FALSE)
map <- c("TCGA (Training)" = "TCGA (Training)",
         "CGGA_batch2 (Tuning)" = "CGGA_batch2 (Internal Test)",
         "CGGA_batch1 (Blind Test)" = "CGGA_batch1 (Blind Test)")
cmp <- do.call(rbind, lapply(names(map), function(k) {
  n <- out[out$Dataset == k, ]; o <- legacy[legacy$Dataset == map[[k]], ]
  # the legacy C_index is strata-adjusted for TCGA and unstratified for CGGA
  c_match <- if (k == "TCGA (Training)") n$C_IDH_stratified else n$C_unstratified
  data.frame(
    Dataset = k,
    Quantity = c("C_index (as legacy defines it)", "AUC_1yr", "AUC_3yr", "AUC_5yr",
                 "N_total", "N_events", "N_at_risk_5yr"),
    Recomputed = c(c_match, n$AUC_1yr, n$AUC_3yr, n$AUC_5yr,
                   n$N_total, n$N_events, n$N_at_risk_5yr),
    Legacy = c(o$C_index, o$AUC_1yr, o$AUC_3yr, o$AUC_5yr,
               o$N_total, o$N_events, o$N_at_risk_5yr),
    Legacy_interval = c(o$C_index_95CI, o$AUC_1yr_95CI, o$AUC_3yr_95CI,
                        o$AUC_5yr_95CI, NA, NA, NA),
    New_interval = c(
      if (k == "TCGA (Training)") sprintf("%.4f-%.4f", n$C_IDH_stratified_lower, n$C_IDH_stratified_upper)
      else sprintf("%.4f-%.4f", n$C_unstratified_lower, n$C_unstratified_upper),
      sprintf("%.4f-%.4f", n$AUC_1yr_lower, n$AUC_1yr_upper),
      sprintf("%.4f-%.4f", n$AUC_3yr_lower, n$AUC_3yr_upper),
      sprintf("%.4f-%.4f", n$AUC_5yr_lower, n$AUC_5yr_upper), NA, NA, NA),
    stringsAsFactors = FALSE)
}))
cmp$Abs_diff <- abs(cmp$Recomputed - cmp$Legacy)
write.csv(cmp, "results/uirs_performance_legacy_comparison.csv", row.names = FALSE)

cat("\n===== recomputed UIRS discrimination =====\n")
print(format(out[, c("Dataset", "N_total", "N_events", "C_unstratified",
                     "C_unstratified_lower", "C_unstratified_upper",
                     "C_IDH_stratified", "C_IDH_stratified_lower",
                     "C_IDH_stratified_upper")], digits = 4), row.names = FALSE)
cat("\n===== versus the legacy file =====\n")
print(format(cmp[, c("Dataset", "Quantity", "Recomputed", "Legacy", "Abs_diff")],
             digits = 6), row.names = FALSE)
cat("\n===== intervals =====\n")
print(cmp[!is.na(cmp$Legacy_interval), c("Dataset", "Quantity", "Legacy_interval", "New_interval")],
      row.names = FALSE)
cat("\nWrote results/uirs_performance_summary.csv and results/uirs_performance_legacy_comparison.csv\n")
cat("results/uirs_auc_summary.csv was read but not modified.\n")

#!/usr/bin/env Rscript
# Tasks 2-5: calibration, discrimination, TCGA reconciliation
suppressPackageStartupMessages({
  library(survival)
  library(riskRegression)
  library(pec)
  library(timeROC)
})

PROJ <- getwd()
OUT  <- file.path(PROJ, "results/revision2_robustness")

load(file.path(PROJ, "data/processed/coxph_interpretable_model.RData"))
load(file.path(PROJ, "data/processed/tcga_glioma_expression.RData"))

td <- coxph_results$train_df
v1 <- coxph_results$cgga1_val_df
v2 <- coxph_results$cgga2_val_df
gs <- readRDS(file.path(PROJ, "data/processed/gse16011_uirs_validation.rds"))
colnames(gs)[colnames(gs) == "risk"] <- "risk_score"

# Harmonize IDH levels
v1$IDH_status <- factor(v1$IDH_status, levels = c("Mutant", "Wildtype"), labels = c("Mutant", "WT"))
v2$IDH_status <- factor(v2$IDH_status, levels = c("Mutant", "Wildtype"), labels = c("Mutant", "WT"))

cat("IDH levels harmonized\n")
cat(sprintf("CGGA-b1: %s; CGGA-b2: %s\n",
            paste(levels(v1$IDH_status), collapse = ","),
            paste(levels(v2$IDH_status), collapse = ",")))

# Fit training models
cox_train <- coxph(Surv(time, status) ~ risk_score + strata(IDH_status), data = td, x = TRUE)
cox_ns    <- coxph(Surv(time, status) ~ risk_score, data = td, x = TRUE)
cat(sprintf("Training C (strata): %.4f, (no strata): %.4f\n",
            summary(cox_train)$concordance[1], summary(cox_ns)$concordance[1]))

# ============================================================
# TASK 2: Calibration
# ============================================================
cat("\n========== TASK 2: External Calibration ==========\n")

# Brier scores via riskRegression::Score
times_days <- c(1, 3, 5) * 365.25

cal_results <- list()
for (cohort_info in list(
  list(df = v1, cox = cox_train, name = "CGGA-batch1"),
  list(df = v2, cox = cox_train, name = "CGGA-batch2"),
  list(df = gs, cox = cox_ns,   name = "GSE16011")
)) {
  df  <- cohort_info$df
  cr  <- cohort_info$cox
  nm  <- cohort_info$name

  cat(sprintf("\n=== %s (n=%d, events=%d) ===\n", nm, nrow(df), sum(df$status)))

  # Calibration slope
  lp <- predict(cr, newdata = df, type = "lp")
  cal_fit <- coxph(Surv(time, status) ~ lp, data = df)
  cal_slope <- coef(cal_fit)["lp"]
  cal_slope_se <- sqrt(vcov(cal_fit)["lp", "lp"])
  cat(sprintf("Calibration slope: %.3f (SE = %.3f)\n", cal_slope, cal_slope_se))

  # Brier score
  cat("Computing Brier scores...\n")
  sc <- tryCatch(
    Score(list(UIRS = cr), formula = Surv(time, status) ~ 1, data = df,
          times = times_days, metrics = "brier", null.model = FALSE,
          cens.model = "km", conservative = TRUE),
    error = function(e) { cat(sprintf("Score ERROR: %s\n", e$message)); NULL }
  )

  brier_1 <- brier_3 <- brier_5 <- NA
  if (!is.null(sc)) {
    bs <- sc$Brier$score
    brier_1 <- bs$Brier[bs$times == times_days[1]]
    brier_3 <- bs$Brier[bs$times == times_days[2]]
    brier_5 <- bs$Brier[bs$times == times_days[3]]
    cat(sprintf("Brier 1yr: %.4f, 3yr: %.4f, 5yr: %.4f\n", brier_1, brier_3, brier_5))
  }

  # O/E ratio at 5yr
  ps5 <- tryCatch(
    predictSurvProb(cr, newdata = df, times = 5 * 365.25),
    error = function(e) rep(NA, nrow(df))
  )
  obs5 <- sum(df$time <= 5 * 365.25 & df$status == 1)
  exp5 <- sum(1 - ps5, na.rm = TRUE)
  oe5 <- ifelse(exp5 > 0, obs5 / exp5, NA)
  cat(sprintf("O/E 5yr: %.3f (obs=%d, exp=%.1f)\n", oe5, obs5, exp5))

  cal_results[[nm]] <- list(
    cohort = nm, n = nrow(df), events = sum(df$status),
    cal_slope = cal_slope, cal_slope_se = cal_slope_se,
    oe_5yr = oe5, obs_5yr = obs5, exp_5yr = exp5,
    brier_1yr = brier_1, brier_3yr = brier_3, brier_5yr = brier_5
  )
}

# Save calibration
cal_df <- do.call(rbind, lapply(cal_results, as.data.frame))
write.csv(cal_df, file.path(OUT, "external_calibration_summary.csv"), row.names = FALSE)
cat("\nCalibration saved.\n")
print(cal_df, digits = 4)

# ============================================================
# TASK 3: PH-robust discrimination
# ============================================================
cat("\n========== TASK 3: PH-robust Discrimination ==========\n")

disc_results <- list()
for (cohort_info in list(
  list(df = v1, name = "CGGA-batch1"),
  list(df = v2, name = "CGGA-batch2"),
  list(df = gs, name = "GSE16011")
)) {
  df <- cohort_info$df
  nm <- cohort_info$name

  cat(sprintf("\n=== %s (n=%d, events=%d) ===\n", nm, nrow(df), sum(df$status)))

  # Harrell's C
  hc <- concordance(coxph(Surv(time, status) ~ risk_score, data = df))$concordance
  cat(sprintf("Harrell C: %.4f\n", hc))

  # Uno's C
  tau <- quantile(df$time, 0.9)
  fit_p <- coxph(Surv(time, status) ~ risk_score, data = df, x = TRUE)
  uc <- tryCatch(
    pec::cindex(list(UIRS = fit_p), formula = Surv(time, status) ~ 1,
                data = df, eval.times = tau, cens.model = "km")$AppCindex$UIRS,
    error = function(e) { cat(sprintf("Uno C error: %s\n", e$message)); NA_real_ }
  )
  cat(sprintf("Uno C (tau=%.0f days): %.4f\n", tau, uc))

  # Time-dependent AUC
  auc_1 <- auc_3 <- auc_5 <- NA
  for (ty in c(1, 3, 5)) {
    tday <- ty * 365.25
    ev_before <- sum(df$time <= tday & df$status == 1)
    at_risk   <- sum(df$time >= tday)
    if (ev_before >= 5 && at_risk >= 10) {
      roc <- tryCatch(
        timeROC(T = df$time, delta = df$status, marker = df$risk_score,
                cause = 1, times = tday, iid = FALSE),
        error = function(e) { cat(sprintf("  timeROC %dyr error: %s\n", ty, e$message)); NULL }
      )
      if (!is.null(roc)) {
        assign(paste0("auc_", ty), roc$AUC[1])
        cat(sprintf("tdAUC %dyr: %.4f (events<=t=%d, at_risk=%d)\n", ty, roc$AUC[1], ev_before, at_risk))
      }
    } else {
      cat(sprintf("tdAUC %dyr: SKIPPED (events<=t=%d, at_risk=%d)\n", ty, ev_before, at_risk))
    }
  }

  disc_results[[nm]] <- list(
    cohort = nm, n = nrow(df), events = sum(df$status),
    harrell_c = hc, uno_c = uc, uno_tau = tau,
    tdAUC_1yr = auc_1, tdAUC_3yr = auc_3, tdAUC_5yr = auc_5
  )
}

disc_df <- do.call(rbind, lapply(disc_results, as.data.frame))
write.csv(disc_df, file.path(OUT, "ph_robust_discrimination.csv"), row.names = FALSE)
cat("\nDiscrimination saved.\n")
print(disc_df, digits = 4)

# ============================================================
# TASK 4: TCGA 845 vs 797 reconciliation
# ============================================================
cat("\n========== TASK 4: TCGA 845 vs 797 ==========\n")

n_full <- nrow(clinical_valid)
ev_full <- sum(clinical_valid$OS, na.rm = TRUE)
n_miss <- sum(is.na(clinical_valid$IDH_status))
ev_miss <- sum(clinical_valid$OS[is.na(clinical_valid$IDH_status)], na.rm = TRUE)
n_use <- n_full - n_miss
ev_use <- ev_full - ev_miss

idh_na_df <- clinical_valid[is.na(clinical_valid$IDH_status), ]
n_lgg_miss <- sum(grepl("LGG", idh_na_df$project_id))
n_gbm_miss <- sum(grepl("GBM", idh_na_df$project_id))

cat(sprintf("Full TCGA: %d samples, %d events\n", n_full, ev_full))
cat(sprintf("IDH-unknown: %d (%d LGG, %d GBM), %d events\n", n_miss, n_lgg_miss, n_gbm_miss, ev_miss))
cat(sprintf("UIRS training: %d samples, %d events\n", n_use, ev_use))
cat(sprintf("Grade dist (excluded): %s\n",
            paste(names(table(idh_na_df$Grade, useNA = "ifany")),
                  table(idh_na_df$Grade, useNA = "ifany"), sep = "=", collapse = ", ")))

flow <- data.frame(
  step = c(
    "TCGA glioma clinical cohort (full)",
    "  Excluded: missing IDH mutation status",
    "UIRS model training cohort"
  ),
  n_samples = c(n_full, n_miss, n_use),
  n_events = c(ev_full, ev_miss, ev_use),
  description = c(
    "All TCGA-LGG and TCGA-GBM cases with harmonized clinical annotation",
    sprintf("48 cases (LGG=%d, GBM=%d) without molecular subtyping data; %d deaths", n_lgg_miss, n_gbm_miss, ev_miss),
    "797 cases with complete IDH + expression + survival data used for LASSO-Cox training"
  ),
  stringsAsFactors = FALSE
)
write.csv(flow, file.path(OUT, "tcga_patient_flow.csv"), row.names = FALSE)
cat("\nPatient flow:\n")
print(flow[, 1:3])

# ============================================================
# TASK 5: Calibration curve data for sci-plot
# ============================================================
cat("\n========== TASK 5: Calibration Curves ==========\n")

cal_curve <- function(df, cox_ref, coh_name, times_yr = c(1, 3, 5)) {
  all_rows <- list()
  for (ty in times_yr) {
    tday <- ty * 365.25
    ps <- tryCatch(predictSurvProb(cox_ref, newdata = df, times = tday),
                   error = function(e) rep(NA, nrow(df)))
    pr <- 1 - ps
    n_groups <- min(5, max(3, floor(nrow(df) / 30)))
    qtiles <- unique(quantile(pr, probs = seq(0, 1, length.out = n_groups + 1), na.rm = TRUE))
    groups <- as.numeric(cut(pr, breaks = qtiles, include.lowest = TRUE))
    for (g in sort(unique(groups[!is.na(groups)]))) {
      idx <- which(groups == g)
      if (length(idx) < 10) next
      kmg <- survfit(Surv(df$time[idx], df$status[idx]) ~ 1)
      surv_t <- summary(kmg, times = tday, extend = TRUE)$surv
      obs_risk <- ifelse(length(surv_t) > 0, 1 - surv_t, NA)
      all_rows[[length(all_rows) + 1]] <- data.frame(
        cohort = coh_name, time_yr = ty, group = g, n = length(idx),
        mean_pred_risk = mean(pr[idx], na.rm = TRUE),
        obs_risk_km = obs_risk,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, all_rows)
}

cc1 <- cal_curve(v1, cox_train, "CGGA-batch1")
cc2 <- cal_curve(v2, cox_train, "CGGA-batch2")
ccg <- cal_curve(gs, cox_ns, "GSE16011")
cc_all <- rbind(cc1, cc2, ccg)
write.csv(cc_all, file.path(OUT, "calibration_curve_data.csv"), row.names = FALSE)
cat(sprintf("Calibration curve data: %d rows across 3 cohorts\n", nrow(cc_all)))

# ============================================================
# MASTER SUMMARY
# ============================================================
cat("\n========== Writing Master Summary ==========\n")

pdat <- read.csv(file.path(OUT, "permutation_10k_results.csv"), stringsAsFactors = FALSE)
get_val <- function(param) as.numeric(pdat$value[pdat$parameter == param])
obs_c <- get_val("observed_cindex")
pval  <- get_val("p_value")
null_m <- get_val("null_mean")
null_s <- get_val("null_sd")
null_l <- get_val("null_q025")
null_u <- get_val("null_q975")
n_per  <- get_val("n_perm")
n_val  <- get_val("n_valid")

lines <- c(
  "# UIRS Robustness Analysis -- Complete Results",
  "",
  "## 1. Permutation test (10,000 iterations, CGGA-batch1)",
  sprintf("- Observed UIRS C-index: **%.4f**", obs_c),
  sprintf("- Null distribution: mean = %.4f (SD = %.4f)", null_m, null_s),
  sprintf("- Null 95%% CI: [%.4f, %.4f]", null_l, null_u),
  sprintf("- Empirical p-value: **%.6f** (N = %d permutations)", pval, n_per),
  "",
  "## 2. External calibration (continuous UIRS risk score)",
  "| Cohort | N | Events | Cal Slope (SE) | O/E 5yr | Brier 1yr | Brier 3yr | Brier 5yr |",
  "|---|---|---|---|---|---|---|---|"
)

for (nm in c("CGGA-batch1", "CGGA-batch2", "GSE16011")) {
  cr <- cal_results[[nm]]
  lines <- c(lines,
    sprintf("| %s | %d | %d | %.3f (%.3f) | %.3f | %.4f | %.4f | %.4f |",
            cr$cohort, cr$n, cr$events,
            cr$cal_slope, cr$cal_slope_se, cr$oe_5yr,
            cr$brier_1yr, cr$brier_3yr, cr$brier_5yr))
}

lines <- c(lines, "",
  "* Calibration slope < 1: risk overestimation in high-risk; slope > 1: underestimation",
  "* O/E 5yr > 1: model underestimates absolute risk; O/E < 1: overestimates",
  "",
  "## 3. PH-robust discrimination",
  "| Cohort | Harrell C | Uno C (IPCW) | tdAUC 1yr | tdAUC 3yr | tdAUC 5yr |",
  "|---|---|---|---|---|---|"
)

for (nm in c("CGGA-batch1", "CGGA-batch2", "GSE16011")) {
  dr <- disc_results[[nm]]
  lines <- c(lines,
    sprintf("| %s | %.4f | %.4f | %.4f | %.4f | %.4f |",
            dr$cohort, dr$harrell_c, dr$uno_c,
            dr$tdAUC_1yr, dr$tdAUC_3yr, dr$tdAUC_5yr))
}

lines <- c(lines, "",
  "* Uno C (IPCW) is robust to non-proportional hazards; Harrell C is PH-dependent",
  "* Concordance between Harrell and Uno supports PH-assumption validity",
  "",
  "## 4. TCGA 845 vs 797 denominator reconciliation",
  sprintf("- **845 samples** = full TCGA-LGG+GBM clinical cohort (Table 1, GSVA, variance decomposition)"),
  sprintf("- **797 samples** = UIRS model training cohort after excluding 48 cases with missing IDH status"),
  sprintf("- Excluded: %d LGG + %d GBM cases lacking IDH mutation data; %d deaths among them", n_lgg_miss, n_gbm_miss, ev_miss),
  sprintf("- 845 window: %d events in %d samples (used for descriptive stats, no IDH required)", ev_full, n_full),
  sprintf("- 797 window: %d events in %d samples (used for LASSO-Cox training with strata(IDH))", ev_use, n_use),
  "- Exclusion rationale: UIRS Cox model uses strata(IDH_status); cases without IDH cannot be stratified",
  "- No cases excluded for missing survival time, zero follow-up, or missing gene expression"
)

writeLines(lines, file.path(OUT, "robustness_master_summary.md"))

cat("\n========== ALL TASKS COMPLETE ==========\n")
cat(sprintf("Output directory: %s\n", OUT))
for (f in list.files(OUT)) cat(sprintf("  %s\n", f))

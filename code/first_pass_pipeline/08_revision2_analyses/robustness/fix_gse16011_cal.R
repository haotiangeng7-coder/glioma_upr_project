#!/usr/bin/env Rscript
# Fix GSE16011 calibration: convert time to days (match TCGA Cox baseline hazard)
suppressPackageStartupMessages({
  library(survival)
  library(riskRegression)
  library(pec)
})

PROJ <- getwd()
OUT  <- file.path(PROJ, "results/revision2_robustness")

load(file.path(PROJ, "data/processed/coxph_interpretable_model.RData"))
gs <- readRDS(file.path(PROJ, "data/processed/gse16011_uirs_validation.rds"))
colnames(gs)[colnames(gs) == "risk"] <- "risk_score"

td <- coxph_results$train_df
cox_ns <- coxph(Surv(time, status) ~ risk_score, data = td, x = TRUE)

# CRITICAL: Convert GSE16011 time from years to days
# TCGA time unit is days (range 1-6423)
# GSE16011 time is years (range 0.02-20.68)
gs$time_orig <- gs$time
gs$time <- gs$time * 365.25

cat(sprintf("GSE16011 time (days): [%.0f, %.0f]\n", min(gs$time), max(gs$time)))
cat(sprintf("GSE16011: n=%d, events=%d\n", nrow(gs), sum(gs$status)))

# Calibration slope on days-converted data
lp <- predict(cox_ns, newdata = gs, type = "lp")  # LP doesn't depend on time unit
cal_fit <- coxph(Surv(time, status) ~ lp, data = gs)
cal_slope <- coef(cal_fit)["lp"]
cal_slope_se <- sqrt(vcov(cal_fit)["lp", "lp"])
cat(sprintf("Calibration slope: %.3f (SE=%.3f)\n", cal_slope, cal_slope_se))

# Brier at 1/3/5 years (in days: 365.25, 1095.75, 1826.25)
times_d <- c(1, 3, 5) * 365.25
cat("Brier scores (days unit):\n")
sc <- Score(list(UIRS = cox_ns), formula = Surv(time, status) ~ 1, data = gs,
            times = times_d, metrics = "brier", null.model = FALSE,
            cens.model = "km", conservative = TRUE)

bs <- sc$Brier$score
for (i in 1:3) {
  cat(sprintf("  %dyr Brier: %.4f\n", c(1,3,5)[i], bs$Brier[i]))
}

# O/E at 5yr (1826.25 days)
ps5 <- predictSurvProb(cox_ns, newdata = gs, times = 5 * 365.25)
obs5 <- sum(gs$time <= 5 * 365.25 & gs$status == 1)
exp5 <- sum(1 - ps5, na.rm = TRUE)
oe5 <- obs5 / exp5
cat(sprintf("O/E 5yr: %.3f (obs=%d, exp=%.1f)\n", oe5, obs5, exp5))

# Calibration curve data
cal_curve <- function(df, cox_ref, coh_name, times_yr = c(1, 3, 5)) {
  all_rows <- list()
  for (ty in times_yr) {
    tday <- ty * 365.25
    ps <- tryCatch(predictSurvProb(cox_ref, newdata = df, times = tday),
                   error = function(e) rep(NA, nrow(df)))
    pr <- 1 - ps
    n_groups <- min(5, max(3, floor(nrow(df) / 30)))
    qtiles <- unique(quantile(pr, probs = seq(0, 1, length.out = n_groups + 1), na.rm = TRUE))
    if (length(qtiles) < 3) {
      cat(sprintf("  WARNING %dyr: only %d unique quantiles for pred_risk (pr range %.3f-%.3f)\n",
                  ty, length(qtiles), min(pr, na.rm=TRUE), max(pr, na.rm=TRUE)))
      # Still try with available groups
      n_groups <- length(qtiles) - 1
      if (n_groups < 1) next
    }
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

ccg <- cal_curve(gs, cox_ns, "GSE16011")
cat(sprintf("GSE16011 cal curves: %d rows\n", nrow(ccg)))

# Merge with existing CGGA calibration data
cc_old <- read.csv(file.path(OUT, "calibration_curve_data.csv"), stringsAsFactors = FALSE)
cc_keep <- cc_old[cc_old$cohort != "GSE16011", ]
cc_new <- rbind(cc_keep, ccg)
write.csv(cc_new, file.path(OUT, "calibration_curve_data.csv"), row.names = FALSE)
cat(sprintf("Updated calibration curves: %d rows\n", nrow(cc_new)))

# Update calibration summary
cal_old <- read.csv(file.path(OUT, "external_calibration_summary.csv"), stringsAsFactors = FALSE)
gse_idx <- which(cal_old$cohort == "GSE16011")
if (length(gse_idx) > 0) {
  cal_old$cal_slope[gse_idx] <- cal_slope
  cal_old$cal_slope_se[gse_idx] <- cal_slope_se
  cal_old$oe_5yr[gse_idx] <- oe5
  cal_old$brier_1yr[gse_idx] <- bs$Brier[1]
  cal_old$brier_3yr[gse_idx] <- bs$Brier[2]
  cal_old$brier_5yr[gse_idx] <- bs$Brier[3]
  cal_old$obs_5yr[gse_idx] <- obs5
  cal_old$exp_5yr[gse_idx] <- exp5
}
write.csv(cal_old, file.path(OUT, "external_calibration_summary.csv"), row.names = FALSE)
cat(sprintf("\nUpdated calibration summary:\n"))
print(cal_old)

cat("\nGSE16011 calibration fixed (time in days).\n")

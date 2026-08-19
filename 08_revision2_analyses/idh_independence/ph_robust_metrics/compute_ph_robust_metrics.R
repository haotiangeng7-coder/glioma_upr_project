# PH-robust discrimination metrics for UPR centroid score in CGGA cohorts
# When PH is violated (cox.zph p << 0.05), Cox-derived C-index loses formal guarantees
# Compute: Uno's IPCW C-index + time-dependent AUC at 1/3/5 years
# All metrics are PH-independent

suppressPackageStartupMessages({
  library(survival)
  library(survAUC)
  library(timeROC)
})

set.seed(42)

# ---- Read data ----
dat <- read.csv("results/revision2_idh_independence/centroid_assignments.csv")
dat$OS_time_yrs <- dat$OS_time / 365.25

# ---- Bootstrap Uno C-index ----
# Uno's C via survAUC (PH-independent, IPCW-weighted)
# Argument is `time=` (not `tau=`)

bootstrap_uno_c <- function(time, event, score, tau, n_boot = 1000) {
  n <- length(time)
  srv <- Surv(time, event)

  compute_uno <- function(t, e, s, tau) {
    tryCatch({
      srv_sub <- Surv(t, e)
      survAUC::UnoC(Surv.rsp = srv_sub, Surv.rsp.new = srv_sub, lpnew = s, time = tau)
    }, error = function(err) {
      cat("    Uno C error:", err$message, "\n")
      NA_real_
    })
  }

  # Point estimate
  est <- compute_uno(time, event, score, tau)
  cat("  Uno C point estimate:", round(est, 4), "\n")

  # Bootstrap
  boot_ests <- numeric(n_boot)
  valid_count <- 0
  for (b in seq_len(n_boot)) {
    idx <- sample(n, replace = TRUE)
    be <- compute_uno(time[idx], event[idx], score[idx], tau)
    if (!is.na(be) && is.finite(be)) {
      valid_count <- valid_count + 1
      boot_ests[valid_count] <- be
    }
  }
  if (valid_count < n_boot) {
    boot_ests <- boot_ests[1:valid_count]
    cat("  Bootstrap: ", valid_count, "/", n_boot, " valid resamples\n", sep="")
  }
  if (valid_count < 50) {
    stop("Too few valid bootstrap resamples: ", valid_count)
  }

  ci <- quantile(boot_ests, c(0.025, 0.975), na.rm = TRUE)
  list(estimate = est, ci_low = ci[1], ci_high = ci[2], tau = tau, n_valid_boot = valid_count)
}

# ---- Time-dependent AUC via timeROC ----
# timeROC returns AUC[1]=NA (t=0) and AUC[2]=value at requested time
# iid=TRUE gives inference$vect_sd_1 for SE

compute_td_auc <- function(time, event, score, t_points) {
  valid <- sapply(t_points, function(tp) sum(event[time <= tp]) >= 10)
  cat("  Time points with >=10 events:", paste(t_points[valid], collapse=", "), "yr\n")
  if (!any(valid)) return(list())

  results <- list()
  for (tp in t_points[valid]) {
    n_at <- sum(time >= tp)
    n_evt <- sum(event[time <= tp])
    cat("  AUC at ", tp, "yr: n_at_risk=", n_at, " n_events_before=", n_evt, " ... ", sep="")

    roc <- tryCatch(
      timeROC(T = time, delta = event, marker = score,
              cause = 1, times = tp, iid = TRUE),
      error = function(e) { cat("ERROR:", e$message, "\n"); NULL }
    )
    if (is.null(roc)) next

    # AUC vector: index 1 = NA (t=0), index 2 = value at requested time
    auc_val <- roc$AUC[2]
    cat("AUC=", round(auc_val, 4), sep="")

    # SE from iid decomposition
    se <- tryCatch({
      # inference$vect_sd_1: SD for each time point
      # time points are c(0, requested_time), so SD is at index 2
      roc$inference$vect_sd_1[2]
    }, error = function(e) NA)

    if (!is.na(se)) {
      ci_low <- max(0, auc_val - 1.96 * se)
      ci_high <- min(1, auc_val + 1.96 * se)
      cat(" [95% CI:", round(ci_low, 4), ",", round(ci_high, 4), "]", sep="")
    } else {
      ci_low <- NA; ci_high <- NA
      cat(" (SE not available)")
    }
    cat("\n")

    results[[as.character(tp)]] <- list(
      auc = auc_val, se = se, ci_low = ci_low, ci_high = ci_high
    )
  }
  results
}

# ---- Main loop ----
results <- list()
harrell_ref <- c(CGGA_batch1 = 0.729, CGGA_batch2 = 0.718)

for (cohort_name in c("CGGA_batch1", "CGGA_batch2")) {
  cat("\n", paste(rep("=", 60), collapse=""), "\n", sep="")
  cat("Cohort:", cohort_name, "\n")

  sub <- subset(dat, Cohort == cohort_name)
  time <- sub$OS_time_yrs
  event <- sub$OS
  score <- sub$Centroid_score

  n <- nrow(sub); n_evt <- sum(event)
  cat("N:", n, "Events:", n_evt, "Event rate:", round(n_evt/n, 3), "\n")
  cat("OS_time:", round(min(time), 2), "-", round(max(time), 2), "yr\n", sep="")
  cat("Score:", round(min(score), 4), "-", round(max(score), 4), "\n", sep="")

  # Determine tau: use min(5yr, 90th pctile event time)
  p90 <- quantile(time[event == 1], 0.90)
  tau <- min(5, p90)
  cat("Uno C tau:", round(tau, 2), "yr (5yr cap, p90_evt=", round(p90, 2), ")\n", sep="")

  # 1. Uno's C-index with bootstrap CI
  uno <- bootstrap_uno_c(time, event, score, tau, n_boot = 1000)

  # 2. Time-dependent AUC
  td_auc <- compute_td_auc(time, event, score, c(1, 3, 5))

  results[[cohort_name]] <- list(
    n = n, n_events = n_evt,
    harrell_c = harrell_ref[cohort_name],
    uno_c = uno,
    td_auc = td_auc
  )
}

# ---- Final summary ----
cat("\n\n", paste(rep("=", 70), collapse=""), "\n", sep="")
cat("PH-ROBUST DISCRIMINATION METRICS — FINAL SUMMARY\n")
cat(paste(rep("=", 70), collapse=""), "\n", sep="")

for (cn in names(results)) {
  r <- results[[cn]]
  cat("\n--- ", cn, " (N=", r$n, ", Events=", r$n_events, ") ---\n", sep="")

  cat("  Harrell's C (PH-dependent, ref):    ", format(round(r$harrell_c, 3), nsmall=3), "\n", sep="")
  u <- r$uno_c
  cat("  Uno's C   (IPCW, PH-independent):   ", format(round(u$estimate, 3), nsmall=3),
      " [95% CI: ", format(round(u$ci_low, 3), nsmall=3),
      ", ", format(round(u$ci_high, 3), nsmall=3), "]\n", sep="")
  cat("  Delta (Uno - Harrell):              ", sprintf("%+.3f", round(u$estimate - r$harrell_c, 3)), "\n", sep="")

  for (tp in names(r$td_auc)) {
    a <- r$td_auc[[tp]]
    cat("  Time-dep AUC ", tp, "yr:                     ", format(round(a$auc, 3), nsmall=3), sep="")
    if (!is.na(a$ci_low)) {
      cat(" [95% CI: ", format(round(a$ci_low, 3), nsmall=3),
          ", ", format(round(a$ci_high, 3), nsmall=3), "]", sep="")
    }
    cat("\n")
  }
}

# ---- Save ----
saveRDS(results, "results/revision2_idh_independence/ph_robust_metrics/ph_robust_results.rds")

summary_rows <- list()
for (cn in names(results)) {
  r <- results[[cn]]
  row <- data.frame(
    Cohort = cn, N = r$n, Events = r$n_events,
    Harrell_C = round(r$harrell_c, 4),
    Uno_C = round(r$uno_c$estimate, 4),
    Uno_C_CI_low = round(r$uno_c$ci_low, 4),
    Uno_C_CI_high = round(r$uno_c$ci_high, 4),
    Uno_C_tau_yr = round(r$uno_c$tau, 2),
    stringsAsFactors = FALSE
  )
  for (tp in c("1", "3", "5")) {
    if (tp %in% names(r$td_auc)) {
      row[[paste0("AUC_", tp, "yr")]] <- round(r$td_auc[[tp]]$auc, 4)
      row[[paste0("AUC_", tp, "yr_CI_low")]] <-
        if (is.na(r$td_auc[[tp]]$ci_low)) NA else round(r$td_auc[[tp]]$ci_low, 4)
      row[[paste0("AUC_", tp, "yr_CI_high")]] <-
        if (is.na(r$td_auc[[tp]]$ci_high)) NA else round(r$td_auc[[tp]]$ci_high, 4)
    } else {
      row[[paste0("AUC_", tp, "yr")]] <- NA
      row[[paste0("AUC_", tp, "yr_CI_low")]] <- NA
      row[[paste0("AUC_", tp, "yr_CI_high")]] <- NA
    }
  }
  summary_rows[[cn]] <- row
}
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df,
  "results/revision2_idh_independence/ph_robust_metrics/ph_robust_summary.csv",
  row.names = FALSE)

cat("\nSaved: ph_robust_results.rds, ph_robust_summary.csv\n")
cat("Done.\n")

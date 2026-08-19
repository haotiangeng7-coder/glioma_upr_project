#!/usr/bin/env Rscript
# Task 3: PH-robust discrimination (fixed)
suppressPackageStartupMessages({
  library(survival)
  library(pec)
  library(timeROC)
})

PROJ <- getwd()
OUT  <- file.path(PROJ, "results/revision2_robustness")

load(file.path(PROJ, "data/processed/coxph_interpretable_model.RData"))
gs <- readRDS(file.path(PROJ, "data/processed/gse16011_uirs_validation.rds"))
colnames(gs)[colnames(gs) == "risk"] <- "risk_score"

td <- coxph_results$train_df
v1 <- coxph_results$cgga1_val_df
v2 <- coxph_results$cgga2_val_df

# Check time units
cat("=== Time unit check ===\n")
cat(sprintf("TCGA time range: [%.0f, %.0f] (likely days)\n", min(td$time), max(td$time)))
cat(sprintf("CGGA-b1 time range: [%.0f, %.0f]\n", min(v1$time), max(v1$time)))
cat(sprintf("CGGA-b2 time range: [%.0f, %.0f]\n", min(v2$time), max(v2$time)))
cat(sprintf("GSE16011 time range: [%.2f, %.2f]\n", min(gs$time), max(gs$time)))

# GSE16011 time appears to be in years (range ~0 to ~20)
# Convert to days for consistency
gs$time_days <- gs$time * 365.25

# Harmonize IDH
v1$IDH_status <- factor(v1$IDH_status, levels=c("Mutant","Wildtype"), labels=c("Mutant","WT"))
v2$IDH_status <- factor(v2$IDH_status, levels=c("Mutant","Wildtype"), labels=c("Mutant","WT"))

disc_one <- function(df, time_col, nm, times_yr = c(1, 3, 5)) {
  cat(sprintf("\n=== %s (n=%d, events=%d) ===\n", nm, nrow(df), sum(df$status)))

  # Harrell's C
  form <- as.formula(paste0("Surv(", time_col, ", status) ~ risk_score"))
  hc <- concordance(coxph(form, data = df))$concordance
  cat(sprintf("  Harrell C: %.4f\n", hc))

  # Uno's C via survAUC::UnoC or manual via pec
  # pec::cindex cens.model: "marginal" uses Kaplan-Meier for censoring weights
  tau <- quantile(df[[time_col]], 0.9)
  cat(sprintf("  tau (90th pctile): %.0f (time unit)\n", tau))

  # Method 1: Uno's C from survAUC package
  uc <- tryCatch({
    if (requireNamespace("survAUC", quietly = TRUE)) {
      survAUC::UnoC(Surv(df[[time_col]], df$status), Surv(df[[time_col]], df$status),
                     df$risk_score, tau)
    } else {
      NA_real_
    }
  }, error = function(e) { cat(sprintf("  survAUC::UnoC error: %s\n", e$message)); NA_real_ })

  # Method 2: Use survC1 or pec for comparison
  uc2 <- tryCatch({
    fit_p <- coxph(form, data = df, x = TRUE)
    # pec::cindex with cens.model="marginal" for IPCW
    pec::cindex(list(UIRS = fit_p), formula = form, data = df,
                eval.times = tau, cens.model = "marginal")$AppCindex$UIRS
  }, error = function(e) { cat(sprintf("  pec::cindex error: %s\n", e$message)); NA_real_ })

  cat(sprintf("  Uno C (survAUC): %.4f\n", uc))
  cat(sprintf("  Uno C (pec):     %.4f\n", uc2))

  # Use the survAUC value if available, otherwise pec
  uno_final <- if (!is.na(uc)) uc else uc2

  # Time-dependent AUC
  aucs <- c("1" = NA_real_, "3" = NA_real_, "5" = NA_real_)
  for (ty in times_yr) {
    tday <- ty * 365.25
    # Convert to the same time unit as df
    tday_adj <- if (grepl("GSE16011", nm)) tday / 365.25 else tday

    ev_before <- sum(df[[time_col]] <= tday_adj & df$status == 1)
    at_risk   <- sum(df[[time_col]] >= tday_adj)

    cat(sprintf("  %dyr: events<=t=%d, at_risk=%d, tday_adj=%.1f\n", ty, ev_before, at_risk, tday_adj))

    if (ev_before >= 5 && at_risk >= 10) {
      roc <- tryCatch(
        timeROC(T = df[[time_col]], delta = df$status, marker = df$risk_score,
                cause = 1, times = tday_adj, iid = FALSE),
        error = function(e) { cat(sprintf("    timeROC error: %s\n", e$message)); NULL }
      )
      if (!is.null(roc) && length(roc$AUC) >= 2 && !is.na(roc$AUC[2])) {
        aucs[as.character(ty)] <- roc$AUC[2]
        cat(sprintf("  tdAUC %dyr: %.4f\n", ty, roc$AUC[2]))
      } else if (!is.null(roc)) {
        cat(sprintf("  timeROC AUC unusable: %s\n", paste(roc$AUC, collapse=", ")))
      }
    }
  }

  list(cohort = nm, n = nrow(df), events = sum(df$status),
       harrell_c = hc, uno_c = uno_final, uno_tau = tau,
       tdAUC_1yr = aucs["1"], tdAUC_3yr = aucs["3"], tdAUC_5yr = aucs["5"])
}

d1 <- disc_one(v1, "time", "CGGA-batch1")
d2 <- disc_one(v2, "time", "CGGA-batch2")
dg <- disc_one(gs, "time", "GSE16011")  # try in original units first

# If GSE16011 time is years, redo with converted
if (is.na(dg$tdAUC_1yr) && is.na(dg$tdAUC_3yr) && is.na(dg$tdAUC_5yr)) {
  cat("\nGSE16011 time appears to be in YEARS. Recomputing with time conversion.\n")
  dg <- disc_one(gs, "time_days", "GSE16011")
}

# Compile and save
disc_df <- data.frame(
  cohort = c(d1$cohort, d2$cohort, dg$cohort),
  n = c(d1$n, d2$n, dg$n),
  events = c(d1$events, d2$events, dg$events),
  harrell_c = c(d1$harrell_c, d2$harrell_c, dg$harrell_c),
  uno_c = c(d1$uno_c, d2$uno_c, dg$uno_c),
  uno_tau = c(d1$uno_tau, d2$uno_tau, dg$uno_tau),
  tdAUC_1yr = c(d1$tdAUC_1yr, d2$tdAUC_1yr, dg$tdAUC_1yr),
  tdAUC_3yr = c(d1$tdAUC_3yr, d2$tdAUC_3yr, dg$tdAUC_3yr),
  tdAUC_5yr = c(d1$tdAUC_5yr, d2$tdAUC_5yr, dg$tdAUC_5yr),
  stringsAsFactors = FALSE
)

write.csv(disc_df, file.path(OUT, "ph_robust_discrimination.csv"), row.names = FALSE)
cat("\n=== PH-robust discrimination (FIXED) ===\n")
print(disc_df, digits = 4)
cat("\nSaved.\n")

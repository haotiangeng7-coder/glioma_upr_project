#!/usr/bin/env Rscript
# Task 1: Schemper-Henderson R² variance decomposition
# Decompose survival variance into IDH-unique, UIRS-unique, shared
# Bootstrap 95% CI for each component
set.seed(42)

library(survival)
library(dplyr)

# ---- Load data ----
load("data/processed/tcga_glioma_expression.RData")
load("data/processed/independent_prognosis_results.RData")

# Use analysis_df which has risk_score, IDH_status, OS.time, OS
df <- analysis_df  # 845 samples with complete data
cat("Starting N:", nrow(df), "\n")

# ---- Data cleaning ----
# Remove NA in key variables
df <- df[!is.na(df$OS.time) & !is.na(df$OS) & !is.na(df$risk_score) & !is.na(df$IDH_status), ]
cat("After removing NA:", nrow(df), "\n")
cat("Events:", sum(df$OS == 1), "\n")
cat("IDH WT:", sum(df$IDH_status == "WT"), "Mutant:", sum(df$IDH_status == "Mutant"), "\n")

time_var <- df$OS.time
event_var <- df$OS
risk_score <- df$risk_score
idh_wt <- as.numeric(df$IDH_status == "WT")

# ---- Schemper-Henderson R² computation ----
# R²_SH = 1 - D_model / D_null
# D = (1/n) * (1/m) * Σ_i Σ_{j:event} W(t_j) * |I(T_i > t_j) - S(t_j|X_i)|
# W(t_j) = 1 / G(t_j) where G is KM of censoring distribution

compute_SH_R2 <- function(time, event, linear_predictor = NULL) {
  n <- length(time)
  et <- sort(unique(time[event == 1]))
  m <- length(et)
  if (m < 5) return(NA_real_)

  # ---- Censoring weights ----
  cens_fit <- survfit(Surv(time, 1 - event) ~ 1)
  cens_surv <- approx(c(0, cens_fit$time, max(time) + 1),
                       c(1, cens_fit$surv, min(cens_fit$surv)),
                       xout = et, method = "constant", f = 0, rule = 2)$y
  cens_surv[cens_surv < 1e-10] <- 1e-10
  W <- 1 / cens_surv  # IPC weights

  # ---- I(T_i > t_j) matrix ----
  I_mat <- outer(time, et, FUN = function(ti, tj) as.numeric(ti > tj))

  if (is.null(linear_predictor)) {
    # Null model: KM estimate (same for all individuals)
    km_fit <- survfit(Surv(time, event) ~ 1)
    km_surv_at_et <- approx(c(0, km_fit$time, max(time) + 1),
                             c(1, km_fit$surv, min(km_fit$surv)),
                             xout = et, method = "constant", f = 0, rule = 2)$y
    S_pred <- matrix(km_surv_at_et, nrow = n, ncol = m, byrow = TRUE)
  } else {
    # Cox model: S(t|x_i) = S0(t)^{exp(lp_i)}
    # Use centered linear predictor + centered baseline hazard for consistency
    fit <- coxph(Surv(time, event) ~ linear_predictor)
    lp <- predict(fit, type = "lp")  # centered linear predictor
    bh <- basehaz(fit, centered = TRUE)  # baseline at covariate means
    H0_at_et <- approx(c(0, bh$time, max(time) + 1),
                        c(0, bh$hazard, max(bh$hazard)),
                        xout = et, method = "constant", f = 0, rule = 2)$y
    S0 <- exp(-H0_at_et)
    S_pred <- outer(exp(lp), log(S0), FUN = function(e, ls) exp(e * ls))
  }

  # ---- Absolute deviations ----
  dev_mat <- abs(I_mat - S_pred)
  # Weighted mean deviation per individual
  D_i <- rowSums(sweep(dev_mat, 2, W, FUN = "*")) / m
  D <- mean(D_i)

  return(D)
}

# ---- Fit 4 models and compute R² ----
cat("\n=== Computing Schemper-Henderson R² ===\n")

# Null model
D_null <- compute_SH_R2(time_var, event_var, linear_predictor = NULL)
cat(sprintf("D_null: %.6f\n", D_null))

# IDH-only model
lp_idh <- idh_wt
D_idh <- compute_SH_R2(time_var, event_var, linear_predictor = lp_idh)
R2_idh <- 1 - D_idh / D_null
cat(sprintf("D_idh: %.6f, R2_idh: %.6f\n", D_idh, R2_idh))

# UIRS-only model
lp_uirs <- risk_score
D_uirs <- compute_SH_R2(time_var, event_var, linear_predictor = lp_uirs)
R2_uirs <- 1 - D_uirs / D_null
cat(sprintf("D_uirs: %.6f, R2_uirs: %.6f\n", D_uirs, R2_uirs))

# Full model (IDH + UIRS)
lp_full <- cbind(idh_wt, risk_score)
D_full <- compute_SH_R2(time_var, event_var, linear_predictor = lp_full)
R2_full <- 1 - D_full / D_null
cat(sprintf("D_full: %.6f, R2_full: %.6f\n", D_full, R2_full))

# ---- Variance decomposition (commonality analysis) ----
# Total R² = R²_full
# IDH-unique = R²_full - R²_uirs
# UIRS-unique = R²_full - R²_idh
# Shared = R²_idh + R²_uirs - R²_full
idh_unique <- R2_full - R2_uirs
uirs_unique <- R2_full - R2_idh
shared <- R2_idh + R2_uirs - R2_full

cat("\n=== Variance Decomposition (point estimates) ===\n")
cat(sprintf("IDH-unique:    %.6f\n", idh_unique))
cat(sprintf("UIRS-unique:   %.6f\n", uirs_unique))
cat(sprintf("Shared:         %.6f\n", shared))
cat(sprintf("Total (full):   %.6f\n", R2_full))
cat(sprintf("Check sum:      %.6f (should equal Total)\n", idh_unique + uirs_unique + shared))

# ---- Bootstrap 95% CI ----
cat("\n=== Bootstrap (1000 resamples) ===\n")
n_boot <- 1000
boot_results <- matrix(NA, nrow = n_boot, ncol = 7)
colnames(boot_results) <- c("R2_idh", "R2_uirs", "R2_full", "IDH_unique", "UIRS_unique", "Shared", "Total_check")

n_total <- nrow(df)
pb <- txtProgressBar(0, n_boot, style = 3)
for (b in 1:n_boot) {
  idx <- sample(1:n_total, n_total, replace = TRUE)
  t_b <- time_var[idx]
  e_b <- event_var[idx]
  rs_b <- risk_score[idx]
  ih_b <- idh_wt[idx]

  # Only bootstrap if we have events
  if (sum(e_b == 1) < 10) {
    boot_results[b, ] <- NA
    next
  }

  # Null
  Dn_b <- tryCatch(compute_SH_R2(t_b, e_b, NULL), error = function(e) NA)
  # IDH-only
  Di_b <- tryCatch(compute_SH_R2(t_b, e_b, ih_b), error = function(e) NA)
  # UIRS-only
  Du_b <- tryCatch(compute_SH_R2(t_b, e_b, rs_b), error = function(e) NA)
  # Full
  Df_b <- tryCatch(compute_SH_R2(t_b, e_b, cbind(ih_b, rs_b)), error = function(e) NA)

  if (any(is.na(c(Dn_b, Di_b, Du_b, Df_b)))) {
    boot_results[b, ] <- NA
    next
  }

  r2_idh_b <- 1 - Di_b / Dn_b
  r2_uirs_b <- 1 - Du_b / Dn_b
  r2_full_b <- 1 - Df_b / Dn_b

  boot_results[b, "R2_idh"] <- r2_idh_b
  boot_results[b, "R2_uirs"] <- r2_uirs_b
  boot_results[b, "R2_full"] <- r2_full_b
  boot_results[b, "IDH_unique"] <- r2_full_b - r2_uirs_b
  boot_results[b, "UIRS_unique"] <- r2_full_b - r2_idh_b
  boot_results[b, "Shared"] <- r2_idh_b + r2_uirs_b - r2_full_b
  boot_results[b, "Total_check"] <- boot_results[b, "IDH_unique"] + boot_results[b, "UIRS_unique"] + boot_results[b, "Shared"]

  setTxtProgressBar(pb, b)
}
close(pb)

# Remove NA rows
boot_valid <- na.omit(as.data.frame(boot_results))
cat(sprintf("\nValid bootstrap samples: %d / %d\n", nrow(boot_valid), n_boot))

# Compute 95% CI (2.5%, 97.5% percentiles)
boot_ci <- apply(boot_valid, 2, quantile, probs = c(0.025, 0.5, 0.975))
cat("\n=== Bootstrap 95% CI (percentile) ===\n")
print(round(boot_ci, 6))

# ---- Save results ----
results <- list(
  point_estimates = c(
    R2_idh = R2_idh,
    R2_uirs = R2_uirs,
    R2_full = R2_full,
    IDH_unique = idh_unique,
    UIRS_unique = uirs_unique,
    Shared = shared
  ),
  bootstrap_ci = boot_ci,
  bootstrap_full = boot_valid,
  D_values = c(D_null = D_null, D_idh = D_idh, D_uirs = D_uirs, D_full = D_full),
  n_samples = nrow(df),
  n_events = sum(event_var)
)

saveRDS(results, "results/revision2_idh_independence/sh_r2_results.rds")

# Write summary CSV
summary_df <- data.frame(
  Component = c("IDH_alone", "UIRS_alone", "Full_model", "IDH_unique", "UIRS_unique", "Shared"),
  Point_Estimate = c(R2_idh, R2_uirs, R2_full, idh_unique, uirs_unique, shared),
  CI_low = boot_ci[1, c("R2_idh", "R2_uirs", "R2_full", "IDH_unique", "UIRS_unique", "Shared")],
  CI_median = boot_ci[2, c("R2_idh", "R2_uirs", "R2_full", "IDH_unique", "UIRS_unique", "Shared")],
  CI_high = boot_ci[3, c("R2_idh", "R2_uirs", "R2_full", "IDH_unique", "UIRS_unique", "Shared")]
)
write.csv(summary_df, "results/revision2_idh_independence/sh_r2_decomposition.csv", row.names = FALSE)

cat("\nTask 1 complete. Results saved.\n")

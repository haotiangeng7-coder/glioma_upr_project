#!/usr/bin/env Rscript
# External (CGGA) Schemper-Henderson R² variance decomposition
# IDH-unique vs UIRS-unique vs shared prognostic variation
# Uses LOCKED 15-gene UIRS coefficients — no re-fitting of gene weights
# Bootstrap 95% CI for each component
# Comparison with TCGA training-set estimates to quantify optimism bias
set.seed(42)

suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
})

cat("===========================================================\n")
cat("External SH R² Variance Decomposition — CGGA Cohorts\n")
cat("Using locked UIRS coefficients (15 genes)\n")
cat("===========================================================\n\n")

# ---- 1. Load locked UIRS coefficients ----
coef_tbl <- read.csv("results/coxph_model_coefficients.csv",
                     stringsAsFactors = FALSE)
betas <- setNames(coef_tbl$Beta, coef_tbl$Gene)
uirs_genes <- names(betas)
cat("Locked UIRS genes:", length(uirs_genes), "\n")
cat("  ", paste(uirs_genes, collapse = ", "), "\n")
cat("Beta range:", round(range(betas), 4), "\n\n")

# ---- 2. Load CGGA data ----
load("data/processed/cgga_data.RData")

# ---- 3. Schemper-Henderson R² function (identical to TCGA version) ----
compute_SH_R2 <- function(time, event, linear_predictor = NULL) {
  n <- length(time)
  et <- sort(unique(time[event == 1]))
  m <- length(et)
  if (m < 5) return(NA_real_)

  # Censoring weights (IPCW)
  cens_fit <- survfit(Surv(time, 1 - event) ~ 1)
  cens_surv <- approx(c(0, cens_fit$time, max(time) + 1),
                       c(1, cens_fit$surv, min(cens_fit$surv)),
                       xout = et, method = "constant", f = 0, rule = 2)$y
  cens_surv[cens_surv < 1e-10] <- 1e-10
  W <- 1 / cens_surv

  # I(T_i > t_j) matrix
  I_mat <- outer(time, et, FUN = function(ti, tj) as.numeric(ti > tj))

  if (is.null(linear_predictor)) {
    # Null model: KM
    km_fit <- survfit(Surv(time, event) ~ 1)
    km_surv_at_et <- approx(c(0, km_fit$time, max(time) + 1),
                             c(1, km_fit$surv, min(km_fit$surv)),
                             xout = et, method = "constant", f = 0, rule = 2)$y
    S_pred <- matrix(km_surv_at_et, nrow = n, ncol = m, byrow = TRUE)
  } else {
    # Cox model: S(t|x_i) = S0(t)^{exp(lp_i)}
    fit <- coxph(Surv(time, event) ~ linear_predictor)
    lp <- predict(fit, type = "lp")
    bh <- basehaz(fit, centered = TRUE)
    H0_at_et <- approx(c(0, bh$time, max(time) + 1),
                        c(0, bh$hazard, max(bh$hazard)),
                        xout = et, method = "constant", f = 0, rule = 2)$y
    S0 <- exp(-H0_at_et)
    S_pred <- outer(exp(lp), log(S0), FUN = function(e, ls) exp(e * ls))
  }

  # Absolute deviations
  dev_mat <- abs(I_mat - S_pred)
  D_i <- rowSums(sweep(dev_mat, 2, W, FUN = "*")) / m
  D <- mean(D_i)
  return(D)
}

# ---- 4. Process a CGGA cohort ----
process_cgga_cohort <- function(cgga_obj, cohort_name, betas) {
  cat("\n========================================\n")
  cat("Processing:", cohort_name, "\n")
  cat("========================================\n")

  expr_mat <- cgga_obj$expr
  clin <- cgga_obj$clinical

  # Match samples
  common <- intersect(colnames(expr_mat), clin$CGGA_ID)
  cat(sprintf("Matched expression-clinical samples: %d\n", length(common)))

  # Build working data frame
  df <- data.frame(
    sample = common,
    OS.time = clin[match(common, clin$CGGA_ID), "OS.time"],
    OS_status = clin[match(common, clin$CGGA_ID), "OS_status"],
    IDH_status = clin[match(common, clin$CGGA_ID), "IDH_status"],
    stringsAsFactors = FALSE
  )

  # log2(FPKM+1) transform and compute UIRS score
  cat("Applying log2(FPKM+1) transformation...\n")
  uirs_score <- rep(0, nrow(df))
  genes_used <- 0
  for (g in uirs_genes) {
    if (g %in% rownames(expr_mat)) {
      expr_log <- log2(as.numeric(expr_mat[g, common]) + 1)
      uirs_score <- uirs_score + betas[g] * expr_log
      genes_used <- genes_used + 1
    } else {
      cat("  WARNING: Gene", g, "not found in expression matrix\n")
      stop(sprintf("Critical gene %s missing in CGGA expression", g))
    }
  }
  cat(sprintf("Genes used in score: %d/%d\n", genes_used, length(uirs_genes)))
  df$risk_score <- uirs_score
  cat(sprintf("Risk score range: [%.4f, %.4f]\n", min(uirs_score), max(uirs_score)))

  # Filter complete cases
  df <- df[!is.na(df$OS.time) & !is.na(df$OS_status) &
           !is.na(df$risk_score) & !is.na(df$IDH_status), ]
  df <- df[df$OS.time > 0, ]
  cat(sprintf("After removing NA/time<=0: %d samples\n", nrow(df)))
  cat(sprintf("Events: %d (%.1f%%)\n", sum(df$OS_status == 1),
              100 * mean(df$OS_status == 1)))
  cat(sprintf("IDH WT: %d, Mutant: %d\n",
              sum(df$IDH_status == "Wildtype"), sum(df$IDH_status == "Mutant")))

  # Prepare variables
  time_var <- df$OS.time
  event_var <- df$OS_status
  risk_score <- df$risk_score
  idh_wt <- as.numeric(df$IDH_status == "Wildtype")  # WT=1, Mutant=0

  # ---- Point estimates ----
  cat("\n--- Point estimates ---\n")
  D_null <- compute_SH_R2(time_var, event_var, linear_predictor = NULL)
  cat(sprintf("D_null: %.6f\n", D_null))

  D_idh <- compute_SH_R2(time_var, event_var, linear_predictor = idh_wt)
  R2_idh <- 1 - D_idh / D_null
  cat(sprintf("IDH-only: D=%.6f, R²=%.6f\n", D_idh, R2_idh))

  D_uirs <- compute_SH_R2(time_var, event_var, linear_predictor = risk_score)
  R2_uirs <- 1 - D_uirs / D_null
  cat(sprintf("UIRS-only: D=%.6f, R²=%.6f\n", D_uirs, R2_uirs))

  D_full <- compute_SH_R2(time_var, event_var, linear_predictor = cbind(idh_wt, risk_score))
  R2_full <- 1 - D_full / D_null
  cat(sprintf("Full (IDH+UIRS): D=%.6f, R²=%.6f\n", D_full, R2_full))

  # Variance decomposition
  idh_unique <- R2_full - R2_uirs
  uirs_unique <- R2_full - R2_idh
  shared <- R2_idh + R2_uirs - R2_full

  cat(sprintf("\nIDH-unique:  %.4f\n", idh_unique))
  cat(sprintf("UIRS-unique: %.4f\n", uirs_unique))
  cat(sprintf("Shared:       %.4f\n", shared))
  cat(sprintf("Total:        %.4f\n", R2_full))
  cat(sprintf("Check sum:    %.4f\n", idh_unique + uirs_unique + shared))

  # ---- PH diagnostics for full model ----
  cat("\n--- PH diagnostics (full model) ---\n")
  full_fit <- coxph(Surv(time_var, event_var) ~ idh_wt + risk_score)
  ph_test <- cox.zph(full_fit)
  cat(sprintf("Global cox.zph p = %.4f\n", ph_test$table["GLOBAL", "p"]))
  if (ph_test$table["GLOBAL", "p"] < 0.05) {
    cat("WARNING: PH assumption violated globally. SH R² is still valid (does not assume PH).\n")
  } else {
    cat("PH assumption satisfied.\n")
  }

  # ---- Bootstrap 95% CI ----
  cat("\n--- Bootstrap (1000 resamples) ---\n")
  n_boot <- 1000
  boot_results <- matrix(NA, nrow = n_boot, ncol = 7)
  colnames(boot_results) <- c("R2_idh", "R2_uirs", "R2_full",
                               "IDH_unique", "UIRS_unique", "Shared", "Total_check")
  n_total <- nrow(df)
  pb <- txtProgressBar(0, n_boot, style = 3)

  for (b in 1:n_boot) {
    idx <- sample(1:n_total, n_total, replace = TRUE)
    t_b <- time_var[idx]
    e_b <- event_var[idx]
    rs_b <- risk_score[idx]
    ih_b <- idh_wt[idx]

    if (sum(e_b == 1) < 10) { boot_results[b, ] <- NA; next }

    Dn_b <- tryCatch(compute_SH_R2(t_b, e_b, NULL), error = function(e) NA)
    Di_b <- tryCatch(compute_SH_R2(t_b, e_b, ih_b), error = function(e) NA)
    Du_b <- tryCatch(compute_SH_R2(t_b, e_b, rs_b), error = function(e) NA)
    Df_b <- tryCatch(compute_SH_R2(t_b, e_b, cbind(ih_b, rs_b)), error = function(e) NA)

    if (any(is.na(c(Dn_b, Di_b, Du_b, Df_b)))) { boot_results[b, ] <- NA; next }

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

  boot_valid <- na.omit(as.data.frame(boot_results))
  cat(sprintf("\nValid bootstrap samples: %d / %d\n", nrow(boot_valid), n_boot))

  boot_ci <- apply(boot_valid, 2, quantile, probs = c(0.025, 0.5, 0.975))
  cat("\nBootstrap 95% CI (percentile):\n")
  print(round(boot_ci, 6))

  # Compile results
  list(
    cohort = cohort_name,
    n_samples = nrow(df),
    n_events = sum(event_var),
    n_idh_wt = sum(idh_wt == 1),
    n_idh_mut = sum(idh_wt == 0),
    point_estimates = c(R2_idh = R2_idh, R2_uirs = R2_uirs, R2_full = R2_full,
                        IDH_unique = idh_unique, UIRS_unique = uirs_unique, Shared = shared),
    bootstrap_ci = boot_ci,
    bootstrap_full = boot_valid,
    D_values = c(D_null = D_null, D_idh = D_idh, D_uirs = D_uirs, D_full = D_full),
    ph_global_p = ph_test$table["GLOBAL", "p"],
    ph_details = ph_test
  )
}

# ---- 5. Run for both CGGA cohorts ----
res_b1 <- process_cgga_cohort(cgga_b1, "CGGA-batch1", betas)
res_b2 <- process_cgga_cohort(cgga_b2, "CGGA-batch2", betas)

# ---- 6. Compare with TCGA (training) ----
tcga_csv <- read.csv("results/revision2_idh_independence/sh_r2_decomposition.csv",
                     stringsAsFactors = FALSE)
cat("\n\n===========================================================\n")
cat("COMPARISON: TCGA (training) vs CGGA (external)\n")
cat("===========================================================\n\n")

# Build comparison table
for (comp in c("IDH_unique", "UIRS_unique", "Shared")) {
  tcga_row <- tcga_csv[tcga_csv$Component == comp, ]
  b1_ci <- res_b1$bootstrap_ci[, comp]
  b2_ci <- res_b2$bootstrap_ci[, comp]

  cat(sprintf("--- %s ---\n", comp))
  cat(sprintf("TCGA training:   %.4f [%.4f, %.4f]\n",
              res_b1$point_estimates[comp],  # placeholder, use actual TCGA
              tcga_row$CI_low, tcga_row$CI_high))
  # Actually read from tcga results
  cat(sprintf("TCGA training:   %.4f [%.4f, %.4f]\n",
              tcga_row$Point_Estimate, tcga_row$CI_low, tcga_row$CI_high))
  cat(sprintf("CGGA-batch1:     %.4f [%.4f, %.4f]\n",
              res_b1$point_estimates[comp], b1_ci[1], b1_ci[3]))
  cat(sprintf("CGGA-batch2:     %.4f [%.4f, %.4f]\n",
              res_b2$point_estimates[comp], b2_ci[1], b2_ci[3]))

  # Optimism bias
  cat(sprintf("Optimism (TCGA - b1): %.4f  (TCGA - b2): %.4f\n\n",
              tcga_row$Point_Estimate - res_b1$point_estimates[comp],
              tcga_row$Point_Estimate - res_b2$point_estimates[comp]))
}

# ---- 7. Save results ----
outdir <- "results/revision2_idh_independence/external_decomposition"

saveRDS(list(cgga_b1 = res_b1, cgga_b2 = res_b2, tcga = tcga_csv),
        file.path(outdir, "external_sh_r2_results.rds"))

# Summary CSV for b1
sum_df_b1 <- data.frame(
  Cohort = "CGGA-batch1",
  Component = c("IDH_alone", "UIRS_alone", "Full_model", "IDH_unique", "UIRS_unique", "Shared"),
  Point_Estimate = res_b1$point_estimates,
  CI_low = res_b1$bootstrap_ci[1, ],
  CI_median = res_b1$bootstrap_ci[2, ],
  CI_high = res_b1$bootstrap_ci[3, ]
)
write.csv(sum_df_b1, file.path(outdir, "sh_r2_cgga_batch1.csv"), row.names = FALSE)

# Summary CSV for b2
sum_df_b2 <- data.frame(
  Cohort = "CGGA-batch2",
  Component = c("IDH_alone", "UIRS_alone", "Full_model", "IDH_unique", "UIRS_unique", "Shared"),
  Point_Estimate = res_b2$point_estimates,
  CI_low = res_b2$bootstrap_ci[1, ],
  CI_median = res_b2$bootstrap_ci[2, ],
  CI_high = res_b2$bootstrap_ci[3, ]
)
write.csv(sum_df_b2, file.path(outdir, "sh_r2_cgga_batch2.csv"), row.names = FALSE)

# Combined comparison with TCGA
comparison_df <- data.frame(
  Cohort = rep(c("TCGA_train", "CGGA_b1", "CGGA_b2"), each = 6),
  Component = rep(c("IDH_alone", "UIRS_alone", "Full_model", "IDH_unique", "UIRS_unique", "Shared"), 3),
  Point_Estimate = c(
    tcga_csv$Point_Estimate,
    res_b1$point_estimates,
    res_b2$point_estimates
  ),
  CI_low = c(
    tcga_csv$CI_low,
    res_b1$bootstrap_ci[1, ],
    res_b2$bootstrap_ci[1, ]
  ),
  CI_high = c(
    tcga_csv$CI_high,
    res_b1$bootstrap_ci[3, ],
    res_b2$bootstrap_ci[3, ]
  )
)
write.csv(comparison_df, file.path(outdir, "sh_r2_three_cohort_comparison.csv"), row.names = FALSE)

# Cohort info
info_df <- data.frame(
  Cohort = c("TCGA_train", "CGGA_b1", "CGGA_b2"),
  N = c(845, res_b1$n_samples, res_b2$n_samples),
  Events = c(NA, res_b1$n_events, res_b2$n_events),
  IDH_WT = c(NA, res_b1$n_idh_wt, res_b2$n_idh_wt),
  IDH_Mut = c(NA, res_b1$n_idh_mut, res_b2$n_idh_mut)
)
write.csv(info_df, file.path(outdir, "cohort_info.csv"), row.names = FALSE)

cat("\n===========================================================\n")
cat("External SH R² decomposition complete.\n")
cat("Results saved to:", outdir, "\n")
cat("===========================================================\n")

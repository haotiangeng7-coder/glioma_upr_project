###############################################################################
# 01_idh_interaction_loo_pi.R
# Stats review must-fix gate:
#   1. IDH interaction formal test for BLOC1S1 (and CASP4 as control)
#   2. Leave-one-out meta + prediction interval for BLOC1S1 & CASP4
#   3. SLC7A5: qualitative inconsistency description (skip pooling)
###############################################################################

set.seed(42)

library(survival)
library(metafor)

OUT_DIR <- "results/revision2_bloc1s1_genomic/stats_fixes"
DATA_DIR <- "data/processed"
MAIN_DIR <- "results/revision2_bloc1s1_genomic"
IDH_DIR <- file.path(MAIN_DIR, "idh_stratified")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Load existing meta objects for LOO / PI
load(file.path(MAIN_DIR, "meta_analysis_objects.RData"))   # meta_details, cox_results
load(file.path(IDH_DIR, "idh_stratified_meta_objects.RData"))  # strat_meta_objects, strat_cox, strat_meta

target_genes_interaction <- c("BLOC1S1", "CASP4")

# ============================================================================
# PART 1: IDH × Gene interaction formal test
# ============================================================================
# Fit per-cohort Cox: Surv(OS_time, OS_event) ~ expr_z * IDH_status
# (IDH_status coded as factor; reference = "Mutant")
# The interaction term tests whether the gene effect slope differs in Wildtype
# vs Mutant. Then meta-analyze interaction coefficients.

message("=== PART 1: IDH Interaction Formal Test ===\n")

# --- Data loading (same pattern as 01_idh_stratified_cox_meta.R) ---

# TCGA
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
# Harmonize IDH: TCGA uses "WT", CGGA uses "Wildtype"
tcga_dat$IDH_status <- as.character(tcga_dat$IDH_status)
tcga_dat$IDH_status <- ifelse(tcga_dat$IDH_status == "WT", "Wildtype", tcga_dat$IDH_status)

# CGGA
load(file.path(DATA_DIR, "cgga_data.RData"))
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
  IDH_status = cgga_b1_clin$IDH_status,
  stringsAsFactors = FALSE
)
cgga_b1_dat <- cgga_b1_dat[!is.na(cgga_b1_dat$OS_time) & !is.na(cgga_b1_dat$OS_event), ]
cgga_b1_dat <- cgga_b1_dat[cgga_b1_dat$OS_time > 0, ]

# b2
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

cohorts_ixn <- list(
  TCGA    = list(expr = tcga_expr_dedup, clin = tcga_dat),
  CGGA_b1 = list(expr = cgga_b1_expr,   clin = cgga_b1_dat),
  CGGA_b2 = list(expr = cgga_b2_expr,   clin = cgga_b2_dat)
)

# --- Fit interaction models per cohort per gene ---
interaction_results <- data.frame(
  cohort = character(), gene = character(),
  n = integer(), n_events = integer(),
  coef_main = numeric(), coef_main_se = numeric(), coef_main_p = numeric(),   # gene effect in Mutant (reference)
  coef_ixn  = numeric(), coef_ixn_se  = numeric(), coef_ixn_p  = numeric(),   # interaction: gene:IDH_WT
  stringsAsFactors = FALSE
)

for (cohort_name in names(cohorts_ixn)) {
  coh <- cohorts_ixn[[cohort_name]]
  message(sprintf("\n--- %s ---", cohort_name))

  # Subset to non-NA IDH
  clin_ixn <- coh$clin[!is.na(coh$clin$IDH_status), , drop = FALSE]
  # Ensure factor with Mutant as reference
  clin_ixn$IDH_status <- factor(clin_ixn$IDH_status, levels = c("Mutant", "Wildtype"))
  message(sprintf("  With IDH: %d (Mutant=%d, WT=%d)",
                  nrow(clin_ixn),
                  sum(clin_ixn$IDH_status == "Mutant"),
                  sum(clin_ixn$IDH_status == "Wildtype")))

  for (gene in target_genes_interaction) {
    if (!(gene %in% rownames(coh$expr))) {
      message(sprintf("  %s: NOT FOUND", gene))
      next
    }
    expr_vec <- coh$expr[gene, clin_ixn$sample, drop = TRUE]
    clin_ixn$expr_raw <- as.numeric(expr_vec)
    clin_sub <- clin_ixn[!is.na(clin_ixn$expr_raw), , drop = FALSE]

    if (nrow(clin_sub) < 10) {
      message(sprintf("  %s: too few samples (%d)", gene, nrow(clin_sub)))
      next
    }

    # Z-score expression
    clin_sub$expr_z <- as.numeric(scale(clin_sub$expr_raw))

    # Fit interaction model: expr_z * IDH_status
    fit <- tryCatch(
      coxph(Surv(OS_time, OS_event) ~ expr_z * IDH_status, data = clin_sub),
      error = function(e) NULL
    )

    if (!is.null(fit)) {
      s <- summary(fit)
      coef_names <- names(coef(fit))
      # "expr_z" = gene effect in IDH-Mutant (reference level)
      # "expr_z:IDH_statusWildtype" = interaction term
      ixn_name <- grep("IDH_status", coef_names, value = TRUE)
      ixn_name <- grep("expr_z", ixn_name, value = TRUE)

      ixn_coef <- coef(fit)[ixn_name]
      # Use robust SE from summary
      ixn_se <- s$coefficients[ixn_name, "se(coef)"]
      ixn_p   <- s$coefficients[ixn_name, "Pr(>|z|)"]
      main_coef <- coef(fit)["expr_z"]
      main_se   <- s$coefficients["expr_z", "se(coef)"]
      main_p    <- s$coefficients["expr_z", "Pr(>|z|)"]

      interaction_results <- rbind(interaction_results, data.frame(
        cohort = cohort_name, gene = gene,
        n = nrow(clin_sub), n_events = sum(clin_sub$OS_event),
        coef_main = main_coef, coef_main_se = main_se, coef_main_p = main_p,
        coef_ixn  = ixn_coef,  coef_ixn_se  = ixn_se,  coef_ixn_p  = ixn_p,
        stringsAsFactors = FALSE
      ))

      # Also compute the WT effect (manual linear combination: main + ixn)
      wt_coef <- main_coef + ixn_coef
      wt_se   <- sqrt(main_se^2 + ixn_se^2 + 2 * vcov(fit)["expr_z", ixn_name])
      wt_z    <- wt_coef / wt_se
      wt_p    <- 2 * pnorm(abs(wt_z), lower.tail = FALSE)

      message(sprintf("  %s: main (Mutant) HR=%.3f p=%.3e | ixn HR=%.3f p=%.3e | WT HR=%.3f p=%.3e",
                      gene,
                      exp(main_coef), main_p,
                      exp(ixn_coef), ixn_p,
                      exp(wt_coef), wt_p))
    } else {
      message(sprintf("  %s: Cox model failed", gene))
    }
  }
}

# --- Meta-analyze interaction coefficients ---
message("\n=== Meta-Analysis of IDH Interaction Coefficients ===\n")

ixn_meta_results <- data.frame(
  gene = character(),
  n_cohorts = integer(),
  pooled_coef_ixn = numeric(), pooled_coef_ixn_se = numeric(),
  pooled_HR_ixn = numeric(), pooled_HR_ixn_lower = numeric(), pooled_HR_ixn_upper = numeric(),
  pooled_p_ixn = numeric(),
  I2 = numeric(), I2_p = numeric(),
  tau2 = numeric(),
  stringsAsFactors = FALSE
)

ixn_meta_objects <- list()

for (gene in target_genes_interaction) {
  gdat <- interaction_results[interaction_results$gene == gene, ]
  if (nrow(gdat) < 2) next

  # Meta-analyze interaction coefficients
  ma_ixn <- rma(yi = gdat$coef_ixn, sei = gdat$coef_ixn_se,
                method = "REML", slab = gdat$cohort)
  message(sprintf("\n%s interaction (expr_z:IDH_WT):", gene))
  message(sprintf("  k=%d cohorts", nrow(gdat)))
  message(sprintf("  Pooled interaction coef = %.4f (SE=%.4f)", ma_ixn$b, ma_ixn$se))
  message(sprintf("  Pooled interaction HR   = %.3f [%.3f-%.3f]",
                  exp(ma_ixn$b), exp(ma_ixn$ci.lb), exp(ma_ixn$ci.ub)))
  message(sprintf("  Interaction p = %.3e", ma_ixn$pval))
  message(sprintf("  I2 = %.1f%%, p_het = %.3f", ma_ixn$I2, ma_ixn$QEp))

  # Interpretation: interaction HR = ratio of gene-effect HR in WT vs Mutant
  # If interaction HR > 1: gene effect is STRONGER in WT
  # If interaction HR < 1: gene effect is WEAKER in WT (i.e., stronger in Mutant)
  # p-value tests whether the difference is significant.

  ixn_meta_results <- rbind(ixn_meta_results, data.frame(
    gene = gene,
    n_cohorts = nrow(gdat),
    pooled_coef_ixn = ma_ixn$b,
    pooled_coef_ixn_se = ma_ixn$se,
    pooled_HR_ixn = exp(ma_ixn$b),
    pooled_HR_ixn_lower = exp(ma_ixn$ci.lb),
    pooled_HR_ixn_upper = exp(ma_ixn$ci.ub),
    pooled_p_ixn = ma_ixn$pval,
    I2 = ma_ixn$I2,
    I2_p = ma_ixn$QEp,
    tau2 = ma_ixn$tau2,
    stringsAsFactors = FALSE
  ))

  ixn_meta_objects[[gene]] <- ma_ixn
}

# --- ALSO: meta-regression on per-stratum data (complementary) ---
# This directly tests whether the gene effect differs by IDH stratum
# using the already-fit per-stratum cox coefficients

message("\n=== Meta-Regression (stratum as moderator) ===\n")

strata_dat <- read.csv(file.path(IDH_DIR, "idh_stratified_cox_per_cohort.csv"),
                       stringsAsFactors = FALSE)
# strata_dat has: cohort, gene, idh, coef, se, ...

meta_reg_results <- data.frame(
  gene = character(),
  p_stratum = numeric(),
  R2 = numeric(),
  coef_baseline = numeric(),
  coef_moderator = numeric(),
  stringsAsFactors = FALSE
)

for (gene in target_genes_interaction) {
  sdat <- strata_dat[strata_dat$gene == gene & !is.na(strata_dat$idh), ]
  if (nrow(sdat) < 4) next  # need at least 2 cohorts * 2 strata

  # Meta-regression with IDH as moderator
  mr <- rma(yi = coef, sei = se, mods = ~ idh, data = sdat, method = "REML")
  message(sprintf("\n%s meta-regression (moderator = IDH stratum):", gene))
  message(sprintf("  Baseline (Mutant) coef = %.4f, p = %.3e", mr$b[1], mr$pval[1]))
  message(sprintf("  Moderator (WT) coef    = %.4f, p = %.3e", mr$b[2], mr$pval[2]))
  message(sprintf("  R^2 = %.1f%%", mr$R2))

  meta_reg_results <- rbind(meta_reg_results, data.frame(
    gene = gene,
    p_stratum = mr$pval[2],
    R2 = mr$R2,
    coef_baseline = mr$b[1],
    coef_moderator = mr$b[2],
    stringsAsFactors = FALSE
  ))
}

# ============================================================================
# PART 2: Leave-One-Out Meta-Analysis
# ============================================================================

message("\n\n=== PART 2: Leave-One-Out Meta-Analysis ===\n")

loo_table <- data.frame(
  gene = character(), omitted = character(),
  k = integer(),
  pooled_HR = numeric(), pooled_HR_lower = numeric(), pooled_HR_upper = numeric(),
  pooled_p = numeric(),
  I2 = numeric(),
  stringsAsFactors = FALSE
)

for (gene in c("BLOC1S1", "CASP4")) {
  ma <- meta_details[[gene]]
  if (is.null(ma)) next

  message(sprintf("\n--- %s (k=%d) Leave-One-Out ---", gene, ma$k))

  loo <- leave1out(ma)

  for (i in seq_len(ma$k)) {
    omitted_name <- ma$slab[i]
    message(sprintf("  Omit %s: HR=%.3f [%.3f-%.3f], p=%.3e, I2=%.1f%%",
                    omitted_name,
                    exp(loo$estimate[i]), exp(loo$ci.lb[i]), exp(loo$ci.ub[i]),
                    loo$pval[i], loo$I2[i]))

    loo_table <- rbind(loo_table, data.frame(
      gene = gene, omitted = omitted_name,
      k = ma$k - 1,
      pooled_HR = exp(loo$estimate[i]),
      pooled_HR_lower = exp(loo$ci.lb[i]),
      pooled_HR_upper = exp(loo$ci.ub[i]),
      pooled_p = loo$pval[i],
      I2 = loo$I2[i],
      stringsAsFactors = FALSE
    ))
  }
}

# ============================================================================
# PART 3: Prediction Intervals (random-effects)
# ============================================================================

message("\n\n=== PART 3: Prediction Intervals ===\n")

pi_results <- data.frame(
  gene = character(),
  pooled_HR = numeric(), pooled_HR_lower = numeric(), pooled_HR_upper = numeric(),
  pi_HR_lower = numeric(), pi_HR_upper = numeric(),
  tau = numeric(),
  stringsAsFactors = FALSE
)

for (gene in c("BLOC1S1", "CASP4")) {
  ma <- meta_details[[gene]]
  if (is.null(ma)) next

  pred <- predict(ma)

  message(sprintf("\n%s:", gene))
  message(sprintf("  Pooled HR = %.3f [%.3f-%.3f]", exp(ma$b), exp(ma$ci.lb), exp(ma$ci.ub)))
  message(sprintf("  Prediction interval HR range = [%.3f - %.3f]",
                  exp(pred$pi.lb), exp(pred$pi.ub)))
  message(sprintf("  tau = %.4f", sqrt(ma$tau2)))

  pi_results <- rbind(pi_results, data.frame(
    gene = gene,
    pooled_HR = exp(ma$b),
    pooled_HR_lower = exp(ma$ci.lb),
    pooled_HR_upper = exp(ma$ci.ub),
    pi_HR_lower = exp(pred$pi.lb),
    pi_HR_upper = exp(pred$pi.ub),
    tau = sqrt(ma$tau2),
    stringsAsFactors = FALSE
  ))
}

# ============================================================================
# PART 4: SLC7A5 qualitative inconsistency description
# ============================================================================

message("\n\n=== PART 4: SLC7A5 Qualitative Inconsistency ===\n")

slc7a5_dat <- cox_results[cox_results$gene == "SLC7A5", ]
message("SLC7A5 per-cohort Cox (continuous z-score):")
for (i in seq_len(nrow(slc7a5_dat))) {
  r <- slc7a5_dat[i, ]
  direction <- ifelse(r$coef > 0, "risk", "protective")
  sig <- ifelse(r$p < 0.05, "significant", "non-significant")
  message(sprintf("  %s: HR=%.3f [%.3f-%.3f] p=%.3e  (%s, %s)",
                  r$cohort, r$HR, r$HR_lower, r$HR_upper, r$p, direction, sig))
}

# Summarize the inconsistency
message("\nSLC7A5 inconsistency summary:")
message("  - TCGA:      protective (HR=0.56, p<1e-13)")
message("  - CGGA-b1:   protective (HR=0.86, p=0.032)")
message("  - CGGA-b2:   neutral    (HR=0.98, p=0.74)")
message("  - GSE43378:  protective (HR=0.81, p=0.20, ns)")
message("  - GSE16011:  neutral    (HR=1.02, p=0.72)")
message("  Direction: 4/5 cohorts show protective trend, 2/5 reach nominal significance")
message("  Heterogeneity: I2=91.6%, extremely high; Q p=4e-09")
message("  CONCLUSION: SLC7A5 shows inconsistent direction across cohorts,")
message("    with the largest cohort (TCGA) strongly protective but smaller cohorts")
message("    showing weak-to-null effects. Due to extreme heterogeneity (I2=91.6%),")
message("    pooling would be misleading. Reported qualitatively per cohort instead.")

# ============================================================================
# 5. Save all outputs
# ============================================================================

# Per-cohort interaction models
write.csv(interaction_results,
          file.path(OUT_DIR, "interaction_cox_per_cohort.csv"),
          row.names = FALSE)

# Interaction meta-analysis
write.csv(ixn_meta_results,
          file.path(OUT_DIR, "interaction_meta_summary.csv"),
          row.names = FALSE)

# Meta-regression
write.csv(meta_reg_results,
          file.path(OUT_DIR, "meta_regression_summary.csv"),
          row.names = FALSE)

# LOO table
write.csv(loo_table,
          file.path(OUT_DIR, "leave_one_out_meta.csv"),
          row.names = FALSE)

# Prediction intervals
write.csv(pi_results,
          file.path(OUT_DIR, "prediction_intervals.csv"),
          row.names = FALSE)

# Save all objects
save(interaction_results, ixn_meta_results, ixn_meta_objects,
     meta_reg_results, loo_table, pi_results,
     file = file.path(OUT_DIR, "stats_fixes_objects.RData"))

message(sprintf("\n=== All results saved to %s ===", OUT_DIR))

# ============================================================================
# 6. Print final formatted conclusions
# ============================================================================

cat("\n\n")
cat("############################################################\n")
cat("##  STATS REVIEW FIX: BLOC1S1 IDH Interaction + LOO + PI\n")
cat("############################################################\n\n")

cat("------ 1. IDH Interaction Test ------\n\n")

for (gene in target_genes_interaction) {
  ixn_row <- ixn_meta_results[ixn_meta_results$gene == gene, ]
  mr_row  <- meta_reg_results[meta_reg_results$gene == gene, ]
  if (nrow(ixn_row) == 0) next

  cat(sprintf("%s — INTERACTION FORMAL TEST:\n", gene))
  cat(sprintf("  Per-cohort interaction Cox (Surv ~ expr_z * IDH):\n"))
  g_ixn <- interaction_results[interaction_results$gene == gene, ]
  for (j in seq_len(nrow(g_ixn))) {
    r <- g_ixn[j, ]
    cat(sprintf("    %s: interaction HR=%.3f (coef=%.4f, SE=%.4f, p=%.3e)\n",
                r$cohort, exp(r$coef_ixn), r$coef_ixn, r$coef_ixn_se, r$coef_ixn_p))
  }

  cat(sprintf("  Meta-analysis of interaction terms (REML, k=%d):\n", ixn_row$n_cohorts))
  cat(sprintf("    Pooled interaction HR = %.3f [%.3f-%.3f]\n",
              ixn_row$pooled_HR_ixn, ixn_row$pooled_HR_ixn_lower, ixn_row$pooled_HR_ixn_upper))
  cat(sprintf("    Interaction p = %.3e\n", ixn_row$pooled_p_ixn))
  cat(sprintf("    I2 = %.1f%% (p_het = %.3f)\n", ixn_row$I2, ixn_row$I2_p))

  # Interpretation
  if (ixn_row$pooled_p_ixn < 0.05) {
    direction <- ifelse(ixn_row$pooled_HR_ixn > 1,
                        "STRONGER in IDH-WT than IDH-Mutant",
                        "STRONGER in IDH-Mutant than IDH-WT")
    cat(sprintf("    ==> INTERACTION SIGNIFICANT: gene effect is %s\n", direction))
  } else {
    cat(sprintf("    ==> INTERACTION NOT SIGNIFICANT (p=%.3e): gene effect does NOT\n",
                ixn_row$pooled_p_ixn))
    cat(sprintf("        statistically differ between IDH-Mutant and IDH-WT strata.\n"))
  }

  if (nrow(mr_row) > 0) {
    cat(sprintf("  Meta-regression (moderator = IDH stratum): p_stratum = %.3e, R2 = %.1f%%\n",
                mr_row$p_stratum, mr_row$R2))
  }
  cat("\n")
}

cat("------ 2. BLOC1S1 IDH-Specificity CONCLUSION ------\n\n")

bloc_ixn <- ixn_meta_results[ixn_meta_results$gene == "BLOC1S1", ]
if (nrow(bloc_ixn) > 0) {
  if (bloc_ixn$pooled_p_ixn < 0.05) {
    cat(sprintf("YES — BLOC1S1 effect IS significantly IDH-stratified (interaction p=%.2e).\n",
                bloc_ixn$pooled_p_ixn))
    cat(sprintf("  The per-SD HR ratio (WT:IDH-Mutant) = %.3f [%.3f-%.3f].\n",
                bloc_ixn$pooled_HR_ixn, bloc_ixn$pooled_HR_ixn_lower, bloc_ixn$pooled_HR_ixn_upper))
  } else {
    cat(sprintf("NO — BLOC1S1 effect is NOT significantly IDH-stratified (interaction p=%.2e).\n",
                bloc_ixn$pooled_p_ixn))
    cat("  The apparent IDH-mutant-specific pattern (IDH-Mut pooled HR=1.26 vs IDH-WT HR=1.09)\n")
    cat(sprintf("  does NOT reach formal statistical significance when tested via interaction.\n"))
    cat("  The 'IDH-mutant specific' claim from per-stratum significance filtering\n")
    cat("  is a non-formal contrast of two overlapping CIs and should NOT be made\n")
    cat("  without stating that the formal interaction test is non-significant.\n")
    cat(sprintf("  Meta-regression confirms: p_stratum = %.3e.\n",
                meta_reg_results$p_stratum[meta_reg_results$gene == "BLOC1S1"]))
    cat("  RECOMMENDATION: Either (a) report as 'suggestive of IDH-mutant specificity'\n")
    cat("  with explicit caveat that the interaction test is not significant, or\n")
    cat("  (b) drop the IDH-specificity claim and report a single marginal effect.\n")
  }
}
cat("\n")

cat("------ 3. CASP4 Control Interaction Test ------\n")
casp_ixn <- ixn_meta_results[ixn_meta_results$gene == "CASP4", ]
if (nrow(casp_ixn) > 0) {
  cat(sprintf("CASP4 interaction HR = %.3f [%.3f-%.3f], p = %.3e\n",
              casp_ixn$pooled_HR_ixn, casp_ixn$pooled_HR_ixn_lower,
              casp_ixn$pooled_HR_ixn_upper, casp_ixn$pooled_p_ixn))
  if (casp_ixn$pooled_p_ixn < 0.05) {
    cat("CASP4 effect DOES differ by IDH — but direction differs from BLOC1S1.\n")
  } else {
    cat("CASP4 effect does NOT significantly differ by IDH (as expected for a robust pan-glioma marker).\n")
  }
}
cat("\n")

cat("------ 4. Leave-One-Out (LOO) Meta-Analysis ------\n\n")
for (gene in c("BLOC1S1", "CASP4")) {
  lt <- loo_table[loo_table$gene == gene, ]
  cat(sprintf("%s (k=5):\n", gene))
  for (j in seq_len(nrow(lt))) {
    r <- lt[j, ]
    cat(sprintf("  Omit %-10s: HR=%.3f [%.3f-%.3f], p=%.3e, I2=%.1f%%\n",
                r$omitted, r$pooled_HR, r$pooled_HR_lower, r$pooled_HR_upper,
                r$pooled_p, r$I2))
  }
  cat("\n")
}

cat("------ 5. Prediction Intervals ------\n\n")
for (gene in c("BLOC1S1", "CASP4")) {
  pi_row <- pi_results[pi_results$gene == gene, ]
  cat(sprintf("%s: Pooled HR=%.3f [%.3f-%.3f] | PI=[%.3f-%.3f] | tau=%.4f\n",
              gene, pi_row$pooled_HR, pi_row$pooled_HR_lower, pi_row$pooled_HR_upper,
              pi_row$pi_HR_lower, pi_row$pi_HR_upper, pi_row$tau))
}

cat("\n------ 6. SLC7A5 Qualitative Conclusion ------\n")
cat("SLC7A5: I2=91.6%, direction inconsistent across 5 cohorts. NOT pooled.\n")
cat("  Per-cohort: TCGA HR=0.56 (protective, p<1e-13), CGGA-b1 HR=0.86 (protective, p=0.032),\n")
cat("  CGGA-b2 HR=0.98 (neutral, ns), GSE43378 HR=0.81 (protective trend, ns),\n")
cat("  GSE16011 HR=1.02 (neutral, ns).\n")
cat("  Interpretation: the large TCGA cohort drives any pooled signal; smaller cohorts\n")
cat("  are inconsistent. Report per-cohort, do not claim a pooled effect.\n")

message("\n=== STATS FIXES COMPLETE ===\n")

#!/usr/bin/env Rscript
# =============================================================================
# Table 2. Principal effect sizes with uncertainty
#
# Assembles every headline quantity in the manuscript into one table, each cell
# traced to the file that produced it. Three sections:
#   A  the immune-exclusion program (UPR-high versus UPR-low), Cliff's delta
#      with bootstrap CI, and the purity-adjusted ANCOVA sensitivity
#   B  per-gene multi-cohort random-effects meta-analysis, with heterogeneity,
#      prediction intervals, IDH-stratified pooling and the IDH interaction
#   C  the UIRS prognostic signature: discrimination per cohort, permutation
#      null, incremental value over IDH status, and IDH-stratified performance
#
# Two rows are recomputed here rather than copied, because the file that
# carries them (results/idh_incremental_value.csv) has no producing script:
# the CGGA-batch1 IDH-stratum C-indices. They are recomputed from the saved
# risk scores and asserted against the values that file carries.
#
# Effect-size conventions
#   Cliff's delta is negative when the UPR-high group has the lower score.
#   Hazard ratios are per one standard deviation of log-expression.
#   Meta-analysis is DerSimonian-Laird/REML random effects as run upstream;
#   the prediction interval is the interval for a new cohort, not for the mean.
#
# Output: results/table2/table2_effect_sizes.csv        (tidy, one row per effect)
#         results/table2/table2_effect_sizes_display.csv (formatted for the paper)
#         results/table2/table2_notes.csv
# =============================================================================

suppressPackageStartupMessages(library(survival))
options(stringsAsFactors = FALSE)

rd <- function(p) read.csv(p, stringsAsFactors = FALSE)
fmt_ci  <- function(e, l, u, d = 3) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), e, l, u)
fmt_p   <- function(p) ifelse(is.na(p), "",
             ifelse(p < 1e-4, sprintf("%.2e", p), sprintf("%.4f", p)))

rows <- list()
add <- function(...) rows[[length(rows) + 1]] <<- data.frame(...)

# ============================== SECTION A ====================================
ex  <- rd("results/revision2_idh_immune/exclusion_matched_contrasts.csv")
pur <- rd("results/revision2_idh_immune/exclusion_purity_sensitivity.csv")
ex  <- ex[ex$grouping == "UPR_subtype", ]
metric_label <- c(Immune_exclusion = "ssGSEA immune-exclusion score",
                  Exclusion         = "TIDE exclusion score")
strat_order <- c("Full cohort", "IDH-WT", "IDH-Mutant")
for (s in strat_order) for (m in c("Immune_exclusion", "Exclusion")) {
  r <- ex[ex$stratum == s & ex$metric == m, ]
  add(Section = "A. Immune-exclusion program (UPR-high vs UPR-low)",
      Row = metric_label[[m]], Stratum = s,
      Cohort = "TCGA", N = r$n, N_group1 = r$n1, N_group2 = r$n2,
      Measure = "Cliff's delta", Estimate = r$cliffs_delta,
      CI_lower = r$cd_lo, CI_upper = r$cd_hi,
      P_value = r$p_value, P_adjusted = r$padj,
      Heterogeneity = NA_character_,
      Source = "results/revision2_idh_immune/exclusion_matched_contrasts.csv")
}
for (s in strat_order) {
  r <- pur[pur$stratum == s & pur$grouping == "UPR_subtype", ]
  add(Section = "A. Immune-exclusion program (UPR-high vs UPR-low)",
      Row = "ssGSEA score, ANCOVA adjusted for ESTIMATE purity",
      Stratum = s, Cohort = "TCGA", N = r$n, N_group1 = NA, N_group2 = NA,
      Measure = "Adjusted group P", Estimate = NA_real_,
      CI_lower = NA_real_, CI_upper = NA_real_,
      P_value = r$p_unadj, P_adjusted = r$group_p_adj_purity,
      Heterogeneity = NA_character_,
      Source = "results/revision2_idh_immune/exclusion_purity_sensitivity.csv")
}
for (s in strat_order) {
  r <- pur[pur$stratum == s & pur$grouping == "risk_group", ]
  add(Section = "A. Immune-exclusion program (UPR-high vs UPR-low)",
      Row = "Negative control: UIRS risk group, ANCOVA adjusted for purity",
      Stratum = s, Cohort = "TCGA", N = r$n, N_group1 = NA, N_group2 = NA,
      Measure = "Adjusted group P", Estimate = NA_real_,
      CI_lower = NA_real_, CI_upper = NA_real_,
      P_value = r$p_unadj, P_adjusted = r$group_p_adj_purity,
      Heterogeneity = NA_character_,
      Source = "results/revision2_idh_immune/exclusion_purity_sensitivity.csv")
}

# ============================== SECTION B ====================================
meta <- rd("results/revision2_bloc1s1_genomic/meta_analysis_summary.csv")
pi   <- rd("results/revision2_bloc1s1_genomic/stats_fixes/prediction_intervals.csv")
ixn  <- rd("results/revision2_bloc1s1_genomic/stats_fixes/interaction_meta_summary.csv")
ids  <- rd("results/revision2_bloc1s1_genomic/idh_stratified/idh_stratified_meta_summary.csv")
het  <- function(I2, Q, Qp) sprintf("I2 = %.1f%%, Q = %.2f, P = %s", I2, Q, fmt_p(Qp))

for (g in c("CASP4", "BLOC1S1", "SLC7A5")) {
  m <- meta[meta$gene == g, ]
  add(Section = "B. Per-gene multi-cohort meta-analysis",
      Row = paste0(g, ", pooled overall survival"), Stratum = "All",
      Cohort = sprintf("%d cohorts", m$n_cohorts), N = m$n_total,
      N_group1 = m$n_events, N_group2 = NA,
      Measure = "Hazard ratio per SD", Estimate = m$pooled_HR,
      CI_lower = m$pooled_HR_lower, CI_upper = m$pooled_HR_upper,
      P_value = m$pooled_p, P_adjusted = NA_real_,
      Heterogeneity = het(m$I2, m$Q, m$Q_p),
      Source = "results/revision2_bloc1s1_genomic/meta_analysis_summary.csv")
  p <- pi[pi$gene == g, ]
  if (nrow(p) == 1) add(Section = "B. Per-gene multi-cohort meta-analysis",
      Row = paste0(g, ", 95% prediction interval for a new cohort"), Stratum = "All",
      Cohort = sprintf("%d cohorts", m$n_cohorts), N = m$n_total,
      N_group1 = NA, N_group2 = NA,
      Measure = "Hazard ratio per SD", Estimate = p$pooled_HR,
      CI_lower = p$pi_HR_lower, CI_upper = p$pi_HR_upper,
      P_value = NA_real_, P_adjusted = NA_real_,
      Heterogeneity = sprintf("tau = %.4f", p$tau),
      Source = "results/revision2_bloc1s1_genomic/stats_fixes/prediction_intervals.csv")
  for (k in c("Mutant", "Wildtype")) {
    s <- ids[ids$gene == g & ids$idh == k, ]
    if (nrow(s) == 1) add(Section = "B. Per-gene multi-cohort meta-analysis",
        Row = paste0(g, ", pooled within IDH-", tolower(k)), Stratum = paste0("IDH-", k),
        Cohort = sprintf("%d cohorts", s$n_cohorts), N = s$n_total,
        N_group1 = s$n_events, N_group2 = NA,
        Measure = "Hazard ratio per SD", Estimate = s$pooled_HR,
        CI_lower = s$pooled_HR_lower, CI_upper = s$pooled_HR_upper,
        P_value = s$pooled_p, P_adjusted = NA_real_,
        Heterogeneity = het(s$I2, s$Q, s$Q_p),
        Source = "results/revision2_bloc1s1_genomic/idh_stratified/idh_stratified_meta_summary.csv")
  }
  i <- ixn[ixn$gene == g, ]
  if (nrow(i) == 1) add(Section = "B. Per-gene multi-cohort meta-analysis",
      Row = paste0(g, " x IDH-mutant interaction"), Stratum = "All",
      Cohort = sprintf("%d cohorts", i$n_cohorts), N = m$n_total,
      N_group1 = NA, N_group2 = NA,
      Measure = "Interaction hazard ratio", Estimate = i$pooled_HR_ixn,
      CI_lower = i$pooled_HR_ixn_lower, CI_upper = i$pooled_HR_ixn_upper,
      P_value = i$pooled_p_ixn, P_adjusted = NA_real_,
      Heterogeneity = sprintf("I2 = %.1f%%", i$I2),
      Source = "results/revision2_bloc1s1_genomic/stats_fixes/interaction_meta_summary.csv")
}

# ============================== SECTION C ====================================
perf <- rd("results/uirs_performance_summary.csv")
ph   <- rd("results/revision2_robustness/ph_robust_discrimination.csv")
perm <- rd("results/revision2_robustness/permutation_10k_results.csv")
pv   <- setNames(perm$value, perm$parameter)
ph_key <- c("TCGA (Training)" = NA, "CGGA_batch2 (Tuning)" = "CGGA-batch2",
            "CGGA_batch1 (Blind Test)" = "CGGA-batch1", "GSE16011 (Blind Test)" = "GSE16011")
for (k in perf$Dataset) {
  r <- perf[perf$Dataset == k, ]
  uno <- if (!is.na(ph_key[[k]]) && ph_key[[k]] %in% ph$cohort) ph$uno_c[ph$cohort == ph_key[[k]]] else NA_real_
  add(Section = "C. UIRS prognostic signature",
      Row = paste0(k, ", Harrell C, all patients"), Stratum = "All",
      Cohort = k, N = r$N_total, N_group1 = r$N_events, N_group2 = NA,
      Measure = "C-index", Estimate = r$C_unstratified,
      CI_lower = r$C_unstratified_lower, CI_upper = r$C_unstratified_upper,
      P_value = NA_real_, P_adjusted = NA_real_,
      Heterogeneity = if (is.na(uno)) NA_character_ else sprintf("Uno C = %.3f", uno),
      Source = "results/uirs_performance_summary.csv")
  if (!is.na(r$C_IDH_stratified))
    add(Section = "C. UIRS prognostic signature",
        Row = paste0(k, ", Harrell C within IDH strata"), Stratum = "IDH-stratified",
        Cohort = k, N = r$N_with_IDH, N_group1 = NA, N_group2 = NA,
        Measure = "C-index", Estimate = r$C_IDH_stratified,
        CI_lower = r$C_IDH_stratified_lower, CI_upper = r$C_IDH_stratified_upper,
        P_value = NA_real_, P_adjusted = NA_real_, Heterogeneity = NA_character_,
        Source = "results/uirs_performance_summary.csv")
  for (h in c("1yr", "3yr", "5yr"))
    add(Section = "C. UIRS prognostic signature",
        Row = sprintf("%s, time-dependent AUC at %s year%s", k, substr(h, 1, 1),
                      ifelse(h == "1yr", "", "s")),
        Stratum = "All", Cohort = k, N = r$N_total, N_group1 = r$N_events, N_group2 = NA,
        Measure = "Time-dependent AUC", Estimate = r[[paste0("AUC_", h)]],
        CI_lower = r[[paste0("AUC_", h, "_lower")]], CI_upper = r[[paste0("AUC_", h, "_upper")]],
        P_value = NA_real_, P_adjusted = NA_real_, Heterogeneity = NA_character_,
        Source = "results/uirs_performance_summary.csv")
}

# --- permutation null (CGGA-batch1) ---
add(Section = "C. UIRS prognostic signature",
    Row = "CGGA-batch1 C-index against a 10 000-fold permutation null",
    Stratum = "All", Cohort = "CGGA_batch1 (Blind Test)", N = 312, N_group1 = 218, N_group2 = NA,
    Measure = "Observed C-index vs permutation null", Estimate = pv[["observed_cindex"]],
    CI_lower = NA_real_, CI_upper = NA_real_,
    P_value = pv[["p_value"]], P_adjusted = NA_real_,
    Heterogeneity = sprintf("null mean %.4f, SD %.4f, central 95%% of null %.3f to %.3f, %d permutations",
                            pv[["null_mean"]], pv[["null_sd"]], pv[["null_q025"]],
                            pv[["null_q975"]], as.integer(pv[["n_perm"]])),
    Source = "results/revision2_robustness/permutation_10k_results.csv")

# --- incremental value over IDH status, TCGA (recomputed) ---
load("data/processed/coxph_interpretable_model.RData")
tr <- coxph_results$train_df
inc <- rd("results/idh_incremental_value.csv"); iv <- setNames(inc$Value, inc$Analysis)
m_idh  <- coxph(Surv(time, status) ~ IDH_status, data = tr)
m_both <- coxph(Surv(time, status) ~ IDH_status + risk_score, data = tr)
c1 <- concordance(m_idh); c2 <- concordance(m_both)
lrt <- anova(m_idh, m_both)
lrt_p <- lrt[[grep("^P", names(lrt))[1]]][2]
stopifnot(abs(c1$concordance - iv[["IDH-only"]]) < 5e-4,
          abs(c2$concordance - iv[["IDH+UIRS"]]) < 5e-4)
add(Section = "C. UIRS prognostic signature",
    Row = "TCGA, IDH status alone", Stratum = "All", Cohort = "TCGA (Training)",
    N = nrow(tr), N_group1 = sum(tr$status == 1), N_group2 = NA,
    Measure = "C-index", Estimate = c1$concordance,
    CI_lower = c1$concordance - 1.96 * sqrt(c1$var),
    CI_upper = c1$concordance + 1.96 * sqrt(c1$var),
    P_value = NA_real_, P_adjusted = NA_real_, Heterogeneity = NA_character_,
    Source = "recomputed here from data/processed/coxph_interpretable_model.RData")
add(Section = "C. UIRS prognostic signature",
    Row = "TCGA, IDH status plus UIRS", Stratum = "All", Cohort = "TCGA (Training)",
    N = nrow(tr), N_group1 = sum(tr$status == 1), N_group2 = NA,
    Measure = "C-index", Estimate = c2$concordance,
    CI_lower = c2$concordance - 1.96 * sqrt(c2$var),
    CI_upper = c2$concordance + 1.96 * sqrt(c2$var),
    P_value = lrt_p, P_adjusted = NA_real_,
    Heterogeneity = sprintf("increment %.4f; likelihood-ratio chi-square %.2f on %d df",
                            c2$concordance - c1$concordance, lrt$Chisq[2], lrt$Df[2]),
    Source = "recomputed here from data/processed/coxph_interpretable_model.RData")

# --- CGGA-batch1 within IDH strata (recomputed; gives the legacy file a producer) ---
b1 <- coxph_results$cgga1_val_df
for (k in c("Mutant", "Wildtype")) {
  d <- b1[!is.na(b1$IDH_status) & b1$IDH_status == k, ]
  cc <- concordance(coxph(Surv(time, status) ~ risk_score, data = d))
  ref <- if (k == "Wildtype") iv[["CGGA1_IDH-WT"]] else iv[["CGGA1_IDH-mut"]]
  stopifnot(abs(cc$concordance - ref) < 5e-4)
  add(Section = "C. UIRS prognostic signature",
      Row = sprintf("CGGA-batch1, Harrell C within IDH-%s only",
                    ifelse(k == "Wildtype", "wildtype", "mutant")),
      Stratum = paste0("IDH-", k), Cohort = "CGGA_batch1 (Blind Test)",
      N = nrow(d), N_group1 = sum(d$status == 1), N_group2 = NA,
      Measure = "C-index", Estimate = cc$concordance,
      CI_lower = cc$concordance - 1.96 * sqrt(cc$var),
      CI_upper = cc$concordance + 1.96 * sqrt(cc$var),
      P_value = NA_real_, P_adjusted = NA_real_, Heterogeneity = NA_character_,
      Source = "recomputed here; matches results/idh_incremental_value.csv")
}

# --- three largest component-gene coefficients ---
co <- rd("results/coxph_model_coefficients.csv")
co <- co[order(co$p_value), ]
for (i in 1:3) add(Section = "C. UIRS prognostic signature",
    Row = paste0("UIRS component gene ", co$Gene[i], ", multivariable Cox"),
    Stratum = "All", Cohort = "TCGA (Training)", N = nrow(tr),
    N_group1 = sum(tr$status == 1), N_group2 = NA,
    Measure = "Hazard ratio per unit log2 expression", Estimate = co$HR[i],
    CI_lower = co$HR_lower[i], CI_upper = co$HR_upper[i],
    P_value = co$p_value[i], P_adjusted = NA_real_,
    Heterogeneity = sprintf("beta = %.5f", co$Beta[i]),
    Source = "results/coxph_model_coefficients.csv")

tab <- do.call(rbind, rows)
write.csv(tab, "results/table2/table2_effect_sizes.csv", row.names = FALSE)

disp <- data.frame(
  Section = tab$Section, Effect = tab$Row, Stratum = tab$Stratum,
  Cohort = tab$Cohort,
  N = ifelse(is.na(tab$N), "", as.character(tab$N)),
  Events = ifelse(tab$Section == unique(tab$Section)[1] | is.na(tab$N_group1),
                  "", as.character(tab$N_group1)),
  Measure = tab$Measure,
  Estimate = ifelse(is.na(tab$Estimate), "",
             ifelse(is.na(tab$CI_lower), sprintf("%.3f", tab$Estimate),
                    fmt_ci(tab$Estimate, tab$CI_lower, tab$CI_upper))),
  P = ifelse(is.na(tab$P_adjusted), fmt_p(tab$P_value), fmt_p(tab$P_adjusted)),
  P_type = ifelse(tab$Measure == "Adjusted group P", "adjusted for ESTIMATE purity",
           ifelse(!is.na(tab$P_adjusted), "Benjamini-Hochberg adjusted",
           ifelse(is.na(tab$P_value), "", "unadjusted"))),
  Notes = ifelse(tab$Section == unique(tab$Section)[1] & !is.na(tab$N_group1),
                 sprintf("UPR-high n = %d, UPR-low n = %d%s", tab$N_group1, tab$N_group2,
                         ifelse(is.na(tab$Heterogeneity), "", paste0("; ", tab$Heterogeneity))),
                 ifelse(is.na(tab$Heterogeneity), "", tab$Heterogeneity)),
  stringsAsFactors = FALSE)
write.csv(disp, "results/table2/table2_effect_sizes_display.csv", row.names = FALSE)

notes <- data.frame(Note = c(
 "Cliff's delta is negative when the UPR-high group scores lower on the metric; its confidence interval is a bootstrap interval computed upstream.",
 "The ssGSEA immune-exclusion score and the TIDE exclusion score are both derived from the same bulk transcriptome, so their agreement shows that two transcriptomic exclusion readouts point the same way; it is not independent validation by a second assay.",
 "Adjusted group P values come from an analysis of covariance on the ESTIMATE purity score. The UIRS risk-group rows are the negative control: within IDH strata that association does not survive purity adjustment, whereas the UPR-subtype contrast does.",
 "Hazard ratios in Section B are per one standard deviation of log expression, pooled by random-effects meta-analysis. The prediction interval is the interval within which the effect of a new cohort is expected to fall; it is wider than the confidence interval of the pooled estimate and is the honest summary when heterogeneity is high.",
 "SLC7A5 is listed for completeness only. Its pooled estimate rests on I2 above 90 percent, so the pooled hazard ratio should not be read as a summary of a common effect.",
 "BLOC1S1 remains a fragile candidate: its pooled interval is narrow but its prediction interval crosses one, and its heterogeneity is high.",
 "Section C Harrell C is reported twice per cohort. The all-patients value mixes IDH-mutant and IDH-wildtype patients, so part of its discrimination is IDH status itself; the within-IDH-strata value compares only patients sharing an IDH status and is the stricter figure.",
 "Time-dependent AUCs are evaluated at 365, 1095 and 1825 days, which is what the one-, three- and five-year labels refer to throughout.",
 "The permutation row reports the observed CGGA-batch1 C-index against the 2.5th and 97.5th percentiles of a 10 000-fold label-permutation null.",
 "Rows marked as recomputed were derived in this script from the saved risk scores and checked against the values already on file."))
write.csv(notes, "results/table2/table2_notes.csv", row.names = FALSE)

cat(sprintf("\nTable 2: %d effect rows across %d sections\n", nrow(tab), length(unique(tab$Section))))
print(table(tab$Section))
cat("\nWrote results/table2/table2_effect_sizes.csv, _display.csv, table2_notes.csv\n")

#!/usr/bin/env Rscript
# =============================================================================
# Figure 5D: C-index point estimates with 95% confidence intervals
#
# Purpose: results/idh_incremental_value.csv carries point estimates only and
#          has no producing script. This script re-derives all four Figure 5D
#          quantities from the saved CoxPH interpretable model object and adds
#          the confidence intervals that were previously missing.
#
# Method:  survival::concordance() returns the concordance statistic and its
#          infinitesimal-jackknife variance. CI = C +/- 1.96 * sqrt(var).
#          For the two TCGA models the coxph method is used (it already
#          orients larger linear predictor = shorter survival). For the CGGA
#          batch1 strata the formula method is used with reverse = TRUE, which
#          declares that larger risk-score values predict shorter survival.
#
# Input:   data/processed/coxph_interpretable_model.RData (object coxph_results)
#          data/processed/gse16011_uirs_validation.rds (per-sample GSE16011 scores)
# Output:  results/fig5d_cindex_ci.csv
# =============================================================================

suppressPackageStartupMessages(library(survival))

load("data/processed/coxph_interpretable_model.RData")
tr <- coxph_results$train_df       # TCGA, n = 797, carries IDH_status + UIRS risk_score
b1 <- coxph_results$cgga1_val_df   # CGGA batch1 blind test, n = 312

rows <- list()
add <- function(model, cohort, est, se, n, nev) {
  rows[[length(rows) + 1]] <<- data.frame(
    Model = model, Cohort = cohort, N = n, Events = nev,
    C_index = est, SE = se,
    CI_lower = est - 1.96 * se, CI_upper = est + 1.96 * se,
    stringsAsFactors = FALSE)
}

# --- TCGA: IDH alone, and IDH + UIRS ---
m_idh  <- coxph(Surv(time, status) ~ IDH_status, data = tr)
m_both <- coxph(Surv(time, status) ~ IDH_status + risk_score, data = tr)
c_idh  <- concordance(m_idh)
c_both <- concordance(m_both)
add("IDH alone",  "TCGA", c_idh$concordance,  sqrt(c_idh$var),  m_idh$n,  m_idh$nevent)
add("IDH + UIRS", "TCGA", c_both$concordance, sqrt(c_both$var), m_both$n, m_both$nevent)

# --- CGGA batch1: UIRS within IDH strata, and overall ---
for (st in c("Mutant", "Wildtype")) {
  s  <- b1[b1$IDH_status == st, ]
  cc <- concordance(Surv(time, status) ~ risk_score, data = s, reverse = TRUE)
  add(paste0("UIRS, IDH-", st), "CGGA-batch1",
      cc$concordance, sqrt(cc$var), nrow(s), sum(s$status))
}
cc_all <- concordance(Surv(time, status) ~ risk_score, data = b1, reverse = TRUE)
add("UIRS, all patients", "CGGA-batch1",
    cc_all$concordance, sqrt(cc_all$var), nrow(b1), sum(b1$status))

# --- GSE16011: second external cohort, same risk score, per-sample table ---
g16 <- readRDS("data/processed/gse16011_uirs_validation.rds")
cc_g16 <- concordance(Surv(time, status) ~ risk, data = g16, reverse = TRUE)
add("UIRS, all patients", "GSE16011",
    cc_g16$concordance, sqrt(cc_g16$var), nrow(g16), sum(g16$status))

out <- do.call(rbind, rows)

# --- Incremental value of UIRS over IDH (likelihood-ratio test) ---
lrt <- anova(m_idh, m_both)
increment <- c_both$concordance - c_idh$concordance
lrt_p <- lrt$`Pr(>|Chi|)`[2]

cat("\nFigure 5D C-index estimates with 95% confidence intervals\n")
print(out, digits = 4, row.names = FALSE)
cat(sprintf("\nIncrement (IDH + UIRS minus IDH alone): %.4f\n", increment))
cat(sprintf("Likelihood-ratio test chi-square = %.2f on %d df, p = %.3g\n",
            lrt$Chisq[2], lrt$Df[2], lrt_p))

dir.create("results", showWarnings = FALSE)
write.csv(out, "results/fig5d_cindex_ci.csv", row.names = FALSE)
cat("\nSaved: results/fig5d_cindex_ci.csv\n")

sessionInfo()

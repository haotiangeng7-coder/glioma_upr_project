#!/usr/bin/env Rscript
# =============================================================================
# Sensitivity: repeat TCGA aliquots in the UIRS training set
#
# Why this exists
#   The delivered TCGA training frame (coxph_results$train_df) holds 797 rows
#   but only 716 distinct patients: 81 rows are repeat sequencing aliquots of
#   the same tumour (01A / 01B / 01C of one barcode). The Cox models behind
#   Figure 5D therefore treat 81 correlated observations as independent, which
#   in principle narrows standard errors and inflates the likelihood-ratio
#   statistic for the IDH + UIRS versus IDH comparison.
#
# What is tested
#   1. As delivered: aliquot rows, ordinary Cox likelihood.
#   2. Same rows with cluster(patient), i.e. a robust sandwich variance that
#      accounts for the within-patient correlation.
#   3. One aliquot per patient (01A preferred over 01B over 01C).
#   4. One row per patient carrying the mean UIRS across that patient's aliquots.
#
# Nothing is refit from expression; the saved risk score is reused throughout.
#
# Input:  data/processed/coxph_interpretable_model.RData
# Output: results/table1/tcga_duplicate_aliquot_sensitivity.csv
# =============================================================================

suppressPackageStartupMessages(library(survival))

load("data/processed/coxph_interpretable_model.RData")
tr <- coxph_results$train_df
tr$patient <- substr(rownames(tr), 1, 12)
tr$stype   <- substr(rownames(tr), 14, 16)

stopifnot(nrow(tr) == 797, length(unique(tr$patient)) == 716)

run <- function(d, analysis, cluster = FALSE) {
  if (cluster) {
    m1 <- coxph(Surv(time, status) ~ IDH_status + cluster(patient), data = d)
    m2 <- coxph(Surv(time, status) ~ IDH_status + risk_score + cluster(patient), data = d)
    s  <- summary(m2)$coefficients
    test <- sprintf("robust Wald z = %.2f, p = %.3g",
                    s["risk_score", "z"], s["risk_score", "Pr(>|z|)"])
  } else {
    m1 <- coxph(Surv(time, status) ~ IDH_status, data = d)
    m2 <- coxph(Surv(time, status) ~ IDH_status + risk_score, data = d)
    a  <- anova(m1, m2)
    test <- sprintf("LRT chi-square = %.2f on 1 df, p = %.3g",
                    a$Chisq[2], a$`Pr(>|Chi|)`[2])
  }
  c1 <- concordance(m1); c2 <- concordance(m2)
  data.frame(
    Analysis      = analysis,
    Rows          = nrow(d),
    Patients      = length(unique(d$patient)),
    Events        = m1$nevent,
    C_IDH         = c1$concordance,
    C_IDH_lower   = c1$concordance - 1.96 * sqrt(c1$var),
    C_IDH_upper   = c1$concordance + 1.96 * sqrt(c1$var),
    C_IDH_UIRS    = c2$concordance,
    C_IDH_UIRS_lower = c2$concordance - 1.96 * sqrt(c2$var),
    C_IDH_UIRS_upper = c2$concordance + 1.96 * sqrt(c2$var),
    Increment     = c2$concordance - c1$concordance,
    Test          = test,
    stringsAsFactors = FALSE)
}

ord <- order(tr$patient, match(tr$stype, c("01A", "01B", "01C")), rownames(tr))
one_per_patient <- tr[ord, ]
one_per_patient <- one_per_patient[!duplicated(one_per_patient$patient), ]

mean_risk <- aggregate(risk_score ~ patient, data = tr, FUN = mean)
patient_mean <- tr[!duplicated(tr$patient), ]
patient_mean$risk_score <- mean_risk$risk_score[match(patient_mean$patient, mean_risk$patient)]

out <- rbind(
  run(tr, "As delivered: aliquot rows, independence assumed"),
  run(tr, "Aliquot rows, cluster(patient) robust variance", cluster = TRUE),
  run(one_per_patient, "One aliquot per patient (01A preferred)"),
  run(patient_mean, "One row per patient, mean UIRS across aliquots")
)

dir.create("results/table1", showWarnings = FALSE, recursive = TRUE)
write.csv(out, "results/table1/tcga_duplicate_aliquot_sensitivity.csv", row.names = FALSE)

print(out[, c("Analysis", "Rows", "Patients", "Events", "C_IDH", "C_IDH_UIRS", "Increment")],
      row.names = FALSE)
cat("\n")
for (i in seq_len(nrow(out))) cat(" -", out$Analysis[i], "->", out$Test[i], "\n")
cat("\nWrote results/table1/tcga_duplicate_aliquot_sensitivity.csv\n")

#!/usr/bin/env Rscript
# Task 3: ATF4 dropout sensitivity analysis
# Compare 14-gene (drop ATF4) vs 15-gene UIRS Cox risk score
# - CGGA-batch1: C-index comparison + bootstrap CI
# - TCGA: 14-gene vs 15-gene risk score correlation
# - GSE16011 context (C=0.668, 14/15 genes)
set.seed(42)

library(survival)
library(dplyr)

# ---- 1. Load data ----
load("data/processed/tcga_glioma_expression.RData")
load("data/processed/cgga_data.RData")
load("data/processed/independent_prognosis_results.RData")

# ---- 2. UIRS 15 genes and Cox coefficients ----
uirs_genes_15 <- c("BLOC1S1", "CASP4", "OS9", "ATF4", "DDOST", "DAD1",
                    "SLC7A5", "PDIA4", "HSPA1B", "PHGDH", "CHAC1", "VEGFA",
                    "EIF2S1", "ATF6B", "SERP1")

cox_coefs <- c(
  BLOC1S1 = 0.311638457053941,
  CASP4 = 0.233165348583356,
  OS9 = 0.203532270318826,
  ATF4 = -0.19363706668367,
  DDOST = 0.180717477622602,
  DAD1 = -0.153724099449584,
  SLC7A5 = -0.151040020667698,
  PDIA4 = 0.0898136714628651,
  HSPA1B = -0.0752567577508991,
  PHGDH = -0.074245937151499,
  CHAC1 = 0.0645476083017253,
  VEGFA = 0.0526341453563298,
  EIF2S1 = -0.0448603033985483,
  ATF6B = 0.0433642738087708,
  SERP1 = -0.00250302624689181
)

# 14 genes (drop ATF4)
uirs_genes_14 <- setdiff(uirs_genes_15, "ATF4")
cox_coefs_14 <- cox_coefs[names(cox_coefs) != "ATF4"]

cat("15-gene model: ", paste(uirs_genes_15, collapse = ", "), "\n")
cat("14-gene model (drop ATF4): ", paste(uirs_genes_14, collapse = ", "), "\n")

# ---- 3. Compute risk scores ----
compute_risk_score <- function(expr_mat, genes, coefs) {
  # expr_mat: genes × samples, raw TPM/FPKM
  # Log2 transform
  expr_log <- log2(expr_mat + 1)

  common_genes <- intersect(genes, rownames(expr_log))
  if (length(common_genes) < length(genes)) {
    cat(sprintf("  Missing genes: %s\n",
        paste(setdiff(genes, rownames(expr_log)), collapse = ", ")))
  }

  expr_sub <- expr_log[common_genes, , drop = FALSE]
  coefs_sub <- coefs[common_genes]

  # Linear predictor
  risk <- crossprod(expr_sub, coefs_sub)
  return(as.numeric(risk))
}

# ---- TCGA ----
cat("\n=== TCGA risk scores ===\n")
tcga_expr <- as.matrix(expr_tpm_symbol)
# Match to analysis_df samples
common_tcga <- intersect(analysis_df$barcode, colnames(tcga_expr))
cat("TCGA matched samples:", length(common_tcga), "\n")

tcga_expr_sub <- tcga_expr[, common_tcga, drop = FALSE]

risk_15_tcga <- compute_risk_score(tcga_expr_sub, uirs_genes_15, cox_coefs)
risk_14_tcga <- compute_risk_score(tcga_expr_sub, uirs_genes_14, cox_coefs_14)

# Correlation
tcga_cor <- cor(risk_15_tcga, risk_14_tcga, method = "pearson")
tcga_spearman <- cor(risk_15_tcga, risk_14_tcga, method = "spearman")
cat(sprintf("TCGA 14-vs-15 risk score Pearson r: %.4f\n", tcga_cor))
cat(sprintf("TCGA 14-vs-15 risk score Spearman rho: %.4f\n", tcga_spearman))

# Survival data for TCGA
tcga_surv <- analysis_df[match(common_tcga, analysis_df$barcode), ]
tcga_surv$risk_15 <- risk_15_tcga
tcga_surv$risk_14 <- risk_14_tcga

# C-index on TCGA
fit_15_tcga <- coxph(Surv(OS.time, OS) ~ risk_15, data = tcga_surv)
fit_14_tcga <- coxph(Surv(OS.time, OS) ~ risk_14, data = tcga_surv)
c15_tcga <- summary(fit_15_tcga)$concordance["C"]
c14_tcga <- summary(fit_14_tcga)$concordance["C"]
cat(sprintf("TCGA C-index 15-gene: %.4f\n", c15_tcga))
cat(sprintf("TCGA C-index 14-gene: %.4f\n", c14_tcga))

# ---- CGGA batch1 ----
cat("\n=== CGGA batch1 risk scores ===\n")
cg1_expr <- as.matrix(cgga_b1$expr)
cg1_clin <- cgga_b1$clinical

cg1_samples <- intersect(colnames(cg1_expr), cg1_clin$Sample_ID)
cg1_expr_sub <- cg1_expr[, cg1_samples, drop = FALSE]
cg1_surv_df <- cg1_clin[match(cg1_samples, cg1_clin$Sample_ID), ]
cat("CGGA batch1 matched samples:", length(cg1_samples), "\n")

cg1_risk_15 <- compute_risk_score(cg1_expr_sub, uirs_genes_15, cox_coefs)
cg1_risk_14 <- compute_risk_score(cg1_expr_sub, uirs_genes_14, cox_coefs_14)

# Check gene overlap
genes_found_15 <- sum(uirs_genes_15 %in% rownames(cg1_expr_sub))
genes_found_14 <- sum(uirs_genes_14 %in% rownames(cg1_expr_sub))
cat(sprintf("Genes in CGGA batch1: %d/15, %d/14\n", genes_found_15, genes_found_14))

# Add to survival data
cg1_surv_df$risk_15 <- cg1_risk_15
cg1_surv_df$risk_14 <- cg1_risk_14

# Only samples with valid OS data
cg1_valid <- cg1_surv_df[!is.na(cg1_surv_df$OS.time) &
                          !is.na(cg1_surv_df$OS_status) &
                          cg1_surv_df$OS.time > 0, ]
cat(sprintf("CGGA batch1 with valid survival: N=%d, events=%d\n",
           nrow(cg1_valid), sum(cg1_valid$OS_status)))

# C-index comparison
fit_15_cg1 <- coxph(Surv(OS.time, OS_status) ~ risk_15, data = cg1_valid)
fit_14_cg1 <- coxph(Surv(OS.time, OS_status) ~ risk_14, data = cg1_valid)
c15_cg1 <- summary(fit_15_cg1)$concordance["C"]
c14_cg1 <- summary(fit_14_cg1)$concordance["C"]
cat(sprintf("CGGA batch1 C-index 15-gene: %.4f\n", c15_cg1))
cat(sprintf("CGGA batch1 C-index 14-gene: %.4f\n", c14_cg1))
cat(sprintf("Delta C-index (15 - 14): %.4f\n", c15_cg1 - c14_cg1))

# Bootstrap CI for both
cat("\n=== Bootstrap C-index (1000 resamples) ===\n")
n_boot <- 1000
boot_cg1 <- replicate(n_boot, {
  idx <- sample(nrow(cg1_valid), nrow(cg1_valid), replace = TRUE)
  f15 <- tryCatch(coxph(Surv(OS.time, OS_status) ~ risk_15, data = cg1_valid[idx, ]), error = function(e) NULL)
  f14 <- tryCatch(coxph(Surv(OS.time, OS_status) ~ risk_14, data = cg1_valid[idx, ]), error = function(e) NULL)
  if (is.null(f15) || is.null(f14)) c(NA, NA)
  else c(summary(f15)$concordance["C"], summary(f14)$concordance["C"])
})
boot_cg1 <- na.omit(t(boot_cg1))
colnames(boot_cg1) <- c("c15", "c14")
delta_boot <- boot_cg1[, "c15"] - boot_cg1[, "c14"]

cat(sprintf("CGGA batch1 15-gene C-index bootstrap median: %.4f [%.4f, %.4f]\n",
    median(boot_cg1[, "c15"]), quantile(boot_cg1[, "c15"], 0.025), quantile(boot_cg1[, "c15"], 0.975)))
cat(sprintf("CGGA batch1 14-gene C-index bootstrap median: %.4f [%.4f, %.4f]\n",
    median(boot_cg1[, "c14"]), quantile(boot_cg1[, "c14"], 0.025), quantile(boot_cg1[, "c14"], 0.975)))
cat(sprintf("CGGA batch1 delta (15-14) bootstrap median: %.4f [%.4f, %.4f]\n",
    median(delta_boot), quantile(delta_boot, 0.025), quantile(delta_boot, 0.975)))

# ---- CGGA batch2 (supplementary) ----
cat("\n=== CGGA batch2 risk scores (supplementary) ===\n")
cg2_expr <- as.matrix(cgga_b2$expr)
cg2_clin <- cgga_b2$clinical

cg2_samples <- intersect(colnames(cg2_expr), cg2_clin$Sample_ID)
cg2_expr_sub <- cg2_expr[, cg2_samples, drop = FALSE]
cg2_surv_df <- cg2_clin[match(cg2_samples, cg2_clin$Sample_ID), ]

cg2_risk_15 <- compute_risk_score(cg2_expr_sub, uirs_genes_15, cox_coefs)
cg2_risk_14 <- compute_risk_score(cg2_expr_sub, uirs_genes_14, cox_coefs_14)

cg2_surv_df$risk_15 <- cg2_risk_15
cg2_surv_df$risk_14 <- cg2_risk_14

cg2_valid <- cg2_surv_df[!is.na(cg2_surv_df$OS.time) &
                          !is.na(cg2_surv_df$OS_status) &
                          cg2_surv_df$OS.time > 0, ]
cat(sprintf("CGGA batch2 with valid survival: N=%d, events=%d\n",
           nrow(cg2_valid), sum(cg2_valid$OS_status)))

fit_15_cg2 <- coxph(Surv(OS.time, OS_status) ~ risk_15, data = cg2_valid)
fit_14_cg2 <- coxph(Surv(OS.time, OS_status) ~ risk_14, data = cg2_valid)
c15_cg2 <- summary(fit_15_cg2)$concordance["C"]
c14_cg2 <- summary(fit_14_cg2)$concordance["C"]
cat(sprintf("CGGA batch2 C-index 15-gene: %.4f\n", c15_cg2))
cat(sprintf("CGGA batch2 C-index 14-gene: %.4f\n", c14_cg2))

# ---- GSE16011 context ----
cat("\n=== GSE16011 context (reference) ===\n")
cat("GSE16011: 14/15 genes found (ATF4 missing), C-index = 0.668 [0.627, 0.707]\n")

# ---- Save results ----
cat("\n=== Saving results ===\n")

# Summary table
atf4_summary <- data.frame(
  Dataset = c("TCGA", "TCGA", "CGGA_batch1", "CGGA_batch1", "CGGA_batch2", "CGGA_batch2", "GSE16011"),
  Model = c("15-gene", "14-gene", "15-gene", "14-gene", "15-gene", "14-gene", "14-gene (14/15 found)"),
  N = c(nrow(tcga_surv), nrow(tcga_surv), nrow(cg1_valid), nrow(cg1_valid),
        nrow(cg2_valid), nrow(cg2_valid), 263),
  Events = c(sum(tcga_surv$OS), sum(tcga_surv$OS), sum(cg1_valid$OS_status),
             sum(cg1_valid$OS_status), sum(cg2_valid$OS_status),
             sum(cg2_valid$OS_status), 234),
  C_index = c(c15_tcga, c14_tcga, c15_cg1, c14_cg1, c15_cg2, c14_cg2, 0.668),
  stringsAsFactors = FALSE
)

# Add bootstrap CI for CGGA batch1
atf4_summary$C_CI_low <- c(NA, NA,
                            quantile(boot_cg1[, "c15"], 0.025),
                            quantile(boot_cg1[, "c14"], 0.025), NA, NA, 0.627)
atf4_summary$C_CI_high <- c(NA, NA,
                             quantile(boot_cg1[, "c15"], 0.975),
                             quantile(boot_cg1[, "c14"], 0.975), NA, NA, 0.707)

write.csv(atf4_summary, "results/revision2_idh_independence/atf4_dropout_summary.csv", row.names = FALSE)

# Save full objects
saveRDS(list(
  risk_15_tcga = risk_15_tcga,
  risk_14_tcga = risk_14_tcga,
  tcga_cor = tcga_cor,
  tcga_spearman = tcga_spearman,
  cg1_risk_15 = cg1_risk_15,
  cg1_risk_14 = cg1_risk_14,
  cg1_valid = cg1_valid,
  cg2_risk_15 = cg2_risk_15,
  cg2_risk_14 = cg2_risk_14,
  cg2_valid = cg2_valid,
  boot_cg1 = boot_cg1,
  delta_boot = delta_boot,
  cox_coefs = cox_coefs,
  cox_coefs_14 = cox_coefs_14
), "results/revision2_idh_independence/atf4_dropout_results.rds")

# Risk score correlation
risk_cor_df <- data.frame(
  Dataset = c("TCGA", "TCGA"),
  Correlation = c("Pearson", "Spearman"),
  r = c(tcga_cor, tcga_spearman)
)
write.csv(risk_cor_df, "results/revision2_idh_independence/atf4_risk_correlation.csv", row.names = FALSE)

cat("\nTask 3 complete.\n")
print(atf4_summary)

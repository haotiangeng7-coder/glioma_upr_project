#!/usr/bin/env Rscript
# Task 2: External UPR subtype replication via nearest-centroid
# Derive UPR two-subtype centroid from TCGA → apply to CGGA-batch1/batch2
# KM + log-rank + C-index (continuous centroid-correlation score)
set.seed(42)

library(survival)
library(survminer)
library(dplyr)

# ---- Load data ----
load("data/processed/tcga_glioma_expression.RData")
load("data/processed/cgga_data.RData")
load("data/processed/consensus_clustering_results.RData")

# ---- 1. Build TCGA centroids from 39 cluster genes ----
cat("=== Building TCGA UPR centroids ===\n")
# Use surv_final which has subtype assignments + barcodes
# Match TCGA expression samples
cluster_genes <- cluster_genes  # 39 genes from consensus clustering
cat("Cluster genes:", length(cluster_genes), "\n")

# Get TCGA expression for cluster genes, log2(TPM+1) scale
# expr_tpm_symbol: genes × samples, genes in rows
common_genes_tcga <- intersect(cluster_genes, rownames(expr_tpm_symbol))
cat("Cluster genes in TCGA expr:", length(common_genes_tcga), "/", length(cluster_genes), "\n")

if (length(common_genes_tcga) < 10) stop("Too few cluster genes in TCGA expression")

tcga_expr <- as.matrix(expr_tpm_symbol[common_genes_tcga, ])
tcga_expr <- log2(tcga_expr + 1)

# Subtype labels
# surv_final has barcode + UPR_subtype
subtype_map <- surv_final[, c("barcode", "UPR_subtype")]
colnames(subtype_map)[1] <- "sample"
subtype_map <- subtype_map[!duplicated(subtype_map$sample), ]

# Match samples
common_samples <- intersect(colnames(tcga_expr), subtype_map$sample)
cat("Samples with both expr and subtype:", length(common_samples), "\n")

tcga_expr_sub <- tcga_expr[, common_samples]
subtype_vec <- subtype_map$UPR_subtype[match(common_samples, subtype_map$sample)]
names(subtype_vec) <- common_samples

cat("UPR-high-risk:", sum(subtype_vec == "UPR-high-risk"), "\n")
cat("UPR-favorable:", sum(subtype_vec == "UPR-favorable"), "\n")

# Compute centroids
high_samples <- names(subtype_vec)[subtype_vec == "UPR-high-risk"]
fav_samples <- names(subtype_vec)[subtype_vec == "UPR-favorable"]

centroid_high <- rowMeans(tcga_expr_sub[, high_samples, drop = FALSE])
centroid_fav <- rowMeans(tcga_expr_sub[, fav_samples, drop = FALSE])

# ---- 2. Nearest-centroid classification for CGGA batch1 ----
cat("\n=== CGGA batch1 nearest-centroid ===\n")

classify_centroid <- function(expr_mat, centroid_h, centroid_f) {
  # Compute correlation to each centroid
  common_genes <- intersect(rownames(expr_mat), names(centroid_h))
  gene_sub_h <- centroid_h[common_genes]
  gene_sub_f <- centroid_f[common_genes]
  expr_sub <- expr_mat[common_genes, , drop = FALSE]

  cor_h <- apply(expr_sub, 2, function(x) cor(x, gene_sub_h, method = "pearson"))
  cor_f <- apply(expr_sub, 2, function(x) cor(x, gene_sub_f, method = "pearson"))

  # Continuous score: higher = more UPR-high-risk
  centroid_score <- cor_h - cor_f
  # Assign subtype
  subtype <- ifelse(centroid_score > 0, "UPR-high-risk", "UPR-favorable")

  return(list(subtype = subtype, score = centroid_score, cor_high = cor_h, cor_fav = cor_f))
}

# CGGA batch1
cg1_expr <- as.matrix(cgga_b1$expr)
cg1_expr <- log2(cg1_expr + 1)
cg1_clin <- cgga_b1$clinical

# Match sample IDs (CGGA expression uses CGGA_ID, clinical uses Sample_ID or CGGA_ID)
cg1_expr_samples <- colnames(cg1_expr)
cg1_clin_samples <- cg1_clin$Sample_ID
common_cg1 <- intersect(cg1_expr_samples, cg1_clin_samples)
cat("CGGA batch1 matched samples:", length(common_cg1), "\n")

# Filter to matched
cg1_expr_sub <- cg1_expr[, common_cg1, drop = FALSE]
cg1_clin_sub <- cg1_clin[match(common_cg1, cg1_clin$Sample_ID), ]

cg1_res <- classify_centroid(cg1_expr_sub, centroid_high, centroid_fav)
cat("CGGA batch1 UPR-high-risk:", sum(cg1_res$subtype == "UPR-high-risk"),
    "UPR-favorable:", sum(cg1_res$subtype == "UPR-favorable"), "\n")

# ---- 3. Nearest-centroid classification for CGGA batch2 ----
cat("\n=== CGGA batch2 nearest-centroid ===\n")
cg2_expr <- as.matrix(cgga_b2$expr)
cg2_expr <- log2(cg2_expr + 1)
cg2_clin <- cgga_b2$clinical

cg2_expr_samples <- colnames(cg2_expr)
cg2_clin_samples <- cg2_clin$Sample_ID
common_cg2 <- intersect(cg2_expr_samples, cg2_clin_samples)
cat("CGGA batch2 matched samples:", length(common_cg2), "\n")

cg2_expr_sub <- cg2_expr[, common_cg2, drop = FALSE]
cg2_clin_sub <- cg2_clin[match(common_cg2, cg2_clin$Sample_ID), ]

cg2_res <- classify_centroid(cg2_expr_sub, centroid_high, centroid_fav)
cat("CGGA batch2 UPR-high-risk:", sum(cg2_res$subtype == "UPR-high-risk"),
    "UPR-favorable:", sum(cg2_res$subtype == "UPR-favorable"), "\n")

# ---- 4. Survival analysis ----
cat("\n=== Survival analysis ===\n")

run_survival <- function(clin, subtype_vec, score_vec, cohort_name) {
  # Build survival data
  surv_df <- data.frame(
    sample = clin$Sample_ID,
    OS.time = as.numeric(clin$OS.time),
    OS = as.numeric(clin$OS_status),
    UPR_subtype = subtype_vec,
    centroid_score = score_vec,
    stringsAsFactors = FALSE
  )
  surv_df <- surv_df[!is.na(surv_df$OS.time) & !is.na(surv_df$OS), ]
  surv_df <- surv_df[surv_df$OS.time > 0, ]  # remove non-positive times

  cat(sprintf("\n%s: N=%d, events=%d\n", cohort_name, nrow(surv_df), sum(surv_df$OS)))

  # PH test for subtype
  fit_ph <- coxph(Surv(OS.time, OS) ~ UPR_subtype, data = surv_df)
  ph_test <- cox.zph(fit_ph)
  cat(sprintf("PH test (UPR_subtype): global p=%.4f\n", ph_test$table["GLOBAL", "p"]))

  # C-index using continuous centroid score
  fit_cont <- coxph(Surv(OS.time, OS) ~ centroid_score, data = surv_df)
  c_idx <- summary(fit_cont)$concordance["C"]
  c_idx_se <- summary(fit_cont)$concordance["se(C)"]
  cat(sprintf("C-index (continuous centroid score): %.4f (SE=%.4f)\n", c_idx, c_idx_se))

  # Bootstrap 95% CI for C-index
  n_boot <- 1000
  c_boot <- replicate(n_boot, {
    idx <- sample(nrow(surv_df), nrow(surv_df), replace = TRUE)
    fit_b <- tryCatch(
      coxph(Surv(OS.time, OS) ~ centroid_score, data = surv_df[idx, ]),
      error = function(e) NULL
    )
    if (is.null(fit_b)) NA else summary(fit_b)$concordance["C"]
  })
  c_boot <- na.omit(c_boot)
  c_ci <- quantile(c_boot, c(0.025, 0.975))
  cat(sprintf("C-index bootstrap 95%% CI: [%.4f, %.4f]\n", c_ci[1], c_ci[2]))

  # KM curves
  fit_km <- survfit(Surv(OS.time, OS) ~ UPR_subtype, data = surv_df)
  logrank_p <- survdiff(Surv(OS.time, OS) ~ UPR_subtype, data = surv_df)$pvalue
  cat(sprintf("Log-rank p: %.6f\n", logrank_p))

  return(list(
    surv_df = surv_df,
    c_index = c_idx,
    c_ci = c_ci,
    logrank_p = logrank_p,
    ph_p = ph_test$table["GLOBAL", "p"],
    fit_km = fit_km,
    subtype_table = table(surv_df$UPR_subtype, surv_df$OS)
  ))
}

cg1_surv <- run_survival(cg1_clin_sub, cg1_res$subtype, cg1_res$score, "CGGA_batch1")
cg2_surv <- run_survival(cg2_clin_sub, cg2_res$subtype, cg2_res$score, "CGGA_batch2")

# ---- 5. Save results ----
cat("\n=== Saving results ===\n")

# Combined summary
summary_rows <- data.frame(
  Cohort = c("CGGA_batch1", "CGGA_batch2"),
  N = c(nrow(cg1_surv$surv_df), nrow(cg2_surv$surv_df)),
  Events = c(sum(cg1_surv$surv_df$OS), sum(cg2_surv$surv_df$OS)),
  UPR_high_risk = c(sum(cg1_surv$surv_df$UPR_subtype == "UPR-high-risk"),
                    sum(cg2_surv$surv_df$UPR_subtype == "UPR-high-risk")),
  UPR_favorable = c(sum(cg1_surv$surv_df$UPR_subtype == "UPR-favorable"),
                    sum(cg2_surv$surv_df$UPR_subtype == "UPR-favorable")),
  C_index = c(cg1_surv$c_index, cg2_surv$c_index),
  C_CI_low = c(cg1_surv$c_ci[1], cg2_surv$c_ci[1]),
  C_CI_high = c(cg1_surv$c_ci[2], cg2_surv$c_ci[2]),
  Logrank_p = c(cg1_surv$logrank_p, cg2_surv$logrank_p),
  PH_p = c(cg1_surv$ph_p, cg2_surv$ph_p)
)
write.csv(summary_rows, "results/revision2_idh_independence/centroid_replication_summary.csv", row.names = FALSE)

# Save full objects
saveRDS(list(
  centroid_high = centroid_high,
  centroid_fav = centroid_fav,
  cluster_genes = common_genes_tcga,
  cg1_res = cg1_res,
  cg2_res = cg2_res,
  cg1_surv = cg1_surv,
  cg2_surv = cg2_surv
), "results/revision2_idh_independence/centroid_replication_results.rds")

# Save per-patient assignments
cg1_out <- data.frame(
  Sample = cg1_surv$surv_df$sample,
  Cohort = "CGGA_batch1",
  UPR_subtype = cg1_surv$surv_df$UPR_subtype,
  Centroid_score = cg1_surv$surv_df$centroid_score,
  OS_time = cg1_surv$surv_df$OS.time,
  OS = cg1_surv$surv_df$OS,
  stringsAsFactors = FALSE
)
cg2_out <- data.frame(
  Sample = cg2_surv$surv_df$sample,
  Cohort = "CGGA_batch2",
  UPR_subtype = cg2_surv$surv_df$UPR_subtype,
  Centroid_score = cg2_surv$surv_df$centroid_score,
  OS_time = cg2_surv$surv_df$OS.time,
  OS = cg2_surv$surv_df$OS,
  stringsAsFactors = FALSE
)
write.csv(rbind(cg1_out, cg2_out),
          "results/revision2_idh_independence/centroid_assignments.csv",
          row.names = FALSE)

cat("\nTask 2 complete.\n")
print(summary_rows)

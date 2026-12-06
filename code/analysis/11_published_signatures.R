###############################################################################
# 11_published_signatures.R  (Revision 3)
# Sensitivity analysis: replace the curated antigen-presentation and IFN-gamma signatures by
# published ones and repeat the key continuous-UPR analyses.
#   APM7  (Senbabaoglu et al. 2016 Genome Biol): HLA-A, HLA-B, HLA-C, B2M, TAP1, TAP2, TAPBP
#   IFNG6 (Ayers et al. 2017 J Clin Invest, Table 2): IDO1, CXCL10, CXCL9, HLA-DRA, STAT1, IFNG
# Curated and published scores are computed together on the same matrices.
# Analyses: (1) three-cohort IDH-wildtype grade 4 pooled models (as 07);
#           (2) Ivy GAP niche-adjusted mixed models (as 04).
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
source("r3_scripts/helpers.R")
suppressPackageStartupMessages({library(metafor); library(lme4); library(lmerTest)})
OUT <- "r3_results/11_published_signatures"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SIG <- list(Antigen_curated = immune_functions$Antigen_presentation,
            APM7_Senbabaoglu = c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP"),
            IFNG_curated = immune_functions$IFN_gamma_response,
            IFNG6_Ayers = c("IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"))
outs <- names(SIG)

# ---- 1. three cohorts ----
cov <- read.csv("r3_results/07_cgga_replication/idhwt_g4_scores_3cohorts.csv", check.names = FALSE)
load("data/processed/cgga_data.RData")
cg <- function(obj) {
  cl <- obj$clinical; keep <- cl$Sample_ID[cl$IDH_status %in% "Wildtype" & cl$Grade %in% "WHO IV"]
  ex <- log2(obj$expr[, intersect(keep, colnames(obj$expr))] + 1); ex[rowSums(ex > 0) > 0.1 * ncol(ex), ]
}
load("data/processed/tcga_glioma_expression.RData")
mats <- list(TCGA = log2(expr_tpm_symbol[, cov$sample[cov$cohort == "TCGA"]] + 1), CGGA_b1 = cg(cgga_b1), CGGA_b2 = cg(cgga_b2))
sc <- do.call(rbind, lapply(names(mats), function(co) {
  s <- score_sets(mats[[co]], SIG); data.frame(cohort = co, sample = rownames(s), s, check.names = FALSE)
}))
cat("Genes found per signature:\n"); print(sapply(SIG, function(g) sapply(mats, function(m) sum(g %in% rownames(m)))))
d <- merge(cov[, c("cohort", "sample", "UPR_noVEGFA", "Hypoxia", "ESTIMATE", "age", "prs")], sc, by = c("cohort", "sample"))
cat("Samples per cohort:\n"); print(table(d$cohort))
cors <- do.call(rbind, lapply(split(d, d$cohort), function(x) data.frame(cohort = x$cohort[1], n = nrow(x),
  rho_antigen_curated_vs_APM7 = cor(x$Antigen_curated, x$APM7_Senbabaoglu, method = "spearman"),
  rho_IFNG_curated_vs_Ayers6 = cor(x$IFNG_curated, x$IFNG6_Ayers, method = "spearman"))))
print(cors, digits = 3); write.csv(cors, file.path(OUT, "curated_vs_published_correlation.csv"), row.names = FALSE)

rk <- function(v) rank(v, na.last = "keep") / sum(!is.na(v))
models <- list(purity_age = "rk(ESTIMATE) + age", plus_hypoxia = "rk(ESTIMATE) + age + rk(Hypoxia)")
res <- do.call(rbind, lapply(unique(d$cohort), function(co) do.call(rbind, lapply(outs, function(y) do.call(rbind, lapply(names(models), function(m) {
  x <- d[d$cohort == co, ]; x <- x[complete.cases(x[, c(y, "ESTIMATE", "age", "Hypoxia")]), ]
  cv <- models[[m]]; if (length(unique(x$prs)) > 1) cv <- paste(cv, "+ prs")
  co2 <- summary(lm(as.formula(sprintf("rk(%s) ~ rk(UPR_noVEGFA) + %s", y, cv)), data = x))$coefficients[2, ]
  data.frame(cohort = co, outcome = y, model = m, n = nrow(x), beta = co2[[1]], se = co2[[2]], p = co2[[4]])
}))))))
write.csv(res, file.path(OUT, "per_cohort_coefficients.csv"), row.names = FALSE)
pooled <- do.call(rbind, lapply(split(res, list(res$outcome, res$model), drop = TRUE), function(x) {
  r <- rma(yi = x$beta, sei = x$se, method = "REML")
  data.frame(outcome = x$outcome[1], model = x$model[1], k = nrow(x), n = sum(x$n), beta = r$b[1], lo = r$ci.lb, hi = r$ci.ub,
             p = r$pval, I2 = r$I2, per_cohort = paste(sprintf("%s %.2f", x$cohort, x$beta), collapse = "; "))
}))
pooled <- pooled[order(pooled$model, match(pooled$outcome, outs)), ]
write.csv(pooled, file.path(OUT, "pooled_3cohort_coefficients.csv"), row.names = FALSE)
print(pooled[, c("model", "outcome", "n", "beta", "lo", "hi", "p", "I2")], digits = 2, row.names = FALSE)

# ---- 2. Ivy GAP ----
genes <- read.csv("data/raw/IvyGAP/rows-genes.csv"); samp <- read.csv("data/raw/IvyGAP/columns-samples.csv")
fpkm <- data.table::fread("data/raw/IvyGAP/fpkm_table.csv", data.table = FALSE)
rownames(fpkm) <- fpkm[[1]]; fpkm <- as.matrix(fpkm[, -1])
sym <- genes$gene_symbol[match(rownames(fpkm), genes$gene_id)]; keep <- !is.na(sym) & !duplicated(sym)
ex <- log2(fpkm[keep, ] + 1); rownames(ex) <- sym[keep]
iv <- read.csv("r3_results/04_ivygap/ivygap_sample_scores.csv", check.names = FALSE)
s2 <- score_sets(ex, SIG); s2 <- data.frame(rna_well_id = rownames(s2), s2, check.names = FALSE)
iv <- merge(iv[, c("rna_well_id", "tumor", "structure", "refhist", "UPR_broad", "Hypoxia")], s2, by = "rna_well_id")
prim <- iv[iv$refhist, ]; prim$structure <- factor(prim$structure)
fit_beta <- function(dat, y, covars) {
  rhs <- paste(c("scale(UPR_broad)", covars, "(1|tumor)"), collapse = " + ")
  co <- summary(lmer(as.formula(sprintf("scale(`%s`) ~ %s", y, rhs)), data = dat))$coefficients[2, ]
  data.frame(beta = unname(co["Estimate"]), se = unname(co["Std. Error"]), p = unname(co["Pr(>|t|)"]))
}
ivr <- do.call(rbind, lapply(outs, function(y) rbind(
  cbind(outcome = y, model = "A_tumor_RE", n = nrow(prim), fit_beta(prim, y, NULL)),
  cbind(outcome = y, model = "B_plus_structure", n = nrow(prim), fit_beta(prim, y, "structure")),
  cbind(outcome = y, model = "C_plus_structure_hypoxia", n = nrow(prim), fit_beta(prim, y, c("structure", "scale(Hypoxia)"))))))
ivr$rho_curated_vs_published <- NA
ivr$rho_curated_vs_published[ivr$outcome == "APM7_Senbabaoglu"] <- cor(prim$Antigen_curated, prim$APM7_Senbabaoglu, method = "spearman")
ivr$rho_curated_vs_published[ivr$outcome == "IFNG6_Ayers"] <- cor(prim$IFNG_curated, prim$IFNG6_Ayers, method = "spearman")
write.csv(ivr, file.path(OUT, "ivygap_niche_models.csv"), row.names = FALSE)
print(ivr, digits = 2, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

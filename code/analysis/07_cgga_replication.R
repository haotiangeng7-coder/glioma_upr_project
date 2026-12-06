###############################################################################
# 07_cgga_replication.R  (Revision 3)
# Independent replication of the continuous-UPR couplings in IDH-wildtype WHO
# grade 4 glioma in CGGA mRNA-seq batch 1 (325) and batch 2 (693), then
# random-effects pooling with TCGA. Models mirror 01b:
#   rank(outcome) ~ rank(UPR_noVEGFA) + rank(ESTIMATE) + age [+ rank(Hypoxia)] [+ tumour status]
# Also repeats the malignant- vs TME-derived UPR split (03).
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
source("r3_scripts/helpers.R")
suppressPackageStartupMessages({library(estimate); library(metafor)})
OUT <- "r3_results/07_cgga_replication"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
load("data/processed/cgga_data.RData")
cls <- read.csv("r3_results/03_cell_of_origin/upr_gene_class.csv")
MAL <- cls$gene[cls$class %in% "Malignant-enriched" & cls$in_UPR78]
TME <- setdiff(cls$gene[cls$class %in% "TME-enriched" & cls$in_UPR78], "VEGFA")

run_estimate <- function(expr_log) {
  i <- tempfile(fileext = ".txt"); f <- tempfile(fileext = ".gct"); o <- tempfile(fileext = ".gct")
  write.table(data.frame(GeneSymbol = rownames(expr_log), expr_log, check.names = FALSE), i, sep = "\t", quote = FALSE, row.names = FALSE)
  filterCommonGenes(i, f, id = "GeneSymbol"); estimateScore(f, o, platform = "illumina")
  e <- read.delim(o, skip = 2, row.names = 1, check.names = FALSE)[, -1]
  colnames(e) <- gsub(".", "-", colnames(e), fixed = TRUE); setNames(as.numeric(e["ESTIMATEScore", ]), colnames(e))
}
build <- function(obj, name) {
  cl <- obj$clinical
  keep <- cl$Sample_ID[cl$IDH_status %in% "Wildtype" & cl$Grade %in% "WHO IV"]
  ex <- log2(obj$expr[, intersect(keep, colnames(obj$expr))] + 1)
  ex <- ex[rowSums(ex > 0) > 0.1 * ncol(ex), ]
  sc <- score_sets(ex, c(list(UPR_noVEGFA = setdiff(UPR_broad_genes, "VEGFA"), UPR_malignant = MAL, UPR_TME = TME,
                              Hypoxia = HYPOXIA_genes),
                         excl_variants[c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly")],
                         immune_functions[c("Antigen_presentation", "IFN_gamma_response")]))
  d <- data.frame(cohort = name, sample = rownames(sc), sc, check.names = FALSE)
  d$ESTIMATE <- run_estimate(ex)[d$sample]
  m <- match(d$sample, cl$Sample_ID)
  d$age <- cl$Age[m]; d$prs <- cl$PRS_type[m]; d$time <- cl$OS.time[m]; d$event <- cl$OS_status[m]
  d
}
d <- rbind(build(cgga_b1, "CGGA_b1"), build(cgga_b2, "CGGA_b2"))
cat("IDH-WT WHO IV per cohort:\n"); print(table(d$cohort, d$prs, useNA = "ifany"))
# TCGA patient-level IDH-WT G4 from 01
t <- read.csv("r3_results/01_tcga_confounding/tcga_sample_level_scores.csv")
t <- t[t$IDH %in% "WT" & t$grade %in% "G4", ]
t$ord <- match(t$sample_code, c("01A", "01B", "01C", "02A", "02B")); t <- t[order(t$patient, t$ord), ]; t <- t[!duplicated(t$patient), ]
load("data/processed/tcga_glioma_expression.RData")
tex <- log2(expr_tpm_symbol[, t$barcode] + 1)
tsc <- score_sets(tex, list(UPR_malignant = MAL, UPR_TME = TME))
td <- data.frame(cohort = "TCGA", sample = t$barcode, UPR_noVEGFA = t$UPR_broad_noVEGFA,
                 UPR_malignant = tsc[t$barcode, "UPR_malignant"], UPR_TME = tsc[t$barcode, "UPR_TME"], Hypoxia = t$Hypoxia,
                 Excl_original7 = t$Excl_original7, Excl_noVEGFA = t$Excl_noVEGFA, Excl_TGFBonly = t$Excl_TGFBonly,
                 Antigen_presentation = t$Antigen_presentation, IFN_gamma_response = t$IFN_gamma,
                 ESTIMATE = t$ESTIMATE, age = t$age, prs = ifelse(t$sample_code %in% c("02A", "02B"), "Recurrent", "Primary"),
                 time = NA, event = NA, check.names = FALSE)
cl <- clinical_valid[!duplicated(clinical_valid$patient), ]
td$time <- cl$OS.time[match(t$patient, cl$patient)]; td$event <- cl$OS[match(t$patient, cl$patient)]
all <- rbind(td, d[, colnames(td)])
write.csv(all, file.path(OUT, "idhwt_g4_scores_3cohorts.csv"), row.names = FALSE)

rk <- function(v) rank(v, na.last = "keep") / sum(!is.na(v))
outs <- c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly", "Antigen_presentation", "IFN_gamma_response")
models <- list(purity_age = "rk(ESTIMATE) + age", plus_hypoxia = "rk(ESTIMATE) + age + rk(Hypoxia)")
fit <- function(x, y, expo, cov) {
  x <- x[complete.cases(x[, c(y, "ESTIMATE", "age", "Hypoxia")]), ]
  if (length(unique(x$prs)) > 1) cov <- paste(cov, "+ prs")
  f <- lm(as.formula(sprintf("rk(%s) ~ %s + %s", y, expo, cov)), data = x)
  co <- summary(f)$coefficients[2, ]
  c(n = nrow(x), beta = co[[1]], se = co[[2]], p = co[[4]])
}
res <- list()
for (co in unique(all$cohort)) for (y in outs) for (m in names(models)) {
  x <- all[all$cohort == co, ]
  res[[length(res) + 1]] <- data.frame(cohort = co, outcome = y, model = m, exposure = "UPR_noVEGFA",
                                       t(fit(x, y, "rk(UPR_noVEGFA)", models[[m]])))
  r2 <- { xx <- x[complete.cases(x[, c(y, "ESTIMATE", "age", "Hypoxia")]), ]
          cv <- models[[m]]; if (length(unique(xx$prs)) > 1) cv <- paste(cv, "+ prs")
          f <- lm(as.formula(sprintf("rk(%s) ~ rk(UPR_malignant) + rk(UPR_TME) + %s", y, cv)), data = xx)
          s <- summary(f)$coefficients
          rbind(data.frame(cohort = co, outcome = y, model = m, exposure = "UPR_malignant (mutually adj.)", n = nrow(xx), beta = s[2, 1], se = s[2, 2], p = s[2, 4]),
                data.frame(cohort = co, outcome = y, model = m, exposure = "UPR_TME (mutually adj.)", n = nrow(xx), beta = s[3, 1], se = s[3, 2], p = s[3, 4])) }
  res[[length(res) + 1]] <- r2
}
res <- do.call(rbind, res)
write.csv(res, file.path(OUT, "per_cohort_coefficients.csv"), row.names = FALSE)

pooled <- do.call(rbind, lapply(split(res, list(res$outcome, res$model, res$exposure), drop = TRUE), function(x) {
  m <- rma(yi = x$beta, sei = x$se, method = "REML")
  data.frame(outcome = x$outcome[1], model = x$model[1], exposure = x$exposure[1], k = nrow(x), n = sum(x$n),
             beta = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2,
             per_cohort = paste(sprintf("%s %.2f (p=%.1g)", x$cohort, x$beta, x$p), collapse = "; "))
}))
pooled$padj <- ave(pooled$p, pooled$model, pooled$exposure, FUN = function(p) p.adjust(p, "BH"))
pooled <- pooled[order(pooled$exposure, pooled$model, pooled$outcome), ]
write.csv(pooled, file.path(OUT, "pooled_3cohort_coefficients.csv"), row.names = FALSE)
print(pooled[, c("exposure", "model", "outcome", "n", "beta", "lo", "hi", "p", "I2")], digits = 2, row.names = FALSE)

# prognosis of continuous UPR within IDH-WT G4 (age-adjusted), pooled
sv <- do.call(rbind, lapply(unique(all$cohort), function(co) {
  x <- all[all$cohort == co & !is.na(all$time) & all$time > 0, ]
  f <- survival::coxph(survival::Surv(time, event) ~ scale(UPR_noVEGFA) + age, data = x)
  s <- summary(f)$coefficients
  data.frame(cohort = co, n = nrow(x), logHR = s[1, 1], se = s[1, 3], p = s[1, 5])
}))
ms <- rma(yi = sv$logHR, sei = sv$se, method = "REML")
sv <- rbind(sv, data.frame(cohort = "Pooled", n = sum(sv$n), logHR = ms$b[1], se = ms$se, p = ms$pval))
sv$HR <- exp(sv$logHR); print(sv, digits = 3)
write.csv(sv, file.path(OUT, "upr_continuous_survival_idhwt_g4.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

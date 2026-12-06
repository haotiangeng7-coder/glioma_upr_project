###############################################################################
# 02b_meta78_systematic.R  (Revision 3)
# Purpose: the manuscript calls CASP4 "the most reproducible prognostic UPR gene",
# but the original meta-analysis covered only 3 pre-selected genes. Here every
# gene of the 78-gene UPR set is meta-analysed across the 5 cohorts, so CASP4's
# rank can be stated against the full set. Also:
#   (i)  TCGA expression on log2(TPM+1) (the original script z-scored raw TPM)
#   (ii) IDH-stratified pooled HRs and CASP4 x IDH interaction for all 78 genes
#   (iii) multivariable Cox (age, grade, IDH, 1p/19q, MGMT) for each gene in the
#         3 annotated cohorts, pooled by random effects
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
source("r3_scripts/02a_load_cohorts.R")   # original loading code (BLOC1S1 script, lines 1-196)
load("data/processed/upr_gene_sets.RData")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
genes78 <- UPR_broad_genes

# ---- (i) TCGA on log scale; keep raw-TPM version to reproduce the original ----
tcga_raw <- tcga_expr_dedup
tcga_log <- log2(tcga_expr_dedup + 1)
cat(sprintf("TCGA raw max = %.1f (raw TPM if >> 20)\n", max(tcga_raw, na.rm = TRUE)))

# ---- clinical covariates for the 3 annotated cohorts ----
tc <- clinical_valid
tc_cov <- data.frame(
  sample = pat_uniq,
  age   = as.numeric(tc$age_at_index[match(pat_uniq, tc$patient)]),
  grade = as.character(tc$paper_Grade[match(pat_uniq, tc$patient)]),
  idh   = as.character(tc$paper_IDH.status[match(pat_uniq, tc$patient)]),
  codel = as.character(tc$paper_IDH.codel.subtype[match(pat_uniq, tc$patient)]),
  mgmt  = as.character(tc$paper_MGMT.promoter.status[match(pat_uniq, tc$patient)]))
tc_cov$idh   <- ifelse(tc_cov$idh == "WT", "Wildtype", ifelse(tc_cov$idh == "Mutant", "Mutant", NA))
tc_cov$codel <- ifelse(tc_cov$codel == "IDHmut-codel", "Codel", ifelse(is.na(tc_cov$codel), NA, "Noncodel"))
tc_cov$grade <- ifelse(tc_cov$grade %in% c("G2", "G3", "G4"), tc_cov$grade, NA)
tc_cov$mgmt  <- ifelse(tc_cov$mgmt %in% c("Methylated", "Unmethylated"), tc_cov$mgmt, NA)

cg_cov <- function(cl, samples) {
  cl <- cl[match(samples, cl$Sample_ID), ]
  data.frame(sample = samples, age = as.numeric(cl$Age),
             grade = c("WHO II" = "G2", "WHO III" = "G3", "WHO IV" = "G4")[as.character(cl$Grade)],
             idh = ifelse(cl$IDH_status == "Mutant", "Mutant", ifelse(cl$IDH_status == "Wildtype", "Wildtype", NA)),
             codel = ifelse(cl$Codel_status == "Codel", "Codel", ifelse(cl$Codel_status == "Non-codel", "Noncodel", NA)),
             mgmt = ifelse(cl$MGMT_status == "methylated", "Methylated", ifelse(cl$MGMT_status == "un-methylated", "Unmethylated", NA)),
             prs = as.character(cl$PRS_type))
}
b1_cov <- cg_cov(cgga_b1_clin, cgga_b1_dat$sample)
b2_cov <- cg_cov(cgga_b2_clin, cgga_b2_dat$sample)
cov_list <- list(TCGA = tc_cov, CGGA_b1 = b1_cov, CGGA_b2 = b2_cov)
for (k in names(cov_list)) { cat(k, "\n"); print(sapply(cov_list[[k]][, -1], function(v) sum(!is.na(v)))) }

cohorts$TCGA$expr <- tcga_log
cohorts_raw <- cohorts; cohorts_raw$TCGA$expr <- tcga_raw

cox_one <- function(dat, formula) {
  f <- tryCatch(coxph(formula, data = dat), error = function(e) NULL)
  if (is.null(f)) return(c(coef = NA, se = NA, p = NA))
  s <- summary(f)$coefficients
  c(coef = s["expr", "coef"], se = s["expr", "se(coef)"], p = s["expr", "Pr(>|z|)"])
}

get_dat <- function(coh, gene, cov = NULL) {
  if (!(gene %in% rownames(coh$expr))) return(NULL)
  d <- coh$clin
  d$expr_raw <- as.numeric(coh$expr[gene, match(d$sample, colnames(coh$expr))])
  d <- d[!is.na(d$expr_raw) & !is.na(d$OS_time) & !is.na(d$OS_event), ]
  if (!is.null(cov)) d <- merge(d, cov, by = "sample")
  if (nrow(d) < 10 || sd(d$expr_raw) == 0) return(NULL)
  d$expr <- as.numeric(scale(d$expr_raw))
  d
}

per_cohort <- function(coh_list, genes, mode = c("uni", "idh_mut", "idh_wt", "interaction", "multi")) {
  mode <- match.arg(mode)
  out <- list()
  for (cn in names(coh_list)) {
    cov <- cov_list[[cn]]
    if (mode != "uni" && is.null(cov)) next
    for (g in genes) {
      d <- get_dat(coh_list[[cn]], g, if (mode == "uni") NULL else cov)
      if (is.null(d)) next
      if (mode %in% c("idh_mut", "idh_wt")) {
        d <- d[!is.na(d$idh) & d$idh == ifelse(mode == "idh_mut", "Mutant", "Wildtype"), ]
        if (nrow(d) < 20) next
        d$expr <- as.numeric(scale(d$expr_raw))
        r <- cox_one(d, Surv(OS_time, OS_event) ~ expr)
      } else if (mode == "interaction") {
        d <- d[!is.na(d$idh), ]
        d$idhwt <- as.integer(d$idh == "Wildtype")
        f <- tryCatch(coxph(Surv(OS_time, OS_event) ~ expr * idhwt, data = d), error = function(e) NULL)
        if (is.null(f)) next
        s <- summary(f)$coefficients
        r <- c(coef = s["expr:idhwt", "coef"], se = s["expr:idhwt", "se(coef)"], p = s["expr:idhwt", "Pr(>|z|)"])
      } else if (mode == "multi") {
        d <- d[complete.cases(d[, c("age", "grade", "idh", "codel")]), ]
        d$codel[d$idh == "Wildtype"] <- "Noncodel"
        r <- cox_one(d, Surv(OS_time, OS_event) ~ expr + age + grade + idh + codel)
      } else {
        r <- cox_one(d, Surv(OS_time, OS_event) ~ expr)
      }
      out[[length(out) + 1]] <- data.frame(cohort = cn, gene = g, n = nrow(d), events = sum(d$OS_event),
                                           coef = r[["coef"]], se = r[["se"]], p = r[["p"]])
    }
  }
  do.call(rbind, out)
}

pool <- function(pc) {
  do.call(rbind, lapply(split(pc, pc$gene), function(x) {
    x <- x[is.finite(x$coef) & is.finite(x$se), ]
    if (nrow(x) < 2) return(NULL)
    m <- tryCatch(rma(yi = x$coef, sei = x$se, method = "REML", control = list(maxiter = 1000)),
                  error = function(e) rma(yi = x$coef, sei = x$se, method = "DL"))
    pr <- predict(m)
    loo <- if (nrow(x) >= 3) sapply(seq_len(nrow(x)), function(i)
      exp(coef(rma(yi = x$coef[-i], sei = x$se[-i], method = "DL")))) else NA
    data.frame(gene = x$gene[1], k = nrow(x), n = sum(x$n), HR = exp(m$b[1]),
               lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2, Q_p = m$QEp,
               PI_lo = exp(pr$pi.lb), PI_hi = exp(pr$pi.ub),
               same_direction = all(sign(x$coef) == sign(m$b[1])),
               n_cohorts_nominal = sum(x$p < 0.05 & sign(x$coef) == sign(m$b[1])),
               LOO_min = min(loo), LOO_max = max(loo))
  }))
}

# ---- run ----
res <- list()
pc_uni     <- per_cohort(cohorts, genes78, "uni");          res$uni <- pool(pc_uni)
pc_uni_raw <- per_cohort(cohorts_raw, genes78, "uni");      res$uni_rawTPM <- pool(pc_uni_raw)
pc_mut     <- per_cohort(cohorts[1:3], genes78, "idh_mut"); res$idh_mut <- pool(pc_mut)
pc_wt      <- per_cohort(cohorts[1:3], genes78, "idh_wt");  res$idh_wt <- pool(pc_wt)
pc_int     <- per_cohort(cohorts[1:3], genes78, "interaction"); res$interaction <- pool(pc_int)
pc_multi   <- per_cohort(cohorts[1:3], genes78, "multi");   res$multivariable <- pool(pc_multi)

for (nm in names(res)) {
  r <- res[[nm]]; r$padj <- p.adjust(r$p, "BH")
  # reproducibility rank: prediction interval excludes 1, then by |log HR| / heterogeneity
  r$PI_excludes_null <- (r$PI_lo > 1) | (r$PI_hi < 1)
  r <- r[order(-r$PI_excludes_null, r$p), ]
  r$rank_by_p <- rank(r$p)
  res[[nm]] <- r
  write.csv(r, file.path(OUT_DIR, sprintf("meta78_%s.csv", nm)), row.names = FALSE)
}
write.csv(rbind(cbind(set = "uni", pc_uni), cbind(set = "uni_rawTPM", pc_uni_raw), cbind(set = "idh_mut", pc_mut),
                cbind(set = "idh_wt", pc_wt), cbind(set = "interaction", pc_int), cbind(set = "multivariable", pc_multi)),
          file.path(OUT_DIR, "meta78_per_cohort.csv"), row.names = FALSE)

# ---- summary: where does CASP4 rank? ----
summ <- do.call(rbind, lapply(names(res), function(nm) {
  r <- res[[nm]]; i <- which(r$gene == "CASP4")
  data.frame(analysis = nm, n_genes = nrow(r), n_PI_excl_null = sum(r$PI_excludes_null),
             n_padj05 = sum(r$padj < 0.05),
             CASP4_HR = r$HR[i], CASP4_lo = r$lo[i], CASP4_hi = r$hi[i], CASP4_p = r$p[i], CASP4_I2 = r$I2[i],
             CASP4_PI = sprintf("%.2f-%.2f", r$PI_lo[i], r$PI_hi[i]), CASP4_rank_by_p = r$rank_by_p[i],
             top5_by_p = paste(head(r$gene[order(r$p)], 5), collapse = ";"))
}))
write.csv(summ, file.path(OUT_DIR, "meta78_CASP4_rank_summary.csv"), row.names = FALSE)
print(summ)
cat("\nTop 15, univariable (log scale):\n")
print(head(res$uni[order(res$uni$p), c("gene", "HR", "lo", "hi", "p", "I2", "PI_lo", "PI_hi", "same_direction", "n_cohorts_nominal")], 15), digits = 3)
cat("\nTop 15, multivariable:\n")
print(head(res$multivariable[order(res$multivariable$p), c("gene", "HR", "lo", "hi", "p", "I2", "PI_lo", "PI_hi")], 15), digits = 3)
save(res, pc_uni, pc_multi, file = file.path(OUT_DIR, "meta78_objects.RData"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))

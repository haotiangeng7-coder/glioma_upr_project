###############################################################################
# T3: formal Bayesian deconvolution (BayesPrism) to obtain tumor-cell-specific
# expression in bulk IDH-wildtype grade 4 tumors, then re-test whether
# tumor-intrinsic UPR activity is coupled to the TGF-beta axis (manuscript 3.4).
#
# Reference : GSE182109 10x raw counts annotated by T1 (cell_type), malignant
#             cells given patient-specific states (BayesPrism recommendation)
# Mixtures  : TCGA STAR unstranded counts and CGGA batch 1 / batch 2 RSEM counts,
#             IDH-wildtype grade 4, one record per patient
# Outputs   : r3_results/T3_bayesprism/
#   theta_<cohort>.csv             cell-type fractions
#   Z_malignant_<cohort>.rds       malignant-cell expression (samples x genes)
#   scores_<cohort>.csv            malignant-intrinsic UPR, malignant TGFB1-3, TAM UPR, bulk TGFB1-3 ...
#   coupling_per_cohort.csv / coupling_pooled.csv
# Resources : ~64-128 GB RAM, N_CORES cores; runtime hours per cohort.
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
suppressPackageStartupMessages({library(BayesPrism); library(Seurat); library(Matrix); library(metafor)})
source("r3_scripts/helpers.R")
N_CORES <- as.integer(Sys.getenv("N_CORES", "16"))
OUT <- "r3_results/T3_bayesprism"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(42)

# ---- reference ----
obj <- readRDS("results/GSE182109_validation/gse182109_seu.rds")
obj <- tryCatch(JoinLayers(obj, assay = "RNA"), error = function(e) obj)
cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
ct <- as.character(obj$cell_type); smp <- sub("_[ACGTN]+-1$", "", colnames(obj))
keep_types <- names(which(table(ct) >= 50))
# cap 300 cells per (sample, type) to keep the reference tractable
idx <- unlist(lapply(split(seq_along(ct), paste(smp, ct)), function(i) if (length(i) > 300) sample(i, 300) else i))
idx <- idx[ct[idx] %in% keep_types]
sc.dat <- t(as.matrix(cnt[, idx]))                          # cells x genes
cell.type.labels <- ct[idx]
cell.state.labels <- ifelse(cell.type.labels == "Malignant", paste0("Malignant_", smp[idx]), cell.type.labels)
cat(sprintf("Reference: %d cells x %d genes\n", nrow(sc.dat), ncol(sc.dat))); print(table(cell.type.labels))
sc.dat <- cleanup.genes(input = sc.dat, input.type = "count.matrix", species = "hs",
                        gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"), exp.cells = 5)
sc.dat <- select.gene.type(sc.dat, gene.type = "protein_coding")

# ---- mixtures ----
pick <- function(x) { x$ord <- match(x$sample_code, c("01A", "01B", "01C", "02A", "02B")); x <- x[order(x$patient, x$ord), ]; x[!duplicated(x$patient), ] }
load("data/processed/tcga_glioma_expression.RData")            # expr_counts_symbol
tsc <- read.csv("r3_results/01_tcga_confounding/tcga_sample_level_scores.csv")
tsc <- pick(tsc[tsc$IDH %in% "WT" & tsc$grade %in% "G4", ])
load("data/processed/cgga_data.RData")
cg <- function(o) { k <- o$clinical$Sample_ID[o$clinical$IDH_status %in% "Wildtype" & o$clinical$Grade %in% "WHO IV"]; o$expr[, intersect(k, colnames(o$expr))] }
mixtures <- list(TCGA = expr_counts_symbol[, tsc$barcode], CGGA_b1 = cg(cgga_b1), CGGA_b2 = cg(cgga_b2))
covars <- read.csv("r3_results/07_cgga_replication/idhwt_g4_scores_3cohorts.csv")   # bulk scores + ESTIMATE, age, hypoxia

upr77 <- setdiff(UPR_broad_genes, "VEGFA")
res <- list()
for (co in names(mixtures)) {
  bk <- t(round(mixtures[[co]]))                                # samples x genes
  pr <- new.prism(reference = sc.dat, mixture = bk, input.type = "count.matrix",
                  cell.type.labels = cell.type.labels, cell.state.labels = cell.state.labels,
                  key = "Malignant", outlier.cut = 0.01, outlier.fraction = 0.1)
  bp <- run.prism(prism = pr, n.cores = N_CORES)
  saveRDS(bp, file.path(OUT, sprintf("bp_%s.rds", co)))
  theta <- get.fraction(bp = bp, which.theta = "final", state.or.type = "type")
  write.csv(theta, file.path(OUT, sprintf("theta_%s.csv", co)))
  zl <- function(cell) { z <- get.exp(bp = bp, state.or.type = "type", cell.name = cell); log2(z / rowSums(z) * 1e6 + 1) }
  Zm <- zl("Malignant"); saveRDS(Zm, file.path(OUT, sprintf("Z_malignant_%s.rds", co)))
  Zt <- if ("TAM" %in% colnames(theta)) zl("TAM") else NULL
  s_m <- score_sets(t(Zm), list(UPR_mal = upr77, TGFB_mal = c("TGFB1", "TGFB2", "TGFB3"), Hypoxia_mal = HYPOXIA_genes))
  d <- data.frame(sample = rownames(Zm), s_m, malignant_fraction = theta[rownames(Zm), "Malignant"])
  if (!is.null(Zt)) d$UPR_TAM <- score_sets(t(Zt), list(UPR_TAM = upr77))[rownames(Zm), "UPR_TAM"]
  cv <- covars[covars$cohort == co, ]
  d <- merge(d, cv[, c("sample", "Excl_TGFBonly", "Excl_noVEGFA", "Antigen_presentation", "ESTIMATE", "age", "Hypoxia", "prs")], by = "sample")
  write.csv(d, file.path(OUT, sprintf("scores_%s.csv", co)), row.names = FALSE)
  rk <- function(v) rank(v) / length(v)
  for (y in c("Excl_TGFBonly", "TGFB_mal", "Excl_noVEGFA", "Antigen_presentation")) {
    f <- paste0("rk(", y, ") ~ rk(UPR_mal) + rk(malignant_fraction) + age + rk(Hypoxia)",
                if (!is.null(d$UPR_TAM)) " + rk(UPR_TAM)" else "", if (length(unique(d$prs)) > 1) " + prs" else "")
    s <- summary(lm(as.formula(f), data = d))$coefficients
    res[[length(res) + 1]] <- data.frame(cohort = co, outcome = y, n = nrow(d), beta = s[2, 1], se = s[2, 2], p = s[2, 4], model = f)
  }
}
res <- do.call(rbind, res); write.csv(res, file.path(OUT, "coupling_per_cohort.csv"), row.names = FALSE)
pooled <- do.call(rbind, lapply(split(res, res$outcome), function(x) { m <- rma(yi = x$beta, sei = x$se, method = "REML")
  data.frame(outcome = x$outcome[1], k = nrow(x), n = sum(x$n), beta = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2) }))
write.csv(pooled, file.path(OUT, "coupling_pooled.csv"), row.names = FALSE); print(pooled)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

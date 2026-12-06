###############################################################################
# 03_cell_of_origin.R  (Revision 3)
# Question: bulk "UPR-high" could reflect more TAM / endothelial cells (the two
# compartments with the highest single-cell UPR scores) rather than tumour-cell
# ER stress. (a) attribute each of the 78 UPR genes to its dominant cell type in
# GSE131928 (both Smart-seq2 and 10x, sample-level pseudobulk to avoid treating
# cells as replicates); (b) split the UPR set into malignant-enriched and
# microenvironment-enriched genes; (c) in TCGA, test which half carries the
# immune-exclusion / antigen-presentation associations and the prognostic signal.
# NOTE: this is a marker-attribution approach; a full Bayesian deconvolution
# (BayesPrism / InstaPrism) is still recommended and is left for another machine.
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
source("r3_scripts/helpers.R")
suppressPackageStartupMessages({library(data.table); library(survival); library(ggplot2)})
OUT <- "r3_results/03_cell_of_origin"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

ann <- read.csv("data/processed/gse131928_percell_annotation_S2.csv")
ann$platform <- ifelse(grepl("_10X$", ann$cell_id), "10X", "SS2")
ann$cell <- sub("_(10X|Smart-seq2)$", "", ann$cell_id)
ann$sample <- ifelse(ann$platform == "10X", sub("_.*", "", ann$cell), sub("-.*", "", ann$cell))
genes_keep <- unique(c(UPR_broad_genes, EXCL7, "PTPRC", "CD68", "PECAM1", "SOX2", "OLIG2", "GFAP"))

read_sc <- function(f, cells) {
  m <- fread(f, data.table = FALSE)
  m <- m[m$GENE %in% genes_keep, ]
  rownames(m) <- m$GENE; m <- as.matrix(m[, -1])
  m[, intersect(colnames(m), cells), drop = FALSE]
}
ss2 <- read_sc("data/raw/scRNA/GSE131928/GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz", ann$cell[ann$platform == "SS2"])
x10 <- read_sc("data/raw/scRNA/GSE131928/GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz", ann$cell[ann$platform == "10X"])
cat(sprintf("SS2: %d genes x %d cells; 10X: %d genes x %d cells\n", nrow(ss2), ncol(ss2), nrow(x10), ncol(x10)))

# sample-level pseudobulk mean (linear scale) per cell type, then median across samples
pb <- function(m, plat) {
  a <- ann[ann$platform == plat, ]; a <- a[match(colnames(m), a$cell), ]
  lin <- if (plat == "SS2") 10 * (2^m - 1) else m          # SS2 file is log2(TPM/10+1); 10X file is linear TPM
  grp <- paste(a$sample, a$celltype, sep = "|")
  ok <- names(which(table(grp) >= 10))                    # sample x cell type with >= 10 cells
  s <- sapply(ok, function(g) rowMeans(lin[, grp == g, drop = FALSE]))
  ct <- sub(".*\\|", "", colnames(s))
  med <- sapply(split(seq_along(ct), ct), function(i) apply(s[, i, drop = FALSE], 1, median))
  list(median = med, n_samples = table(ct))
}
p_ss2 <- pb(ss2, "SS2"); p_10x <- pb(x10, "10X")
print(p_ss2$n_samples); print(p_10x$n_samples)

attrib <- function(med, plat) {
  g <- intersect(rownames(med), c(UPR_broad_genes, EXCL7))
  med <- med[g, , drop = FALSE]
  spec <- med / rowSums(med)
  micro <- intersect(colnames(med), c("TAM", "Microglia", "Endothelial", "DC"))
  data.frame(platform = plat, gene = g, top_celltype = colnames(med)[apply(med, 1, which.max)],
             malignant_share = spec[, "Malignant"],
             myeloid_endo_share = rowSums(spec[, micro, drop = FALSE]),
             malignant_vs_best_TME = med[, "Malignant"] / apply(med[, micro, drop = FALSE], 1, max))
}
write.csv(round(p_ss2$median, 3), file.path(OUT, "pseudobulk_median_SS2.csv"))
write.csv(round(p_10x$median, 3), file.path(OUT, "pseudobulk_median_10X.csv"))
at <- rbind(attrib(p_ss2$median, "SS2"), attrib(p_10x$median, "10X"))
write.csv(at, file.path(OUT, "upr_gene_cell_type_attribution.csv"), row.names = FALSE)

# consensus class: malignant-enriched if malignant >= best TME compartment on both platforms (log2 ratio > 0)
w <- reshape(at[, c("platform", "gene", "malignant_vs_best_TME", "top_celltype")], idvar = "gene",
             timevar = "platform", direction = "wide")
w$lr_SS2 <- log2(w$malignant_vs_best_TME.SS2); w$lr_10X <- log2(w$malignant_vs_best_TME.10X)
w$class <- ifelse(w$lr_SS2 > 0 & w$lr_10X > 0, "Malignant-enriched",
           ifelse(w$lr_SS2 < 0 & w$lr_10X < 0, "TME-enriched", "Discordant"))
w$in_UPR78 <- w$gene %in% UPR_broad_genes
write.csv(w, file.path(OUT, "upr_gene_class.csv"), row.names = FALSE)
cat("\nUPR78 classes:\n"); print(table(w$class[w$in_UPR78]))
cat("\nKey genes:\n"); print(w[w$gene %in% c("CASP4", "VEGFA", "XBP1", "PDIA4", "ATF4", "DDIT3", "HSPA5", "BLOC1S1", "TGFB1", "TGFB2", "IL10", "WNT5A"),
                               c("gene", "top_celltype.SS2", "top_celltype.10X", "lr_SS2", "lr_10X", "class")], digits = 3)

MAL <- na.omit(w$gene[w$class %in% "Malignant-enriched" & w$in_UPR78 & w$gene != "VEGFA"])
TME <- na.omit(w$gene[w$class %in% "TME-enriched" & w$in_UPR78 & w$gene != "VEGFA"])
writeLines(c(paste("Malignant-enriched:", paste(MAL, collapse = ",")), paste("TME-enriched:", paste(TME, collapse = ","))),
           file.path(OUT, "upr_split_gene_lists.txt"))

# ---- (c) TCGA ----
load("data/processed/tcga_glioma_expression.RData")
d <- read.csv("r3_results/01_tcga_confounding/tcga_sample_level_scores.csv")
expr_log <- log2(expr_tpm_symbol[, d$barcode] + 1)
sp <- score_sets(expr_log, list(UPR_malignant = MAL, UPR_TME = TME))
d$UPR_malignant <- sp[d$barcode, "UPR_malignant"]; d$UPR_TME <- sp[d$barcode, "UPR_TME"]
pick <- function(x){x$ord <- match(x$sample_code, c("01A","01B","01C","02A","02B")); x <- x[order(x$patient,x$ord,x$barcode),]; x[!duplicated(x$patient),]}
pops <- list("IDH-WT G4" = pick(d[d$IDH %in% "WT" & d$grade %in% "G4", ]),
             "IDH-mut G2-3" = pick(d[d$IDH %in% "Mutant" & d$grade %in% c("G2", "G3"), ]),
             "All IDH-WT" = pick(d[d$IDH %in% "WT", ]), "All IDH-mut" = pick(d[d$IDH %in% "Mutant", ]))
rk <- function(v) rank(v) / length(v)
outs <- c("Excl_ssGSEA", "Excl_noVEGFA", "Excl_TGFBonly", "TIDE_Exclusion", "Antigen_presentation", "IFN_gamma", "MCP_CD8")
res <- do.call(rbind, lapply(names(pops), function(p) do.call(rbind, lapply(outs, function(y) {
  x <- pops[[p]]; x <- x[complete.cases(x[, c(y, "ESTIMATE", "age", "Hypoxia")]), ]
  f <- lm(rk(x[[y]]) ~ rk(UPR_malignant) + rk(UPR_TME) + rk(ESTIMATE) + age + rk(Hypoxia), data = x)
  co <- summary(f)$coefficients
  data.frame(population = p, outcome = y, n = nrow(x),
             rho_malignant = cor(x$UPR_malignant, x[[y]], method = "spearman"),
             rho_TME = cor(x$UPR_TME, x[[y]], method = "spearman"),
             beta_malignant_adj = co[2, 1], p_malignant_adj = co[2, 4],
             beta_TME_adj = co[3, 1], p_TME_adj = co[3, 4])
}))))
write.csv(res, file.path(OUT, "tcga_malignant_vs_tme_upr_associations.csv"), row.names = FALSE)
print(res, digits = 3)

# survival: mutually adjusted, IDH-stratified (TCGA patient level)
cl <- clinical_valid[!duplicated(clinical_valid$patient), ]
sv <- do.call(rbind, lapply(names(pops)[3:4], function(p) {
  x <- pops[[p]]; x$time <- cl$OS.time[match(x$patient, cl$patient)]; x$event <- cl$OS[match(x$patient, cl$patient)]
  x <- x[!is.na(x$time) & x$time > 0 & !is.na(x$grade), ]
  f <- coxph(Surv(time, event) ~ scale(UPR_malignant) + scale(UPR_TME) + age + grade, data = x)
  s <- summary(f)$coefficients
  data.frame(population = p, n = nrow(x), term = rownames(s)[1:2], HR = exp(s[1:2, 1]), p = s[1:2, 5])
}))
write.csv(sv, file.path(OUT, "tcga_malignant_vs_tme_upr_survival.csv"), row.names = FALSE)
print(sv, digits = 3)

g <- ggplot(w[w$in_UPR78, ], aes(lr_SS2, lr_10X, colour = class)) + geom_hline(yintercept = 0, lty = 2) +
  geom_vline(xintercept = 0, lty = 2) + geom_point() +
  ggrepel::geom_text_repel(aes(label = gene), size = 2.2, max.overlaps = 30, show.legend = FALSE) + theme_bw(base_size = 9) +
  labs(x = "log2(malignant / best TME compartment), Smart-seq2", y = "log2(malignant / best TME compartment), 10x",
       title = "Cell-of-origin of the 78 UPR genes (GSE131928, sample-level pseudobulk)")
ggsave(file.path(OUT, "upr_gene_cell_of_origin.pdf"), g, width = 7.5, height = 6.5)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

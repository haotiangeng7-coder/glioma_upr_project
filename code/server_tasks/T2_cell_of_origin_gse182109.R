###############################################################################
# T2: replicate the UPR-gene cell-of-origin attribution (r3_scripts/03) in GSE182109
# (independent 10x cohort, raw UMI counts). Requires T1 output.
# Output: r3_results/T2_gse182109_cell_of_origin/
#   upr_gene_class_gse182109.csv  - per-gene log2(malignant / top TME) and class
#   concordance_with_gse131928.csv - agreement with the GSE131928 classes used in the paper
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
load("data/processed/upr_gene_sets.RData")
OUT <- "r3_results/T2_gse182109_cell_of_origin"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS("results/GSE182109_validation/gse182109_seu.rds")
# fixed at run time: the RNA assay has one counts layer per sample; GetAssayData errors on split layers, so join first
obj <- JoinLayers(obj, assay = "RNA"); cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
stopifnot(ncol(cnt) == ncol(obj))
ct <- obj$cell_type
smp <- sub("_[ACGTN]+-1$", "", colnames(obj))            # cell names were prefixed with the sample id at merge
cat("cells per type:\n"); print(table(ct))
genes <- intersect(c(UPR_broad_genes, "TGFB1", "TGFB2", "TGFB3", "VEGFA", "VEGFB", "IL10", "WNT5A"), rownames(cnt))
lib <- Matrix::colSums(cnt)
grp <- paste(smp, ct, sep = "|")
ok <- names(which(table(grp) >= 10))
# sample x cell-type pseudobulk CPM (sum of counts / sum of library sizes), then median across samples
pb <- sapply(ok, function(g) { i <- which(grp == g); Matrix::rowSums(cnt[genes, i, drop = FALSE]) / sum(lib[i]) * 1e6 })
ctype <- sub(".*\\|", "", colnames(pb))
med <- sapply(split(seq_along(ctype), ctype), function(i) apply(pb[, i, drop = FALSE], 1, median))
write.csv(round(med, 3), file.path(OUT, "pseudobulk_median_cpm.csv"))
tme <- intersect(colnames(med), c("TAM", "Microglia", "Endothelial"))
lr <- log2((med[, "Malignant"] + 0.1) / (apply(med[, tme, drop = FALSE], 1, max) + 0.1))
res <- data.frame(gene = rownames(med), top_celltype = colnames(med)[apply(med, 1, which.max)],
                  lr_GSE182109 = lr, class_GSE182109 = ifelse(lr > 0, "Malignant-enriched", "TME-enriched"))
write.csv(res, file.path(OUT, "upr_gene_class_gse182109.csv"), row.names = FALSE)
old <- read.csv("r3_results/03_cell_of_origin/upr_gene_class.csv")
m <- merge(old[old$in_UPR78, c("gene", "class", "lr_SS2", "lr_10X")], res, by = "gene")
m$concordant <- (m$class == "Malignant-enriched" & m$lr_GSE182109 > 0) | (m$class == "TME-enriched" & m$lr_GSE182109 < 0)
write.csv(m, file.path(OUT, "concordance_with_gse131928.csv"), row.names = FALSE)
cat("\nAgreement with GSE131928 classes (Discordant rows excluded):\n")
print(table(m$class, m$class_GSE182109))
cat(sprintf("Spearman lr(10x GSE131928) vs lr(GSE182109): %.2f\n", cor(m$lr_10X, m$lr_GSE182109, method = "spearman", use = "complete.obs")))
print(m[m$gene %in% c("CASP4", "XBP1", "VEGFA", "PHGDH", "PSAT1", "SLC7A1", "EIF2S1", "UGGT1", "KDELR1", "DNAJB11"), ])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

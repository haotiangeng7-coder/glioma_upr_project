# 06: GSE121810 (Cloughesy 2019, recurrent GBM; neoadjuvant pembrolizumab n=14 vs adjuvant-only n=15, tumour
# resected after one neoadjuvant dose vs untreated). Survival is not deposited in GEO, so only the
# on-treatment shift can be tested: does PD-1 exposure move UPR / exclusion / IFN programmes?
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
source("r3_scripts/helpers.R")
OUT <- "r3_results/06_gse121810"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
x <- as.data.frame(readxl::read_excel("data/raw/GSE121810/GSE121810_Prins.PD1NeoAdjv.Jul2018.HUGO.PtID.xlsx"))
x <- x[!duplicated(x$Genes) & !is.na(x$Genes), ]; rownames(x) <- x$Genes; m <- as.matrix(x[, -1])
cpm <- log2(t(t(m) / colSums(m)) * 1e6 + 1)
sm <- readLines(gzfile("data/raw/GSE121810/GSE121810_series_matrix.txt.gz"))
ttl <- gsub('"', "", strsplit(grep("^!Sample_title", sm, value = TRUE), "\t")[[1]][-1])
thr <- gsub('"|therapy: ', "", strsplit(grep("^!Sample_characteristics_ch1", sm, value = TRUE)[1], "\t")[[1]][-1])
arm <- setNames(ifelse(grepl("neoadjuvant", thr), "neoadjuvant", "adjuvant"), paste0("Pt", sub("Patient (\\d+) tumor", "\\1", ttl)))
pid <- sub("_.*", "", colnames(cpm)); grp <- arm[pid]
cls <- read.csv("r3_results/03_cell_of_origin/upr_gene_class.csv")
sets <- c(list(UPR78 = UPR_broad_genes, UPR_TME = cls$gene[cls$class %in% "TME-enriched" & cls$in_UPR78],
               UPR_malignant = cls$gene[cls$class %in% "Malignant-enriched" & cls$in_UPR78], Hypoxia = HYPOXIA_genes),
          excl_variants[c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly")],
          immune_functions[c("Antigen_presentation", "IFN_gamma_response", "Cytolytic_activity")])
sc <- score_sets(cpm, sets)
res <- do.call(rbind, lapply(colnames(sc), function(s) {
  a <- sc[grp == "adjuvant", s]; b <- sc[grp == "neoadjuvant", s]; cd <- cliffs(b, a)
  data.frame(score = s, n_adj = length(a), n_neo = length(b), cliffs_neo_vs_adj = cd[["delta"]], lo = cd[["lo"]], hi = cd[["hi"]],
             p = wilcox.test(b, a)$p.value)
}))
res$padj <- p.adjust(res$p, "BH"); print(res, digits = 3)
cr <- sapply(c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly", "Antigen_presentation", "IFN_gamma_response"), function(y)
  cor(sc[, "UPR_TME"], sc[, y], method = "spearman"))
print(round(cr, 2))
write.csv(res, file.path(OUT, "pd1_arm_shift.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(sc), arm = grp, sc), file.path(OUT, "gse121810_scores.csv"), row.names = FALSE)

# ---- R3 sensitivity (added after GSE182109 replication): only 3 of the 7 malignant-enriched genes
# replicated (PHGDH, PSAT1, DNAJB11); re-test the arm shift with those genes and with the 77-gene set ----
s3 <- score_sets(cpm, list(UPR_malignant_replicated3 = c("PHGDH", "PSAT1", "DNAJB11"), UPR77 = setdiff(UPR_broad_genes, "VEGFA")))
sens <- do.call(rbind, lapply(colnames(s3), function(s) {
  a <- s3[grp == "adjuvant", s]; b <- s3[grp == "neoadjuvant", s]; cd <- cliffs(b, a)
  data.frame(score = s, n_adj = length(a), n_neo = length(b), cliffs_neo_vs_adj = cd[["delta"]], lo = cd[["lo"]], hi = cd[["hi"]],
             p = wilcox.test(b, a)$p.value, padj = NA)
}))
print(sens, digits = 3)
write.csv(sens, file.path(OUT, "pd1_arm_shift_sensitivity.csv"), row.names = FALSE)

###############################################################################
# 05_cptac_protein.R  (Revision 3)
# Protein-level checks in CPTAC glioblastoma (Wang et al. 2021, LinkedOmics tables;
# IDH1-R132H cases removed -> IDH-wildtype GBM):
#  1. Does CASP4 protein track myeloid proteins (compartment reading of CASP4)?
#  2. Does a protein-level UPR score track antigen-presentation proteins
#     (the most robust transcript-level association)?
#  3. Does p-eIF2a (EIF2S1 S52 phosphosite, i.e. S51 of the mature protein; residual
#     after regressing on total EIF2S1 protein) - a direct PERK/ISR activity readout -
#     track UPR transcripts, antigen presentation, myeloid and exclusion-ligand proteins?
#  4. Are the exclusion ligands (TGFB1/2, VEGFA, WNT5A) detectable and do they follow UPR?
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
source("r3_scripts/helpers.R")
OUT <- "r3_results/05_cptac"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) { x <- data.table::fread(f, data.table = FALSE); rownames(x) <- x[[1]]; as.matrix(x[, -1]) }
prot <- rd("data/raw/CPTAC/HS_CPTAC_GBM_proteome_mssm_per_gene.cct")
phos <- rd("data/raw/CPTAC/HS_CPTAC_GBM_phosphoproteome_mssm_site.cct")
rna  <- rd("data/raw/CPTAC/HS_CPTAC_GBM_rnaseq_fpkm_uq_log2.cct")
maf <- data.table::fread("data/raw/CPTAC/somatic.maf.gz", data.table = FALSE, select = c("Hugo_Symbol", "Tumor_Sample_Barcode", "HGVSp_Short"))
idhmut <- unique(sub("_T$", "", maf$Tumor_Sample_Barcode[maf$Hugo_Symbol == "IDH1" & maf$HGVSp_Short == "p.R132H"]))
cases <- setdiff(Reduce(intersect, list(colnames(prot), colnames(phos), colnames(rna))), idhmut)
cat(sprintf("CPTAC GBM: %d cases with RNA+protein+phospho after removing %d IDH1-R132H\n", length(cases), length(idhmut)))
prot <- prot[, cases]; phos <- phos[, cases]; rna <- rna[, cases]

zrow <- function(m) t(scale(t(m)))
setscore <- function(m, genes, min_n = 3) {
  g <- intersect(genes, rownames(m)); g <- g[rowSums(!is.na(m[g, , drop = FALSE])) >= 0.8 * ncol(m)]
  if (length(g) < min_n) return(list(score = rep(NA, ncol(m)), n = length(g)))
  list(score = colMeans(zrow(m[g, , drop = FALSE]), na.rm = TRUE), n = length(g), genes = g)
}
cls <- read.csv("r3_results/03_cell_of_origin/upr_gene_class.csv")
sets <- list(UPR78 = UPR_broad_genes, UPR_TME = cls$gene[cls$class %in% "TME-enriched" & cls$in_UPR78],
             UPR_malignant = cls$gene[cls$class %in% "Malignant-enriched" & cls$in_UPR78],
             AntigenPres = immune_functions$Antigen_presentation,
             Myeloid = c("CD14", "CD163", "ITGAM", "AIF1", "CD68", "MRC1", "FCGR3A", "CSF1R", "LYZ", "MSR1"),
             IFNG = immune_functions$IFN_gamma_response, Hypoxia = HYPOXIA_genes)
ps <- lapply(sets, function(s) setscore(prot, s)); rs <- lapply(sets, function(s) setscore(rna, s))
cat("Proteins scored per set:\n"); print(sapply(ps, `[[`, "n"))
d <- data.frame(case = cases, sapply(ps, `[[`, "score"))
colnames(d)[-1] <- paste0("prot_", names(sets))
d <- cbind(d, setNames(as.data.frame(sapply(rs, `[[`, "score")), paste0("rna_", names(sets))))
for (g in c("CASP4", "TGFB1", "TGFB2", "VEGFA", "WNT5A", "CD8A", "PTPRC", "HSPA5", "PDIA4", "CD274"))
  d[[paste0("p_", g)]] <- if (g %in% rownames(prot)) prot[g, cases] else NA
for (g in c("CASP4", "VEGFA", "TGFB1")) d[[paste0("r_", g)]] <- rna[g, cases]
site <- grep("^EIF2S1-S52", rownames(phos), value = TRUE)[1]
d$phos_eIF2a_S52 <- phos[site, cases]
d$p_EIF2S1 <- prot["EIF2S1", cases]
ok <- !is.na(d$phos_eIF2a_S52) & !is.na(d$p_EIF2S1)
d$eIF2a_S52_resid <- NA; d$eIF2a_S52_resid[ok] <- resid(lm(phos_eIF2a_S52 ~ p_EIF2S1, data = d[ok, ]))
cat(sprintf("p-eIF2a site %s measured in %d/%d cases\n", site, sum(ok), length(cases)))
write.csv(d, file.path(OUT, "cptac_case_scores.csv"), row.names = FALSE)

pairs <- list(
  c("p_CASP4", "prot_Myeloid"), c("p_CASP4", "p_PTPRC"), c("r_CASP4", "p_CASP4"),
  c("prot_UPR78", "prot_AntigenPres"), c("prot_UPR_TME", "prot_AntigenPres"), c("prot_UPR_malignant", "prot_AntigenPres"),
  c("prot_UPR78", "prot_Myeloid"), c("prot_UPR_TME", "prot_Myeloid"), c("prot_UPR_malignant", "prot_Myeloid"),
  c("prot_UPR78", "rna_UPR78"), c("prot_UPR78", "p_TGFB1"), c("prot_UPR78", "p_TGFB2"), c("prot_UPR78", "p_VEGFA"),
  c("prot_UPR78", "p_WNT5A"), c("prot_UPR78", "p_CD8A"), c("prot_UPR78", "prot_Hypoxia"),
  c("eIF2a_S52_resid", "rna_UPR78"), c("eIF2a_S52_resid", "prot_UPR78"), c("eIF2a_S52_resid", "prot_AntigenPres"),
  c("eIF2a_S52_resid", "prot_Myeloid"), c("eIF2a_S52_resid", "p_TGFB1"), c("eIF2a_S52_resid", "p_VEGFA"),
  c("eIF2a_S52_resid", "p_CD8A"), c("eIF2a_S52_resid", "prot_Hypoxia"), c("eIF2a_S52_resid", "rna_UPR_malignant"))
cor_tab <- do.call(rbind, lapply(pairs, function(p) {
  x <- d[[p[1]]]; y <- d[[p[2]]]; k <- !is.na(x) & !is.na(y)
  if (sum(k) < 15) return(data.frame(x = p[1], y = p[2], n = sum(k), rho = NA, p = NA))
  ct <- cor.test(x[k], y[k], method = "spearman", exact = FALSE)
  data.frame(x = p[1], y = p[2], n = sum(k), rho = unname(ct$estimate), p = ct$p.value)
}))
cor_tab$padj <- p.adjust(cor_tab$p, "BH")
write.csv(cor_tab, file.path(OUT, "cptac_protein_correlations.csv"), row.names = FALSE)
print(cor_tab, digits = 3)

# partial: protein UPR vs antigen presentation adjusting for myeloid protein content
k <- complete.cases(d[, c("prot_UPR78", "prot_AntigenPres", "prot_Myeloid")])
pc <- ppcor::pcor.test(d$prot_UPR78[k], d$prot_AntigenPres[k], d$prot_Myeloid[k], method = "spearman")
pc2 <- ppcor::pcor.test(d$p_CASP4[k], d$prot_AntigenPres[k], d$prot_Myeloid[k], method = "spearman")
part <- data.frame(test = c("UPR78 prot ~ AntigenPres prot | Myeloid prot", "CASP4 prot ~ AntigenPres prot | Myeloid prot"),
                   n = sum(k), partial_rho = c(pc$estimate, pc2$estimate), p = c(pc$p.value, pc2$p.value))
write.csv(part, file.path(OUT, "cptac_partial_correlations.csv"), row.names = FALSE)
print(part)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
# TGFB1 protein coupling: is it explained by myeloid content / hypoxia?
k <- complete.cases(d[, c("prot_UPR78", "p_TGFB1", "prot_Myeloid", "prot_Hypoxia", "prot_UPR_malignant", "prot_UPR_TME")])
pt <- do.call(rbind, lapply(c("prot_UPR78", "prot_UPR_TME", "prot_UPR_malignant"), function(u) {
  a <- ppcor::pcor.test(d[[u]][k], d$p_TGFB1[k], d[k, c("prot_Myeloid", "prot_Hypoxia")], method = "spearman")
  data.frame(test = paste(u, "~ TGFB1 prot | Myeloid + Hypoxia prot"), n = sum(k), partial_rho = a$estimate, p = a$p.value)
}))
print(pt); write.csv(pt, file.path(OUT, "cptac_tgfb1_partial.csv"), row.names = FALSE)

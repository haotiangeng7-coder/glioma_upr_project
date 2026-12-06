# helpers.R — shared gene sets and utilities for Revision 3 analyses
suppressPackageStartupMessages({library(GSVA); library(dplyr)})
set.seed(42)
immune_cell_markers <- list(
  "Activated B cell" = c("BLK", "CD19", "FAM30A", "FCRL2", "MS4A1", "PNOC", "SPIB", "TCL1A"),
  "Activated CD4 T cell" = c("DPP4", "ICOS", "IL2RA", "IL4R", "OAS1", "UBE2L6"),
  "Activated CD8 T cell" = c("CD8A", "CD8B", "EOMES", "GZMA", "GZMB", "IFNG", "PRF1"),
  "Central memory CD4 T cell" = c("AQP3", "CD28", "CCR7", "IL7R"),
  "Central memory CD8 T cell" = c("CCR7", "CD8A", "SELL"),
  "Effector memory CD4 T cell" = c("CCL5", "CXCR3", "GZMK", "NKG7"),
  "Effector memory CD8 T cell" = c("CD8A", "GZMA", "GZMK", "NKG7"),
  "Gamma delta T cell" = c("CD160", "KLRC3", "TRDC", "TRGC1", "TRGC2"),
  "Immature B cell" = c("CD19", "CD79A", "CD79B", "IGHM", "MME"),
  "Macrophage" = c("CD14", "CD68", "CSF1R", "ITGAM", "MSR1"),
  "MDSC" = c("ARG1", "CD33", "ITGAM", "S100A8", "S100A9"),
  "Monocyte" = c("CD14", "CSF1R", "FCGR1A", "LYZ", "VCAN"),
  "Natural killer cell" = c("FCER1G", "GNLY", "KLRB1", "KLRD1", "KLRF1", "NCAM1", "NKG7"),
  "Natural killer T cell" = c("CD160", "CD244", "NKG7", "ZBTB16"),
  "Plasmacytoid dendritic cell" = c("CLEC4C", "IL3RA", "IRF7", "LILRA4", "NRP1"),
  "Regulatory T cell" = c("CTLA4", "FOXP3", "IL2RA", "IKZF2"),
  "T follicular helper cell" = c("BCL6", "CD200", "CXCL13", "CXCR5", "ICOS", "PDCD1"),
  "Type 1 T helper cell" = c("IFNG", "STAT1", "STAT4", "TBX21"),
  "Type 2 T helper cell" = c("GATA3", "IL13", "IL4", "IL5", "STAT6"),
  "Type 17 T helper cell" = c("IL17A", "IL17F", "IL22", "RORC"),
  "Mast cell" = c("CPA3", "HDC", "KIT", "MS4A2", "TPSAB1", "TPSB2"),
  "Eosinophil" = c("CCR3", "CLC", "EPX", "PRG2", "SIGLEC8"),
  "Neutrophil" = c("CEACAM3", "CSF3R", "ELANE", "FCGR3B", "S100A12"),
  "Activated dendritic cell" = c("BATF3", "CD1C", "CLEC10A", "FCER1A", "HLA-DQA1"),
  "Immature dendritic cell" = c("CCR6", "CD1A", "CD1E"),
  "Type 1 IFN Response" = c("IFI35", "IFI44", "IFIT1", "IFIT3", "MX1", "OAS1"),
  "Type 2 IFN Response" = c("CXCL10", "CXCL9", "GBP1", "IDO1", "IFNG", "STAT1")
)
immune_functions <- list(
  Cytolytic_activity = c("GZMA", "GZMB", "PRF1", "GNLY", "NKG7",
                         "GZMK", "GZMH", "KLRK1"),
  Antigen_presentation = c("HLA-A", "HLA-B", "HLA-C", "B2M",
                           "TAP1", "TAP2", "TAPBP",
                           "PSMB8", "PSMB9", "PSME1", "PSME2"),
  T_cell_activation = c("CD3D", "CD3E", "CD3G", "CD28", "ICOS",
                         "LCK", "ZAP70", "ITK", "CD247"),
  IFN_gamma_response = c("IFNG", "IFNGR1", "IFNGR2", "STAT1",
                          "IRF1", "GBP1", "GBP2", "CXCL9", "CXCL10"),
  Immune_exclusion = c("TGFB1", "TGFB2", "TGFB3",
                       "VEGFA", "VEGFB", "IL10", "WNT5A"),
  T_cell_exhaustion = c("PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4",
                         "TOX", "TOX2", "ENTPD1", "LAYN"),
  Immunosuppression = c("CD274", "IDO1", "ARG1", "IL10", "TGFB1",
                         "FOXP3", "CD33", "SIGLEC15")
)

load("data/processed/upr_gene_sets.RData")  # UPR_broad_genes, IRE1_XBP1_genes, PERK_ATF4_genes, ATF6_genes ...
hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
HYPOXIA_genes <- unique(hallmark$gene_symbol[hallmark$gs_name == "HALLMARK_HYPOXIA"])
TGFB_HALLMARK_genes <- unique(hallmark$gene_symbol[hallmark$gs_name == "HALLMARK_TGF_BETA_SIGNALING"])

# Exclusion signature variants
EXCL7 <- immune_functions$Immune_exclusion
excl_variants <- list(
  Excl_original7   = EXCL7,
  Excl_noVEGFA     = setdiff(EXCL7, "VEGFA"),
  Excl_noUPRgenes  = setdiff(EXCL7, UPR_broad_genes),
  Excl_TGFBonly    = c("TGFB1", "TGFB2", "TGFB3"),
  Excl_noVEGF      = setdiff(EXCL7, c("VEGFA", "VEGFB"))
)
for (g in EXCL7) excl_variants[[paste0("Excl_drop_", g)]] <- setdiff(EXCL7, g)

score_sets <- function(expr_log, sets, min_size = 2) {
  sets <- lapply(sets, function(s) intersect(s, rownames(expr_log)))
  sets <- sets[sapply(sets, length) >= min_size]
  t(gsva(ssgseaParam(exprData = as.matrix(expr_log), geneSets = sets, minSize = min_size), verbose = FALSE))
}

cliffs <- function(x, y, nboot = 2000) {
  # positive when x > y
  d <- function(a, b) { o <- outer(a, b, "-"); (sum(o > 0) - sum(o < 0)) / length(o) }
  est <- d(x, y)
  bs <- replicate(nboot, d(sample(x, replace = TRUE), sample(y, replace = TRUE)))
  c(delta = est, lo = unname(quantile(bs, .025)), hi = unname(quantile(bs, .975)))
}

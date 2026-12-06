###############################################################################
# 10_supp_tables.R  (Revision 3) - Supplementary_Tables_R3.xlsx
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
suppressPackageStartupMessages(library(openxlsx))
R <- "r3_results"; D <- "delivery_results"
OUTD <- "r3_manuscript"; dir.create(OUTD, showWarnings = FALSE)
load("data/processed/upr_gene_sets.RData")
cls <- read.csv(file.path(R, "03_cell_of_origin/upr_gene_class.csv"))
genes <- data.frame(gene = UPR_broad_genes,
  arm = sapply(UPR_broad_genes, function(g) paste(c("IRE1-XBP1", "PERK-ATF4", "ATF6")[c(g %in% IRE1_XBP1_genes, g %in% PERK_ATF4_genes, g %in% ATF6_genes)], collapse = ";")),
  cell_of_origin_class = cls$class[match(UPR_broad_genes, cls$gene)],
  log2_malignant_vs_topTME_SS2 = cls$lr_SS2[match(UPR_broad_genes, cls$gene)],
  log2_malignant_vs_topTME_10x = cls$lr_10X[match(UPR_broad_genes, cls$gene)],
  in_7gene_exclusion_signature = UPR_broad_genes %in% c("TGFB1", "TGFB2", "TGFB3", "VEGFA", "VEGFB", "IL10", "WNT5A"))
# Cliff's delta stored as favorable-vs-high-risk; flip so that positive = higher in UPR-high-risk (as in text and Fig 1B)
flip <- function(d) { if ("cliffs_delta" %in% names(d)) { lo <- d$lo; d$cliffs_delta <- -d$cliffs_delta; d$lo <- -d$hi; d$hi <- -lo }; d }
tabs <- list(
  list("S0", "Baseline characteristics of the five bulk transcriptomic cohorts", read.csv(file.path(R, "cohort_characteristics.csv"), check.names = FALSE, header = TRUE)),
  list("S1", "Single-cell cell-type counts, GSE131928 discovery cohort", read.csv(file.path(D, "Part1_SingleCell/annotation/TableS1_celltype_counts.csv"))),
  list("S2", "The 78-gene UPR set: branch membership and single-cell cell-of-origin class", genes),
  list("S3", "Cliff's delta for the exclusion contrast under signature variants (TCGA, 797 aliquot profiles; positive = higher in UPR-high-risk)", flip(read.csv(file.path(R, "01_tcga_confounding/exclusion_variants_cliffs_delta.csv")))),
  list("S4", "Composition of UPR subtypes within IDH strata (grade, Verhaak subtype, 1p/19q, MGMT, pan-glioma methylation cluster)", read.csv(file.path(R, "01_tcga_confounding/minority_group_composition.csv"))),
  list("S5", "Within-IDH adjustment ladder: subtype and continuous-UPR effects on rank-scaled immune readouts", read.csv(file.path(R, "01_tcga_confounding/within_idh_adjusted_models.csv"))),
  list("S6", "Patient-level re-analysis of the exclusion contrast (primary aliquot; per-patient mean; Cliff's delta positive = higher in UPR-high-risk)", flip(read.csv(file.path(R, "01_tcga_confounding/patient_level_exclusion.csv")))),
  list("S7", "Restricted populations (IDH-wildtype grade 4 / grade 2-3; IDH-mutant by 1p/19q; Cliff's delta positive = higher in UPR-high-risk)", flip(read.csv(file.path(R, "01_tcga_confounding/restricted_population_exclusion.csv")))),
  list("S8", "Continuous UPR activity in TCGA IDH-wildtype grade 4 and IDH-mutant grade 2-3, including Verhaak adjustment",
       merge(read.csv(file.path(R, "01_tcga_confounding/continuous_upr_idhwt_gbm.csv")),
             cbind(population = "IDH-WT G4", read.csv(file.path(R, "01_tcga_confounding/continuous_upr_idhwt_gbm_plus_verhaak.csv"))[, c("outcome", "beta_plus_verhaak", "p")]),
             by = c("population", "outcome"), all.x = TRUE)),
  list("S9", "Per-cohort coefficients, IDH-wildtype grade 4 (TCGA, CGGA batch 1, CGGA batch 2)", read.csv(file.path(R, "07_cgga_replication/per_cohort_coefficients.csv"))),
  list("S10", "Random-effects pooled coefficients across the three cohorts (n = 512)", read.csv(file.path(R, "07_cgga_replication/pooled_3cohort_coefficients.csv"))),
  list("S11", "Single-cell attribution of UPR and exclusion genes (sample-level pseudobulk, GSE131928)", read.csv(file.path(R, "03_cell_of_origin/upr_gene_cell_type_attribution.csv"))),
  list("S12", "Malignant- versus TME-derived UPR scores against immune readouts (TCGA)", read.csv(file.path(R, "03_cell_of_origin/tcga_malignant_vs_tme_upr_associations.csv"))),
  list("S13", "Ivy GAP: distribution of scores across anatomic structures (linear mixed models)", read.csv(file.path(R, "04_ivygap/anatomic_distribution.csv"))),
  list("S14", "Ivy GAP: UPR coupling with immune readouts, niche- and hypoxia-adjusted", rbind(
       read.csv(file.path(R, "04_ivygap/upr_coupling_niche_adjusted.csv"))[, c("predictor", "outcome", "model", "beta", "se", "p", "padj")],
       cbind(predictor = "UPR_broad", read.csv(file.path(R, "04_ivygap/upr_coupling_all270_sensitivity.csv"))[, c("outcome", "model", "beta", "se", "p")], padj = NA))),
  list("S15", "CPTAC glioblastoma protein-level correlations (IDH-wildtype, n = 96)", read.csv(file.path(R, "05_cptac/cptac_protein_correlations.csv"))),
  list("S16", "CPTAC partial correlations", rbind(read.csv(file.path(R, "05_cptac/cptac_partial_correlations.csv")), read.csv(file.path(R, "05_cptac/cptac_tgfb1_partial.csv")))),
  list("S17", "Checkpoint genes through successive deconfounding layers", read.csv(file.path(R, "08_checkpoints/checkpoint_layers.csv"))),
  list("S18", "Meta-analysis of 78 UPR genes, univariable, log2 expression (5 cohorts)", read.csv(file.path(R, "02_meta78/meta78_uni.csv"))),
  list("S19", "Meta-analysis of 78 UPR genes, univariable, TCGA on raw TPM (scale used in the first-pass analysis)", read.csv(file.path(R, "02_meta78/meta78_uni_rawTPM.csv"))),
  list("S20", "Meta-analysis within IDH-mutant tumors (3 cohorts)", read.csv(file.path(R, "02_meta78/meta78_idh_mut.csv"))),
  list("S21", "Meta-analysis within IDH-wildtype tumors (3 cohorts)", read.csv(file.path(R, "02_meta78/meta78_idh_wt.csv"))),
  list("S22", "Gene x IDH-wildtype interaction (3 cohorts)", read.csv(file.path(R, "02_meta78/meta78_interaction.csv"))),
  list("S23", "Multivariable meta-analysis (age, grade, IDH, 1p/19q; 3 cohorts)", read.csv(file.path(R, "02_meta78/meta78_multivariable.csv"))),
  list("S24", "Per-cohort Cox estimates for all meta-analyses", read.csv(file.path(R, "02_meta78/meta78_per_cohort.csv"))),
  list("S25", "Prognostic value of continuous UPR activity within IDH-wildtype grade 4 (age-adjusted)", read.csv(file.path(R, "07_cgga_replication/upr_continuous_survival_idhwt_g4.csv"))),
  list("S26", "GSE121810: neoadjuvant pembrolizumab versus adjuvant-only arms (last two rows: sensitivity with the 3 malignant-enriched genes replicated in GSE182109, and with the 77-gene set)", rbind(read.csv(file.path(R, "06_gse121810/pd1_arm_shift.csv")), read.csv(file.path(R, "06_gse121810/pd1_arm_shift_sensitivity.csv")))),
  list("S27", "Single-cell UPR: sample-level re-tests of cell-level contrasts", read.csv(file.path(D, "revision_stats/sample_level_statistics_summary.csv"))),
  list("S28", "Replication of UPR gene cell-of-origin attribution in GSE182109 (log2 malignant / top TME, versus GSE131928)", { x <- read.csv(file.path(R, "T2_gse182109_cell_of_origin/concordance_with_gse131928.csv")); x$lr_10X <- ifelse(is.finite(x$lr_10X), as.character(round(x$lr_10X, 4)), "-Inf (no expression in one cell type)"); x }),
  list("S29", "BayesPrism: malignant-cell UPR against bulk and malignant-cell TGF-beta readouts (per cohort and pooled)", {
       pc <- read.csv(file.path(R, "T3_bayesprism/coupling_per_cohort.csv")); pp <- read.csv(file.path(R, "T3_bayesprism/coupling_pooled.csv"))
       pp <- data.frame(cohort = "Pooled (random effects)", outcome = pp$outcome, n = pp$n, beta = pp$beta, se = NA, p = pp$p, model = sprintf("k = %d; 95%% CI %.3f to %.3f; I2 = %.0f%%", pp$k, pp$lo, pp$hi, pp$I2)); rbind(pc, pp) }),
  list("S30", "Visium (17 glioblastoma sections): per-section UPR-TGFB1-3 and CD8-neighborhood statistics", read.csv(file.path(R, "T4_visium/per_section.csv"))),
  list("S31", "Visium: random-effects pooled estimates across sections", read.csv(file.path(R, "T4_visium/pooled.csv"))),
  list("S32", "Sensitivity analysis with published signatures: curated antigen-presentation and IFN-gamma signatures versus the APM set of Senbabaoglu et al. 2016 (HLA-A, HLA-B, HLA-C, B2M, TAP1, TAP2, TAPBP) and the IFN-gamma 6-gene signature of Ayers et al. 2017 (IDO1, CXCL10, CXCL9, HLA-DRA, STAT1, IFNG). Rows: three-cohort pooled coefficients of continuous UPR activity (IDH-wildtype grade 4; TAP2 and IFNG absent from CGGA), Ivy GAP niche models, and Spearman correlations between curated and published scores",
       { a <- read.csv(file.path(R, "11_published_signatures/pooled_3cohort_coefficients.csv")); a$analysis <- "Three cohorts, pooled"
         b <- read.csv(file.path(R, "11_published_signatures/ivygap_niche_models.csv")); b$analysis <- "Ivy GAP (122 samples, 10 tumors)"
         c <- read.csv(file.path(R, "11_published_signatures/curated_vs_published_correlation.csv")); c$analysis <- "Curated vs published (Spearman rho)"
         plyr::rbind.fill(a[, c("analysis", setdiff(names(a), "analysis"))], b, c) })
)
# labels follow order of first citation in the manuscript (cohort table moved from main text to S1)
for (i in seq_along(tabs)) tabs[[i]][[1]] <- paste0("S", i)
wb <- createWorkbook()
toc <- data.frame(Table = sapply(tabs, `[[`, 1), Caption = sapply(tabs, `[[`, 2), Rows = sapply(tabs, function(t) nrow(t[[3]])))
addWorksheet(wb, "Contents"); writeData(wb, "Contents", toc); setColWidths(wb, "Contents", 1:3, c(8, 120, 8))
for (t in tabs) { addWorksheet(wb, t[[1]]); writeData(wb, t[[1]], t[[2]], startRow = 1); writeData(wb, t[[1]], t[[3]], startRow = 3) }
saveWorkbook(wb, file.path(OUTD, "Supplementary_Tables.xlsx"), overwrite = TRUE)
print(toc[, c("Table", "Rows")])

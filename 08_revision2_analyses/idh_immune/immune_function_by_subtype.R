###############################################################################
# immune_function_by_subtype.R
#
# Why this exists
#   Figure 1E and the Results text report antigen-presentation and IFN-gamma
#   ssGSEA comparisons "by UPR subtype" within each IDH stratum. The only
#   immune-function tables saved in this directory
#   (immune_function_fullcohort/idhwt/idhmut.csv) are grouped by risk_group,
#   not by UPR subtype: idh_stratified_immune_reanalysis.R line 191 sets
#   risk_group as the grouping factor and lines 200-202 test on it. The four
#   adjusted p-values quoted in the manuscript match neither those files nor
#   any other saved table, so the quantity behind Figure 1E has no on-disk
#   provenance.
#
#   The risk_group tables are also the wrong grouping to substitute in:
#   exclusion_purity_sensitivity.csv shows the immune-exclusion contrast
#   survives ESTIMATE adjustment under UPR_subtype grouping (IDH-WT p =
#   0.00178, IDH-mutant p = 0.00188) but collapses under risk_group grouping
#   (0.401 and 0.194). The manuscript's grouping discipline is therefore
#   UPR subtype, and this script recomputes the immune-function panel on that
#   grouping so Figure 1E can be sourced from a saved table.
#
# Method (chosen to be method-identical to the analyses already in this
# directory, changing only the grouping variable)
#   Group comparison: two-sided Wilcoxon rank-sum test (stats::wilcox.test,
#     exact = NULL, i.e. normal approximation with continuity correction at
#     these sample sizes and with ties) on the pre-computed ssGSEA scores in
#     imm_func_scores. Same test as idh_stratified_immune_reanalysis.R.
#   Multiplicity: Benjamini-Hochberg across the 7 immune functions, applied
#     within each stratum. Same as the risk_group version.
#   Effect size: Cliff's delta, oriented positive when UPR-high-risk exceeds
#     UPR-favorable. Same estimator as fix_major_revisions.R.
#   Purity sensitivity: ANCOVA on ranks, exactly as fix_major_revisions.R
#     lines 360-364 -- rank-transform the score within the stratum, then
#     nested-model F test of lm(rank ~ group + ESTIMATEScore) against
#     lm(rank ~ ESTIMATEScore). ESTIMATEScore is used as the purity proxy,
#     as there.
#   Nothing is refit and no score is recomputed; the saved ssGSEA scores are
#   reused.
#
# Input:  data/processed/{upr_gene_sets, tcga_glioma_expression,
#           consensus_clustering_results, risk_model_final,
#           clinical_characterization_results, immune_analysis_results,
#           immunotherapy_prediction_results}.RData
#         results/revision2_idh_immune/immune_function_{fullcohort,idhwt,
#           idhmut}.csv  (read for comparison only, never overwritten)
# Output: results/revision2_idh_immune/immune_function_subtype_{fullcohort,
#           idhwt,idhmut}.csv
#         results/revision2_idh_immune/immune_function_subtype_purity_sensitivity.csv
#         results/revision2_idh_immune/immune_function_grouping_comparison.csv
###############################################################################

source("00_setup/config.R")

suppressPackageStartupMessages({
  library(dplyr)
})

load(file.path(DATA_PROC, "upr_gene_sets.RData"))
load(file.path(DATA_PROC, "tcga_glioma_expression.RData"))
load(file.path(DATA_PROC, "consensus_clustering_results.RData"))
load(file.path(DATA_PROC, "risk_model_final.RData"))
load(file.path(DATA_PROC, "clinical_characterization_results.RData"))
load(file.path(DATA_PROC, "immune_analysis_results.RData"))
load(file.path(DATA_PROC, "immunotherapy_prediction_results.RData"))

set.seed(SEED)
OUT <- file.path(RES_DIR, "revision2_idh_immune")

for (obj in c("risk_group_train", "cluster_df", "heatmap_data",
              "expr_tpm_symbol", "imm_func_scores", "est_df")) {
  if (!exists(obj)) stop(sprintf("required object '%s' not found in the loaded RData", obj))
}

# ---- Master sample table: identical construction to the two sibling scripts ----
rg_df  <- data.frame(barcode = names(risk_group_train),
                     risk_group = as.character(risk_group_train),
                     stringsAsFactors = FALSE)
master <- merge(cluster_df, rg_df, by = "barcode", all = TRUE)
master <- merge(master, heatmap_data[, c("barcode", "IDH_status")], by = "barcode", all.x = TRUE)
master <- master[!is.na(master$IDH_status) & master$IDH_status %in% c("WT", "Mutant"), ]
master <- master[master$barcode %in% colnames(expr_tpm_symbol), ]
master <- master[!is.na(master$risk_group), ]

cat(sprintf("Master: %d samples (IDH-WT %d, IDH-mutant %d)\n",
            nrow(master), sum(master$IDH_status == "WT"), sum(master$IDH_status == "Mutant")))
cat(sprintf("  UPR subtype: favorable %d, high-risk %d\n",
            sum(master$UPR_subtype == "UPR-favorable", na.rm = TRUE),
            sum(master$UPR_subtype == "UPR-high-risk", na.rm = TRUE)))

# ---- Score table keyed by barcode, with grouping metadata ----
common <- intersect(master$barcode, colnames(imm_func_scores))
cat(sprintf("Samples with pre-computed ssGSEA immune-function scores: %d\n", length(common)))
FUNCS <- rownames(imm_func_scores)

sc <- as.data.frame(t(imm_func_scores[, common, drop = FALSE]))
sc$barcode <- rownames(sc)
sc <- merge(sc, master[, c("barcode", "UPR_subtype", "risk_group", "IDH_status")], by = "barcode")

cliffs_delta <- function(x, y) {
  # positive when x stochastically exceeds y
  (sum(outer(x, y, ">")) - sum(outer(x, y, "<"))) / (length(x) * length(y))
}

# ---- Per-stratum comparison, grouped by UPR subtype ----
do_stratum <- function(d, stratum_name) {
  d <- d[!is.na(d$UPR_subtype), ]
  n_hi  <- sum(d$UPR_subtype == "UPR-high-risk")
  n_fav <- sum(d$UPR_subtype == "UPR-favorable")
  cat(sprintf("\n%s: n = %d (UPR-high-risk %d, UPR-favorable %d)\n",
              stratum_name, nrow(d), n_hi, n_fav))
  if (n_hi < 2 || n_fav < 2) { cat("  insufficient group sizes, skipped\n"); return(NULL) }

  res <- lapply(FUNCS, function(f) {
    hi  <- d[[f]][d$UPR_subtype == "UPR-high-risk"]
    fav <- d[[f]][d$UPR_subtype == "UPR-favorable"]
    data.frame(
      Function          = f,
      n_high_risk       = length(hi),
      n_favorable       = length(fav),
      median_high_risk  = median(hi),
      median_favorable  = median(fav),
      delta_median      = median(hi) - median(fav),
      cliffs_delta      = cliffs_delta(hi, fav),
      p_value           = wilcox.test(hi, fav)$p.value,
      stringsAsFactors  = FALSE
    )
  })
  res <- do.call(rbind, res)
  res$padj <- p.adjust(res$p_value, method = "BH")
  res$stratum <- stratum_name
  print(res[, c("Function", "median_high_risk", "median_favorable",
                "cliffs_delta", "p_value", "padj")], row.names = FALSE)
  res
}

sub_full <- do_stratum(sc, "Full cohort")
sub_wt   <- do_stratum(sc[sc$IDH_status == "WT", ], "IDH-WT")
sub_mut  <- do_stratum(sc[sc$IDH_status == "Mutant", ], "IDH-Mutant")

write.csv(sub_full, file.path(OUT, "immune_function_subtype_fullcohort.csv"), row.names = FALSE)
write.csv(sub_wt,   file.path(OUT, "immune_function_subtype_idhwt.csv"),      row.names = FALSE)
write.csv(sub_mut,  file.path(OUT, "immune_function_subtype_idhmut.csv"),     row.names = FALSE)

# ---- Purity sensitivity (ANCOVA on ranks), all 7 functions, both groupings ----
est_df$barcode_clean <- gsub("\\.", "-", est_df$barcode)
pur <- merge(sc, est_df[, c("barcode_clean", "StromalScore", "ImmuneScore", "ESTIMATEScore")],
             by.x = "barcode", by.y = "barcode_clean", all = FALSE)
cat(sprintf("\nESTIMATE-merged samples: %d\n", nrow(pur)))

pur_rows <- list()
for (gv in c("UPR_subtype", "risk_group")) {
  for (st in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
    d <- if (st == "Full cohort") pur else
         pur[pur$IDH_status == ifelse(st == "IDH-WT", "WT", "Mutant"), ]
    d <- d[!is.na(d[[gv]]), ]
    if (nrow(d) < 10 || length(unique(d[[gv]])) < 2) next
    grps <- sort(unique(d[[gv]]))
    for (f in FUNCS) {
      g1 <- d[[f]][d[[gv]] == grps[1]]
      g2 <- d[[f]][d[[gv]] == grps[2]]
      d$score_rank <- rank(d[[f]])
      lm_red  <- lm(score_rank ~ ESTIMATEScore, data = d)
      lm_full <- lm(score_rank ~ as.factor(d[[gv]]) + ESTIMATEScore, data = d)
      pur_rows[[length(pur_rows) + 1]] <- data.frame(
        stratum = st, grouping = gv, Function = f,
        group1 = grps[1], group2 = grps[2],
        med_group1 = median(g1), med_group2 = median(g2),
        p_unadj = wilcox.test(g1, g2)$p.value,
        purity_confound_p = wilcox.test(d$ESTIMATEScore[d[[gv]] == grps[1]],
                                        d$ESTIMATEScore[d[[gv]] == grps[2]])$p.value,
        p_adj_purity = anova(lm_red, lm_full)$`Pr(>F)`[2],
        n = nrow(d), stringsAsFactors = FALSE
      )
    }
  }
}
pur_out <- do.call(rbind, pur_rows)
write.csv(pur_out, file.path(OUT, "immune_function_subtype_purity_sensitivity.csv"), row.names = FALSE)

cat("\n=== Purity sensitivity, antigen presentation and IFN-gamma only ===\n")
print(pur_out[pur_out$Function %in% c("Antigen_presentation", "IFN_gamma_response"),
              c("stratum", "grouping", "Function", "p_unadj", "p_adj_purity", "n")],
      row.names = FALSE)

# ---- Side-by-side comparison with the saved risk_group tables ----
old_files <- c("Full cohort" = "immune_function_fullcohort.csv",
               "IDH-WT"      = "immune_function_idhwt.csv",
               "IDH-Mutant"  = "immune_function_idhmut.csv")
new_tabs  <- list("Full cohort" = sub_full, "IDH-WT" = sub_wt, "IDH-Mutant" = sub_mut)

cmp <- list()
for (st in names(old_files)) {
  o <- read.csv(file.path(OUT, old_files[[st]]), stringsAsFactors = FALSE)
  n <- new_tabs[[st]]
  if (is.null(n)) next
  m <- merge(o[, c("Function", "p_value", "padj")],
             n[, c("Function", "p_value", "padj")],
             by = "Function", suffixes = c("_riskgroup", "_subtype"))
  m$stratum <- st
  cmp[[st]] <- m[, c("stratum", "Function", "p_value_riskgroup", "padj_riskgroup",
                     "p_value_subtype", "padj_subtype")]
}
cmp <- do.call(rbind, cmp)
write.csv(cmp, file.path(OUT, "immune_function_grouping_comparison.csv"), row.names = FALSE)

cat("\n=== risk_group (saved) vs UPR_subtype (new): adjusted p-values ===\n")
print(cmp, row.names = FALSE, digits = 3)

cat("\nWrote:\n")
for (f in c("immune_function_subtype_fullcohort.csv",
            "immune_function_subtype_idhwt.csv",
            "immune_function_subtype_idhmut.csv",
            "immune_function_subtype_purity_sensitivity.csv",
            "immune_function_grouping_comparison.csv")) cat("  ", file.path(OUT, f), "\n")
cat("\nR version:", R.version.string, "\n")

###############################################################################
# Provenance table for the p-values printed in the Figure 1 legend
#
# The published Figure 1B and 1E values are reproduced here exactly. They were
# computed under UPR_subtype grouping, as the legend states, but under two
# different Benjamini-Hochberg families, neither of which was declared:
#   Panel B (immune exclusion): BH across the 3 strata
#     {Full cohort, IDH-WT, IDH-Mutant} -- 3 tests.
#   Panel E (antigen presentation, IFN-gamma): BH across the 2 functions x
#     2 IDH strata grid -- 4 tests.
# Neither family is the 7-function within-stratum family used in the tables
# above, which is why the published numbers do not appear in any saved file.
# This block writes them out so each legend value has a source row, and
# records the family so the legend and Methods can state it.
###############################################################################

sc_excl <- sc[!is.na(sc$UPR_subtype), ]
pw <- function(d, f) wilcox.test(d[[f]][d$UPR_subtype == "UPR-high-risk"],
                                 d[[f]][d$UPR_subtype == "UPR-favorable"])$p.value
strat <- list("Full cohort" = sc_excl,
              "IDH-WT"      = sc_excl[sc_excl$IDH_status == "WT", ],
              "IDH-Mutant"  = sc_excl[sc_excl$IDH_status == "Mutant", ])

famB <- vapply(strat, pw, numeric(1), f = "Immune_exclusion")
adjB <- p.adjust(famB, method = "BH")

famE <- c(vapply(strat[c("IDH-WT","IDH-Mutant")], pw, numeric(1), f = "Antigen_presentation"),
          vapply(strat[c("IDH-WT","IDH-Mutant")], pw, numeric(1), f = "IFN_gamma_response"))
names(famE) <- c("AP.IDH-WT","AP.IDH-Mutant","IFN.IDH-WT","IFN.IDH-Mutant")
adjE <- p.adjust(famE, method = "BH")

prov <- rbind(
  data.frame(panel = "1B", quantity = "Immune exclusion (ssGSEA)",
             stratum = names(famB),
             bh_family = "3 strata (full cohort, IDH-WT, IDH-mutant) for this score",
             n_tests_in_family = 3L,
             n = vapply(strat, nrow, integer(1)),
             raw_p = as.numeric(famB), padj = as.numeric(adjB),
             manuscript_value = c(NA, "1.8e-08", "1.2e-08"), stringsAsFactors = FALSE),
  data.frame(panel = "1E",
             quantity = rep(c("Antigen presentation (ssGSEA)", "IFN-gamma response (ssGSEA)"), each = 2),
             stratum = rep(c("IDH-WT", "IDH-Mutant"), 2),
             bh_family = "2 functions x 2 IDH strata",
             n_tests_in_family = 4L,
             n = rep(vapply(strat[c("IDH-WT","IDH-Mutant")], nrow, integer(1)), 2),
             raw_p = as.numeric(famE), padj = as.numeric(adjE),
             manuscript_value = c("7.6e-05", "6.8e-03", "2.6e-04", "2.1e-07"),
             stringsAsFactors = FALSE))
prov$grouping <- "UPR_subtype"
prov$test <- "two-sided Wilcoxon rank-sum"
prov$padj_2sf <- signif(prov$padj, 2)
prov <- prov[, c("panel","quantity","stratum","grouping","n","test","raw_p",
                 "bh_family","n_tests_in_family","padj","padj_2sf","manuscript_value")]
write.csv(prov, file.path(OUT, "figure1_pvalue_provenance.csv"), row.names = FALSE)

cat("\n=== Figure 1 legend p-values: published value vs recomputed ===\n")
print(prov[, c("panel","quantity","stratum","n","raw_p","padj_2sf","manuscript_value")],
      row.names = FALSE, digits = 3)
cat("\nAlso wrote: ", file.path(OUT, "figure1_pvalue_provenance.csv"), "\n")

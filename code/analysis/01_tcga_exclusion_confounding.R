###############################################################################
# 01_tcga_exclusion_confounding.R  (Revision 3)
# Stress-tests the central claim (UPR subtype -> immune exclusion, IDH-independent)
#  1. reproduce the original contrast (797 aliquot profiles)
#  2. VEGFA circularity: VEGFA is both a UPR-set gene and an exclusion-signature gene
#  3. composition of the minority groups that carry the within-IDH contrasts
#  4. within-IDH adjustment for grade, age, Verhaak subtype, purity, hypoxia,
#     myeloid/endothelial content (rank-based linear models)
#  5. continuous UPR activity instead of the dichotomous subtype
#  6. patient-level re-analysis (one primary aliquot per patient; per-patient mean)
#  7. IDH-WT grade 4 only (closest to WHO 2021 glioblastoma) and IDH-mut by 1p/19q
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
source("r3_scripts/helpers.R")
suppressPackageStartupMessages({library(MCPcounter); library(estimate); library(ggplot2)})
OUT <- "r3_results/01_tcga_confounding"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DELIV <- "delivery_results"

load("data/processed/tcga_glioma_expression.RData")
expr_log <- log2(expr_tpm_symbol + 1)
asg <- read.csv(file.path(DELIV, "Part2_BulkSubtyping/clustering/upr_subtype_assignments.csv"))
cat(sprintf("Assignments: %d; found in expression: %d\n", nrow(asg), sum(asg$barcode %in% colnames(expr_log))))
asg <- asg[asg$barcode %in% colnames(expr_log), ]
cl <- clinical_clean[match(asg$barcode, clinical_clean$barcode), ]
d <- data.frame(barcode = asg$barcode, patient = substr(asg$barcode, 1, 12),
                sample_code = substr(asg$barcode, 14, 16), UPR_subtype = asg$UPR_subtype,
                age = as.numeric(cl$age_at_index), grade = as.character(cl$paper_Grade),
                IDH = as.character(cl$paper_IDH.status), codel = as.character(cl$paper_IDH.codel.subtype),
                MGMT = as.character(cl$paper_MGMT.promoter.status),
                verhaak = as.character(cl$paper_Transcriptome.Subtype), project = cl$project_id)
d$meth_cluster <- as.character(cl$paper_Pan.Glioma.DNA.Methylation.Cluster)
d$ABSOLUTE <- suppressWarnings(as.numeric(as.character(cl$paper_ABSOLUTE.purity)))
d$grade[!d$grade %in% c("G2", "G3", "G4")] <- NA
d$verhaak[d$verhaak %in% c("", "NA")] <- NA
d$meth_cluster[d$meth_cluster %in% c("", "NA")] <- NA

# ---- scores ----
fun_scores <- score_sets(expr_log[, d$barcode], immune_functions)            # same 7-set run as original
var_scores <- score_sets(expr_log[, d$barcode], excl_variants)
ctx_scores <- score_sets(expr_log[, d$barcode], list(Hypoxia = HYPOXIA_genes, UPR_broad = UPR_broad_genes,
                                                     IRE1_XBP1 = IRE1_XBP1_genes, PERK_ATF4 = PERK_ATF4_genes,
                                                     ATF6 = ATF6_genes, UPR_broad_noVEGFA = setdiff(UPR_broad_genes, "VEGFA")))
mcp <- t(MCPcounter.estimate(expr_log[, d$barcode], featuresType = "HUGO_symbols"))
tmp_in <- tempfile(fileext = ".txt"); tmp_f <- tempfile(fileext = ".gct"); tmp_o <- tempfile(fileext = ".gct")
write.table(data.frame(GeneSymbol = rownames(expr_log), expr_log[, d$barcode], check.names = FALSE),
            tmp_in, sep = "\t", quote = FALSE, row.names = FALSE)
filterCommonGenes(tmp_in, tmp_f, id = "GeneSymbol"); estimateScore(tmp_f, tmp_o, platform = "illumina")
est <- read.delim(tmp_o, skip = 2, row.names = 1, check.names = FALSE)[, -1]; colnames(est) <- gsub(".", "-", colnames(est), fixed = TRUE)
d$ESTIMATE <- as.numeric(est["ESTIMATEScore", d$barcode])
d$Excl_ssGSEA <- fun_scores[d$barcode, "Immune_exclusion"]
d$Antigen_presentation <- fun_scores[d$barcode, "Antigen_presentation"]
d$IFN_gamma <- fun_scores[d$barcode, "IFN_gamma_response"]
d <- cbind(d, var_scores[d$barcode, ], ctx_scores[d$barcode, ])
d$MCP_Mono <- mcp[d$barcode, "Monocytic lineage"]; d$MCP_Endo <- mcp[d$barcode, "Endothelial cells"]
d$MCP_Fibro <- mcp[d$barcode, "Fibroblasts"]; d$MCP_CD8 <- mcp[d$barcode, "CD8 T cells"]
tide <- read.csv(file.path(DELIV, "revision2_tide/tide_full_results.csv"))
d$TIDE_Exclusion <- tide$Exclusion[match(d$barcode, tide$barcode)]
d$high <- as.integer(d$UPR_subtype == "UPR-high-risk")
write.csv(d, file.path(OUT, "tcga_sample_level_scores.csv"), row.names = FALSE)

d797 <- d[d$IDH %in% c("WT", "Mutant"), ]
cat(sprintf("IDH-annotated aliquot profiles: %d (original 797)\n", nrow(d797)))
strata <- list("IDH-WT" = d797[d797$IDH == "WT", ], "IDH-Mutant" = d797[d797$IDH == "Mutant", ])

# ---- 1-2. reproduction + VEGFA circularity: Cliff's delta per signature variant ----
excl_cols <- c("Excl_ssGSEA", colnames(var_scores), "TIDE_Exclusion")
cd_tab <- do.call(rbind, lapply(names(strata), function(s) do.call(rbind, lapply(excl_cols, function(v) {
  x <- strata[[s]]; a <- x[[v]][x$high == 0]; b <- x[[v]][x$high == 1]
  cd <- cliffs(a, b)   # negative = high-risk higher, as in the manuscript
  data.frame(stratum = s, score = v, n_fav = length(a), n_high = length(b),
             cliffs_delta = cd[["delta"]], lo = cd[["lo"]], hi = cd[["hi"]], p = wilcox.test(a, b)$p.value)
}))))
cd_tab$padj <- p.adjust(cd_tab$p, "BH")
write.csv(cd_tab, file.path(OUT, "exclusion_variants_cliffs_delta.csv"), row.names = FALSE)
print(cd_tab[, c("stratum", "score", "n_fav", "n_high", "cliffs_delta", "lo", "hi", "padj")], digits = 3)
cat("VEGFA in UPR_broad set:", "VEGFA" %in% UPR_broad_genes, "; exclusion genes in UPR set:",
    paste(intersect(EXCL7, UPR_broad_genes), collapse = ","), "\n")

# ---- 3. who are the minority groups? ----
comp <- do.call(rbind, lapply(names(strata), function(s) {
  x <- strata[[s]]
  do.call(rbind, lapply(c("grade", "verhaak", "codel", "MGMT", if ("meth_cluster" %in% colnames(x)) "meth_cluster"), function(v) {
    tb <- table(x$UPR_subtype, x[[v]], useNA = "no")
    p <- tryCatch(fisher.test(tb, simulate.p.value = TRUE, B = 1e5)$p.value, error = function(e) NA)
    pr <- round(100 * prop.table(tb, 1), 1)
    data.frame(stratum = s, variable = v, level = rep(colnames(tb), each = nrow(tb)),
               subtype = rep(rownames(tb), ncol(tb)), n = as.vector(tb), pct = as.vector(pr), fisher_p = p)
  }))
}))
age <- do.call(rbind, lapply(names(strata), function(s) { x <- strata[[s]]
  data.frame(stratum = s, subtype = c("UPR-favorable", "UPR-high-risk"),
             age_median = tapply(x$age, x$UPR_subtype, median, na.rm = TRUE)[c("UPR-favorable", "UPR-high-risk")],
             wilcox_p = wilcox.test(age ~ UPR_subtype, data = x)$p.value) }))
write.csv(comp, file.path(OUT, "minority_group_composition.csv"), row.names = FALSE)
write.csv(age, file.path(OUT, "minority_group_age.csv"), row.names = FALSE)
print(subset(comp, variable %in% c("grade", "verhaak", "meth_cluster") & n > 0), row.names = FALSE)
print(age)

# ---- 4. adjusted models within IDH strata (rank-transformed outcome) ----
adj_sets <- list(
  M0_unadjusted       = character(0),
  M1_purity           = "ESTIMATE",
  M1b_ABSOLUTE_purity = "ABSOLUTE",
  M2_clinical         = c("ESTIMATE", "age", "grade"),
  M3_clin_verhaak     = c("ESTIMATE", "age", "grade", "verhaak"),
  M4_plus_hypoxia     = c("ESTIMATE", "age", "grade", "verhaak", "Hypoxia"),
  M5_plus_cellcontent = c("ESTIMATE", "age", "grade", "verhaak", "Hypoxia", "MCP_Mono", "MCP_Endo", "MCP_Fibro"))
fit_adj <- function(x, y, expo, covs) {
  cc <- x[complete.cases(x[, c(y, expo, covs)]), ]
  cc$yr <- rank(cc[[y]]) / nrow(cc)
  f <- lm(as.formula(paste("yr ~", paste(c(expo, covs), collapse = " + "))), data = cc)
  co <- summary(f)$coefficients
  row <- if (expo == "high") "high" else expo
  data.frame(n = nrow(cc), n_high = if (expo == "high") sum(cc$high) else NA,
             n_fav = if (expo == "high") sum(cc$high == 0) else NA,
             estimate = co[row, 1], se = co[row, 2], p = co[row, 4])
}
outcomes <- c("Excl_ssGSEA", "Excl_noVEGFA", "Excl_TGFBonly", "TIDE_Exclusion", "Antigen_presentation", "IFN_gamma")
adj <- do.call(rbind, lapply(names(strata), function(s) do.call(rbind, lapply(outcomes, function(y)
  do.call(rbind, lapply(names(adj_sets), function(m) {
    covs <- adj_sets[[m]]
    if (s == "IDH-WT") covs <- covs else covs <- covs   # grade varies in both strata
    cbind(stratum = s, outcome = y, model = m, exposure = "UPR_subtype(high vs fav)",
          fit_adj(strata[[s]], y, "high", covs))
  }))))))
# continuous UPR activity (UPR_broad without VEGFA to avoid shared gene)
adj_c <- do.call(rbind, lapply(names(strata), function(s) do.call(rbind, lapply(outcomes, function(y)
  do.call(rbind, lapply(names(adj_sets), function(m) {
    x <- strata[[s]]; x$UPRz <- as.numeric(scale(x$UPR_broad_noVEGFA))
    cbind(stratum = s, outcome = y, model = m, exposure = "UPR_broad_noVEGFA (per SD)",
          fit_adj(x, y, "UPRz", adj_sets[[m]]))
  }))))))
adj_all <- rbind(adj, adj_c)
adj_all$padj <- ave(adj_all$p, adj_all$model, adj_all$exposure, FUN = function(p) p.adjust(p, "BH"))
write.csv(adj_all, file.path(OUT, "within_idh_adjusted_models.csv"), row.names = FALSE)
print(subset(adj_all, outcome %in% c("Excl_ssGSEA", "Excl_noVEGFA", "Excl_TGFBonly"))[,
      c("stratum", "outcome", "model", "exposure", "n", "estimate", "p")], digits = 3, row.names = FALSE)

# ---- 6. patient level ----
pick_primary <- function(x) {
  x$ord <- match(x$sample_code, c("01A", "01B", "01C", "02A", "02B"))
  x <- x[order(x$patient, x$ord, x$barcode), ]
  x[!duplicated(x$patient), ]
}
num_cols <- c("Excl_ssGSEA", "Excl_noVEGFA", "Excl_TGFBonly", "TIDE_Exclusion", "ESTIMATE", "Hypoxia", "UPR_broad_noVEGFA",
              "MCP_Mono", "MCP_Endo", "MCP_Fibro", "age", "Antigen_presentation", "IFN_gamma")
pp <- pick_primary(d797)
pm <- d797 %>% group_by(patient) %>%
  summarise(across(all_of(num_cols), ~ mean(.x, na.rm = TRUE)),
            UPR_subtype = names(sort(table(UPR_subtype), decreasing = TRUE))[1],
            n_subtypes = n_distinct(UPR_subtype),
            IDH = first(IDH), grade = first(grade), verhaak = first(verhaak), .groups = "drop") %>% as.data.frame()
pm$high <- as.integer(pm$UPR_subtype == "UPR-high-risk")
cat(sprintf("Patient-level: primary-aliquot n=%d; per-patient mean n=%d; patients whose aliquots disagree on subtype: %d\n",
            nrow(pp), nrow(pm), sum(pm$n_subtypes > 1)))
pl_tab <- do.call(rbind, lapply(c("primary_aliquot", "patient_mean"), function(k) {
  z <- if (k == "primary_aliquot") pp else pm
  do.call(rbind, lapply(c("WT", "Mutant"), function(s) do.call(rbind, lapply(c("Excl_ssGSEA", "Excl_noVEGFA", "TIDE_Exclusion"), function(v) {
    x <- z[z$IDH == s, ]; a <- x[[v]][x$high == 0]; b <- x[[v]][x$high == 1]; cd <- cliffs(a, b)
    m3 <- fit_adj(x, v, "high", c("ESTIMATE", "age", "grade", "verhaak"))
    m4 <- fit_adj(x, v, "high", c("ESTIMATE", "age", "grade", "verhaak", "Hypoxia"))
    data.frame(level = k, IDH = s, score = v, n_fav = length(a), n_high = length(b), cliffs_delta = cd[["delta"]],
               lo = cd[["lo"]], hi = cd[["hi"]], p = wilcox.test(a, b)$p.value,
               adj_M3_est = m3$estimate, adj_M3_p = m3$p, adj_M4_est = m4$estimate, adj_M4_p = m4$p)
  }))))
}))
write.csv(pl_tab, file.path(OUT, "patient_level_exclusion.csv"), row.names = FALSE)
print(pl_tab, digits = 3)

# ---- 7. restricted populations ----
rs <- list("IDH-WT grade 4" = d797[d797$IDH == "WT" & d797$grade %in% "G4", ],
           "IDH-WT grade 2-3" = d797[d797$IDH == "WT" & d797$grade %in% c("G2", "G3"), ],
           "IDH-mut non-codel" = d797[d797$IDH == "Mutant" & d797$codel %in% "IDHmut-non-codel", ],
           "IDH-mut codel" = d797[d797$IDH == "Mutant" & d797$codel %in% "IDHmut-codel", ])
rs_tab <- do.call(rbind, lapply(names(rs), function(s) do.call(rbind, lapply(c("Excl_ssGSEA", "Excl_noVEGFA", "TIDE_Exclusion"), function(v) {
  x <- rs[[s]]; a <- x[[v]][x$high == 0]; b <- x[[v]][x$high == 1]
  if (length(a) < 5 || length(b) < 5) return(data.frame(population = s, score = v, n_fav = length(a), n_high = length(b),
                                                       cliffs_delta = NA, lo = NA, hi = NA, p = NA, rho_UPR = NA, rho_p = NA))
  cd <- cliffs(a, b); ct <- cor.test(x$UPR_broad_noVEGFA, x[[v]], method = "spearman", exact = FALSE)
  data.frame(population = s, score = v, n_fav = length(a), n_high = length(b), cliffs_delta = cd[["delta"]],
             lo = cd[["lo"]], hi = cd[["hi"]], p = wilcox.test(a, b)$p.value, rho_UPR = unname(ct$estimate), rho_p = ct$p.value)
}))))
write.csv(rs_tab, file.path(OUT, "restricted_population_exclusion.csv"), row.names = FALSE)
print(rs_tab, digits = 3)

# ---- figure: forest of subtype effect across adjustment ladder ----
fp <- subset(adj_all, exposure == "UPR_subtype(high vs fav)" & outcome %in% c("Excl_ssGSEA", "Excl_noVEGFA", "Excl_TGFBonly", "TIDE_Exclusion"))
fp$model <- factor(fp$model, levels = rev(names(adj_sets)))
g <- ggplot(fp, aes(estimate, model)) + geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbarh(aes(xmin = estimate - 1.96 * se, xmax = estimate + 1.96 * se), height = 0.2) + geom_point() +
  facet_grid(stratum ~ outcome) + theme_bw(base_size = 8) +
  labs(x = "UPR-high-risk vs favorable, difference in rank-scaled score (95% CI)", y = NULL,
       title = "Within-IDH exclusion contrast under sequential adjustment")
ggsave(file.path(OUT, "adjustment_ladder_forest.pdf"), g, width = 10, height = 4.5)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("Done.\n")

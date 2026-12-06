###############################################################################
# 04_ivygap_anatomic.R  (Revision 3)
# Question: where does the UPR / immune-exclusion program sit anatomically in
# glioblastoma, and does the UPR-exclusion coupling survive once the anatomic
# niche (e.g. hypoxic pseudopalisades, microvascular proliferation) is held fixed?
# Data: Ivy Glioblastoma Atlas Project, laser-microdissected RNA-seq (FPKM).
# Primary set: 122 "reference histology" samples (LE, IT, CT, CTpan, CTmvp).
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
source("r3_scripts/helpers.R")
suppressPackageStartupMessages({library(lme4); library(lmerTest); library(ggplot2); library(MCPcounter)})
OUT <- "r3_results/04_ivygap"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

genes <- read.csv("data/raw/IvyGAP/rows-genes.csv")
samp  <- read.csv("data/raw/IvyGAP/columns-samples.csv")
fpkm  <- data.table::fread("data/raw/IvyGAP/fpkm_table.csv", data.table = FALSE)
rownames(fpkm) <- fpkm[[1]]; fpkm <- as.matrix(fpkm[, -1])
sym <- genes$gene_symbol[match(rownames(fpkm), genes$gene_id)]
keep <- !is.na(sym) & !duplicated(sym)
expr <- log2(fpkm[keep, ] + 1); rownames(expr) <- sym[keep]
samp$rna_well_id <- as.character(samp$rna_well_id)
expr <- expr[, samp$rna_well_id]
cat(sprintf("Ivy GAP: %d genes x %d samples, %d tumors\n", nrow(expr), ncol(expr), length(unique(samp$tumor_name))))

samp$structure <- sub("-.*", "", samp$structure_abbreviation)
samp$refhist <- grepl("reference-histology", samp$structure_abbreviation)
samp$tumor <- samp$tumor_name

sets <- c(list(UPR_broad = UPR_broad_genes, IRE1_XBP1 = IRE1_XBP1_genes,
               PERK_ATF4 = PERK_ATF4_genes, ATF6 = ATF6_genes,
               Hypoxia = HYPOXIA_genes),
          immune_functions[c("Antigen_presentation", "IFN_gamma_response", "Cytolytic_activity")],
          excl_variants[c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly")],
          immune_cell_markers[c("Activated CD8 T cell", "Macrophage", "MDSC", "Monocyte")])
sc <- as.data.frame(score_sets(expr, sets))
mcp <- t(MCPcounter.estimate(expr, featuresType = "HUGO_symbols"))
sc$MCP_CD8 <- mcp[, "CD8 T cells"]; sc$MCP_Mono <- mcp[, "Monocytic lineage"]
sc$MCP_Endo <- mcp[, "Endothelial cells"]
sc$rna_well_id <- rownames(sc)
d <- merge(samp[, c("rna_well_id", "tumor", "structure", "refhist", "structure_abbreviation")], sc, by = "rna_well_id")
write.csv(d, file.path(OUT, "ivygap_sample_scores.csv"), row.names = FALSE)

prim <- d[d$refhist, ]
prim$structure <- factor(prim$structure, levels = c("LE", "IT", "CT", "CTpan", "CTmvp"))
cat("Primary set:\n"); print(table(prim$structure))

score_cols <- setdiff(colnames(sc), "rna_well_id")

# ---- 1. Anatomic distribution of each score (mixed model, random tumor) ----
anat <- do.call(rbind, lapply(score_cols, function(s) {
  f <- lmer(as.formula(sprintf("scale(`%s`) ~ structure + (1|tumor)", s)), data = prim)
  a <- anova(f)
  em <- tapply(prim[[s]], prim$structure, median)
  data.frame(score = s, F = a$`F value`, p = a$`Pr(>F)`,
             t(setNames(round(em, 4), paste0("median_", names(em)))),
             top_structure = names(which.max(em)))
}))
anat$padj <- p.adjust(anat$p, "BH")
write.csv(anat, file.path(OUT, "anatomic_distribution.csv"), row.names = FALSE)
print(anat[, c("score", "F", "padj", "top_structure")])

# ---- 2. UPR coupling with exclusion / immune readouts, niche-adjusted ----
# Model A: score ~ UPR + (1|tumor)              (between-sample, within-tumor)
# Model B: score ~ UPR + structure + (1|tumor)  (holds anatomic niche fixed)
# Model C: Model B + Hypoxia                    (additionally holds hypoxia fixed)
fit_beta <- function(dat, y, x, covars) {
  rhs <- paste(c(sprintf("scale(`%s`)", x), covars, "(1|tumor)"), collapse = " + ")
  f <- lmer(as.formula(sprintf("scale(`%s`) ~ %s", y, rhs)), data = dat)
  co <- summary(f)$coefficients[2, ]
  c(beta = unname(co["Estimate"]), se = unname(co["Std. Error"]), p = unname(co["Pr(>|t|)"]))
}
outcomes <- c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly", "Activated CD8 T cell", "MCP_CD8",
              "Cytolytic_activity", "Antigen_presentation", "IFN_gamma_response",
              "Macrophage", "MCP_Mono", "MCP_Endo")
coup <- do.call(rbind, lapply(c("UPR_broad", "IRE1_XBP1", "PERK_ATF4", "ATF6"), function(x) {
  do.call(rbind, lapply(outcomes, function(y) {
    rbind(
      data.frame(predictor = x, outcome = y, model = "A_tumor_RE", t(fit_beta(prim, y, x, NULL))),
      data.frame(predictor = x, outcome = y, model = "B_plus_structure", t(fit_beta(prim, y, x, "structure"))),
      data.frame(predictor = x, outcome = y, model = "C_plus_structure_hypoxia", t(fit_beta(prim, y, x, c("structure", "scale(Hypoxia)")))))
  }))
}))
coup$padj <- ave(coup$p, coup$model, FUN = function(p) p.adjust(p, "BH"))
write.csv(coup, file.path(OUT, "upr_coupling_niche_adjusted.csv"), row.names = FALSE)
print(subset(coup, predictor == "UPR_broad")[, c("outcome", "model", "beta", "p", "padj")], row.names = FALSE)

# ---- 3. Sensitivity: all 270 samples, structure collapsed to parent class ----
d$structure <- factor(d$structure)
sens <- do.call(rbind, lapply(outcomes, function(y)
  data.frame(outcome = y, model = "all270_plus_structure_hypoxia",
             t(fit_beta(d, y, "UPR_broad", c("structure", "scale(Hypoxia)"))))))
write.csv(sens, file.path(OUT, "upr_coupling_all270_sensitivity.csv"), row.names = FALSE)
print(sens)

# ---- 4. Figure ----
long <- tidyr::pivot_longer(prim, cols = c("UPR_broad", "Hypoxia", "Excl_original7", "Excl_noVEGFA",
                                           "Activated CD8 T cell", "Macrophage"),
                            names_to = "score", values_to = "value")
long$score <- factor(long$score, levels = c("UPR_broad", "Hypoxia", "Excl_original7", "Excl_noVEGFA",
                                            "Activated CD8 T cell", "Macrophage"))
p1 <- ggplot(long, aes(structure, value, fill = structure)) +
  geom_boxplot(outlier.size = 0.4, width = 0.65) + geom_line(aes(group = tumor), alpha = 0.15, linewidth = 0.3) +
  facet_wrap(~score, scales = "free_y", nrow = 2) + theme_bw(base_size = 9) +
  theme(legend.position = "none") + labs(x = "Ivy GAP anatomic structure", y = "ssGSEA score",
  title = "UPR, hypoxia, exclusion and immune scores across GBM anatomic niches (n = 122, 10 tumors)")
ggsave(file.path(OUT, "ivygap_anatomic_scores.pdf"), p1, width = 9, height = 5.5)
p2 <- ggplot(prim, aes(UPR_broad, Excl_noVEGFA, colour = structure)) + geom_point(size = 1.5) +
  geom_smooth(aes(group = structure), method = "lm", se = FALSE, linewidth = 0.5) + theme_bw(base_size = 9) +
  labs(title = "UPR vs exclusion (VEGFA removed) within anatomic niches")
ggsave(file.path(OUT, "ivygap_upr_vs_exclusion.pdf"), p2, width = 5.5, height = 4)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("Done.\n")

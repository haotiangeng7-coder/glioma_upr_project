###############################################################################
# 09_figures.R  (Revision 3) - main figures 1-5 for the rewritten manuscript
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(ggrepel)})
R <- "r3_results"; FIG <- "r3_figures"; dir.create(FIG, showWarnings = FALSE)
C1 <- "#2a78d6"; C2 <- "#eb6834"; C3 <- "#1baf7a"; INK <- "#3d3d3a"; MUTED <- "#8a8984"
th <- theme_classic(base_size = 7) + theme(
  axis.line = element_line(linewidth = 0.3, colour = INK), axis.ticks = element_line(linewidth = 0.3, colour = INK),
  axis.text = element_text(colour = INK), strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7),
  legend.key.size = unit(3, "mm"), legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
  plot.title = element_text(size = 7.5, face = "bold"), panel.grid.major.x = element_line(colour = "#ecebe7", linewidth = 0.25))
tags <- theme(plot.tag = element_text(size = 9, face = "bold"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300, bg = "white")
}
strat_cols <- c("IDH-wildtype" = C1, "IDH-mutant" = C2)
relab <- function(s) ifelse(s %in% c("IDH-WT", "WT"), "IDH-wildtype", "IDH-mutant")

# ============================ FIGURE 1 =======================================
comp <- read.csv(file.path(R, "01_tcga_confounding/minority_group_composition.csv"))
g <- comp %>% filter(variable == "grade") %>% mutate(stratum = relab(stratum),
       subtype = recode(subtype, "UPR-favorable" = "Fav.", "UPR-high-risk" = "High"), level = factor(level, levels = c("G4", "G3", "G2")))
nlab <- g %>% group_by(stratum, subtype) %>% summarise(n = sum(n), .groups = "drop")
p1a <- ggplot(g, aes(subtype, n, fill = level)) + geom_col(width = 0.65, colour = "white", linewidth = 0.3) +
  geom_text(data = nlab, aes(subtype, n, label = paste0("n=", n)), inherit.aes = FALSE, vjust = -0.4, size = 2.2, colour = INK) +
  facet_wrap(~stratum, scales = "free_y") + scale_fill_manual(values = c(G2 = "#c9dcf3", G3 = "#7fa9e2", G4 = "#1f5fae"), name = "WHO grade") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + labs(x = "UPR subtype", y = "Tumors") + th +
  theme(panel.grid.major.x = element_blank())

cd <- read.csv(file.path(R, "01_tcga_confounding/exclusion_variants_cliffs_delta.csv")) %>%
  filter(score %in% c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly", "TIDE_Exclusion")) %>%
  mutate(stratum = relab(stratum), score = factor(score, levels = rev(c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly", "TIDE_Exclusion")),
         labels = rev(c("7-gene exclusion (original)", "7-gene minus VEGFA", "TGFB1-3 only", "TIDE Exclusion"))))
p1b <- ggplot(cd, aes(-cliffs_delta, score, colour = stratum)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = -hi, xmax = -lo), height = 0, linewidth = 0.4, position = position_dodge(0.55)) +
  geom_point(size = 1.6, position = position_dodge(0.55)) + scale_colour_manual(values = strat_cols, name = NULL) +
  labs(x = "Cliff's delta, UPR-high-risk vs favorable (95% CI)", y = NULL) + th + theme(legend.position = "bottom", legend.direction = "vertical")

adj <- read.csv(file.path(R, "01_tcga_confounding/within_idh_adjusted_models.csv")) %>%
  filter(exposure == "UPR_subtype(high vs fav)", outcome %in% c("Excl_ssGSEA", "TIDE_Exclusion")) %>%
  mutate(stratum = relab(stratum),
         model = factor(model, levels = rev(c("M0_unadjusted", "M1_purity", "M1b_ABSOLUTE_purity", "M2_clinical", "M3_clin_verhaak", "M4_plus_hypoxia", "M5_plus_cellcontent")),
                        labels = rev(c("Unadjusted", "+ ESTIMATE purity", "ABSOLUTE purity only", "+ age, grade", "+ Verhaak subtype", "+ hypoxia", "+ myeloid/endothelial/fibroblast"))),
         outcome = recode(outcome, Excl_ssGSEA = "7-gene score", TIDE_Exclusion = "TIDE Exclusion"))
p1c <- ggplot(adj, aes(estimate, model, colour = stratum)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = estimate - 1.96 * se, xmax = estimate + 1.96 * se), height = 0, linewidth = 0.4, position = position_dodge(0.6)) +
  geom_point(size = 1.4, position = position_dodge(0.6)) + facet_wrap(~outcome) +
  scale_colour_manual(values = strat_cols, guide = "none") +
  scale_x_continuous(breaks = c(0, 0.2, 0.4)) +
  labs(x = "Subtype effect on rank-scaled score (95% CI)", y = NULL) + th

cp <- read.csv(file.path(R, "08_checkpoints/checkpoint_layers.csv"))
sgn <- function(b, p) sign(b) * -log10(pmax(p, 1e-12))
cpl <- cp %>% transmute(gene, `Full cohort\n(subtype)` = -log10(pmax(L1_full_padj, 1e-12)),
                        `IDH-wildtype\n(subtype)` = -log10(pmax(L2_idhwt_padj, 1e-12)),
                        `IDH-wildtype\n+ grade, age, purity` = sgn(L3_idhwt_gradeadj_beta, L3_padj),
                        `IDH-wt grade 4\ncontinuous UPR` = sgn(L4h_beta, L4h_padj)) %>%
  pivot_longer(-gene, names_to = "layer", values_to = "v") %>%
  mutate(layer = factor(layer, levels = c("Full cohort\n(subtype)", "IDH-wildtype\n(subtype)", "IDH-wildtype\n+ grade, age, purity", "IDH-wt grade 4\ncontinuous UPR")),
         sig = abs(v) > -log10(0.05))
ord <- cp$gene[order(cp$L4h_beta)]
cpl$gene <- factor(cpl$gene, levels = ord)
p1d <- ggplot(cpl, aes(layer, gene, fill = pmax(pmin(v, 12), -12))) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_point(data = filter(cpl, sig), size = 0.5, colour = "white") +
  scale_fill_gradient2(low = C1, mid = "#f2f1ee", high = C2, midpoint = 0, name = "signed\n-log10 FDR") +
  labs(x = NULL, y = NULL) + th + theme(axis.line = element_blank(), axis.ticks = element_blank(),
       axis.text.x = element_text(angle = 35, hjust = 1), panel.grid.major.x = element_blank(), axis.text.y = element_text(size = 5.5))
p1b <- p1b + scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75)) + guides(colour = guide_legend(direction = "vertical"))
fig1 <- p1a + p1b + p1c + p1d + plot_layout(design = "AAABBB\nCCCDDD\nCCCDDD", heights = c(1, 0.8, 0.8)) +
  plot_annotation(tag_levels = "A") & tags
save_fig(fig1, "Fig1_confounding_layers", 180, 175)

# ============================ FIGURE 2 =======================================
s3 <- read.csv(file.path(R, "07_cgga_replication/idhwt_g4_scores_3cohorts.csv"))
s3 <- s3 %>% group_by(cohort) %>% mutate(rU = rank(UPR_noVEGFA) / n(), rT = rank(Excl_TGFBonly) / n()) %>% ungroup() %>%
  mutate(cohort = recode(cohort, CGGA_b1 = "CGGA batch 1", CGGA_b2 = "CGGA batch 2"))
rh <- s3 %>% group_by(cohort) %>% summarise(rho = cor(UPR_noVEGFA, Excl_TGFBonly, method = "spearman"), n = n())
p2a <- ggplot(s3, aes(rU, rT)) + geom_point(size = 0.5, colour = C1, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, colour = INK, linewidth = 0.5, se = FALSE) +
  geom_text(data = rh, aes(0.02, 0.98, label = sprintf("rho = %.2f\nn = %d", rho, n)), hjust = 0, vjust = 1, size = 2.2, colour = INK) +
  facet_wrap(~cohort) + coord_equal() + labs(x = "UPR activity, rank (VEGFA removed)", y = "TGFB1-3 score, rank") + th

pool <- read.csv(file.path(R, "07_cgga_replication/pooled_3cohort_coefficients.csv"))
oc <- c(Excl_original7 = "7-gene exclusion", Excl_noVEGFA = "7-gene minus VEGFA", Excl_TGFBonly = "TGFB1-3",
        Antigen_presentation = "Antigen presentation", IFN_gamma_response = "IFN-gamma response")
pb <- pool %>% filter(exposure == "UPR_noVEGFA") %>%
  mutate(outcome = factor(oc[outcome], levels = rev(oc)), model = recode(model, purity_age = "purity + age", plus_hypoxia = "+ hypoxia"))
p2b <- ggplot(pb, aes(beta, outcome, colour = model)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, position = position_dodge(0.5)) +
  geom_point(size = 1.5, position = position_dodge(0.5)) + scale_colour_manual(values = c("purity + age" = C1, "+ hypoxia" = C2), name = "Adjusted for") +
  labs(x = "Pooled standardized rank coefficient (95% CI)\n3 cohorts, n = 512 IDH-wt grade 4", y = NULL) + th + theme(legend.position = "bottom", legend.direction = "vertical")

cls <- read.csv(file.path(R, "03_cell_of_origin/upr_gene_class.csv")) %>% filter(in_UPR78, is.finite(lr_SS2), is.finite(lr_10X))
cls$class <- factor(cls$class, levels = c("Malignant-enriched", "Discordant", "TME-enriched"))
lab <- c("CASP4", "XBP1", "VEGFA", "HSPA5", "DDIT3", "PDIA4", "PHGDH", "PSAT1", "EIF2S1", "ATF4", "UGGT1", "SLC7A1", "BLOC1S1")
p2c <- ggplot(cls, aes(lr_SS2, lr_10X, colour = class)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = MUTED) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = MUTED) + geom_point(size = 1.2) +
  geom_text_repel(data = filter(cls, gene %in% lab), aes(label = gene), size = 2, colour = INK, max.overlaps = 50, segment.size = 0.2) +
  scale_colour_manual(values = c("Malignant-enriched" = C2, "Discordant" = MUTED, "TME-enriched" = C1), name = NULL) +
  labs(x = "log2 malignant / top TME compartment\n(Smart-seq2)", y = "log2 malignant / top TME\n(10x)") + th + theme(legend.position = "bottom", legend.direction = "vertical")

pm <- pool %>% filter(exposure != "UPR_noVEGFA", model == "plus_hypoxia") %>%
  mutate(outcome = factor(oc[outcome], levels = rev(oc)), exposure = ifelse(grepl("malignant", exposure), "Malignant-derived UPR", "TME-derived UPR"))
p2d <- ggplot(pm, aes(beta, outcome, colour = exposure)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, position = position_dodge(0.5)) +
  geom_point(size = 1.5, position = position_dodge(0.5)) + scale_colour_manual(values = c("Malignant-derived UPR" = C2, "TME-derived UPR" = C1), name = NULL) +
  labs(x = "Pooled coefficient, mutually adjusted\n+ purity, age, hypoxia (95% CI)", y = NULL) + th + theme(legend.position = "bottom", legend.direction = "vertical")
fig2 <- p2a / (p2b | p2c | p2d) + plot_layout(heights = c(1, 1.25)) + plot_annotation(tag_levels = "A") & tags
save_fig(fig2, "Fig2_continuous_upr_tgfb", 180, 140)

# ============================ FIGURE 3 =======================================
iv <- read.csv(file.path(R, "04_ivygap/ivygap_sample_scores.csv"), check.names = FALSE) %>% filter(refhist)
iv$structure <- factor(iv$structure, levels = c("LE", "IT", "CT", "CTpan", "CTmvp"))
lv <- c(UPR_broad = "UPR (78 genes)", PERK_ATF4 = "PERK-ATF4 arm", Hypoxia = "Hallmark hypoxia",
        Excl_TGFBonly = "TGFB1-3", Excl_noVEGFA = "7-gene minus VEGFA", Antigen_presentation = "Antigen presentation")
il <- iv %>% select(tumor, structure, all_of(names(lv))) %>% pivot_longer(-c(tumor, structure)) %>% mutate(name = factor(lv[name], levels = lv))
p3a <- ggplot(il, aes(structure, value)) + geom_line(aes(group = tumor), colour = MUTED, alpha = 0.35, linewidth = 0.25) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = NA, colour = C1, linewidth = 0.35) + geom_point(size = 0.4, colour = C1, alpha = 0.6) +
  facet_wrap(~name, scales = "free_y", nrow = 2) + labs(x = "Ivy GAP anatomic structure (n = 122 samples, 10 tumors)", y = "ssGSEA score") + th +
  theme(panel.grid.major.x = element_blank())
cpl3 <- read.csv(file.path(R, "04_ivygap/upr_coupling_niche_adjusted.csv")) %>%
  filter(predictor == "UPR_broad", outcome %in% c("Excl_original7", "Excl_noVEGFA", "Excl_TGFBonly", "Antigen_presentation", "IFN_gamma_response", "Activated CD8 T cell", "Macrophage")) %>%
  mutate(outcome = factor(recode(outcome, Excl_original7 = "7-gene exclusion", Excl_noVEGFA = "7-gene minus VEGFA", Excl_TGFBonly = "TGFB1-3",
                                 Antigen_presentation = "Antigen presentation", IFN_gamma_response = "IFN-gamma response",
                                 `Activated CD8 T cell` = "Activated CD8 T cell"),
                          levels = rev(c("7-gene exclusion", "7-gene minus VEGFA", "TGFB1-3", "Antigen presentation", "IFN-gamma response", "Activated CD8 T cell", "Macrophage"))),
         model = factor(recode(model, A_tumor_RE = "Tumor random effect", B_plus_structure = "+ anatomic structure", C_plus_structure_hypoxia = "+ structure + hypoxia"),
                        levels = c("Tumor random effect", "+ anatomic structure", "+ structure + hypoxia")))
p3b <- ggplot(cpl3, aes(beta, outcome, colour = model)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = beta - 1.96 * se, xmax = beta + 1.96 * se), height = 0, linewidth = 0.4, position = position_dodge(0.6)) +
  geom_point(size = 1.4, position = position_dodge(0.6)) + scale_colour_manual(values = c(C1, C3, C2), name = NULL) +
  labs(x = "Standardized coefficient of UPR (95% CI), linear mixed model", y = NULL) + th + theme(legend.position = "bottom", legend.direction = "vertical")
fig3 <- p3a / p3b + plot_layout(heights = c(1.5, 1)) + plot_annotation(tag_levels = "A") & tags
save_fig(fig3, "Fig3_ivygap_niches", 180, 150)

# ============================ FIGURE 4 =======================================
cp4 <- read.csv(file.path(R, "05_cptac/cptac_case_scores.csv"))
sc_plot <- function(x, y, xl, yl) {
  r <- cor.test(cp4[[x]], cp4[[y]], method = "spearman", exact = FALSE)
  ggplot(cp4, aes(.data[[x]], .data[[y]])) + geom_point(size = 1, colour = C1, alpha = 0.75) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = INK, linewidth = 0.5) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.3, size = 2.3, colour = INK,
             label = sprintf("rho = %.2f, P = %.1e\nn = %d", r$estimate, r$p.value, sum(complete.cases(cp4[, c(x, y)])))) +
    labs(x = xl, y = yl) + th
}
p4a <- sc_plot("prot_UPR78", "p_TGFB1", "UPR protein score (59 proteins)", "TGF-beta1 protein")
pt <- read.csv(file.path(R, "05_cptac/cptac_tgfb1_partial.csv")) %>%
  mutate(set = c("All UPR proteins", "TME-derived UPR", "Malignant-derived UPR"))
pt$set <- factor(pt$set, levels = rev(pt$set))
p4b <- ggplot(pt, aes(partial_rho, set)) + geom_col(width = 0.55, fill = C2) +
  geom_text(aes(label = sprintf("P = %.1e", p)), hjust = -0.1, size = 2.2, colour = INK) +
  scale_x_continuous(limits = c(0, 0.7), expand = c(0, 0)) + labs(x = "Partial rho with TGF-beta1 protein\n| myeloid + hypoxia proteins", y = NULL) + th
p4c <- sc_plot("prot_Myeloid", "p_CASP4", "Myeloid protein score (10 proteins)", "CASP4 protein")
fig4 <- (p4a | p4b | p4c) + plot_annotation(tag_levels = "A") & tags
save_fig(fig4, "Fig4_cptac_protein", 180, 60)

# ============================ FIGURE 5 =======================================
mv <- read.csv(file.path(R, "02_meta78/meta78_multivariable.csv")) %>% arrange(HR) %>% mutate(gene = factor(gene, levels = gene))
hl <- c("XBP1", "PDIA4", "EDEM1", "CASP4", "VEGFA", "BLOC1S1")
p5a <- ggplot(mv, aes(HR, gene)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = PI_excludes_null), height = 0, linewidth = 0.3) +
  geom_point(aes(colour = PI_excludes_null), size = 0.8) +
  scale_colour_manual(values = c(`TRUE` = C2, `FALSE` = MUTED), labels = c(`TRUE` = "Prediction interval excludes 1", `FALSE` = "Includes 1"), name = NULL) +
  scale_x_log10() + scale_y_discrete(labels = function(g) ifelse(g %in% hl, g, "")) +
  labs(x = "Pooled HR per SD, multivariable\n(age, grade, IDH, 1p/19q; 3 cohorts)", y = "75 UPR genes") + th +
  theme(axis.text.y = element_text(size = 5.5, face = "bold"), axis.ticks.y = element_blank(), legend.position = "bottom")
pc <- read.csv(file.path(R, "02_meta78/meta78_per_cohort.csv")) %>% filter(gene == "CASP4", set %in% c("uni", "uni_rawTPM")) %>%
  mutate(HR = exp(coef), lo = exp(coef - 1.96 * se), hi = exp(coef + 1.96 * se),
         set = recode(set, uni = "log2(TPM+1)", uni_rawTPM = "raw TPM (original)"),
         cohort = factor(recode(cohort, CGGA_b1 = "CGGA b1", CGGA_b2 = "CGGA b2"), levels = rev(c("TCGA", "CGGA b1", "CGGA b2", "GSE16011", "GSE43378"))))
pu <- bind_rows(read.csv(file.path(R, "02_meta78/meta78_uni.csv")) %>% mutate(set = "log2(TPM+1)"),
                read.csv(file.path(R, "02_meta78/meta78_uni_rawTPM.csv")) %>% mutate(set = "raw TPM (original)")) %>%
  filter(gene == "CASP4") %>% mutate(cohort = "Pooled", label = sprintf("I2 = %.0f%%", I2))
pc <- bind_rows(pc, pu %>% select(set, cohort, HR, lo, hi, label)); pc$cohort <- factor(pc$cohort, levels = c("Pooled", rev(c("TCGA", "CGGA b1", "CGGA b2", "GSE16011", "GSE43378"))))
p5b <- ggplot(pc, aes(HR, cohort, colour = set)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, position = position_dodge(0.5)) +
  geom_point(aes(shape = cohort == "Pooled"), size = 1.6, position = position_dodge(0.5)) +
  geom_text(data = filter(pc, cohort == "Pooled"), aes(x = hi, label = label), hjust = -0.15, size = 2.1, position = position_dodge(0.5), show.legend = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") + scale_colour_manual(values = c(C1, C2), name = "TCGA scale") +
  scale_x_log10(limits = c(0.95, 3.6)) + labs(x = "CASP4 HR per SD (univariable)", y = NULL, title = "Only TCGA differs between scalings") + th + theme(legend.position = "bottom", legend.direction = "vertical")
st <- bind_rows(read.csv(file.path(R, "02_meta78/meta78_idh_mut.csv")) %>% mutate(stratum = "IDH-mutant"),
                read.csv(file.path(R, "02_meta78/meta78_idh_wt.csv")) %>% mutate(stratum = "IDH-wildtype"),
                read.csv(file.path(R, "02_meta78/meta78_multivariable.csv")) %>% mutate(stratum = "All, multivariable")) %>%
  filter(gene %in% c("XBP1", "PDIA4", "EDEM1", "CASP4")) %>%
  mutate(stratum = factor(stratum, levels = c("IDH-mutant", "IDH-wildtype", "All, multivariable")), gene = factor(gene, levels = rev(c("XBP1", "PDIA4", "EDEM1", "CASP4"))))
p5c <- ggplot(st, aes(HR, gene, colour = stratum)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, position = position_dodge(0.6)) +
  geom_point(size = 1.5, position = position_dodge(0.6)) + scale_colour_manual(values = c(C2, C1, C3), name = NULL) +
  scale_x_log10() + labs(x = "Pooled HR per SD (95% CI)", y = NULL) + th + theme(legend.position = "bottom", legend.direction = "vertical")
fig5 <- (p5a | (p5b / p5c)) + plot_layout(widths = c(1, 1.3)) + plot_annotation(tag_levels = "A") & tags
save_fig(fig5, "Fig5_prognostic_meta78", 180, 130)
cat("Figures written to", FIG, "\n")

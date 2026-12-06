###############################################################################
# 09b_figS2_server.R - Supplementary Figure S2: server analyses (T2 GSE182109 attribution,
# T3 BayesPrism, T4 Visium). Same style as 09_figures.R.
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(ggrepel); library(metafor)})
R <- "r3_results"; FIG <- "r3_figures"; dir.create(FIG, showWarnings = FALSE)
C1 <- "#2a78d6"; C2 <- "#eb6834"; C3 <- "#1baf7a"; INK <- "#3d3d3a"; MUTED <- "#8a8984"
th <- theme_classic(base_size = 7) + theme(
  axis.line = element_line(linewidth = 0.3, colour = INK), axis.ticks = element_line(linewidth = 0.3, colour = INK),
  axis.text = element_text(colour = INK), strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7),
  legend.key.size = unit(3, "mm"), legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
  plot.title = element_text(size = 7.5, face = "bold"), panel.grid.major.x = element_line(colour = "#ecebe7", linewidth = 0.25))
tags <- theme(plot.tag = element_text(size = 9, face = "bold"))

# ---- A: attribution replication ----
m <- read.csv(file.path(R, "T2_gse182109_cell_of_origin/concordance_with_gse131928.csv"))
m <- m[!is.na(m$gene), ]
m$cls <- factor(m$class, levels = c("Malignant-enriched", "TME-enriched", "Discordant"))
m$x <- m$lr_SS2   # 10x ratio is -Inf for genes absent from malignant 10x cells
m <- m[!is.na(m$cls) & !is.na(m$x) & !is.na(m$lr_GSE182109), ]
lab <- m[m$class == "Malignant-enriched" | m$gene %in% c("CASP4", "XBP1", "VEGFA", "HSPA5"), ]
pA <- ggplot(m, aes(x, lr_GSE182109, colour = cls)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = MUTED, linetype = 2) + geom_vline(xintercept = 0, linewidth = 0.3, colour = MUTED, linetype = 2) +
  geom_point(size = 1.4, alpha = 0.85) +
  geom_text_repel(data = lab, aes(label = gene), size = 2.1, colour = INK, segment.size = 0.2, max.overlaps = 30, seed = 1, box.padding = 0.4, min.segment.length = 0) +
  scale_colour_manual(values = c("Malignant-enriched" = C2, "TME-enriched" = C1, "Discordant" = MUTED), name = "GSE131928 class") +
  labs(x = "GSE131928: log2 malignant / top TME\n(Smart-seq2)", y = "GSE182109: log2 malignant / top TME") +
  scale_x_continuous(expand = expansion(mult = 0.06)) + scale_y_continuous(expand = expansion(mult = 0.06)) +
  th + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1), legend.background = element_blank(), panel.grid.major.x = element_blank())

# ---- B: BayesPrism per cohort + pooled ----
pc <- read.csv(file.path(R, "T3_bayesprism/coupling_per_cohort.csv"))
pl <- read.csv(file.path(R, "T3_bayesprism/coupling_pooled.csv"))
bp <- rbind(transform(pc[, c("cohort", "outcome", "n", "beta")], lo = pc$beta - 1.96 * pc$se, hi = pc$beta + 1.96 * pc$se),
            data.frame(cohort = "Pooled", outcome = pl$outcome, n = pl$n, beta = pl$beta, lo = pl$lo, hi = pl$hi))
bp$cohort <- factor(recode(bp$cohort, CGGA_b1 = "CGGA batch 1", CGGA_b2 = "CGGA batch 2"),
                    levels = rev(c("TCGA", "CGGA batch 1", "CGGA batch 2", "Pooled")))
bp$outcome <- factor(bp$outcome, levels = c("Excl_TGFBonly", "TGFB_mal", "Excl_noVEGFA", "Antigen_presentation"),
                     labels = c("Bulk TGFB1-3", "Malignant-cell TGFB1-3", "Exclusion without VEGFA", "Antigen presentation"))
bp$type <- ifelse(bp$cohort == "Pooled", "Pooled", "Cohort")
pB <- ggplot(bp, aes(beta, cohort, colour = type)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = MUTED) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) + geom_point(aes(shape = type), size = 1.6) +
  facet_wrap(~outcome, ncol = 2) + scale_colour_manual(values = c(Cohort = C1, Pooled = INK), guide = "none") +
  scale_shape_manual(values = c(Cohort = 16, Pooled = 18), guide = "none") +
  labs(x = "Rank beta of malignant-cell UPR (95% CI)", y = NULL) + th

# ---- C, D: Visium per section + pooled ----
ps <- read.csv(file.path(R, "T4_visium/per_section.csv"))
forest <- function(b, se, lab, xl) {
  r <- rma(yi = b, sei = se, method = "REML")
  d <- rbind(data.frame(section = sub("_ST$", "", ps$section), est = b, lo = b - 1.96 * se, hi = b + 1.96 * se, type = "Section"),
             data.frame(section = sprintf("Pooled (I2 = %.0f%%)", r$I2), est = r$b[1], lo = r$ci.lb, hi = r$ci.ub, type = "Pooled"))
  d$section <- factor(d$section, levels = rev(c(d$section[d$type == "Section"][order(b)], d$section[d$type == "Pooled"])))
  ggplot(d, aes(est, section, colour = type)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = MUTED) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) + geom_point(aes(shape = type), size = 1.4) +
    scale_colour_manual(values = c(Section = C3, Pooled = INK), guide = "none") +
    scale_shape_manual(values = c(Section = 16, Pooled = 18), guide = "none") +
    labs(x = xl, y = NULL, title = lab) + th + theme(axis.text.y = element_text(size = 5.5))
}
pC <- forest(ps$b_UPR_hyp, ps$se_UPR_hyp, "Visium: TGFB1-3 ~ UPR + hypoxia", "Spot-level rank beta (95% CI)")
pD <- forest(ps$CD8nbr_diff_hiUPR_minus_loUPR * 1000, ps$CD8nbr_se * 1000, "Visium: CD8 signal around UPR-high spots",
             "Neighborhood CD8 score, top - bottom\nUPR quintile (x 1000, 95% CI)")

fig <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1.1)) + plot_annotation(tag_levels = "A") & tags
ggsave(file.path(FIG, "FigS2_server_validation.pdf"), fig, width = 180, height = 190, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "FigS2_server_validation.png"), fig, width = 180, height = 190, units = "mm", dpi = 300, bg = "white")
cat("FigS2 written\n")

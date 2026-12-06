###############################################################################
# 03_forest_plots.R
# IDH-stratified forest plots for BLOC1S1 & CASP4
# Stacked layout: IDH-Mutant section + IDH-Wildtype section per gene
# Manual base graphics — no metafor::forest() layout conflicts
# SEED=42
###############################################################################
set.seed(42)

OUT_DIR <- "results/revision2_bloc1s1_genomic/idh_stratified"

load(file.path(OUT_DIR, "idh_stratified_meta_objects.RData"))

# ─────────────────────────────────────────────────────────
# Colors
# ─────────────────────────────────────────────────────────
MUT_STUDY  <- "#2166AC"
MUT_POOLED <- "#053061"
WT_STUDY   <- "#B2182B"
WT_POOLED  <- "#67001F"

# ─────────────────────────────────────────────────────────
# Build per-stratum data list
# ─────────────────────────────────────────────────────────
build_stratum <- function(gene, idh, col_study, col_pooled) {
  tag <- paste0(gene, "_", idh)
  ma <- strat_meta_objects[[tag]]
  sr <- strat_meta[strat_meta$gene == gene & strat_meta$idh == idh, ]
  gd <- per_cohort_out[per_cohort_out$gene == gene & per_cohort_out$idh == idh, ]
  gd <- gd[order(gd$cohort), ]

  list(
    gene     = gene,
    idh      = idh,
    yi       = c(gd$coef, ma$b),
    vi       = c(gd$se^2, ma$se^2),
    HR       = c(gd$HR, exp(ma$b)),
    HR_lower = c(gd$HR_lower, exp(ma$ci.lb)),
    HR_upper = c(gd$HR_upper, exp(ma$ci.ub)),
    p        = c(gd$p, ma$pval),
    slab     = c(sprintf("%s (n=%d, events=%d)", gd$cohort, gd$n, gd$n_events),
                 sprintf("Pooled RE (k=%d, n=%d, events=%d)", nrow(gd), sum(gd$n), sum(gd$n_events))),
    is_pooled = c(rep(FALSE, nrow(gd)), TRUE),
    I2        = sr$I2,
    I2_p      = sr$I2_p,
    col_study = col_study,
    col_pooled= col_pooled
  )
}

bloc_mut  <- build_stratum("BLOC1S1", "Mutant",   MUT_STUDY, MUT_POOLED)
bloc_wt   <- build_stratum("BLOC1S1", "Wildtype", WT_STUDY,  WT_POOLED)
casp4_mut <- build_stratum("CASP4",   "Mutant",   MUT_STUDY, MUT_POOLED)
casp4_wt  <- build_stratum("CASP4",   "Wildtype", WT_STUDY,  WT_POOLED)

# ─────────────────────────────────────────────────────────
# Shared x-range from all data
# ─────────────────────────────────────────────────────────
all_lower <- c(bloc_mut$HR_lower, bloc_wt$HR_lower,
               casp4_mut$HR_lower, casp4_wt$HR_lower)
all_upper <- c(bloc_mut$HR_upper, bloc_wt$HR_upper,
               casp4_mut$HR_upper, casp4_wt$HR_upper)
xmin <- 0.5
xmax <- max(all_upper) * 1.05

# ─────────────────────────────────────────────────────────
# Single stacked forest plot
# ─────────────────────────────────────────────────────────
draw_stacked_forest <- function(p_mut, p_wt, out_pdf) {

  n1 <- length(p_mut$yi)
  n2 <- length(p_wt$yi)
  n_total <- n1 + n2 + 3  # +3 for section gap + overall padding
  # Layout rows: Mutant rows (n1) + pooled_mut_gap + Wildtype rows (n2) + pooled_wt
  # Row positions from top (largest y):
  gap <- 1.2
  y_vals <- numeric(0)
  # Mutant section
  y_mut_rows <- seq(n_total, n_total - n1 + 1)
  # Pooled Mutant
  y_mut_pool <- y_mut_rows[n1] - gap
  # Wildtype section
  y_wt_rows <- seq(y_mut_pool - gap, y_mut_pool - gap - n2 + 1)
  # Pooled Wildtype
  y_wt_pool <- y_wt_rows[n2] - gap

  pdf(out_pdf, width = 11, height = 8, family = "sans", pointsize = 10)

  par(mar = c(4.5, 1, 3, 2), mgp = c(2.5, 0.7, 0))

  plot.new()
  plot.window(xlim = c(log(xmin), log(xmax) + 0.6),
              ylim = c(y_wt_pool - 1, n_total + 2))

  # X-axis
  axis(1, at = log(c(0.5, 0.75, 1, 1.25, 1.5, 2, 3)),
       labels = c("0.50", "0.75", "1.00", "1.25", "1.50", "2.00", "3.00"),
       cex.axis = 0.85)
  title(xlab = "Hazard Ratio per 1-SD increase (95% CI)", cex.lab = 0.85)

  # Reference line
  abline(v = log(1), lty = 2, col = "gray50", lwd = 1)

  # ─── Draw one stratum ───
  draw_stratum_section <- function(s, row_y, pool_y, x_ann_right) {
    # Study rows
    for (i in seq_along(s$yi)) {
      if (!s$is_pooled[i]) {
        y <- row_y[i]
        ci_lo <- log(s$HR_lower[i])
        ci_hi <- log(s$HR_upper[i])
        est   <- log(s$HR[i])
        points(est, y, pch = 22, bg = s$col_study, col = s$col_study,
               cex = min(2.0, max(0.6, 1.2 / sqrt(s$vi[i] + 0.005))))
        lines(c(ci_lo, ci_hi), c(y, y), col = s$col_study, lwd = 1.8)
        # Label (left)
        text(log(xmin) + 0.1, y, s$slab[i], pos = 4, cex = 0.7, col = "gray20")
        # Annotation (right)
        ann <- sprintf("HR=%.2f [%.2f-%.2f]  p=%s",
                       s$HR[i], s$HR_lower[i], s$HR_upper[i],
                       formatC(s$p[i], format="e", digits=2))
        text(x_ann_right, y, ann, pos = 4, cex = 0.55, col = "gray40")
      }
    }
    # Pooled diamond
    pooled_row <- which(s$is_pooled)
    poly_x <- c(log(s$HR_lower[pooled_row]), log(s$HR[pooled_row]),
                log(s$HR_upper[pooled_row]), log(s$HR[pooled_row]))
    poly_y <- c(pool_y, pool_y + 0.3, pool_y, pool_y - 0.3)
    polygon(poly_x, poly_y, col = s$col_pooled, border = s$col_pooled)
    # Pooled label
    text(log(xmin) + 0.1, pool_y,
         sprintf("Pooled RE   I²=%.1f%%", s$I2),
         pos = 4, cex = 0.8, col = s$col_pooled, font = 2)
    anno_p <- sprintf("HR=%.2f [%.2f-%.2f]  p=%s",
                      s$HR[pooled_row], s$HR_lower[pooled_row],
                      s$HR_upper[pooled_row],
                      formatC(s$p[pooled_row], format="e", digits=2))
    text(x_ann_right, pool_y, anno_p, pos = 4, cex = 0.65,
         col = s$col_pooled, font = 2)
    # Top label
    text(log(xmin) + 0.1, max(row_y) + 0.5,
         s$idh, pos = 4, cex = 1.05, col = s$col_pooled, font = 2)
  }

  # Annotation right-edge x-position
  x_ann <- log(xmax) + 0.25

  draw_stratum_section(p_mut, y_mut_rows, y_mut_pool, x_ann)
  draw_stratum_section(p_wt,  y_wt_rows,  y_wt_pool,  x_ann)

  # Title
  title(main = sprintf("%s: IDH-Stratified Prognostic Meta-Analysis", p_mut$gene),
        line = 1.5, cex.main = 1.2, font.main = 2)

  box()

  dev.off()
  message(sprintf("Saved: %s", out_pdf))
}

# ═══════════════════════════════════════════════════════════════════════════
# Produce both plots
# ═══════════════════════════════════════════════════════════════════════════

draw_stacked_forest(bloc_mut, bloc_wt,
  file.path(OUT_DIR, "idh_stratified_forest_BLOC1S1.pdf"))

draw_stacked_forest(casp4_mut, casp4_wt,
  file.path(OUT_DIR, "idh_stratified_forest_CASP4.pdf"))

message("All forest plots complete.")

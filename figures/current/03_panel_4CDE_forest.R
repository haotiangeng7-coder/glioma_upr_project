# ============================================================================
# Panels 4C, 4D, 4E: BLOC1S1 forest plots (ggplot2-based, shared log-HR
# x-axis and row height for patchwork/grid consistency).
#   4C: 5-cohort meta-analysis + pooled CI diamond + prediction-interval (PI)
#       diamond (PI shown distinct, wider, grey -- crosses HR=1)
#   4D: leave-one-out sensitivity (5 rows, one cohort omitted per row) + the
#       full 5-cohort pooled estimate as a reference row
#   4E: BLOC1S1 x IDH interaction term, per-cohort (3 cohorts) + pooled
#       (non-significant, p=0.052, crosses HR_ixn=1)
#
# All statistics read directly from pipeline CSVs; nothing recomputed.
# Interpretive caveat sentences ("PI crosses 1.0 - CANDIDATE not validated",
# "TCGA-dependent", "trend, n.s.") are NOT painted on these panels -- per
# hard-constraint resolution they are reserved for the figure caption. Only
# a compact "n.s." significance marker and a labeled HR=1 reference line are
# drawn in-panel (both are allowed: reference line + standard significance
# marker).
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

GENOM_DIR <- "results/revision2_bloc1s1_genomic"

cox_per_cohort   <- read_csv(file.path(GENOM_DIR, "cox_continuous_per_cohort.csv"), show_col_types = FALSE)
pred_intervals   <- read_csv(file.path(GENOM_DIR, "stats_fixes", "prediction_intervals.csv"), show_col_types = FALSE)
loo_meta         <- read_csv(file.path(GENOM_DIR, "stats_fixes", "leave_one_out_meta.csv"), show_col_types = FALSE)
meta_summary     <- read_csv(file.path(GENOM_DIR, "meta_analysis_summary.csv"), show_col_types = FALSE)
ixn_per_cohort   <- read_csv(file.path(GENOM_DIR, "stats_fixes", "interaction_cox_per_cohort.csv"), show_col_types = FALSE)
ixn_summary      <- read_csv(file.path(GENOM_DIR, "stats_fixes", "interaction_meta_summary.csv"), show_col_types = FALSE)

GENE <- "BLOC1S1"
FOREST_XLIM <- c(0.5, 3.0)   # shared log-HR x-axis across 4C/4D/4E, per blueprint

sig_marker <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "n.s."))))
}

# ---- 4C: 5-cohort meta-analysis + CI diamond + PI diamond ------------------
build_data_4C <- function() {
  cohort_rows <- cox_per_cohort %>%
    filter(gene == GENE) %>%
    transmute(label = cohort, n = n, n_events = n_events,
              HR = HR, lower = HR_lower, upper = HR_upper, p = p,
              row_type = "study")

  pi <- pred_intervals %>% filter(gene == GENE)
  ms <- meta_summary %>% filter(gene == GENE)

  pooled_row <- tibble::tibble(
    label = "Pooled (random-effects)", n = ms$n_total, n_events = ms$n_events,
    HR = ms$pooled_HR, lower = ms$pooled_HR_lower, upper = ms$pooled_HR_upper,
    p = ms$pooled_p, row_type = "pooled"
  )
  pi_row <- tibble::tibble(
    label = "95% Prediction interval", n = NA, n_events = NA,
    HR = pi$pooled_HR, lower = pi$pi_HR_lower, upper = pi$pi_HR_upper,
    p = NA, row_type = "pi"
  )

  bind_rows(cohort_rows, pooled_row, pi_row) %>%
    mutate(row_id = row_number(),
           label = factor(label, levels = rev(label)))
}

# ---- 4D: leave-one-out + full-pooled reference row --------------------------
build_data_4D <- function() {
  loo_rows <- loo_meta %>%
    filter(gene == GENE) %>%
    transmute(label = paste0("Omit ", omitted), n = NA, n_events = NA,
              HR = pooled_HR, lower = pooled_HR_lower, upper = pooled_HR_upper,
              p = pooled_p, row_type = "loo")

  ms <- meta_summary %>% filter(gene == GENE)
  full_row <- tibble::tibble(
    label = "All 5 cohorts (reference)", n = ms$n_total, n_events = ms$n_events,
    HR = ms$pooled_HR, lower = ms$pooled_HR_lower, upper = ms$pooled_HR_upper,
    p = ms$pooled_p, row_type = "pooled"
  )

  bind_rows(loo_rows, full_row) %>%
    mutate(row_id = row_number(), label = factor(label, levels = rev(label)))
}

# ---- 4E: interaction term, per-cohort + pooled -------------------------------
build_data_4E <- function() {
  ixn_rows <- ixn_per_cohort %>%
    filter(gene == GENE) %>%
    mutate(
      HR_ixn = exp(coef_ixn),
      lower = exp(coef_ixn - 1.96 * coef_ixn_se),
      upper = exp(coef_ixn + 1.96 * coef_ixn_se)
    ) %>%
    transmute(label = cohort, n = NA, n_events = NA,
              HR = HR_ixn, lower = lower, upper = upper, p = coef_ixn_p,
              row_type = "study")

  ixs <- ixn_summary %>% filter(gene == GENE)
  pooled_row <- tibble::tibble(
    label = "Pooled interaction", n = NA, n_events = NA,
    HR = ixs$pooled_HR_ixn, lower = ixs$pooled_HR_ixn_lower, upper = ixs$pooled_HR_ixn_upper,
    p = ixs$pooled_p_ixn, row_type = "pooled"
  )

  bind_rows(ixn_rows, pooled_row) %>%
    mutate(row_id = row_number(), label = factor(label, levels = rev(label)))
}

# ---- shared forest builder ---------------------------------------------------
# top_margin_mm parameter ADDED this round (coordinator layout-polish pass --
# discovered during the mandatory re-QC of the whole composite, NOT part of
# the coordinator's 2 explicitly requested fixes, but a genuine overlap
# defect that must not ship): panel 4E's row labels ("Pooled interaction" /
# "TCGA" / "CGGA_b1" / "CGGA_b2") were rendering with VISIBLE vertical
# overlap -- confirmed by a 2x zoomed pixel crop showing "TCGA" drawn
# directly on top of "Pooled interaction"'s descenders and touching
# "CGGA_b1" below it. Root cause: 4C/4D/4E share this one build_forest()
# function/theme, but after the font-overhaul session split row 2 into
# row2a (4C|4D, 44mm slot, 6-7 rows each) and row2b (4E, only 32mm slot, 4
# rows), the FIXED vertical chrome (tag gutter + top/bottom plot.margin +
# x-axis title/ticks, ~25mm total, independent of row count) ate a much
# larger fraction of 4E's shorter slot -- net usable plotting height for
# labels dropped to ~7mm for 4E's rows vs ~19mm for 4C/4D's rows, i.e. 4E
# actually had LESS room per row despite having fewer rows. Since 4E no
# longer needs to align top-to-bottom with 4C/4D (they are separate
# patchwork rows after the split, only sharing column width for visual
# consistency), giving 4E a smaller top margin here is safe -- default 6mm
# (unchanged for 4C/4D) vs 4mm for 4E, reclaiming ~2mm of net row space
# with no effect on 4C/4D.
build_forest <- function(df, panel_letter, x_title, xlim = FOREST_XLIM, show_pi = FALSE,
                          top_margin_mm = 6) {
  df <- df %>% mutate(sig = sig_marker(p))

  p <- ggplot(df, aes(x = HR, y = label))

  if (show_pi) {
    pi_df <- df %>% filter(row_type == "pi")
    p <- p + geom_errorbarh(data = pi_df, aes(xmin = lower, xmax = upper),
                             height = 0.28, colour = COL$pi_border, linewidth = 0.9)
    p <- p + geom_point(data = pi_df, shape = 23, size = 3.2,
                         fill = COL$pi_fill, colour = COL$pi_border, stroke = 0.6)
  }

  study_df <- df %>% filter(row_type %in% c("study", "loo"))
  pooled_df <- df %>% filter(row_type == "pooled")

  p <- p +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.35) +
    geom_errorbarh(data = study_df, aes(xmin = lower, xmax = upper), height = 0.16,
                    colour = "grey20", linewidth = 0.45) +
    geom_point(data = study_df, size = 1.15, shape = 15, colour = "grey20") +
    geom_errorbarh(data = pooled_df, aes(xmin = lower, xmax = upper), height = 0.16,
                    colour = "black", linewidth = 0.55) +
    geom_point(data = pooled_df, shape = 18, size = 3.0, colour = "black") +
    # Leading 2 spaces ADDED to the label string this round (coordinator
    # layout-polish directive): `aes(x=Inf), hjust=0` anchors the text's own
    # LEFT edge exactly at the panel's right boundary with zero gap -- the
    # first character ("0" of "0.87...") was drawn touching the border line
    # itself. `position_nudge()`/a numeric offset added to `x` cannot fix
    # this (Inf + any finite constant is still Inf, so any data-space nudge
    # has no effect on an Inf-anchored geom). Prepending fixed leading-space
    # characters to the label string itself is the robust idiom here: it
    # creates a small, consistent physical gap (space-glyph width is roughly
    # constant regardless of the rest of the string) WITHOUT reintroducing
    # the fragile data-coordinate coupling that the x=Inf switch was
    # specifically adopted to eliminate (see the extensive header comment
    # above on the original multiplier-hack failure). Applied identically to
    # both label branches (with/without significance marker) so 4C/4D/4E all
    # get the same gap.
    geom_text(aes(x = Inf,
                  label = ifelse(sig == "" | row_type == "pi",
                                  sprintf("  %.2f [%.2f-%.2f]", HR, lower, upper),
                                  sprintf("  %.2f [%.2f-%.2f] %s", HR, lower, upper, sig))),
              size = pt2mm(8), hjust = 0, family = FONT_FAMILY) +
    # Tick breaks trimmed to 0.5/1/2 (log10-evenly-spaced, gap=0.301 each --
    # dropping "3" removed a decorative break; no BLOC1S1 HR point estimate
    # or CI bound in 4C/4D/4E reaches above ~1.6, and the widest interval
    # anywhere in the three panels -- the 4C prediction-interval diamond --
    # tops out at 1.89, verified directly from
    # stats_fixes/prediction_intervals.csv). Root cause of the residual
    # "0.5"/"1" label collision (v2 QC crop) was NOT break spacing -- it was
    # the scale's upper numeric limit reserving far more axis range than
    # needed, compressing the visible 0.5-2 tick region.
    #
    # ROOT-CAUSE CORRECTION (this session, font-overhaul QC): two earlier
    # attempts at this same problem (multiplier 1.5, then 1.7x on
    # `xlim[2]`) were the WRONG lever and were reverted. Both tried to fix a
    # PHYSICAL clearance problem (will the annotation string's ink cross the
    # panel's right border line?) by tuning the DATA-coordinate upper limit,
    # because the annotation was anchored via `geom_text(aes(x = xlim[2] *
    # 1.35), hjust = 0)` -- a fixed DATA value. That coupling is fragile by
    # construction: growing the multiplier only pushes the anchor a few
    # more pixels from the border, but the annotation STRING itself (up to
    # 22.93mm long at the 8pt floor, e.g. "0.97 [0.88-1.06] n.s.") is far
    # wider than any reasonable clearance gap, so raising the multiplier
    # from 1.5 to 1.7 merely moved WHICH character the border sliced
    # through (confirmed empirically: rendered-PDF pixel measurement showed
    # the anchor moved from fraction 0.952 to 0.901 of panel width as
    # intended, but the border line still visibly crossed the 2nd-3rd
    # character of every HR/CI string, since >85% of the string's own
    # length necessarily extends past that anchor into/past the border
    # regardless of where the anchor itself sits inside the panel). No
    # further multiplier increase fixes this without either wasting most of
    # the panel's width as dead axis range or eventually pushing the anchor
    # so far left it collides with the plotted error bars/points.
    #
    # Fix: decouple the annotation from the data scale entirely.
    # `geom_text(aes(x = Inf), hjust = 0)` is ggplot2's built-in idiom for
    # anchoring text exactly AT the panel's right edge (Inf resolves to the
    # panel boundary at draw time, not to a data value) -- the full string
    # then bleeds rightward into the margin via
    # plot.margin(right=26mm)+coord_cartesian(clip="off"), with NO part of
    # the string positioned inside the visible data area, so the border
    # line can never cross through annotation ink again, at any font size.
    # This also means the visible x-axis range no longer needs to reserve
    # any padding for the annotation -- limits reverted to the plain
    # `xlim` (HR 0.5-3.0) passed in, i.e. the multiplier hack is removed.
    scale_x_log10(limits = xlim, breaks = c(0.5, 1, 2),
                   labels = c("0.5", "1", "2"),
                   expand = expansion(mult = c(0.02, 0))) +
    # y-expansion tightened 0.6(default)->0.4 units on each end this round:
    # discrete-scale default padding is a FIXED number of category-units
    # regardless of row count, so it eats a proportionally bigger slice of
    # 4E's already-short row budget (4 rows) than 4C/4D's (6-7 rows). 0.4
    # still leaves clear separation between the axis frame and the
    # first/last row's marker in all three panels (verified visually) while
    # reclaiming real vertical room for row-label spacing.
    scale_y_discrete(expand = expansion(add = c(0.4, 0.4))) +
    coord_cartesian(clip = "off") +
    labs(x = x_title, y = NULL) +
    theme_frontiers(base_size = GEOM$font_axis_title_pt) +
    theme(
      axis.text.y = element_text(size = GEOM$font_axis_tick_pt, colour = "black"),
      panel.grid.major.y = element_blank(),
      # Right margin raised 24->26mm to fit the 8pt HR/CI annotation text
      # (was ~5.3pt/24mm; measured real longest string at 8pt Arial, e.g.
      # "0.86 [0.67-1.12] n.s.", is 22.93mm -- 26mm leaves a real safety
      # margin). This margin, plus the row-label column (measured real max
      # "Pooled (random-effects)"/"All 5 cohorts (reference)" ~29mm at 8pt),
      # no longer fits 3 panels side-by-side at 60mm each with adequate
      # clearance -- 07_assemble_fig4.R restructures row 2 into two
      # sub-rows (4C+4D at 90mm each, then 4E alone at 90mm) instead of one
      # row of three 60mm columns. Top margin is a parameter now (see
      # top_margin_mm header comment) -- 6mm default for 4C/4D, 4mm for 4E.
      plot.margin = margin(top_margin_mm, 26, 3, 3, unit = "mm")
    ) +
    panel_label(panel_letter)

  p
}

build_panel_4C <- function() build_forest(build_data_4C(), "c", "Hazard ratio (log scale)", show_pi = TRUE)
build_panel_4D <- function() build_forest(build_data_4D(), "d", "Pooled hazard ratio (log scale)")
build_panel_4E <- function() build_forest(build_data_4E(), "e", "HR (BLOC1S1 x IDH-mut interaction)",
                                            top_margin_mm = 4)

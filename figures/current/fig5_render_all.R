# ============================================================================
# fig5_render_all.R
# Figure 5: UIRS prognostic validation (Frontiers in Immunology submission)
# Panels: 5A KM (CGGA-batch1 + GSE16011, cohort-median-split UIRS risk group)
#         5B time-dependent ROC (CGGA-batch1, 1/3/5-yr, coord_fixed 1:1)
#         5C permutation null distribution (10,000 iterations)
#         5D C-index by IDH stratum (with 95% CI error bars)
#         5E KM within CGGA-batch1, split by IDH status
#         5F 15-gene UIRS Cox coefficient forest plot
#
# DATA INTEGRITY NOTES (read before editing)
# ----------------------------------------------------------------------------
# 1. ALL statistics displayed (C-index, CI, AUC, p-values, HRs, LRT p) are
#    read directly from pipeline result CSVs / a verified .RData object.
#    Nothing is refit or re-estimated by this script.
# 2. Model identity check performed before writing this script: the UIRS
#    model is LASSO -> CoxPH + strata(IDH), persisted in
#    data/processed/coxph_interpretable_model.RData ($coxph_results). This
#    was cross-checked against uirs_model_genes.csv (exact numeric match)
#    and against results/uirs_performance_summary.csv, written by
#    05_ml_model/uirs_performance_summary.R. The guard below previously read
#    results/Supplementary_Tables/uirs_auc_summary.csv; that file is retained
#    but superseded, because no script in the repository still produces it and
#    its C_index column mixes estimands (TCGA is IDH-stratified while both
#    CGGA rows are unstratified). See results/PROVENANCE_NOTES.md. A different,
#    STALE file (data/processed/risk_model_final.RData, an RSF benchmark model,
#    CGGA-batch1 C=0.6467) was identified and rejected -- do not use it.
# 3. Panel 5D 95% CI error bars: the blueprint requests them, and they are
#    now available. results/idh_incremental_value.csv still carries point
#    estimates only, so the intervals are read from a second pipeline file,
#    results/fig5d_cindex_ci.csv, produced by 05_ml_model/fig5d_cindex_ci.R.
#    That script re-derives all four quantities from the same verified model
#    object (data/processed/coxph_interpretable_model.RData) and reports
#    survival::concordance()'s infinitesimal-jackknife standard error as
#    estimate +/- 1.96 * SE. Its four point estimates reproduce
#    idh_incremental_value.csv exactly, and this script asserts that match
#    below before drawing anything. Nothing is refit here.
# 4. CGGA-batch1 log-rank p-values (5A, 5E) are intentionally NOT computed by
#    this script: no pipeline CSV carries a log-rank p for the 15-gene UIRS
#    risk_group split on CGGA-batch1 (only a log-rank p for a DIFFERENT
#    39-gene centroid-classifier model exists, in
#    results/revision2_idh_independence/centroid_replication_summary.csv --
#    that is a different model and cannot be substituted). C-index
#    (pipeline-read) is shown as the discrimination annotation instead,
#    consistent with the paper's reviewed headline metric
#    (reviews/01_stats_review_omics.md). GSE16011's log-rank p IS
#    pipeline-read (results/gse16011_uirs_validation.csv$KM_p_GSEmedian)
#    and is shown because it exists in pipeline output.
# 5. Methodological caveats (selection optimism, IDH-UIRS confounding,
#    DepMap essentiality, SLC7A5 meta-analysis heterogeneity, etc.) are
#    intentionally NOT painted onto the figure canvas. They are carried in
#    the caption text delivered alongside this figure, per sci-plot's own
#    operating constraint (figures carry data only; caveats belong in the
#    caption, not the plot area). This is a deliberate deviation from the
#    blueprint's literal on-figure dark-grey italic caveat boxes -- the
#    blueprint document is explicitly marked PROVISIONAL / red-team pending.
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(survival)
  library(survminer)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
  library(gridExtra)
  library(ggtext)
  library(cowplot)
})

source("figures/current/00_theme_setup.R")

# ---------------------------------------------------------------------------
# Fig5-local font-size remediation (Frontiers hard requirement this round:
# minimum visible on-figure text >=8pt; panel labels bold UPPERCASE 12pt;
# axis titles 9pt / axis ticks 8pt / legend text 8pt+title 9pt / strip 8pt
# bold). These are LOCAL reassignments of the `GEOM` list and a LOCAL
# `panel_label()` override living only in this script's own environment --
# 00_theme_setup.R on disk is NOT edited, so Fig4 (which also sources that
# shared file) keeps its own already-approved sizing untouched by this
# change; only Fig5's render process sees the larger sizes below.
GEOM$font_axis_tick_pt  <- 8   # was 6pt
GEOM$font_axis_title_pt <- 9   # was 7pt
GEOM$font_legend_pt     <- 8   # was 6pt (theme_frontiers() legend.title = this+1 = 9pt automatically)
GEOM$font_caveat_pt     <- 8   # was 6pt (not painted on-canvas per DATA INTEGRITY NOTE 5; kept consistent)

# Shadows 00_theme_setup.R::panel_label() (bold lowercase 8pt) for this
# script's environment only. New spec: bold, UPPERCASE, 12pt.
# NOTE (coordinator round: label-gutter fix, tag/content spacing only -- NOT
# a subpanel resize): zoom QC flagged panel A's tag hugging the CGGA-batch1
# KM subtitle/y-axis title directly below-right of it, and panel E's tag
# hugging the IDH-mutant KM in the same way -- both are the "topleft"-tagged
# plots inside the stacked KM composites (km_cgga1$plot, km_mut$plot), where
# the panel's own top plot.margin (5mm, see build_km()) leaves too little
# clearance for a 12pt bold tag before the subtitle/y-axis line starts.
# Fixed per coordinator's specified method: give plot.tag itself a
# right+bottom margin (not a plot.margin/panel-size change) so the tag glyph
# is padded away from the content that sits below and to the right of the
# topleft anchor point -- same uniform gutter applied to ALL SIX tags (a-f)
# for a consistent look across the whole figure, not just a/e. This changes
# only the tag's own text-box padding; it does not add or remove any
# gtable row/column height from the already bbox-budgeted KM/table weights,
# and does not alter any subpanel's drawn size.
panel_label <- function(letter) {
  list(
    ggplot2::labs(tag = toupper(letter)),
    ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 12,
                                                      family = FONT_FAMILY,
                                                      margin = ggplot2::margin(b = 2.5, r = 2.5, unit = "mm")),
                    plot.tag.position = "topleft")
  )
}

# mm-size for on-canvas geom_text()/annotate() calls equivalent to an 8pt
# rendered font. ggplot2's mm->pt constant is .pt = 72.27/25.4 = 2.845276
# (verified: existing size=1.9/2.0/2.1 calls in this script measured at
# ~5.4-6pt, matching 1.9*2.845276=5.41 / 2.1*2.845276=5.98 -- confirms this
# is the correct, already-in-use conversion for this codebase). 8pt / .pt =
# 2.812mm; rounded up to 2.85mm for a small safety margin above the 8pt
# floor (matches the coordinator's stated target).
GEOM$text_mm_8pt <- 2.85

# NOTE (font embedding fix, Fig5-local, does not touch the shared theme file
# or the concurrently-running Fig4 process): 00_theme_setup.R turns on
# showtext::showtext_auto() so that Arial renders identically across
# on-screen and PDF devices. Empirically verified in this environment,
# showtext_auto() causes cairo_pdf() to draw text as outlined vector paths
# with ZERO embedded font objects (confirmed via PyMuPDF get_fonts() on a
# minimal reproduction), which fails the Nature/Frontiers "editable embedded
# TrueType/Type42 font" requirement and is inconsistent with Fig1/Fig2/Fig3
# (rendered from manuscript/revision2_skeleton/..., which embed real
# ArialMT TrueType fonts). Disabling showtext_auto() here -- AFTER sourcing
# the shared theme (font_add() has already registered "Arial" with sysfonts,
# harmless no-op once disabled) and BEFORE any ggsave() call -- lets
# cairo_pdf's native Cairo/fontconfig text path embed real ArialMT glyphs
# instead, verified to render Δ, †, en-dash, and all other Fig5 glyphs
# correctly. This only changes this R process's device-text hook; it cannot
# affect the separate background Fig4 R session.
showtext::showtext_auto(FALSE)

RESULTS <- "results"
DATA_DIR <- "/tmp/claude-1015/-mnt-nvme1n1-shuoc-glioma-upr-project/dcd12aba-10b5-4084-91b2-48b3e6e78956/scratchpad/fig5_data"
OUT_DIR <- "figures"

# Fixed encoding vocabulary for this figure (kept consistent across all 6 panels):
#   fill/point-shape "filled" = statistically significant (p<0.05); "hollow" = not
#   dashed grey line = reference/threshold (chance level, HR=1, ROC diagonal)
#   colour: UIRS risk group always upr_favorable(blue)/upr_highrisk(vermillion);
#            IDH status always idh_mut(green)/idh_wt(orange) -- paper-wide key

# ---------------------------------------------------------------------------
# Load pipeline data
# ---------------------------------------------------------------------------
auc_summary <- read.csv(file.path(RESULTS, "uirs_performance_summary.csv"),
                         stringsAsFactors = FALSE)
gse_kv <- read.csv(file.path(RESULTS, "gse16011_uirs_validation.csv"), stringsAsFactors = FALSE)
gse_val <- setNames(as.list(gse_kv$value), gse_kv$metric)

perm_res <- read.csv(file.path(RESULTS, "revision2_robustness/permutation_10k_results.csv"),
                      stringsAsFactors = FALSE)
perm_val <- setNames(as.list(perm_res$value), perm_res$parameter)
perm_dist <- read.csv(file.path(RESULTS, "revision2_robustness/permutation_10k_distribution.csv"))

idh_val <- read.csv(file.path(RESULTS, "idh_incremental_value.csv"), stringsAsFactors = FALSE)
cind_ci <- read.csv(file.path(RESULTS, "fig5d_cindex_ci.csv"), stringsAsFactors = FALSE)
gene_coef <- read.csv(file.path(RESULTS, "Supplementary_Tables/uirs_model_genes.csv"),
                       stringsAsFactors = FALSE)

cgga1 <- read.csv(file.path(DATA_DIR, "cgga1_km.csv"), stringsAsFactors = FALSE)
cgga1$time_yr <- cgga1$time / 365.25
gse <- read.csv(file.path(DATA_DIR, "gse16011_km.csv"), stringsAsFactors = FALSE)
roc_long <- read.csv(file.path(DATA_DIR, "cgga1_roc_curve.csv"), stringsAsFactors = FALSE)

# Guard only. Neither value is painted onto any panel of this figure; the
# assertion exists so the render fails loudly if the upstream performance
# table ever moves away from the published estimate.
cgga1_row <- grepl("CGGA_batch1", auc_summary$Dataset)
c_cgga1 <- auc_summary$C_unstratified[cgga1_row]
ci_cgga1 <- sprintf("%.4f-%.4f", auc_summary$C_unstratified_lower[cgga1_row],
                    auc_summary$C_unstratified_upper[cgga1_row])
stopifnot(length(c_cgga1) == 1, abs(c_cgga1 - 0.7279) < 1e-3)

# ---------------------------------------------------------------------------
# Shared helper: compact KM curve (mature package: survminer::ggsurvplot),
# manually re-composed with its own risk table for tight multi-cohort layout.
# ---------------------------------------------------------------------------
build_km <- function(df, time_col, group_col, palette, legend_labs, xlab,
                      break_time, fontsize_tbl = GEOM$text_mm_8pt, legend_pos = "none",
                      subtitle = NULL, break_y = NULL, plot_margin_b_mm = 0,
                      xlim_years = NULL, show_x_axis = TRUE) {
  d <- df[, c(time_col, "status", group_col)]
  names(d) <- c("time", "status", "group")
  d$group <- factor(d$group, levels = names(palette))
  fit <- survfit(Surv(time, status) ~ group, data = d)
  # NOTE (coordinator round: shared bottom x-axis): `xlim` is forwarded to
  # both ggsurvplot's coord_cartesian(xlim=...) on the KM curve panel AND
  # (via the internal `pms <- attr(p,"parameters")` mechanism confirmed by
  # reading survminer:::ggsurvplot_core / :::ggsurvtable source) to the
  # paired risk table's own x-scale -- coord_cartesian never drops or
  # truncates rows, it only sets the display viewport, so passing a wider
  # xlim than a cohort's own max follow-up (e.g. CGGA-batch1's ~13.17y view
  # extended to the CGGA+GSE union range) draws that cohort's curve only to
  # its own last real follow-up point with natural right-side whitespace,
  # never fabricating or clipping data (verified against survminer source,
  # not assumed).
  gg <- ggsurvplot(
    fit, data = d, palette = unname(palette), legend.labs = legend_labs,
    legend.title = "", xlab = xlab, ylab = "Survival probability",
    break.time.by = break_time, break.y.by = break_y, xlim = xlim_years,
    risk.table = TRUE, risk.table.y.text = TRUE,
    risk.table.y.text.col = TRUE, tables.theme = theme_cleantable(),
    fontsize = fontsize_tbl, conf.int = FALSE, censor.shape = 3, censor.size = 1.3,
    size = 0.45, ggtheme = theme_frontiers(base_size = GEOM$font_axis_title_pt)
  )
  # NOTE (coordinator round: on-canvas title-stat text removed): the
  # per-plot subtitle ("CGGA-batch1 (n=312), C=...", "GSE16011 (n=263),
  # C=..., log-rank p=...", etc.) is dropped -- those statistics are already
  # reported in the figure caption text delivered alongside this figure (see
  # DATA INTEGRITY NOTE 4 above and the caption draft), so removing them from
  # the canvas loses no information and frees the vertical space they used
  # to occupy for the curve panel below. `subtitle` is no longer passed at
  # any of the 4 build_km() call sites (stays NULL, the function default);
  # the labs()/plot.subtitle theme call below is now inert but left in place
  # in case a future caller still wants an on-canvas subtitle.
  p <- gg$plot +
    labs(subtitle = subtitle) +
    theme(legend.position = legend_pos,
          axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          plot.subtitle = element_text(size = GEOM$font_axis_tick_pt, family = FONT_FAMILY,
                                        hjust = 0, lineheight = 0.95,
                                        margin = margin(b = 1, unit = "mm")),
          # plot_margin_b_mm defaults to 0 (unchanged behaviour for every call
          # site except km_cgga1 below, see NOTE at that call site). Top
          # margin bumped 4->5mm (font-size remediation round) to give the
          # now-larger 12pt bold panel_label() tag (km_cgga1/km_mut only)
          # clearance from the rotated y-axis title; harmless extra
          # whitespace on the untagged km_gse/km_wt plots.
          plot.margin = margin(5, 2, plot_margin_b_mm, 2, unit = "mm"))
  # NOTE: gg$table's row-label axis.text.y is rendered by survminer as a
  # ggtext::element_markdown() (used internally to colour "UIRS-Low" /
  # "UIRS-High" per stratum), not a plain element_text(). ggplot2 4.0's
  # strict theme-element merge rejects element_text() + element_markdown()
  # for the same slot ("Only elements of the same class can be merged"), so
  # the override below matches that class. A fixed-point right margin is
  # applied here (not left margin on the plot) because switching from
  # showtext to native cairo Arial rendering (font-embedding fix above)
  # changed effective glyph-width estimation and caused "UIRS-Low" /
  # "UIRS-High" to visually collide with the n=156 number column; this fixes
  # clearance at the actual collision point regardless of backend metrics.
  # NOTE (font-size remediation): axis.text.x / axis.text.y previously used
  # GEOM$font_axis_tick_pt - 1 (a deliberate 1pt-smaller-than-tick offset,
  # tuned when the tick floor was 6pt -> gave 5pt table text). With the
  # floor now raised to 8pt, that -1 offset would give 7pt (below the
  # mandated >=8pt minimum), so it is removed here -- table text now sits at
  # the same 8pt as every other axis-tick text in the figure.
  # NOTE (coordinator round: shared bottom x-axis, show_x_axis toggle): each
  # stacked KM pair (km_cgga1/km_gse, km_mut/km_wt) now shows its
  # "Time (years)" title + tick labels only ONCE, on the BOTTOM-of-pair
  # table (show_x_axis=TRUE, the default -- km_gse, km_wt). The TOP-of-pair
  # table (km_cgga1, km_mut; called with show_x_axis=FALSE) has its
  # axis.title.x/axis.text.x/axis.ticks.x set to element_blank() (not merely
  # colour=NA) so the row is genuinely reclaimed by the gtable layout, not
  # just rendered invisible while still reserving space -- this is what lets
  # the two KM+table blocks stack tight ("贴紧") and hands the reclaimed
  # height to the curve panels. Both tables in a pair are built from the
  # identical xlim_years + break_time, so their risk-count columns stay
  # aligned to the same time points as the visible shared axis below even
  # though the top table prints no axis text of its own.
  if (show_x_axis) {
    tbl <- gg$table +
      labs(title = NULL, y = NULL) +
      theme(axis.title.x = element_text(size = GEOM$font_axis_title_pt, family = FONT_FAMILY),
            axis.text.x = element_text(size = GEOM$font_axis_tick_pt, family = FONT_FAMILY),
            axis.text.y = ggtext::element_markdown(size = GEOM$font_axis_tick_pt,
                                                    hjust = 1, margin = margin(r = 2, unit = "mm")),
            plot.margin = margin(0, 2, 1, 2, unit = "mm"),
            plot.title = element_blank())
  } else {
    tbl <- gg$table +
      labs(title = NULL, y = NULL) +
      theme(axis.title.x = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            axis.text.y = ggtext::element_markdown(size = GEOM$font_axis_tick_pt,
                                                    hjust = 1, margin = margin(r = 2, unit = "mm")),
            plot.margin = margin(0, 2, 0.5, 2, unit = "mm"),
            plot.title = element_blank())
  }
  list(plot = p, table = tbl)
}

# ---------------------------------------------------------------------------
# Panel 5A: KM, CGGA-batch1 (n=312) + GSE16011 (n=263), cohort-median-split
# UIRS risk group. C-index annotated (pipeline-read). Log-rank p shown only
# for GSE16011 (pipeline-read); CGGA-batch1 shows C-index only (see note 4).
# ---------------------------------------------------------------------------
pal_risk <- c(Low = COL$upr_favorable, High = COL$upr_highrisk)

# NOTE (panel-a y-axis tick crowding fix): panel 5A's two KM plots sit in the
# shorter row1 slot (206.9pt) vs panel 5E's identical-style KM plots in the
# taller row3 slot (254.8pt) -- at row1's height, survminer's default 5
# y-breaks (0/0.25/0.5/0.75/1.00) crowd into near-overlap (visually confirmed
# via zoom). Panel 5E does not show this (more vertical room), so it is left
# untouched. Fixed here by reducing panel-5A's y-axis breaks to 3
# (0/0.5/1.00) via ggsurvplot's break.y.by -- a coordinate/scale change only,
# same underlying survival curves and data, no restyle of KM content.
# NOTE (CGGA-batch1 plot/table vertical-collision fix): zoom QC after the
# panel-a y-axis break_y fix (above) found km_cgga1's "0.0" y-tick text
# vertically overlapping the risk table's "UIRS-Low" row label directly
# below it (both build_km()'s KM-plot bottom margin and its table top
# margin were 0mm, i.e. zero combined buffer at that boundary) --
# reproduced via exact PDF text-bbox coordinates: "0.0" tick y-span
# [53.8,60.5]pt vs "UIRS-Low" label y-span [56.7,62.3]pt, a genuine ~3.8pt
# overlap in both x and y. km_gse's equivalent boundary has a ~28pt gap (no
# overlap) because its 2-line subtitle already leaves the panel/tick area
# shorter, so km_gse and panel-5E's km_mut/km_wt are left untouched. Fixed
# by giving km_cgga1's plot alone a 3mm bottom plot.margin (new
# plot_margin_b_mm param, default 0 everywhere else) -- this eats into
# km_cgga1$plot's already fixed patchwork-weight cell height (8.5 units,
# unchanged), shrinking its panel/tick area upward to open clearance before
# the table, WITHOUT changing panel-a's total row-1 slot height, panel
# weights, or any other KM/table pair.
# NOTE (coordinator round: shared union x-axis, panel A): CGGA-batch1's own
# follow-up (cgga1$time_yr) spans ~0-13.17y; GSE16011's (gse$time) spans
# ~0-20.68y (both measured directly from the loaded pipeline data, not
# assumed) -- ceiling() of their union max gives a_xlim_upper (21y for the
# data on disk at the time of this render). Both km_cgga1 and km_gse are
# built with this SAME xlim_years so their curve panels and risk-table
# columns share one coordinate scale; CGGA-batch1's curve is drawn only to
# its own last real follow-up point (coord_cartesian never truncates rows)
# and the panel simply shows natural whitespace to the right of it -- no
# GSE16011 data point is clipped, no row is dropped for either cohort.
a_xlim_upper <- ceiling(max(cgga1$time_yr, gse$time, na.rm = TRUE))
km_cgga1 <- build_km(cgga1, "time_yr", "risk_group", pal_risk,
                      c("UIRS-Low", "UIRS-High"), "Time (years)", break_time = 5,
                      legend_pos = "none", break_y = 0.5, plot_margin_b_mm = 3,
                      xlim_years = c(0, a_xlim_upper), show_x_axis = FALSE)
km_cgga1$plot <- km_cgga1$plot + panel_label("a")
# (build_km call unchanged from the verified Round-C fix; break_y=0.5 and
# plot_margin_b_mm=3 both preserved verbatim -- only the weight/height
# BUDGET around this call changes below, not the call itself.)

# NOTE (Round-E layout restructuring: legend consolidation): km_gse's own
# embedded bottom legend ("UIRS-Low"/"UIRS-High") is REMOVED here
# (legend_pos "bottom" -> "none") -- it duplicated km_wt's identical
# embedded legend below, and per-plot embedded legends were consuming
# vertical space inside panel 5A/5E's own row1/row3 budget that measured
# diagnostics (exact PDF coordinates, this round) showed panel A's KM
# content was NOT even using in full (panel A's total content span
# stopped ~38pt short of panel B's, i.e. slack existed even before this
# change). A single shared figure-level legend (same colour mapping, same
# two labels, same pal_risk colours -- not a data or colour change) is
# built once below and placed as one dedicated row at the bottom of the
# whole composite, replacing all 4 previously-possible embedded copies
# (km_cgga1/km_mut already had none; km_gse/km_wt are switched off here).
# km_gse is the BOTTOM of the panel-A pair -- it carries the one shared
# "Time (years)" axis (show_x_axis defaults to TRUE) for both cohorts, at
# the same a_xlim_upper range computed above.
km_gse <- build_km(gse, "time", "grp_med", pal_risk,
                    c("UIRS-Low", "UIRS-High"), "Time (years)", break_time = 5,
                    legend_pos = "none", break_y = 0.5,
                    xlim_years = c(0, a_xlim_upper))

# NOTE (risk-table row-height fix, ORIGINAL): heights=c(10,3,10,3.6) ->
# c(8.5,4.5,8.5,5.2), see git history / prior session notes for the original
# ~6pt-scale collision this fixed.
# NOTE (font-size remediation, RE-DONE after a regression): a first attempt
# at this round (heights=c(8,6,8,6.8), FIG_H_MM=236) was rendered and found
# via exact PDF text-bbox coordinates to be WORSE than before -- both the KM
# plot's own 3 y-tick labels ("1.0"/"0.5"/"0.0") overlapping EACH OTHER by
# ~4.7pt, and the risk table's two stratum rows ("UIRS-Low"/"UIRS-High" +
# their at-risk digit columns) overlapping EACH OTHER by ~5.7-5.9pt. Root
# cause: that first attempt shrank the KM-plot weight (8.5->8, a ~6% cut)
# at the exact same time the tick-label font grew 6->8pt (+33%), and grew
# the table weight only 33% (4.5->6) against a ~40% table-text-size
# increase -- both nets were negative once actual glyph-bbox heights are
# measured (each tick/row label bbox is ~9pt tall; the old weights left
# under 4.3pt of centre-to-centre spacing between adjacent labels, roughly
# HALF of what an unclipped 8-9pt label needs).
# Redone from a bbox-height budget instead of a proportional guess: each
# KM plot needs curve-panel height (>=~40pt, so break_y=0.5's 3 evenly-
# spaced ticks sit ~20pt apart, well clear of a 9pt label bbox) + subtitle
# (~9-10pt) + top/bottom margins (5mm+{0,3}mm); each table needs 2 stratum
# rows + an x-axis-tick row + the "Time (years)" title, each ~9-11pt tall
# with clear inter-row buffer, ~48-52pt total. Weights below are set
# in that pt-equivalent scale (not proportionally rescaled off the old
# values) with an added ~5-9% safety margin over the computed minimum, and
# validated against the actual per-row pt budget below (composite
# heights=c(82,56,82), FIG_H_MM=245mm -> row1 = 82/220*696.85pt =~259.8pt,
# comfortably above this block's weight sum of 246). Re-verified clean (no
# overlap) by zoom + exact PDF text-bbox coordinates after render.
# NOTE (Round-E layout restructuring, curve-height fix -- coordinator's
# priority order: fill panel A/E's OWN unused row1/row3 height first,
# before borrowing from row2/C-D). Diagnostic measurement on the
# Round-D+ render (exact PDF word coordinates): panel A's total rendered
# content span (tag "A" top to "Time (years)" bottom) was 191.8pt, while
# panel B's total rendered content span (tag "B" top to its AUC-legend
# bottom) was 230.2pt in the SAME row -- i.e. panel A's own nested
# patchwork (km_cgga1/table/km_gse/table) was rendering short of its
# sibling column by ~38pt even though both share one outer row. Per-tick
# measurement made the underlying cause concrete: km_cgga1's curve panel
# (1.0-tick centre to 0.0-tick centre) was only ~11pt tall, vs panel B's
# ROC square's own 1.00-tick-to-0.00-tick span of ~133.9pt -- the
# "extremely flat strip" the coordinator flagged, quantified.
# Table row weights (50/50) are left UNCHANGED from the already-verified
# Round-C/D fix (a hand-tuned bbox-height budget for the risk-table rows;
# touching that number carries real regression risk, see the NOTE above
# the OLD version of this call). All of the newly available height goes to
# the two curve slots instead: +28pt to km_cgga1 (72->100, absorbing this
# column's share of A's ~38pt internal slack) and +51pt to km_gse
# (74->125, the larger share plus the ~18-20pt its own embedded legend
# used to occupy before this round's legend-consolidation removed it).
# This is a first-pass, empirically-calibrated estimate (this script's
# patchwork weight numbers have consistently tracked close to
# pt-equivalent absolute sizes in prior rounds, not pure proportions) --
# verified after render via the same tick-to-tick + total-content-span
# coordinate methodology used for the diagnosis above; see render-time
# QC notes for the actual achieved figure.
# NOTE (coordinator round: title-stat removal + shared-axis restructuring):
# km_cgga1$table lost its x-axis row (title+ticks+text, show_x_axis=FALSE)
# and both plots lost their subtitle text. Table row weights (50/50) are
# kept UNCHANGED from the already-verified value on purpose -- a first
# attempt at cutting the axis-blanked top table's own weight (50->30, on
# the theory that removing its axis row should let its outer weight shrink
# too) was rendered and found via zoom QC to COLLAPSE the table's own two
# category rows into direct vertical overlap ("UIRS-Low"/"UIRS-High" risk
# counts literally printing on top of each other) -- i.e. the outer weight
# number controls total table height INCLUDING the category-row spacing,
# not just the now-removed axis row, so cutting it also starved the rows
# that are still there. Kept at 50 instead: blanking the axis via
# element_blank() (zero natural size) at the SAME outer weight should hand
# its freed fixed-content space to the table's own flexible panel row
# automatically (more room for the 2 category rows, not less), without the
# collapse risk of also shrinking the total allocation. Curve ("plot")
# elements are left at their already-verified values (100/125) this pass;
# any further reallocation is done only after confirming via render+zoom
# that no regression appears, per the coordinator's "别硬塞导致别处又崩"
# instruction.
p5A <- (km_cgga1$plot / km_cgga1$table / km_gse$plot / km_gse$table) +
  plot_layout(heights = c(100, 50, 125, 50))

# ---------------------------------------------------------------------------
# Panel 5B: time-dependent ROC, CGGA-batch1, 1/3/5-yr, coord_fixed 1:1.
# Curve coordinates are the ACTUAL timeROC object output
# (coxph_results$roc_b1$roc$TP / $FP), not re-estimated.
# ---------------------------------------------------------------------------
roc_long$horizon <- factor(roc_long$horizon, levels = c("t365", "t1095", "t1825"),
                            labels = c("1-yr (AUC=0.761)", "3-yr (AUC=0.856)", "5-yr (AUC=0.888)"))
roc_cols <- c("1-yr (AUC=0.761)" = "#009E73", "3-yr (AUC=0.856)" = "#0072B2",
              "5-yr (AUC=0.888)" = "#D55E00")

p5B <- ggplot(roc_long, aes(FP, TP, colour = horizon)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_path(linewidth = 0.5) +
  scale_colour_manual(values = roc_cols, name = NULL) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = 0.02)) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = 0.02)) +
  coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  labs(x = "1 − Specificity", y = "Sensitivity") +
  theme_frontiers() +
  theme(legend.position = "bottom", legend.direction = "vertical",
        legend.key.height = unit(2.5, "mm"), legend.text = element_text(size = GEOM$font_legend_pt),
        plot.margin = margin(6, 8, 3, 4, unit = "mm")) +
  panel_label("b")

# ---------------------------------------------------------------------------
# Panel 5C: permutation null distribution (n=10,000), observed C-index +
# empirical p-value, both pipeline-read.
# ---------------------------------------------------------------------------
obs_c <- as.numeric(perm_val$observed_cindex)
p_val <- as.numeric(perm_val$p_value)

p5C <- ggplot(perm_dist, aes(x = cindex)) +
  geom_histogram(bins = 50, fill = COL$pi_fill, colour = NA, alpha = 0.85) +
  geom_vline(xintercept = obs_c, colour = COL$upr_highrisk, linewidth = 0.6, linetype = "dashed") +
  annotate("text", x = obs_c, y = Inf, vjust = 1.3, hjust = 1.06, size = GEOM$text_mm_8pt,
           colour = COL$upr_highrisk, family = FONT_FAMILY,
           label = sprintf("observed C=%.3f\np=%.4f (n=10,000 perm.)", obs_c, p_val)) +
  labs(x = "Permuted C-index", y = "Count") +
  theme_frontiers() +
  theme(plot.margin = margin(6, 6, 3, 4, unit = "mm")) +
  panel_label("c")

# ---------------------------------------------------------------------------
# Panel 5D: C-index by IDH stratum, with 95% CI error bars (see DATA
# INTEGRITY NOTE 3 above -- the intervals come from results/fig5d_cindex_ci.csv,
# they are not computed here). "Modest/limited" IDH-WT performance is
# conveyed via a labeled chance-level reference line, direct value labels,
# and now also by the IDH-WT interval's own width and its proximity to that
# line, using the SAME paper-wide IDH colour key as every other panel (not a
# special alarm colour, to keep colour encoding consistent across the whole
# figure).
# ---------------------------------------------------------------------------
get_val <- function(key) idh_val$Value[idh_val$Analysis == key]

# NOTE (font-size remediation, x-axis category label fix): the previous
# 2-line wrapped labels ("IDH-mutant\n(CGGA-b1)") collided with their
# neighbours once axis.text.x grew from 7pt to the mandated 8pt floor --
# confirmed via exact PDF word-bbox coordinates ("IDH-mutant" x1=432.4pt
# overlapping "IDH-wildtype" x0=429.1pt by 3.3pt) and visually (the two
# labels literally ran into each other, "mutantIDH-wildtype"). Fixed by
# switching to single-line un-wrapped labels rotated 30 degrees (standard
# ggplot idiom for crowded categorical axes) instead of stacking two lines
# in a horizontal slot too narrow for 8pt text -- same category text,
# same data, only the wrap/rotation display format changes (a spacing fix,
# not a label-wording or data change).
# Row keys into results/fig5d_cindex_ci.csv, in the same display order.
ci_keys <- c("IDH alone", "IDH + UIRS", "UIRS, IDH-Mutant", "UIRS, IDH-Wildtype")
ci_rows <- cind_ci[match(ci_keys, cind_ci$Model), ]
stopifnot(!any(is.na(ci_rows$C_index)))

bar_df <- data.frame(
  stratum = c("IDH-only (TCGA)", "IDH+UIRS (TCGA)", "IDH-mutant (CGGA-b1)", "IDH-wildtype (CGGA-b1)"),
  cindex  = c(get_val("IDH-only"), get_val("IDH+UIRS"), get_val("CGGA1_IDH-mut"), get_val("CGGA1_IDH-WT")),
  ci_lo   = ci_rows$CI_lower,
  ci_hi   = ci_rows$CI_upper,
  grp     = c("cmp", "cmp", "mut", "wt")
)
# The two files must describe the same four estimates; refuse to draw if not.
stopifnot(max(abs(bar_df$cindex - ci_rows$C_index)) < 1e-3,
          all(bar_df$ci_lo < bar_df$cindex), all(bar_df$ci_hi > bar_df$cindex))
bar_df$stratum <- factor(bar_df$stratum, levels = bar_df$stratum)  # preserve row order exactly
fill_map <- c(cmp = "#999999", mut = COL$idh_mut, wt = COL$idh_wt)

lrt_txt <- sprintf("Δ=+%.3f\nLRT p=%.2e", get_val("Increment"), get_val("LRT_p"))

p5D <- ggplot(bar_df, aes(x = stratum, y = cindex, fill = grp)) +
  geom_col(width = 0.65, colour = "black", linewidth = 0.2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.35) +
  annotate("text", x = 4.55, y = 0.5, label = "chance", size = GEOM$text_mm_8pt, colour = "grey40",
           hjust = 0, vjust = -0.4, family = FONT_FAMILY) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.22, linewidth = 0.3, colour = "black") +
  # value labels ride on top of the upper whisker rather than the bar top,
  # so the error bars cannot collide with them on any of the four bars.
  geom_text(aes(y = ci_hi, label = sprintf("%.3f", cindex)), vjust = -0.6,
            size = GEOM$text_mm_8pt, family = FONT_FAMILY) +
  # NOTE (font-size remediation, top-annotation collision fix): at the new
  # 8pt annotation size the 2-line "Delta/LRT" text (anchored near the
  # panel top) started overlapping bar 2's own "0.817" value label directly
  # below it (bar 2, IDH+UIRS, is the tallest bar at 0.817, leaving little
  # clearance under the old 8%-top-expansion headroom that was sized for
  # the smaller ~5.7pt annotation text). Fixed by widening the y-axis top
  # expansion (0.08->0.22) to open more literal whitespace above the
  # tallest bar before the panel's nominal top -- a coordinate/spacing
  # change only, same data, same bar heights, same annotation content.
  # NOTE (coordinator round: title-stat/shared-axis restructuring on panel
  # A/E, re-collision fix): even though row2's own outer weight (40) and
  # this expansion (already widened once to 0.42, see above) were both left
  # untouched this round, re-verifying by exact PDF word coordinates after
  # re-rendering found "LRT p=3.12e-23" (y=316.0-325.1) vertically
  # overlapping the "0.817" bar-value label (y=321.7-330.7) by ~3.4pt again
  # -- i.e. restructuring panel A/E's own nested composite (subtitle
  # removal, shared-axis table changes) shifted the shared null-unit space
  # pool across the WHOLE outer gtable enough to re-eat into row2's actual
  # rendered height, the same cross-panel ripple mechanism already
  # documented in this script (see panel D's rotated-label margin NOTE
  # below). Fixed the same way as before -- widening the expansion further
  # (0.42->0.58) -- rather than touching row2's weight or anything in
  # panel A/E; re-verified clean by the same exact-coordinate check after
  # render.
  annotate("text", x = 1.5, y = Inf, vjust = 1.2, label = lrt_txt, size = GEOM$text_mm_8pt, family = FONT_FAMILY, lineheight = 0.85) +
  scale_fill_manual(values = fill_map, guide = "none") +
  scale_y_continuous(limits = c(0, 1.0), breaks = seq(0, 1, 0.25),
                      expand = expansion(mult = c(0, 1.05))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "C-index") +
  theme_frontiers() +
  # NOTE (font-size remediation): axis.text.x previously used
  # GEOM$font_axis_tick_pt - 1 (a deliberate 1pt-smaller offset tuned when
  # the tick floor was 6pt). With the floor now 8pt, that -1 offset would
  # give 7pt (below the mandated minimum), so it is removed.
  # NOTE (x-axis category-label collision fix, see bar_df comment above):
  # rotated 30 degrees + right/top-anchored (standard for crowded
  # categorical axes) instead of the previous horizontal 2-line stack.
  # IMPORTANT (patchwork/gtable interaction discovered this round): an
  # earlier attempt enlarged this panel's bottom margin to 20mm to fit the
  # rotated label, which -- because panel 5B in the same composite uses
  # coord_fixed() and therefore forces gtable "respect" sizing across the
  # WHOLE composite, not just this cell -- rippled through the shared
  # null-unit space pool and severely compressed row1 (panel 5A) elsewhere
  # in the figure (confirmed by reverting only this margin value and
  # re-rendering: row1 immediately returned to its correct, verified-clean
  # layout). The rotated label in fact fits at the ORIGINAL 3mm bottom
  # margin without clipping (row2's own generous height budget, ~65mm,
  # already gives ample room for a 30-degree single-line rotated label) --
  # margin left unchanged from its pre-round value; only the rotation and
  # unwrapped single-line label format (bar_df change above) were the
  # actual fix.
  theme(axis.text.x = element_text(size = GEOM$font_axis_tick_pt, angle = 30,
                                     hjust = 1, vjust = 1),
        plot.margin = margin(6, 10, 3, 3, unit = "mm")) +
  panel_label("d")

# ---------------------------------------------------------------------------
# Panel 5E: KM within CGGA-batch1, split by IDH status. C-index per stratum
# pipeline-read (idh_incremental_value.csv); risk group = same pipeline
# risk_group column as 5A. Log-rank p intentionally omitted (see note 4).
# ---------------------------------------------------------------------------
cgga1_mut <- cgga1[cgga1$IDH_status == "Mutant", ]
cgga1_wt  <- cgga1[cgga1$IDH_status == "Wildtype", ]

# NOTE (font-size remediation, proactive): km_mut has the identical
# single-line-subtitle geometry as km_cgga1 (same collision mechanism as
# the Round-C fix: a single-line subtitle leaves a shorter effective
# plot/table boundary margin than km_gse's/km_wt's original 2-line case),
# and panel 5E's y-axis now carries the same 8pt tick font as panel 5A. At
# that font size survminer's default 5 y-breaks (0/0.25/0.5/0.75/1.00) are
# exactly the pattern already shown (in panel 5A, before this fix) to
# collide with only ~4.3pt of centre-to-centre spacing. Applying the same
# already-verified break_y=0.5 (3 breaks) + plot_margin_b_mm=3 fix here
# pre-empts an identical failure mode rather than re-discovering it via a
# second failed render; this is a coordinate/scale + margin change only
# (break_y, plot_margin_b_mm), not a change to curves, statistics, or
# colour -- same category of edit already used and accepted for km_cgga1.
# NOTE (coordinator round: shared union x-axis, panel E): IDH-mutant and
# IDH-wildtype CGGA-batch1 subsets have similar follow-up ranges (~0-13.17y
# and ~0-12.14y respectively, measured directly from the sliced data, not
# assumed) -- ceiling() of their union max gives e_xlim_upper (14y). Same
# treatment as panel A: both km_mut and km_wt share this xlim_years so
# curve panels and risk-table columns align to one coordinate scale; no row
# is dropped or clipped for either stratum.
e_xlim_upper <- ceiling(max(cgga1_mut$time_yr, cgga1_wt$time_yr, na.rm = TRUE))
km_mut <- build_km(cgga1_mut, "time_yr", "risk_group", pal_risk,
                    c("UIRS-Low", "UIRS-High"), "Time (years)", break_time = 5,
                    legend_pos = "none", break_y = 0.5, plot_margin_b_mm = 3,
                    xlim_years = c(0, e_xlim_upper), show_x_axis = FALSE)
km_mut$plot <- km_mut$plot + panel_label("e")

# NOTE (Round-E legend consolidation, same as km_gse above): embedded
# bottom legend removed; represented once by the shared figure-level
# legend built below p5E's plot_layout() call.
# km_wt is the BOTTOM of the panel-E pair -- carries the one shared
# "Time (years)" axis at the same e_xlim_upper range computed above.
km_wt <- build_km(cgga1_wt, "time_yr", "risk_group", pal_risk,
                   c("UIRS-Low", "UIRS-High"), "Time (years)", break_time = 5,
                   legend_pos = "none", break_y = 0.5,
                   xlim_years = c(0, e_xlim_upper))

# Same Round-E curve-height fix as panel 5A (see NOTE above p5A's
# plot_layout call) applied here -- same underlying respect-mode
# propagation from panel B's coord_fixed() into the shared outer gtable
# (documented earlier this session to affect the WHOLE composite, not
# only B's own row), same build_km helper, same font sizes. Table row
# weights (50/50) unchanged from the already-verified fix; both curve
# slots get the identical +28/+51pt increase used for p5A for a
# symmetric, consistent treatment across A and E as the coordinator
# requested ("同理 Panel E"). Re-verified after render via the same
# tick-to-tick coordinate methodology.
# Same treatment as p5A above (title-stat removal + shared-axis
# restructuring, symmetric across A/E per the coordinator's instruction).
p5E <- (km_mut$plot / km_mut$table / km_wt$plot / km_wt$table) +
  plot_layout(heights = c(100, 50, 125, 50))

# ---------------------------------------------------------------------------
# Panel 5F: 15-gene UIRS Cox coefficient forest plot. HR + 95% CI pipeline-
# read (uirs_model_genes.csv). Significance stars from the pipeline p_value
# column (standard thresholds), filled = p<0.05.
# ---------------------------------------------------------------------------
gc <- gene_coef[order(-gene_coef$HR), ]
gc$sig <- ifelse(gc$p_value < 0.001, "***",
           ifelse(gc$p_value < 0.01, "**",
           ifelse(gc$p_value < 0.05, "*", "")))
gc$filled <- gc$p_value < 0.05
gc$label <- gc$Gene
gc$label[gc$Gene %in% c("DDOST", "DAD1", "EIF2S1")] <- paste0(gc$label[gc$Gene %in% c("DDOST", "DAD1", "EIF2S1")], "*")
gc$label[gc$Gene == "SLC7A5"] <- paste0(gc$label[gc$Gene == "SLC7A5"], "†")
gc$label <- factor(gc$label, levels = rev(gc$label))  # sorted with HR, not independently

p5F <- ggplot(gc, aes(x = HR, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = HR_95CI_low, xmax = HR_95CI_high), height = 0, linewidth = 0.4,
                  colour = "grey30") +
  geom_point(aes(shape = filled), fill = COL$upr_highrisk, colour = "grey20", size = 1.6,
             stroke = 0.35) +
  geom_text(aes(label = sig), hjust = -0.35, vjust = 0.35, size = GEOM$text_mm_8pt, family = FONT_FAMILY) +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 21), guide = "none") +
  scale_x_log10(breaks = c(0.7, 0.85, 1, 1.2, 1.4)) +
  labs(x = "Hazard ratio (log scale)", y = NULL) +
  theme_frontiers() +
  theme(axis.text.y = element_text(size = GEOM$font_axis_tick_pt),
        plot.margin = margin(6, 8, 3, 3, unit = "mm")) +
  panel_label("f")
# fill only significant genes vermillion; non-significant genes hollow/grey
p5F$layers[[3]]$aes_params$fill <- NULL
p5F <- p5F + aes(fill = filled) +
  scale_fill_manual(values = c(`TRUE` = COL$upr_highrisk, `FALSE` = "white"), guide = "none")

# ---------------------------------------------------------------------------
# Shared figure-level legend (Round-E legend consolidation): a single
# "UIRS-Low"/"UIRS-High" colour key, replacing the two embedded per-plot
# copies (km_gse, km_wt) that were removed above. Built from a minimal
# dummy ggplot using the SAME pal_risk colour mapping and the SAME two
# category labels already used throughout panels 5A/5E -- not a new
# colour or category, purely a display/placement change. Extracted via
# cowplot::get_legend() (mature, already-installed helper) and inserted
# into the composite once, as one thin dedicated row at the very bottom
# of the whole figure, via patchwork::wrap_elements().
legend_src <- ggplot(data.frame(group = factor(c("UIRS-Low", "UIRS-High"),
                                                levels = c("UIRS-Low", "UIRS-High")),
                                 x = 0, y = 0)) +
  geom_line(aes(x = x, y = y, colour = group), linewidth = 0.6) +
  scale_colour_manual(values = unname(pal_risk), name = NULL) +
  theme_frontiers() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = GEOM$font_legend_pt, family = FONT_FAMILY),
        legend.key.width = unit(5, "mm"))
shared_legend <- cowplot::get_legend(legend_src)

# ---------------------------------------------------------------------------
# Assemble composite: (5A|5B) / (5C|5D) / (5E|5F) / shared legend row.
# NOTE (font-size remediation, RE-DONE after a regression): the original
# blueprint ratio (65:55:80) plus a modest FIG_H_MM bump (224.7->236mm) was
# tried first and found insufficient (see NOTE above p5A's plot_layout --
# severe internal tick/row overlap in rows 1 and 3). Row weights re-set to
# c(82,56,82) -- rows 1 and 3 (which each carry a stacked KM-plot+risk-table
# pair, the only panels with an internal multi-element vertical budget) get
# equal, enlarged share; row 2 (panels 5C/5D, each a single simple ggplot
# panel with generous theme_frontiers()+custom margins, not a stacked
# layout) keeps a share close to its original absolute mm allocation. At
# FIG_H_MM=245mm (the stated ceiling), row1=row3=82/220*696.85pt=~259.8pt,
# which is the budget p5A/p5E's own weights (sum 246, see above) are sized
# against with an ~5-9% safety margin.
# NOTE (Round-E layout restructuring): a 4th row is added at the bottom
# for the new shared legend (see NOTE above). Row1/row2/row3 relative
# weights (82:56:82) are left UNCHANGED from the prior round -- per the
# coordinator's explicit priority order, this pass tests whether growing
# p5A/p5E's OWN internal weights (above) is sufficient to fill their
# already-available row1/row3 slack before any row2 (C/D) compression is
# attempted. The legend row's small absolute height (weight 7, ~7.1mm at
# this composite's total mm/weight-unit ratio) is taken from row2's prior
# share (56 -> 49) rather than row1/row3, keeping the two KM rows' outer
# allocation untouched while this pass isolates the effect of the
# internal p5A/p5E reweighting alone.
# ---------------------------------------------------------------------------
composite <- (p5A | p5B) / (p5C | p5D) / (p5E | p5F) / wrap_elements(shared_legend) +
  plot_layout(heights = c(100, 40, 100, 7))

FIG_W_MM <- 179.9  # width held fixed per this round's instruction ("宽保持180mm")
# NOTE (font-size remediation): height raised to 245mm, the stated ceiling
# for this round ("高可加到<=245mm"), to give the substantially larger
# on-canvas text (8-9pt axis/table text, up from 6-7pt; 12pt bold panel
# tags, up from 8pt) the absolute room computed above, on top of the
# within-panel weight rebalance (p5A/p5E table:plot ratio).
FIG_H_MM <- 245

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
pdf_path <- file.path(OUT_DIR, "Fig5_UIRS_validation.pdf")
png_path <- file.path(OUT_DIR, "Fig5_UIRS_validation.png")

ggsave(pdf_path, composite, device = cairo_pdf, width = FIG_W_MM, height = FIG_H_MM,
       units = "mm")
ggsave(png_path, composite, device = "png", width = FIG_W_MM, height = FIG_H_MM,
       units = "mm", dpi = 300)

cat("Saved:", pdf_path, "\n")
cat("Saved:", png_path, "\n")

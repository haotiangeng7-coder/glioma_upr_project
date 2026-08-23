# ============================================================================
# Figure 4 master composite assembly: (4A|4B) / (4C|4D|4E) / (4F|4G) / (4H)
#
# ASSEMBLY-MECHANISM MIGRATION (this session, per explicit coordinator/user
# process-discipline directive): rebuilt from raw grid.layout()/pushViewport()
# nesting to patchwork idioms (`+`/`/`/plot_layout(widths=, heights=)`). This
# is a layout/composition-MECHANISM change only -- every sub-panel's own
# build_panel_*() function (content, geometry, statistics, color) is
# byte-for-byte unchanged from the already-QC-passed v4 render; only HOW the
# panels are stitched together changed. Rationale for the migration: patchwork
# combines native vector ggplot objects directly (no intermediate fixed-mm
# raster/rescale step), so pt font sizes stay physically constant regardless
# of how the overall canvas is scaled, and slot sizing is expressed as
# `unit(..., "mm")` in `plot_layout()` rather than manual nested
# `viewport(layout.pos.row/col=...)` bookkeeping. Verified equivalent (mm
# proportions preserved exactly, non-ggplot content correctly letterboxed/
# centered rather than stretched) via isolated reproductions before
# committing here: patchwork 1.3.2 plot_layout(widths=unit(...,"mm")) renders
# proportionally correct absolute mm splits; wrap_elements(full=<grob>)
# centers a fixed-size grob within a larger allocated cell without stretching
# it (confirmed with a synthetic 90x30mm-box-in-180x40mm-cell test); nested
# `row / row / row` patchwork objects (each with its own internal
# plot_layout(widths=...)) combine correctly under an outer
# plot_layout(heights=...).
#
# Non-ggplot content handling (panel 4A raster+legend, panel 4H letterbox):
# each is bundled into a single grob and passed to patchwork::wrap_elements
# (full = ...), which treats it as one composable patchwork element. Panel
# 4A's chord diagram is rasterized ONCE, at exactly its final slot size
# (60mm, 1200dpi, via panel_4A_raster_grob() -- unchanged from the prior
# session's embedding-mechanism fix) and is not rescaled anywhere in this
# script, consistent with the directive that CellChat/circlize-derived
# raster content must not be re-scaled after being fixed at final size.
#
# IMPORTANT bundling-mechanism finding (this session, part 1): the first
# migration attempt bundled panel 4A/4H via grid::grid.grabExpr() wrapping a
# NESTED pushViewport(viewport(layout = grid.layout(...))) / layout.pos.col
# structure, then passed the captured grob to wrap_elements(full = ...).
# That rendered correctly as an ISOLATED single-panel test but silently
# mispositioned (clipped at the top-left edge, as if drawn relative to a
# different/larger reference frame) once embedded at row-1 inside the real
# 4-row nested patchwork stack (row1/row2/row3/row4). Fix: do NOT capture a
# nested grid.layout()/pushViewport() scene via grid.grabExpr() for panel
# structure. Instead build panel 4A as a plain `gtable` (explicit
# unit(...,"mm") widths/heights, cells added via gtable_add_grob()) --
# gtables are the same object type ggplotGrob() itself returns -- and attach
# the raster's own fixed-size viewport directly to its `vp` slot
# (grob$vp <- viewport(...)) rather than via an external
# pushViewport/popViewport pair. Panel 4H uses the same `$vp <-` attachment
# technique. grid.grabExpr() is still used, but ONLY as a small leaf-level
# capture of ComplexHeatmap::draw() (no nested grid.layout of this script's
# own construction).
#
# IMPORTANT bundling-mechanism finding (this session, part 2 -- the actual
# root cause of the clipping, found AFTER the gtable rewrite above still
# left panel 4A clipped): the clipping was never specific to panel 4A or to
# grid.grabExpr() at all. It reproduces for ANY panel occupying the FIRST
# position in a `p1 + p2 + p3 + plot_layout(widths = unit(c(...), "mm"))`
# patchwork row -- confirmed with a minimal vanilla-ggplot2 repro (no custom
# theme, no tags, no grid.grabExpr): swapping which panel sits first moves
# the clipping to whichever panel is now first (panel 4C's y-axis/tag
# disappear when 4C leads row 2; swap to 4D-first and 4D's y-axis/tag
# disappear instead, while 4C displays perfectly in position 2). This is a
# genuine patchwork/gtable unit-arithmetic defect specific to `unit(...,
# "mm")`-typed (absolute-physical-unit) widths/heights passed to
# plot_layout() -- it does not occur with plain numeric (relative) weights.
# Fix: every `plot_layout(widths = unit(c(...), "mm"))` /
# `plot_layout(heights = unit(c(...), "mm"))` call below is replaced with
# plain numeric vectors (e.g. `widths = c(84, 96)`). This preserves EXACT
# absolute mm sizing without reintroducing the bug: each row's cairo device
# width (or, for the outer stack, the total device height) is set to
# exactly the sum of that row's declared column/row values, so patchwork's
# relative-proportion split of a fixed-size absolute device reproduces the
# identical physical mm split that unit(mm) widths were meant to express --
# confirmed via a side-by-side minimal repro (unit(mm): clipped; plain
# numeric, same total device size: fully correct, "wt" axis title and full
# plot title both visible). No sub-panel internal code was touched to reach
# this fix -- it is purely an assembly-layer unit-type change, consistent
# with the process-discipline directive that layout-only fixes (not
# sub-panel edits) are the correct response to a doesn't-fit/mis-renders
# finding surfaced during composition QC.
#
# IMPORTANT bundling-mechanism finding (this session, part 3 -- found during
# the mandatory zoom-in QC gate AFTER parts 1+2 were both applied and panel
# 4A's circle/legend rendered correctly): the bold "a" panel-tag was
# completely missing from the rendered PDF -- not clipped, not mispositioned,
# simply absent, confirmed by a wide 30x25mm top-left crop showing nothing
# but white space above the chord diagram. Isolated reproduction traced this
# to nesting depth specifically: a hand-rolled `textGrob("a", ...)` added as
# its own cell via `gtable_add_grob()` renders correctly when panel 4A's
# gtable is drawn standalone, AND when row1 (4A+4B) is rendered alone as a
# single-level patchwork row -- but silently vanishes once that same row1 is
# re-embedded as the first element of a SECOND, outer patchwork composition
# (`row1 / row2 / row3 / row4 + plot_layout(heights = ...)`), even though
# every other visual element in the same gtable (the raster circle, the
# legend) survives that identical two-level nesting intact. Meanwhile,
# ggplot2's OWN native tag mechanism (`labs(tag=) + theme(plot.tag.position=
# "topleft")`, i.e. this file's `panel_label()` helper from
# 00_theme_setup.R) DID survive the identical two-level nesting for every
# other panel (4C's "c", 4D's "d", etc. -- all pure ggplot objects with a
# native tag applied before ever being combined by patchwork). Conclusion:
# patchwork's internal gtable-flattening when re-embedding an
# already-patchwork-composed row into a further outer patchwork stack does
# not reliably preserve arbitrary hand-added extra grobs bolted onto a raw
# gtable via gtable_add_grob(), but DOES reliably preserve ggplot2/
# patchwork's own official plot.tag gtable structure at any nesting depth.
# Fix: removed the hand-rolled `label_g`/textGrob cell from
# `panel_4A_combined_grob()` entirely (renamed to
# `panel_4A_raster_legend_grob()`, now only the raster+legend gtable) and
# instead apply the tag via `panel_label("a")` on the `wrap_elements()`-
# wrapped object at the row1 construction site below -- the same
# nesting-safe mechanism already used by every other lettered panel.
# Confirmed via isolated reproduction (2-level nested nested stack, identical
# to the real script's structure): hand-rolled textGrob cell -> "a" absent;
# panel_label() on the wrapped element -> "a" fully visible, correctly
# positioned top-left. No sub-panel internal code touched; this is again a
# pure assembly-layer mechanism change in this file.
#
# DEVIATION FROM BLUEPRINT LAYOUT (disclosed here + delivery report, carried
# from a prior session -- NOT revisited this session):
# manuscript/frontiers_immunol_skeleton/03_figure_composition_blueprint.md
# specifies row 4 as (heatmap|schematic) at a 40mm row height (total figure height
# 75+55+55+40=225mm, "at upper limit"). Empirical rendering demonstrated
# panel 4H (4-row x 16-col annotated correlation heatmap with cohort
# annotation + legend) needs ~50mm minimum height alone, more than the entire
# row-4 budget (40mm) has for BOTH of them combined -- a genuine minimum-
# legible-footprint conflict for a square-cell heatmap (figure-aspect-
# integrity.md: "if a cell is too small ... the layout contract needs
# adjustment, not the panel"). The blueprint itself pre-authorizes exactly
# this contingency ("If total height >225mm: move the heatmap to a
# supplementary figure", stated twice), and the supplementary roster
# pre-lists it as the expanded version of that panel. This composite applies
# that pre-authorized fallback: the heatmap is DROPPED from the main Fig4
# composite and becomes Supplementary Figure S1 (rendered by
# 08_supp_fig_s1.R from 05_supp_s1_heatmap.R); the schematic becomes panel
# 4H and occupies the last row alone, full width, letterboxed at its
# intrinsic 132x32mm. Fig4 is therefore an eight-panel figure lettered
# 4A-4H with no gap.
#
# IMPORTANT bundling-mechanism finding (this session, part 4 -- found during
# the mandatory zoom-in QC gate AFTER part 3's "a"-tag fix, while re-verifying
# row 2's "c"/"d"/"e" tags): a wide boundary crop initially looked like the
# tags were merely "present, just outside a too-narrow earlier crop window" --
# but precise pixel-row-density measurement (dark-pixel counts per mm row,
# not eyeballed crops) showed this was NOT a crop-calibration artifact after
# all. Row 2 (`build_panel_4C() + build_panel_4D() + build_panel_4E()`, three
# raw ggplot objects with native `plot.tag` combined directly via `+`, no
# wrap_elements()) rendered its ENTIRE content -- tag, axis frame, and first
# data row -- shifted upward by ~5-6mm relative to row 2's declared 75mm
# boundary (ROW_H[1]), i.e. bleeding into row 1's own allocated space, when
# nested as the 2nd row of the outer 4-row stack. Isolated reproduction
# (3-panel dummy row, same nesting depth) reproduced the same upward shift
# (~3-4mm) and confirmed the fix: wrapping EACH panel in
# `wrap_elements(full = <ggplot>)` before combining via `+` restores the
# tag/content position to within ~2-3mm of the row's true declared boundary
# (matching row 1's own already-correct 4A/4B construction, which already
# used wrap_elements() for exactly this reason). Root cause is the same
# family as part 2/part 3: patchwork's gtable-flattening across a second
# nesting level does not preserve a raw multi-panel `p1+p2+p3` row's
# intra-row vertical reference frame reliably, but DOES preserve the
# reference frame of a `wrap_elements()`-wrapped composite. Fix applied here:
# row 2 (4C/4D/4E) and row 3 (4F/4G) are now built by wrapping each
# individual panel in `wrap_elements(full = ...)` before combining -- no
# sub-panel internal code touched, pure assembly-layer mechanism change,
# consistent with the process-discipline directive.
#
# Total composite height (pre font-overhaul): 75+55+55+36 = 221mm.
#
# FONT-SIZE OVERHAUL, row-2 RESTRUCTURE (this session, coordinator-directed):
# bumping every on-figure text element to Frontiers' >=8pt floor broke the
# row-2 "4C | 4D | 4E, three 60mm columns" layout -- not a cosmetic
# crowding issue but a genuine arithmetic infeasibility, confirmed by
# measuring REAL Arial-8pt text widths (grid::stringWidth via a throwaway
# cairo_pdf device, not estimated) for the actual longest strings in the
# pipeline data: the widest row label ("Pooled (random-effects)" /
# "All 5 cohorts (reference)") is 28.93mm, the widest HR/CI annotation
# string ("0.86 [0.67-1.12] n.s.") is 22.93mm. Left margin + row-label
# column + a legible minimum plot area + right-margin annotation column
# sums to ~67mm per panel minimum with only a thin safety buffer -- three
# of those cannot fit in 60mm columns (180mm/3) without shaving every
# buffer to near zero, which the sci-plot clearance-budget rule explicitly
# forbids ("never ship a figure where label-to-element clearance is
# measured in sub-mm"). Root cause is family-wide (three panels share one
# `build_forest()` design), not a single-panel bug, so the fix is a layout
# restructure, not a per-panel font shrink (which would violate the 8pt
# floor) or margin-shaving (which would violate the safety-margin rule).
# Fix: row 2 becomes two sub-rows -- row2a = 4C | 4D (90mm each, both need
# ~67mm -> ~23mm/34% slack) and row2b = 4E | blank spacer (4E needs only
# ~59mm at 90mm -> ~31mm/53% slack, comfortably the most generous of the
# three). This costs +21mm of total figure height (55mm -> 76mm for the
# forest section), which the coordinator's raised 245mm cap (was 225mm)
# was explicitly sized to absorb. Panel 4H's own redesign (see
# 06_panel_4H_schematic.R) costs 0mm of extra height (fixed by widening its
# canvas, not heightening it, since it already sat alone in a full-width
# row), leaving headroom. New total: 75+44+32+55+36 = 242mm (<=245mm cap).
# ============================================================================

suppressPackageStartupMessages({
  library(grid)
  library(gtable)
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
})

FIGDIR <- "figures/current"
source(file.path(FIGDIR, "00_theme_setup.R"))
source(file.path(FIGDIR, "01_panel_4A_circos.R"))
source(file.path(FIGDIR, "02_panel_4B_bars.R"))
source(file.path(FIGDIR, "03_panel_4CDE_forest.R"))
source(file.path(FIGDIR, "04_panel_4FG_scatter.R"))
source(file.path(FIGDIR, "06_panel_4H_schematic.R"))

CANVAS_W_MM <- GEOM$width_double_mm            # 180
# ============================================================================
# LAYOUT REDESIGN this round (coordinator directive): eliminate the blank
# column that used to sit beside panel 4E (old row2b = 4E | plot_spacer()).
# Fix = a genuine two-INDEPENDENT-column layout rather than five stacked
# full-width rows: panel 4B is redrawn taller/narrower (3x2 facet grid, see
# 02_panel_4B_bars.R) so it can occupy a single cell spanning the combined
# height of what used to be row1+row2 (4A's row + 4C's row); 4D moves up
# into 4C's former row-2a slot is retired, 4D drops down to share a row with
# 4E instead of an empty spacer. Reading order left-to-right/top-to-bottom
# is still A,B,C,D,E,F,G,I (confirmed via crop QC below):
#   row1:  A            | B (top half, spans row1+row2)
#   row2:  C             | (B, bottom half)
#   row3:  D            | E
#   row4:  F            | G
#   row5:  I (full width)
#
# Mechanism: two independently-assembled vertical stacks (left_col = A/C/D/F,
# right_col = B/E/G), each using patchwork's relative plot_layout(heights=...)
# with the SAME underlying mm-derived weights so their row3/row4 boundaries
# land at an identical fraction of the shared body height and visually align
# across the column split -- combined side-by-side via `|`, then that
# combined body is stacked above the full-width row5 (I) via `/`. Every leaf
# panel is still individually wrap_elements()-wrapped before being placed
# into its stack (the proven-safe pattern from the "part 4" finding above),
# so this generalizes that pattern rather than replacing it.
#
# mm budget: H_A/H_C/H_DE unchanged from each panel's own previously-QC'd
# individual needs (75mm for 4A's 66mm raster+margins; 44mm for 4C, already
# proven sufficient for a 7-row forest panel; 44mm reused for the new D|E
# row -- D has 6 rows, E has 4, both <= the 7-row content 44mm was already
# proven to comfortably fit, so this is a safe reuse, not a new size).
# H_A+H_C=119mm is 4B's new total height budget (vs 75mm before, when it was
# a 2x3 grid) -- comfortably more than a 3-row facet grid needs. The 8mm
# needed to stay at the <=245mm cap after adding a dedicated D|E row (vs the
# old layout's zero-height blank spacer) is trimmed from row4 (F|G:
# 55->52mm) and row5 (I: 35->30mm), the two panels judged most likely to
# tolerate a modest reduction (scatter panels and a fixed-content schematic,
# vs. the densely-packed multi-row forest/circos panels); re-verified
# empirically via full-composite crop QC after this change, per the
# clearance-budget rule (never ship borderline spacing on guesswork alone).
H_A  <- 75  # row1: 4A alone (left) / top portion of 4B (right)
H_C  <- 44  # row2: 4C alone (left) / bottom portion of 4B (right)
H_DE <- 44  # row3: 4D | 4E
H_FG <- 52  # row4: 4F | 4G
H_SCHEM <- 30  # row5: 4H schematic, full width

ROW_H_LEFT  <- c(H_A, H_C, H_DE, H_FG)         # 4A / 4C / 4D / 4F stack
ROW_H_RIGHT <- c(H_A + H_C, H_DE, H_FG)        # 4B / 4E / 4G stack
H_BODY <- H_A + H_C + H_DE + H_FG              # 215mm (rows 1-4 combined)
CANVAS_H_MM <- H_BODY + H_SCHEM                # 245 (<=245mm cap)

OUT_DIR <- "figures"
PDF_PATH <- file.path(OUT_DIR, "Fig4_BLOC1S1_cellchat.pdf")
PNG_PATH <- file.path(OUT_DIR, "Fig4_BLOC1S1_cellchat.png")

## ---- Panel 4A: raster chord diagram + pathway legend, bundled into ONE ----
## gtable (not grid.grabExpr) so patchwork/wrap_elements composes it
## correctly at any nesting depth -- see the "IMPORTANT bundling-mechanism
## finding" header comments for why grid.grabExpr() of a nested grid.layout()
## scene was abandoned, and why the panel-tag is deliberately NOT added as a
## grob inside this gtable (part 3 finding: a hand-rolled textGrob cell does
## not survive two-level-deep patchwork nesting; panel_label() applied at the
## wrap_elements() call site does). Internal proportions (60mm circle : 24mm
## legend column, within the 84mm-wide x 75mm-tall slot) are unchanged from
## the already-QC-passed v4 layout.
panel_4A_raster_legend_grob <- function() {
  # Raster diameter GROWN 60->66mm this round (coordinator layout-polish
  # directive: "环整体放大...更充分利用面板空间"). Root cause of the
  # complaint: a 60mm-square raster centered in this cell's 75mm-tall
  # allocation left a real, visible 7.5mm blank margin above AND below the
  # ring (confirmed by pixel crop) -- the ring was never actually filling
  # the vertical space available to it. Widening is done SQUARELY (both
  # width and height by the same 60->66mm amount, not just height) to keep
  # the chord diagram circular -- non-uniformly stretching it into an oval
  # would misrepresent the diagram (figure-aspect-integrity.md). This is a
  # pure raster-resolution change: panel_4A_raster_grob(size_mm=66) re-runs
  # the SAME render_panel_4A() (same circos.par, same facing="bending.outside"
  # tangential labels, same radial gap) at a larger absolute raster size --
  # circlize's relative (fraction-of-canvas) coordinate system means the
  # ring and its label gap simply scale up together with no separate edit
  # needed to 01_panel_4A_circos.R. Text drawn via `cex` against the raster
  # device's fixed dpi=1200 stays the SAME ABSOLUTE point size (8.4pt)
  # regardless of the raster's overall mm/px dimensions (cex multiplies
  # ragg::agg_png's pointsize=12 default, translated to pixels via dpi
  # alone, independent of canvas width/height) -- so growing the ring does
  # not shrink the ">=8pt" floor; if anything it gives the fixed-size labels
  # MORE relative headroom within the (now larger) label track.
  raster_g <- panel_4A_raster_grob(size_mm = 66)
  raster_g$vp <- viewport(width = unit(66, "mm"), height = unit(66, "mm"))

  # Leaf-level grid.grabExpr() capture of ONLY the ComplexHeatmap legend (no
  # nested grid.layout of this script's own construction) -- independently
  # verified safe in isolation earlier this session; explicit width/height
  # keep its recording device matched to its real 24x75mm placement size.
  # Legend column width (24mm) is UNCHANGED -- untouched by this round's
  # ring-size edit, so the earlier "COLLAGEN"-clipping fix it carries stays
  # intact.
  legend_g <- grid.grabExpr(
    ComplexHeatmap::draw(legend_4A_grob(), just = "center"),
    width = 24 / 25.4, height = 75 / 25.4
  )

  gt <- gtable(widths = unit(c(66, 24), "mm"), heights = unit(75, "mm"))
  gt <- gtable_add_grob(gt, raster_g, t = 1, l = 1, clip = "off", name = "raster")
  gt <- gtable_add_grob(gt, legend_g, t = 1, l = 2, clip = "off", name = "legend")
  gt
}

## ---- Panel 4H: letterboxed at its intrinsic 172x32mm footprint (widened -
## from 132mm this session, see below) within a full-width 180mm row cell -
## (row 4 has no second panel after 4H moved to
## S5). A fixed-size viewport is attached directly to the ggplotGrob's own
## `vp` slot (rather than an external grid.grabExpr()-wrapped
## pushViewport/popViewport pair, which was the mechanism implicated in the
## panel-4A clipping bug) -- panel 4H's own build function is untouched, so
## this remains a pure assembly-mechanism change. Confirmed via isolated
## reproduction that wrap_elements(full=...) centers/letterboxes a
## fixed-mm grob inside a larger cell rather than stretching it.
panel_4H_letterboxed_grob <- function() {
  g <- ggplotGrob(build_panel_4H())
  # intrinsic canvas widened 132->172mm this session (06_panel_4H_schematic.R
  # font-size-overhaul redesign: wider boxes to fit 8pt 2-line labels;
  # height unchanged at 32mm -- see that file's header comment).
  g$vp <- viewport(width = unit(172, "mm"), height = unit(32, "mm"))
  g
}

## ---- Left column stack: 4A / 4C / 4D / 4F (each individually wrapped) -----
## Every leaf panel is wrap_elements()-wrapped before being placed into the
## `/` stack -- the proven-safe pattern from the "part 4" finding (raw
## ggplot objects nested N levels deep inside an outer stack shift their
## rendered content upward; wrap_elements() per panel prevents this). The
## "a" tag is applied at this wrap_elements() call site (4A's content is a
## raster/gtable, not a ggplot, so it cannot carry panel_label() internally
## the way 4C/4D/4F do via their own build_panel_*() functions).
left_col <- (wrap_elements(full = panel_4A_raster_legend_grob()) + panel_label("a")) /
  wrap_elements(full = build_panel_4C()) /
  wrap_elements(full = build_panel_4D()) /
  wrap_elements(full = build_panel_4F()) +
  plot_layout(heights = ROW_H_LEFT)

## ---- Right column stack: 4B / 4E / 4G (each individually wrapped) ---------
## 4B is now the tall 3x2-facet redesign (02_panel_4B_bars.R) sized to its
## own H_A+H_C budget (119mm) -- a single ggplot object with no internal row
## break, so it simply occupies that combined height as one cell; no special
## "spanning" mechanism is needed beyond giving it the matching combined
## weight in ROW_H_RIGHT[1].
right_col <- wrap_elements(full = highlight_pdl1_strip(build_panel_4B())) /
  wrap_elements(full = build_panel_4E()) /
  wrap_elements(full = build_panel_4G()) +
  plot_layout(heights = ROW_H_RIGHT)

## ---- Body = left_col | right_col, columns 90:90mm --------------------------
## Both stacks are proportioned against the SAME total (H_BODY = 215mm) using
## shared H_DE/H_FG breakpoints, so row3 (4D|4E) and row4 (4F|4G) land at
## identical vertical fractions in both columns and visually align across
## the column split -- verified empirically via crop QC after render (not
## assumed from the ratio math alone).
## NOTE: explicit parentheses required here -- R's operator precedence has
## binary `+` bind TIGHTER than `|` (see ?Syntax), so without them
## `left_col | right_col + plot_layout(...)` would parse as
## `left_col | (right_col + plot_layout(...))`, silently attaching the width
## spec only to right_col instead of the combined row.
body <- (left_col | right_col) +
  plot_layout(widths = c(90, 90))

## ---- Row 5: 4H only, letterboxed, full width -------------------------------
row5 <- wrap_elements(full = panel_4H_letterboxed_grob())

## ---- Stack body (rows 1-4) above row 5 (4H) --------------------------------
fig4 <- body / row5 +
  plot_layout(heights = c(H_BODY, H_SCHEM))

cairo_pdf(PDF_PATH, width = mm2in(CANVAS_W_MM), height = mm2in(CANVAS_H_MM), family = FONT_FAMILY)
print(fig4)
dev.off()

cat(sprintf("Fig4 PDF written: %s (%.1f x %.1f mm)\n", PDF_PATH, CANVAS_W_MM, CANVAS_H_MM))

## ---- Raster preview PNG (300 dpi, matches the pre-existing PNG's measured -
## dpi=299.9994) -- PNG_PATH was declared above but never actually written by
## this script (dead variable); added here so the composite's raster preview
## is regenerated alongside the vector PDF, per sci-plot's requirement that
## every figure ship both a vector PDF and a high-res raster preview. Renders
## the SAME fig4 grid object (not a rasterization of the PDF file, since no
## PDF-rasterization tool -- pdftoppm/magick/ghostscript -- is installed on
## this system) via ragg::agg_png at the same physical mm dimensions as the
## PDF, so panel text/line weights are identical between the two outputs.
ragg::agg_png(PNG_PATH, width = CANVAS_W_MM, height = CANVAS_H_MM, units = "mm", res = 300)
print(fig4)
dev.off()

cat(sprintf("Fig4 PNG written: %s (%.1f x %.1f mm @ 300dpi)\n", PNG_PATH, CANVAS_W_MM, CANVAS_H_MM))

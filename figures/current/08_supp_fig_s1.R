# ============================================================================
# Supplementary Figure S1: BLOC1S1-program correlation heatmap (standalone).
#
# This is the heatmap panel dropped from the Fig4 composite --
# 05_supp_s1_heatmap.R was left fully built and ready to reuse for this
# rendering by the Fig4 assembly script's own header comment, and that is
# exactly what this script does: it calls the SAME
# build_supp_s1()/draw_supp_s1() functions (no
# duplicated data-loading/reshaping logic, no recomputation of any
# statistic -- every rho/q-value/n is read verbatim from the pipeline's own
# results/revision2_bloc1s1_scrna/fdr_corrected/all_pseudobulk_fdr_corrected.csv
# via 05_supp_s1_heatmap.R, unchanged) but at a LARGER cell_side (7mm
# instead of Fig4's compressed 4mm) because this figure is no longer squeezed
# into a shared composite row -- it gets its own full page. This is "build
# fresh at final size" (the correct way to size a vector/ComplexHeatmap
# object), not "rescale an already-rendered fixed-size artifact" -- consistent
# with the panel-priority discipline (vector, final size; no post-hoc
# rescaling).
#
# No panel letter is drawn (tag = NULL): as a single-panel standalone
# supplementary figure there is no multi-panel composite to cross-reference
# a sub-panel letter against.
#
# Content/guardrail (verified directly from the data by 05_supp_s1_heatmap.R
# itself, restated here for the caption): ALR and ATF6 rows are FDR-
# significant (q<0.05) with the SAME sign in both Discovery (GSE131928) and
# Validation (GSE182109) cohorts -- i.e. they replicate cross-platform. The
# PERK/ATF4 row does NOT replicate: weak, non-significant trend in Discovery
# (all q>0.05) and, in most validation cell types, an FDR-significant but
# INVERTED (opposite-sign) relationship. This is the reason this heatmap
# was moved out of the main Fig4 composite into a supplementary
# figure per the blueprint's own pre-authorized fallback, and is disclosed in
# the caption (not painted onto the plot beyond the standard color key / "NT"
# cell label already built into the panel).
# ============================================================================

suppressPackageStartupMessages({
  library(grid)
  library(ComplexHeatmap)
  library(circlize)
})

FIGDIR <- "figures/current"
source(file.path(FIGDIR, "00_theme_setup.R"))
source(file.path(FIGDIR, "05_supp_s1_heatmap.R"))

OUT_DIR <- "figures"
PDF_PATH <- file.path(OUT_DIR, "FigS1_BLOC1S1_program_correlation.pdf")
PNG_PATH <- file.path(OUT_DIR, "FigS1_BLOC1S1_program_correlation.png")

# Canvas: double-column width (180mm, matching every main figure in this
# project for visual consistency across the paper's figure set) x a height
# sized to comfortably fit the heatmap body (7mm x 16 cols x 4 rows =
# 112 x 28mm) plus row labels, rotated column labels, cohort annotation
# strip, column-split titles, and the right-side legend block. Empirically
# verified via the mandatory zoom-in QC gate (PyMuPDF pixel-row/col density
# profiling at 1200dpi): an initial 100mm-tall canvas left the rendered
# content (ComplexHeatmap centers its own drawing within whatever viewport
# it is given) occupying only ~51mm with ~24-25mm of dead whitespace above
# AND below -- no clipping, but wastefully sparse for a standalone
# supplementary figure. Tightened to 72mm, re-verified to confirm this
# still left adequate (not borderline) clearance on all four edges.
#
# Font-size overhaul (this session): 05_supp_s1_heatmap.R's row/column/
# annotation/legend text all grew toward the 8pt floor (column_names_gp
# 5.4pt->8pt is the single largest jump -- this is the ROTATED, 90-degree
# column label, whose text-block LENGTH runs vertically down the canvas, so
# this particular growth eats directly into the height budget, unlike a
# purely horizontal label). The 72mm canvas tuned for the old, smaller
# fonts is no longer safe headroom at the new sizes. Re-verified via the
# same PyMuPDF pixel-row-density-profiling method used to originally reach
# 72mm: an initial 95mm-tall probe render measured actual rendered content
# spanning rows 202-883px of 1121px (17.1mm top / 20.1mm bottom margin,
# 57.7mm content block -- ComplexHeatmap's content block is a FIXED size
# that merely centers within whatever canvas height it is given, confirmed
# by comparing this measurement to the pre-overhaul 100mm-probe numbers).
# Tightened to 78mm (57.7mm content + ~10.15mm margin/side, a real,
# measured, non-borderline safety margin >>2mm) -- re-verify below.
CANVAS_W_MM <- GEOM$width_double_mm  # 180
CANVAS_H_MM <- 78

cairo_pdf(PDF_PATH, width = mm2in(CANVAS_W_MM), height = mm2in(CANVAS_H_MM), family = FONT_FAMILY)
grid.newpage()
draw_supp_s1(cell_side = 7, tag = NULL)
dev.off()

cat(sprintf("FigS1 PDF written: %s (%.1f x %.1f mm)\n", PDF_PATH, CANVAS_W_MM, CANVAS_H_MM))

## ---- Raster preview PNG (300 dpi) ------------------------------------------
## PNG_PATH was declared above but never written by this script (dead
## variable); added here so the supplementary figure ships the same
## vector-PDF-plus-raster-preview pair as every other figure in the set.
## Redraws the SAME heatmap object through ragg::agg_png at the same physical
## mm dimensions as the PDF, rather than rasterising the PDF file (no
## PDF-rasterisation tool is installed here), so text and line weights match
## between the two outputs.
ragg::agg_png(PNG_PATH, width = CANVAS_W_MM, height = CANVAS_H_MM, units = "mm", res = 300)
grid.newpage()
draw_supp_s1(cell_side = 7, tag = NULL)
dev.off()

cat(sprintf("FigS1 PNG written: %s (%.1f x %.1f mm @ 300dpi)\n", PNG_PATH, CANVAS_W_MM, CANVAS_H_MM))

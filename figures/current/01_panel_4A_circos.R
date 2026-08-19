# ============================================================================
# Panel 4A: CellChat chord diagram, UPR-low tumors, PD-L1 / MIF / COLLAGEN
# pathways among 5 cell types. Direction + strength (summed communication
# probability) ONLY -- CellChat sample-level permutation p-values are
# degenerate at n=9/group (many pathways share identical p to machine
# precision; empirically verified) and are NOT plotted anywhere in this
# panel, per mandatory honesty guardrail.
#
# Data: results/Supplementary_Tables/cellchat_all_interactions_low.csv
#   columns used: source, target, pathway_name, prob
# ============================================================================

suppressPackageStartupMessages({
  library(circlize)
  library(dplyr)
  library(readr)
  library(grid)
})

edges_raw <- read_csv(
  "results/Supplementary_Tables/cellchat_all_interactions_low.csv",
  show_col_types = FALSE
)

sel_pathways <- c("PD-L1", "MIF", "COLLAGEN")
edges <- edges_raw %>%
  filter(pathway_name %in% sel_pathways) %>%
  group_by(source, target, pathway_name) %>%
  summarise(prob = sum(prob), .groups = "drop")

# COLLAGEN's raw summed prob (up to ~15) is ~100-300x larger than PD-L1
# (~0.05) and MIF (~0.2-2), so a single linear-prob chord width scale would
# render PD-L1/MIF links invisible and defeat this panel's purpose (show
# ROUTING structure for all three pathways). Link width is therefore
# normalized WITHIN each pathway (divided by that pathway's own max prob)
# so each pathway's internal routing pattern is visible at comparable visual
# weight. Absolute magnitude comparison across pathways/UPR groups is the
# explicit job of panel 4B (raw, unnormalized contribution values) -- this
# normalization is disclosed in the figure caption, not hidden.
edges <- edges %>%
  group_by(pathway_name) %>%
  mutate(prob_norm = prob / max(prob)) %>%
  ungroup()

celltypes <- c("Malignant", "TAM", "Astrocyte", "Endothelial", "Oligodendrocyte")
stopifnot(all(unique(c(edges$source, edges$target)) %in% celltypes))

sector_col <- c(
  "Malignant"       = "#E64B35",
  "TAM"             = "#4DBBD5",
  "Astrocyte"       = "#7E6148",
  "Endothelial"     = "#FFDC91",
  "Oligodendrocyte" = "#B09C85"
)

# Pathway link colors (distinct from cell-type sector fills).
# FIXED this session (coordinator-flagged color-encoding conflict): the
# previous PD-L1=#D55E00 / MIF=#0072B2 pair reused the EXACT same hex codes
# as COL$upr_highrisk / COL$upr_favorable (00_theme_setup.R) -- i.e. within
# this same Fig4 composite, orange/blue meant "UPR-high-risk / UPR-favorable"
# in panel 4B but "PD-L1 / MIF pathway" in panel 4A, a direct semantic
# collision (same color, two unrelated meanings, in the same figure). Colors
# below are ColorBrewer Dark2 (colorblind-safe, Wong 2010 palette family)
# entries chosen specifically because they do not overlap the blue/vermillion
# reserved for UPR grouping anywhere in this manuscript's shared color key.
pathway_col <- c(
  "COLLAGEN" = "#999999",  # bulk structural signal, muted grey so it doesn't visually swamp PD-L1/MIF
  "PD-L1"    = "#7570B3",  # Dark2 purple -- clearly distinct from UPR blue/orange
  "MIF"      = "#1B9E77"   # Dark2 teal-green -- clearly distinct from UPR blue/orange
)

render_panel_4A <- function() {
  circos.clear()
  # STRUCTURAL FIX this round (coordinator diagnosis): rounds 1-3 tried to
  # separate the outer sector labels from the ring purely by nudging the
  # label's y-offset *inside* the single pre-allocated outer track. That
  # could never work: with canvas.xlim/ylim at circlize's default (+/-1),
  # the outermost track's own outer edge sits flush on the canvas/raster
  # edge, so the ring + that one thin track already filled the canvas
  # edge-to-edge with zero room outside. Tuning a y-offset *inside* an
  # already-flush track cannot create a real external gap.
  #
  # Fix = restructure the radial geometry, not the y-offset:
  #  1. Modest canvas widening (+/-1.05 -- far short of the +/-1.45/+/-1.15
  #     over-correction reverted in Round 2, which was sized for horizontal
  #     text and shrank the ring far more than needed) opens a small safety
  #     margin at the raster edge so tangential label glyphs are never at
  #     risk of clipping there.
  #  2. The single outer track is split into TWO pre-allocated tracks: an
  #     outer LABEL track, and -- between it and the ring -- a second,
  #     genuinely blank GAP track with its own track.height and zero
  #     internal margin. That gap track is real, unpainted radial space
  #     (~1.5 mm at final 66 mm raster size): the ring's colored-arc outer
  #     edge and the label's inner edge are now separated by an actual band
  #     of nothing, not a small offset inside a track that already touched
  #     the ring.
  #  3. Ring's own colored-arc + link geometry is otherwise untouched
  #     (grid.col / col / transparency / direction all identical) -- it
  #     simply now receives whatever nominal radius remains after the label
  #     + gap tracks are reserved (1 - 0.10 - 0.05 = 0.85 of nominal radius,
  #     vs 0.92 previously), a ~12% radius reduction from last round's
  #     edge-to-edge version and only ~3% smaller than the pre-session
  #     original -- "slightly smaller" as the accepted cost of real external
  #     separation, not a materially shrunken ring.
  circos.par(
    start.degree = 90, gap.degree = 4,
    canvas.xlim = c(-1.05, 1.05), canvas.ylim = c(-1.05, 1.05),
    track.margin = c(0.01, 0.01), points.overflow.warning = FALSE
  )
  LABEL_TRACK_HEIGHT <- 0.10  # outer track: holds the sector-name text
  GAP_TRACK_HEIGHT   <- 0.05  # inner-of-the-two-outer track: real blank gap

  # link color by pathway, ordered so COLLAGEN (largest, most numerous) is
  # drawn first / at the back, PD-L1 and MIF drawn last / on top for visibility
  edges_ord <- edges %>% arrange(match(pathway_name, c("COLLAGEN", "MIF", "PD-L1")))
  link_col <- pathway_col[edges_ord$pathway_name]

  chordDiagram(
    edges_ord[, c("source", "target", "prob_norm")],
    order = celltypes,
    grid.col = sector_col,
    col = link_col,
    transparency = 0.25,
    directional = 1,
    direction.type = c("diffHeight", "arrows"),
    link.arr.type = "big.arrow",
    annotationTrack = c("grid"),
    # Two pre-allocated tracks (list-of-lists form, confirmed against
    # circlize:::parsePreAllocateTracksValue): track.index=1 (outermost) =
    # label band; track.index=2 = blank spacer band (the visible gap). Each
    # given track.margin=c(0,0) so the physical footprint is exactly its own
    # track.height, with no hidden extra buffer folded in -- makes the
    # resulting radial gap directly computable and verifiable.
    preAllocateTracks = list(
      list(track.height = LABEL_TRACK_HEIGHT, track.margin = c(0, 0),
           bg.col = NA, bg.border = NA),
      list(track.height = GAP_TRACK_HEIGHT, track.margin = c(0, 0),
           bg.col = NA, bg.border = NA)
    ),
    link.sort = TRUE, link.decreasing = TRUE
  )

  # Track 1 (outermost) = sector-name labels. facing/niceFacing UNCHANGED
  # from the pre-session baseline (tangential, auto-upright) -- only the
  # track it lives in, and its position within that track, changed. Text is
  # now centered in the label track's own band (adj = c(0.5, 0.5) at y=0.5)
  # since the ring-separation job is done entirely by the dedicated blank
  # track.index=2 below it, not by this position.
  circos.trackPlotRegion(
    track.index = 1, panel.fun = function(x, y) {
      sector.name <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      # cex is a multiplier of the raster device's par("ps") (confirmed
      # empirically: ragg::agg_png() with no explicit pointsize= defaults to
      # ps=12), NOT an absolute pt size -- circos.text has no native pt
      # argument. Font-size floor is 8pt; cex=0.70 -> 0.70*12=8.4pt.
      circos.text(mean(xlim), 0.5, sector.name,
                   facing = "bending.outside", niceFacing = TRUE,
                   adj = c(0.5, 0.5), cex = 0.70, font = 2, family = FONT_FAMILY)
    }, bg.border = NA
  )
  # Track 2 is intentionally left untouched after preAllocateTracks creates
  # it -- it is drawn blank (bg.col = NA, bg.border = NA) by design: this is
  # the real white radial gap between the label band and the ring's colored
  # outer edge, not a track that needs any content.
  circos.clear()
}

# Grid legend for pathway link colors (drawn separately from the chord
# diagram itself so it can be composited alongside it in the final panel).
legend_4A_grob <- function() {
  ComplexHeatmap::Legend(
    labels = names(pathway_col), legend_gp = grid::gpar(fill = pathway_col),
    title = "Pathway", title_gp = grid::gpar(fontsize = GEOM$font_legend_pt + 1,
                                              fontface = "bold", fontfamily = FONT_FAMILY),
    labels_gp = grid::gpar(fontsize = GEOM$font_legend_pt, fontfamily = FONT_FAMILY),
    grid_height = grid::unit(3, "mm"), grid_width = grid::unit(3, "mm")
  )
}

# circlize/chordDiagram is fundamentally a BASE-graphics package (its
# plotting-region setup uses graphics::par()/plot.new(), not grid
# viewports); grid::grid.grabExpr() and gridBase bridging were both tested
# and found unreliable (silently dropped content / spurious extra PDF page)
# when mixed with grid.newpage()+pushViewport() in this circlize version.
#
# SUPERSEDED THIS SESSION: an earlier version of this function rendered to a
# standalone SVG device and imported via grImport2::pictureGrob(...,
# ext="gridSVG") -- documented at the time as "the robust, VECTOR-preserving
# solution." Empirical QC this session found that claim was WRONG: drawing
# that SVG-imported picture grob into the shared master cairo_pdf() device
# silently corrupts font embedding for the ENTIRE composite document, not
# just this panel -- confirmed via isolated reproduction (a standalone
# cairo_pdf with only ggplot2 text embeds fonts correctly: /BaseFont,
# /FontFile, /TrueType all present; the same device embeds ZERO font objects
# anywhere in the document once panel_4A_picture_grob() is drawn into it
# first, even for unrelated ggplot text drawn afterward). grImport2 itself
# warns "This picture may not have been generated by Cairo graphics; errors
# may result" -- i.e. the SVG round-trip is genuinely incompatible with this
# toolchain, not a false alarm.
#
# Fix: render the chord diagram directly to a high-resolution raster (ragg
# cairo-quality PNG device, 1200dpi -- Elsevier's own line-art resolution
# floor) at its exact final slot size, then embed as a plain grid::rasterGrob.
# Raster embedding never touches cairo's font subsystem, so it cannot
# reproduce the corruption. This is a one-time rasterization at final
# composite size (not rescaled afterward), consistent with the general rule
# that CellChat-derived / circlize-derived panels with no native grid/vector
# path may be rasterized once at final slot size while every other panel in
# the composite remains true vector ggplot/grid content.
panel_4A_raster_grob <- function(size_mm = 60, dpi = 1200) {
  px <- round(size_mm / 25.4 * dpi)
  tmp_png <- tempfile(fileext = ".png")
  ragg::agg_png(tmp_png, width = px, height = px, res = dpi, background = "white")
  render_panel_4A()
  grDevices::dev.off()
  img <- png::readPNG(tmp_png)
  grid::rasterGrob(img, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"),
                    interpolate = TRUE)
}

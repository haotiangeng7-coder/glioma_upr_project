# ============================================================================
# 00_theme_setup.R
# Shared theme / palette for Frontiers in Immunology figure composites
# (glioma UPR manuscript). Created by sci-plot during Figure 4 rendering
# because this file was referenced by the composition blueprint hand-off as
# an already-existing authoritative asset, but did not exist on disk. Values
# below are transcribed VERBATIM from
# manuscript/frontiers_immunol_skeleton/03_figure_composition_blueprint.md
# ("Journal Geometry Specification" + "Paper-Wide Shared Color Key" tables),
# not invented. Future figures (Fig1/Fig2/Fig3/Fig5) already exist as
# rendered PDFs without this file; this script does not retroactively alter
# them, it only formalizes the shared spec for new/re-rendered panels.
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(showtext)
  library(sysfonts)
})

# ---- Fonts -----------------------------------------------------------------
# Frontiers default: Arial / Helvetica sans-serif. Register via sysfonts +
# showtext so that both on-screen and PDF (cairo_pdf) devices embed the
# requested family. The directory holding the four Arial faces is taken from
# the GLIOMA_FONT_DIR environment variable, falling back to ~/.fonts, which is
# where they sit on the machine the figures were rendered on. If any face is
# missing the theme falls back to the generic sans family; panel geometry is
# unaffected, only the glyphs change.
.font_dir <- Sys.getenv("GLIOMA_FONT_DIR", unset = path.expand("~/.fonts"))
.arial_paths <- list(
  regular    = file.path(.font_dir, "arial.ttf"),
  bold       = file.path(.font_dir, "arialbd.ttf"),
  italic     = file.path(.font_dir, "ariali.ttf"),
  bolditalic = file.path(.font_dir, "arialbi.ttf")
)
if (all(file.exists(unlist(.arial_paths)))) {
  FONT_FAMILY <- "Arial"
} else {
  FONT_FAMILY <- "sans"
}

# ROOT-CAUSE FIX (this session, replacing an earlier WRONG assumption): do
# NOT call showtext::showtext_auto(). It was originally added on the
# assumption that it was needed for cairo_pdf() to find/embed Arial. Empirical
# isolation this session proved the opposite: showtext_auto() globally hijacks
# ALL subsequent grid/graphics text drawing on ANY active device -- including
# plain ggplot2 output with no ComplexHeatmap/circlize involvement at all
# (isolated minimal reproduction: font_add()+showtext_auto() then a bare
# ggplot() + geom_point() + theme_bw() call -> zero embedded font objects,
# /BaseFont count 0) -- by rendering every glyph as its own filled outline
# shape instead of letting cairo_pdf embed a real font object. This produced
# visually-correct-but-NOT-EMBEDDED ("outlined") text across the ENTIRE Fig4
# composite document (every panel, not just the panel-4A/ComplexHeatmap
# legend where the corruption was first noticed), which silently violated
# the Nature-style font-embedding requirement and the sci-plot anti-pattern
# against outlined/non-searchable text -- undetected until the mandatory
# Step-6 PDF-integrity check (/BaseFont, /FontFile, /TrueType counts).
#
# It is also unnecessary in this environment: both cairo_pdf(family="Arial")
# and ragg::agg_png() already resolve "Arial" natively via the system's own
# fontconfig/systemfonts database to the SAME TTF files this block used to
# register by hand (confirmed: systemfonts::match_fonts("Arial") resolves to
# the Arial .ttf files directly with no font_add()/showtext call
# at all). The "font family 'Arial' not found in PostScript font database"
# warning that R sometimes prints is an unrelated, harmless C_textBounds
# metrics-lookup artifact -- it fires identically whether or not the
# showtext corruption is present, and is not a signal that anything is
# actually broken.
#
# library(showtext)/library(sysfonts) are left loaded (harmless; only
# *_auto()/font_add() calls, now removed, had any effect) in case a future
# panel genuinely needs showtext for a device systemfonts/fontconfig cannot
# resolve on its own -- but the default path for every panel in this figure
# is now plain cairo_pdf()/ragg::agg_png() native font resolution.

# ---- Journal geometry (Frontiers in Immunology) -----------------------------
# Font-size overhaul (this session, coordinator-directed): Frontiers' hard
# floor is "minimum visible text >=8pt" -- the original values below (6/7/8pt)
# were sized for a visual hierarchy under an implicit assumption that on-screen
# review would never be held to a strict pt-size gate. Bumped so that EVERY
# tier, including the smallest (axis ticks/legend/caveat), clears 8pt; the
# panel-label tag is raised to 12pt bold and forced uppercase (see
# panel_label() below) per the same directive. max_height_mm raised 225->245
# to give the larger fonts room without cramping (coordinator-authorized this
# round only; width_double_mm is NOT raised -- 180mm stays a hard ceiling).
GEOM <- list(
  width_double_mm = 180,
  max_height_mm   = 245,
  font_axis_tick_pt  = 8,
  font_axis_title_pt = 9,
  font_panel_label_pt = 12,
  font_legend_pt = 8,
  font_caveat_pt = 8
)

# Convert a point size to the mm value ggplot2's `size=` aesthetic expects
# (geom_text/annotate("text",...) size is in mm, NOT pt; ggplot2's internal
# .pt constant = 72.27/25.4). Use this for every hardcoded on-figure text
# `size=` in the panel scripts so the intent ("this is N pt") stays legible
# in the source instead of a bare unexplained mm literal.
pt2mm <- function(pt) pt * 25.4 / 72.27

# ---- Paper-wide shared color key (verbatim hex from blueprint) -------------
COL <- list(
  upr_favorable   = "#0072B2",  # Okabe-Ito blue
  upr_highrisk    = "#D55E00",  # Okabe-Ito vermillion
  idh_mut         = "#009E73",  # Okabe-Ito green
  idh_wt          = "#E69F00",  # Okabe-Ito orange
  pi_fill         = "#999999",
  pi_border       = "#333333",
  caveat_text     = "#444444"
)

RDBU11 <- rev(RColorBrewer::brewer.pal(11, "RdBu"))  # low(blue,neg) - white - high(red,pos); reversed so red=positive rho

# ---- Base theme --------------------------------------------------------------
theme_frontiers <- function(base_size = GEOM$font_axis_title_pt) {
  theme_bw(base_size = base_size, base_family = FONT_FAMILY) +
    theme(
      text = element_text(family = FONT_FAMILY, colour = "black"),
      axis.text  = element_text(size = GEOM$font_axis_tick_pt, colour = "black"),
      axis.title = element_text(size = GEOM$font_axis_title_pt, colour = "black"),
      legend.text  = element_text(size = GEOM$font_legend_pt),
      legend.title = element_text(size = GEOM$font_legend_pt + 1),
      strip.text = element_text(size = GEOM$font_axis_tick_pt, face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.2),
      plot.title = element_blank(),
      # top margin raised 3->5mm: the 12pt bold panel tag (was 8pt) needs
      # more top clearance to avoid crowding the plot area; panels with
      # extra right-side content (e.g. the forest-plot HR/CI column) still
      # override plot.margin locally after calling this theme.
      plot.margin = margin(5, 4, 3, 4, unit = "mm"),
      legend.position = "right"
    )
}

panel_label <- function(letter) {
  # Bold UPPERCASE 12pt panel label, top-left, per the font-size-overhaul
  # directive (was lowercase 8pt). toupper() is applied here, inside the
  # helper, so every existing call site (panel_label("a"), panel_label("b'),
  # etc.) renders uppercase automatically with no per-call-site edits needed.
  # NOTE 1: with the installed ggplot2 4.0.3, plot.tag.position must be the
  # character keyword "topleft" -- a numeric c(x,y) npc vector (the form
  # used in older ggplot2 idioms) silently fails to draw the tag at all.
  # NOTE 2 (the real bug): `labs(tag=letter) + theme(...)` evaluated on its
  # own, BEFORE being added to an actual ggplot object, silently returns
  # NULL in this ggplot2 version (verified empirically:
  # `class(labs(tag="a") + theme(...))` -> "NULL"). Since `ggplot_obj + NULL`
  # is a documented ggplot2 no-op, every previous `+ panel_label(letter)`
  # call silently dropped the tag with no warning/error. Fixed by returning
  # a LIST of the two components instead of pre-adding them -- ggplot2
  # supports `plot + list(a, b)` by applying each list element in sequence,
  # which is the correct idiom here.
  #
  # margin ADDED this round (coordinator layout-polish directive): traced
  # via ggplot2's internal `table_add_tag()` (location="margin", the path
  # keyword positions like "topleft" take) -- it reserves a brand-new
  # dedicated row/column for the tag sized EXACTLY to the tag grob's own
  # rendered bounding box (`grobHeight`/`grobWidth`, with margin_y=TRUE/
  # margin_x=TRUE so the element's `margin=` IS included in that box if
  # set). With no margin set (the prior state), that reserved gutter was
  # only as tall/wide as the bare glyph itself, i.e., near-zero clearance --
  # confirmed by pixel crop: panel B's "B" sat close enough to its own
  # (long, rotated) y-axis title and the PD-L1 facet strip to read as
  # crowded, even though the two elements are technically in separate
  # gtable cells. Adding an explicit bottom+right margin here grows that
  # reserved gutter uniformly for every lettered panel (A-I) -- panel A,
  # whose corner was already spacious, is unaffected in practice (its
  # raster content starts well inside the enlarged gutter regardless).
  # Panel sizes themselves (ROW_H / canvas mm) are untouched; this only
  # reallocates a couple mm of a panel's OWN top-left margin from "zero
  # gutter around the tag" to "small gutter around the tag", per
  # "留一致的小间隙" applied identically at the single shared call site.
  list(
    ggplot2::labs(tag = toupper(letter)),
    ggplot2::theme(plot.tag = ggplot2::element_text(
                      face = "bold", size = GEOM$font_panel_label_pt,
                      family = FONT_FAMILY,
                      margin = ggplot2::margin(b = 2.5, r = 2.5, unit = "mm")),
                    plot.tag.position = "topleft")
  )
}

mm2in <- function(mm) mm / 25.4

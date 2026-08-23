# ============================================================================
# Panel 4H: BLOC1S1-UPR-ALR proposed mechanistic hypothesis schematic
# (box-and-arrow diagram; per sci-plot Step 3b this is a schematic panel, not
# a data plot -- labeled boxes/arrows and short evidence-tier tags on each
# arrow ARE this panel's content).
#
# Two evidence tiers are visually distinguished (never present a hypothesis
# as validated fact):
#  - SOLID arrow: ATF6-branch UPR activity <-> BLOC1S1 correlation is REAL,
#    data-driven evidence from this study (cross-platform replicated,
#    q<0.05 in both discovery and validation scRNA cohorts -- see
#    Supplementary Figure S1).
#  - DASHED arrows + "?" glyph: the downstream mechanistic steps (BLOC1S1 ->
#    autophagic lysosome reformation -> KIF5B/ARL8B-mediated autolysosome
#    tubulation) are HYPOTHESIS ONLY -- established in hepatocytes (Wu et al.
#    2021, Autophagy, PMID 33629936; citation corrected this session to match
#    the main-text reference, which had been updated to Wu K et al. 2021 but
#    this panel's on-figure label had not been synced) but never tested in
#    glioma.
#
# HARD-CONSTRAINT RESOLUTION (applied here, deviating from an earlier
# scratch draft of this panel): the negative functional-evidence summary
# (DepMap Chronos, CPTAC protein-survival p, HPA IHC) is NOT painted on this
# panel. A block of prose enumerating validation status is exactly the
# "explanatory text box / validation-status remarks" category the sci-plot
# hard constraints prohibit inside the plotting area, regardless of panel
# type. That content is carried in the figure caption only (see caption
# draft in the delivery report). The on-figure banner is trimmed to a short
# categorical tag ("Proposed mechanistic hypothesis") rather than a full
# disclaimer sentence, consistent with the dispatch spec for this panel.
#
# Negative-evidence values (real, sourced, NOT fabricated -- reserved for
# caption use only):
#  - DepMap Chronos ~ -0.03 (not a glioma dependency) -- value as stated in
#    manuscript/frontiers_immunol_draft/04_discussion.md line 15; no raw
#    DepMap CSV was located in results/ this session, so this number's
#    provenance is the already-reviewed manuscript prose, not a re-derived
#    pipeline output -- flagged as a caption-only provenance caveat.
#  - CPTAC protein-survival p=1.0 -- results/hpa_protein_evidence.md
#  - HPA IHC negative in glioma; "Not prognostic" -- results/hpa_protein_evidence.md
# ============================================================================

suppressPackageStartupMessages(library(ggplot2))

## ---- muted grey-blue schematic palette ----
COL_BOX_FILL   <- "#EDF0F4"
COL_BOX_BORDER <- "#5D6D7E"
COL_SOLID_ARR  <- "#2E5A87"   # muted navy -- real, data-supported link
COL_HYPO_ARR   <- "#8FA3B3"   # lighter muted blue-grey -- hypothesis-only
COL_HYPO_TEXT  <- "#5D6D7E"
COL_BANNER_TXT <- "#2C3E50"
COL_SEPARATOR  <- "#999999"   # neutral grey title-rule (coordinator-requested
                               # replacement for the previous solid light-blue
                               # banner block, which was pure decoration with
                               # no data meaning and risked reading as another
                               # blue-coded category in a figure where blue is
                               # already reserved for UPR-favorable)

## Canvas in physical mm (device width/height set to match xlim/ylim 1:1),
## so box/font/spacing arithmetic below is directly in mm. The master
## composite letterboxes this panel within its row-height allocation rather
## than stretching it, per figure-aspect-integrity.md.
##
## Font-size overhaul (this session): box/arrow-label text bumped 5.4pt/
## 4.4pt -> 8pt floor. Real Arial-8pt text widths were measured (grid::
## stringWidth via a throwaway cairo_pdf device, not estimated) to size the
## boxes: widest box-label line "autolysosome tubulation" = 28.57mm ->
## box_w widened 22->35mm (35-28.57=6.43mm total padding, ~3.2mm/side).
## This is a WIDTH-only fix: measured 2-line text-block height at 8pt/
## lineheight=0.88 is only ~5.1mm, comfortably inside the ORIGINAL box_h/
## vertical budget once padding is accounted for, so CANVAS_H barely needs
## to grow (32->32mm unchanged; box_h nudged 11->12mm for a touch more
## padding) -- confirming the coordinator-flagged crowding was a horizontal
## text-vs-box-width problem, not a vertical one. Growing CANVAS_W instead
## of CANVAS_H costs zero extra figure height, since this panel already
## sits alone in row 4 and is letterboxed within the FULL 180mm row width
## (was under-using it at the old 132mm intrinsic width).
CANVAS_W <- 172; CANVAS_H <- 32

box_w <- 35; box_h <- 12
box_y <- 8
box_x <- c(4, 47, 90, 133)  # left edges; 35mm box + 8mm gap pitch = 43mm
box_labels <- c(
  "ATF6-branch UPR\nactivity",
  "BLOC1S1\nexpression",
  "Autophagic lysosome\nreformation (ALR)",
  "KIF5B-mediated\nautolysosome tubulation"
)

boxes <- data.frame(
  xmin = box_x, xmax = box_x + box_w, ymin = box_y, ymax = box_y + box_h,
  label = box_labels
)

arrow_from_x <- boxes$xmax[1:3]
arrow_to_x   <- boxes$xmin[2:4]
arrows_df <- data.frame(
  x = arrow_from_x, xend = arrow_to_x,
  y = box_y + box_h / 2, yend = box_y + box_h / 2,
  tier = c("data", "hypothesis", "hypothesis")
)

# label y (bottom-anchor, vjust=0) raised from box_top+1.8 to box_top+2.4:
# the 2-line label text block grew from ~4.4pt (~3.1mm tall) to 8pt
# (~5.1mm tall) and needs more clearance both from the boxes below and the
# title separator above (see build_panel_4H()'s separator y, moved
# 30.8->29.5 for the same reason -- verified by direct measurement that
# adjacent arrow-label text spans (each up to 32.46mm wide, centered
# 43mm apart) clear each other by >9mm and clear the separator by 2mm).
arrow_labels <- data.frame(
  x = (arrow_from_x + arrow_to_x) / 2,
  y = box_y + box_h + 2.4,
  label = c(
    "rho=0.68-0.94, q<0.05\n(this study, cross-platform)",
    "hypothesized; not tested\nin glioma",
    "established in hepatocytes\nonly (Wu et al., 2021)"
  ),
  tier = c("data", "hypothesis", "hypothesis")
)

qmark <- data.frame(x = (arrow_from_x[2:3] + arrow_to_x[2:3]) / 2, y = box_y + box_h / 2 + 0.3)

build_panel_4H <- function() {
  ggplot() +
    # short categorical title (top) -- NOT a disclaimer sentence; the
    # negative-evidence detail lives in the caption only. Coordinator-fixed
    # this session: previously sat on a solid light-blue banner block, which
    # was pure decoration (no data meaning) and risked being read as another
    # blue-coded category in a figure where blue is reserved for UPR-
    # favorable (panel 4B). Replaced with a thin neutral grey rule under the
    # title -- a plain section divider, not a color-coded element.
    annotate("text", x = CANVAS_W / 2, y = (33 + CANVAS_H) / 2,
             label = "Proposed mechanistic hypothesis",
             color = COL_BANNER_TXT, fontface = "bold", size = pt2mm(9), family = FONT_FAMILY) +
    # separator moved 30.8->29.5: the title text grew (7.4pt->9pt, taller
    # bounding box) and the arrow labels below grew far more (2-line block
    # ~3.1mm->~5.1mm tall) -- 29.5 keeps >=2mm clearance from both sides
    # (measured, not eyeballed; see header comment above).
    annotate("segment", x = 0, xend = CANVAS_W, y = 29.5, yend = 29.5,
             color = COL_SEPARATOR, linewidth = 0.35) +
    # boxes
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = COL_BOX_FILL, color = COL_BOX_BORDER, linewidth = 0.45) +
    geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label),
              size = pt2mm(8), family = FONT_FAMILY, lineheight = 0.88, color = "#1B1B1B") +
    # arrows: solid (data-supported) vs dashed (hypothesis-only)
    geom_segment(data = arrows_df[arrows_df$tier == "data", ],
                 aes(x = x, xend = xend, y = y, yend = yend),
                 color = COL_SOLID_ARR, linewidth = 0.6,
                 arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    geom_segment(data = arrows_df[arrows_df$tier == "hypothesis", ],
                 aes(x = x, xend = xend, y = y, yend = yend),
                 color = COL_HYPO_ARR, linewidth = 0.55, linetype = "42",
                 arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    # "?" glyphs on hypothesis-only arrows
    geom_text(data = qmark, aes(x = x, y = y), label = "?",
              color = COL_HYPO_ARR, fontface = "bold", size = pt2mm(9), family = FONT_FAMILY) +
    # arrow evidence-tier labels (core schematic content, not a caveat)
    geom_text(data = arrow_labels, aes(x = x, y = y, label = label, color = tier),
              size = pt2mm(8), family = FONT_FAMILY, lineheight = 0.88, vjust = 0) +
    scale_color_manual(values = c(data = COL_SOLID_ARR, hypothesis = COL_HYPO_TEXT), guide = "none") +
    coord_cartesian(xlim = c(0, CANVAS_W), ylim = c(0, CANVAS_H), expand = FALSE, clip = "off") +
    theme_void(base_size = GEOM$font_axis_tick_pt) +
    theme(plot.margin = margin(1, 1, 1, 1, "mm")) +
    panel_label("h")
}

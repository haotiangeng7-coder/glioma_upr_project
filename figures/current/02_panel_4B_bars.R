# ============================================================================
# Panel 4B: CellChat signaling contribution bar plot -- selected pathways
# (PD-L1, MHC-II, SELL, ACTIVIN, MIF, COLLAGEN) x UPR group (high vs low).
# Raw "contribution" values only (direction/magnitude); NO p-values plotted
# (CellChat sample-level permutation p is degenerate at n=9/group).
#
# Data: results/cellchat_signaling_contribution.csv
#   columns used: name (pathway), contribution, group
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

cc_contrib <- read_csv(
  "results/cellchat_signaling_contribution.csv",
  show_col_types = FALSE
)

sel_pathways_4B <- c("PD-L1", "MHC-II", "SELL", "ACTIVIN", "MIF", "COLLAGEN")

plot_df_4B <- cc_contrib %>%
  filter(name %in% sel_pathways_4B) %>%
  transmute(
    pathway = factor(name, levels = sel_pathways_4B),
    upr_group = factor(ifelse(group == "UPR-high", "UPR-high", "UPR-low"),
                        levels = c("UPR-low", "UPR-high")),
    contribution = contribution
  )

stopifnot(nrow(plot_df_4B) == length(sel_pathways_4B) * 2)

upr_group_col <- c("UPR-low" = "#0072B2", "UPR-high" = "#D55E00")  # paper-wide shared color key

# Strip background colors: PD-L1 highlighted (vermillion-tinted) to flag it
# as the panel's key comparison; all other pathway strips neutral grey. This
# is a legitimate visual-encoding choice (fill color), not painted
# interpretive text -- the "opposite to cell-line literature" statement
# itself is caption-only per hard-constraint resolution.
strip_fill_4B <- setNames(rep("grey92", length(sel_pathways_4B)), sel_pathways_4B)
strip_fill_4B["PD-L1"] <- "#F5CBB3"  # light vermillion tint (Okabe-Ito-derived)

build_panel_4B <- function() {
  ggplot(plot_df_4B, aes(x = upr_group, y = contribution, fill = upr_group)) +
    geom_col(width = 0.68, colour = "grey20", linewidth = 0.15) +
    geom_text(aes(label = sprintf("%.2f", contribution)), vjust = -0.4,
              size = pt2mm(8), family = FONT_FAMILY, colour = "black") +
    # nrow 2->3 this round (coordinator layout-redesign directive): panel B
    # switches from a 2-row x 3-col facet grid to a 3-row x 2-col grid so it
    # can occupy a taller, narrower cell that spans rows 1+2 of the new
    # composite layout (eliminating the blank column that used to sit beside
    # panel 4E). facet_wrap's default fill order is row-major, so with
    # ncol auto-computed as ceiling(6/3)=2, the 6 pathways now fill as
    # row1=PD-L1|MHC-II, row2=SELL|ACTIVIN, row3=MIF|COLLAGEN -- PD-L1 (the
    # highlighted strip) is still the first-filled facet, so
    # highlight_pdl1_strip()'s generic (t,l)-sorted row-major re-derivation
    # (see that function's own header comment) continues to correctly locate
    # it with no code change needed there. Data/values/colors unchanged.
    facet_wrap(~pathway, nrow = 3, scales = "free_y") +
    scale_fill_manual(values = upr_group_col, name = "UPR group") +
    # headroom above bars widened again 0.30->0.40 this round (coordinator
    # layout-polish directive, fresh QC finding: the tallest bar's value
    # label in each of the 6 facets -- e.g. 32.14 (MHC-II), 192.36
    # (COLLAGEN) -- was still crowding/crossing the facet's top border
    # despite the prior 0.30 fix). geom_text's `vjust=-0.4` positions the
    # label ABOVE its anchor by a fixed fraction of the text's own absolute
    # height (an 8pt-font-dependent quantity, roughly (1+0.4)*line-height
    # ~=4.7mm), while `expansion(mult=...)` reserves headroom in DATA units
    # that gets converted to a physical mm gap depending on the facet's own
    # (free_y) range and the panel's real plotted height -- these two
    # quantities are only loosely coupled, so 0.30 mult left an insufficient
    # physical mm margin for the fixed ~4.7mm label extent in at least the
    # tightest facets. 0.40 gives a materially larger physical safety
    # margin; re-verified empirically on the full composite render (not
    # just an isolated panel-only test) after this change, per the
    # clearance-budget rule (never ship borderline spacing).
    scale_y_continuous(expand = expansion(mult = c(0, 0.40))) +
    labs(x = NULL, y = "CellChat signaling contribution (a.u.)") +
    theme_frontiers(base_size = GEOM$font_axis_title_pt) +
    theme(
      # angle 0->45 (QC finding, this session): at the 8pt floor, "UPR-low"/
      # "UPR-high" tick labels are wide enough to collide within each of the
      # 6 narrow (3-column facet_wrap) panels -- confirmed by direct
      # pixel-crop zoom on the actually-rendered PDF (MIF/COLLAGEN facets
      # showed "UPR-lowUPR-high" merged with no gap). 45-degree rotation
      # (standard sci-plot fix for dense/long categorical tick labels)
      # resolves the collision without redesigning the fill/legend encoding.
      axis.text.x = element_text(size = GEOM$font_axis_tick_pt, angle = 45, hjust = 1, vjust = 1),
      strip.background = element_rect(fill = "grey92", colour = NA),
      strip.text = element_text(size = GEOM$font_axis_tick_pt, face = "bold"),
      legend.position = "bottom",
      # legend.title margin ADDED this round (coordinator layout-polish
      # directive): theme_frontiers()'s shared legend.title element_text has
      # no right margin, so with legend.position="bottom" (title immediately
      # left of the first key swatch on the same horizontal line) the title
      # string "UPR group" sat with its last character ("p") touching the
      # blue swatch -- confirmed by pixel crop. This override MERGES with
      # (does not replace) the base theme_frontiers() legend.title element
      # via ggplot2's standard theme-element merge, so the inherited size
      # (font_legend_pt+1) is preserved; only the previously-unset margin
      # field is added here.
      legend.title = element_text(margin = margin(r = 3, unit = "mm")),
      # legend.text margin ADDED this round (Round-5 zoom-in QC finding on the
      # newly-rendered 3x2-grid layout): pixel measurement showed the "UPR-low"
      # key label's last glyph ("w") sat ~0.08mm from the following "UPR-high"
      # key's orange swatch -- effectively touching, same root cause as the
      # legend.title fix above (ggplot2's default legend.text has no right
      # margin, so with legend.position="bottom" each key's text runs directly
      # into the next key's swatch). Same fix pattern: an explicit right
      # margin merged onto the inherited legend.text element (size stays at
      # font_legend_pt from theme_frontiers()).
      legend.text = element_text(margin = margin(r = 4, unit = "mm")),
      panel.spacing = unit(3, "mm")
    ) +
    panel_label("b")
}

# Apply per-facet strip fill (PD-L1 highlighted) via gtable surgery.
#
# Two real bugs found and fixed here during v2 zoom-in QC (both silently
# produced an all-grey strip row with no visible tint, for two independent
# reasons -- fixing only one would not have been sufficient):
#  1. Index-order mismatch: gt$layout$name lists strip-t-<col>-<row> entries
#     in an internal order that is NOT row-major visual order (empirically:
#     row2 strips first, then row1) -- so `strip_idx[i]` was not aligned
#     with `sel_pathways_4B[i]`. Fixed by explicitly sorting strip_idx by
#     (t ascending, l ascending), which reconstructs true row-major order
#     (facet_wrap's default fill direction) and is verified to match
#     sel_pathways_4B's factor-level order.
#  2. Wrong target grob: each strip's `gt$grobs[[i]]` is a 1x1 gtable whose
#     single cell holds one gTree (name "strip.gTree...") bundling BOTH the
#     background rect and the text label as its own children -- there is no
#     separately-addressable "strip.background" gtable cell to layer a new
#     rect grob on top of via gtable_add_grob(). Fixed by reaching directly
#     into that gTree's children, finding the child grob named
#     "strip.background..." (confirmed via str() inspection: a `rect` grob
#     with `gp$fill = "grey92"`), and overwriting its `gp$fill` in place --
#     no new grob/z-order needed, this recolors the actual background.
highlight_pdl1_strip <- function(p) {
  gt <- ggplotGrob(p)
  strip_idx <- which(grepl("^strip-t", gt$layout$name))
  ord <- order(gt$layout$t[strip_idx], gt$layout$l[strip_idx])
  strip_idx <- strip_idx[ord]  # now in row-major order matching sel_pathways_4B

  for (i in seq_along(strip_idx)) {
    if (sel_pathways_4B[i] != "PD-L1") next
    strip_cell_gtable <- gt$grobs[[strip_idx[i]]]
    gtree <- strip_cell_gtable$grobs[[1]]
    bg_child <- which(grepl("^strip\\.background", names(gtree$children)))
    stopifnot(length(bg_child) == 1)  # fail loudly, not silently, if ggplot2 renames this internal
    gtree$children[[bg_child]]$gp$fill <- strip_fill_4B["PD-L1"]
    strip_cell_gtable$grobs[[1]] <- gtree
    gt$grobs[[strip_idx[i]]] <- strip_cell_gtable
  }
  gt
}

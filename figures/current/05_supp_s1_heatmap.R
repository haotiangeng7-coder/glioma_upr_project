# ============================================================================
# Supplementary Figure S1: BLOC1S1-program correlation heatmap.
# (Built here as a reusable panel; rendered standalone by 08_supp_fig_s1.R.)
# 4 rows (UPR-branch / ALR scores) x up to 16 columns (cell types x 2
# datasets). Fill = Spearman rho (diverging RdBu, centered 0); ONLY FDR
# q<0.05 cells are colored -- non-significant cells shown flat grey, and
# cells that could not be tested (insufficient n) shown as a distinct "NT"
# grey cell (never fabricated as a false zero or silently omitted).
#
# PERK/ATF4 row is the honesty-guardrail-relevant row: it shows a weak,
# NON-significant positive trend in discovery (all q>0.05) and an INVERTED
# (negative), FDR-significant relationship in most validation cell types --
# i.e. PERK/ATF4 does NOT reproduce with a consistent sign across cohorts, in
# contrast to ALR and ATF6, which are FDR-significant with the SAME (positive)
# sign in both cohorts. This is the data basis for the mandatory guardrail:
# cross-platform coupling is to ALR/ATF6, NOT PERK. Disclosed in the caption,
# not painted on the panel beyond the standard color key / "NT" cell label.
#
# Data source (real, pipeline FDR-corrected table, read directly -- NOT
# recomputed): results/revision2_bloc1s1_scrna/fdr_corrected/
#   all_pseudobulk_fdr_corrected.csv (225 rows; the correct SUPERSET source,
#   containing BOTH significant and non-significant correlations -- distinct
#   from fdr_survivors_q005.csv, which contains only the 116 significant rows
#   and would silently misrepresent non-significant cells as "not tested" if
#   used here instead).
#
# score column harmonization: the IRE1/XBP1 branch score is named
# "IRE1_XBP1_nc_mean" in the discovery cohort and "IRE1_XBP1_clean_mean" in
# the validation cohort (different upstream gene-set cleaning step per
# cohort, not a different biological quantity) -- both relabeled to a single
# harmonized "IRE1_XBP1" row.
#
# Missing cell (Microglia x discovery, all 4 programs): GSE131928 has only 3
# microglia cells passing the pipeline's own n_cells>=10 pseudobulk QC filter
# -- too few for correlation testing, so no row exists in the source table.
# Shown as "NT" (not tested), never fabricated as a zero.
#
# fdr_significant_q005 column: stored as the strings "True"/"False" (written
# by an upstream Python step), not R logical -- parsed via as.logical()
# (case-insensitive TRUE/FALSE match), not isTRUE() on the raw string (which
# would silently evaluate to FALSE for every cell).
# ============================================================================

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

RESD_SC <- "results/revision2_bloc1s1_scrna"

CELLTYPES <- c("TAM", "Malignant", "Microglia", "Astrocyte", "Oligodendrocyte",
               "Endothelial", "CD4 T", "CD8 T")
ROW_SCORES <- c("IRE1_XBP1", "PERK_mean", "ATF6_mean", "ALR_score")
ROW_LABELS <- c(IRE1_XBP1 = "IRE1/XBP1", PERK_mean = "PERK/ATF4",
                 ATF6_mean = "ATF6", ALR_score = "ALR")
DATASETS <- c("GSE131928_discovery", "GSE182109_validation")
DS_LABEL <- c(GSE131928_discovery = "Discovery", GSE182109_validation = "Validation")

build_supp_s1 <- function(cell_side = 4) {
  d <- read.csv(file.path(RESD_SC, "fdr_corrected/all_pseudobulk_fdr_corrected.csv"))
  d$cell_type <- gsub("_", " ", d$cell_type)
  d <- d[d$gene == "BLOC1S1", ]
  d$score_h <- d$score
  d$score_h[d$score %in% c("IRE1_XBP1_nc_mean", "IRE1_XBP1_clean_mean")] <- "IRE1_XBP1"
  d <- d[d$score_h %in% ROW_SCORES, ]

  col_ids <- expand.grid(cell_type = CELLTYPES, dataset = DATASETS, stringsAsFactors = FALSE)
  col_ids <- col_ids[order(match(col_ids$dataset, DATASETS), match(col_ids$cell_type, CELLTYPES)), ]
  col_ids$col_name <- paste(col_ids$dataset, col_ids$cell_type, sep = "||")

  mat      <- matrix(NA_real_, nrow = length(ROW_SCORES), ncol = nrow(col_ids),
                      dimnames = list(ROW_LABELS[ROW_SCORES], col_ids$col_name))
  sig_mat  <- matrix(FALSE, nrow = length(ROW_SCORES), ncol = nrow(col_ids), dimnames = dimnames(mat))
  test_mat <- matrix(FALSE, nrow = length(ROW_SCORES), ncol = nrow(col_ids), dimnames = dimnames(mat))

  for (i in seq_along(ROW_SCORES)) {
    sc <- ROW_SCORES[i]
    for (j in seq_len(nrow(col_ids))) {
      row <- d[d$score_h == sc & d$cell_type == col_ids$cell_type[j] & d$dataset == col_ids$dataset[j], ]
      if (nrow(row) == 1) {
        mat[i, j]      <- row$spearman_rho
        sig_mat[i, j]  <- isTRUE(as.logical(row$fdr_significant_q005))
        test_mat[i, j] <- TRUE
      }
    }
  }

  # display matrix: rho where FDR-significant; NA (grey) elsewhere (both
  # tested-but-ns and not-tested cells render NA -- "NT" cells are
  # additionally text-labeled below to distinguish them from tested-ns)
  disp_mat <- mat
  disp_mat[!sig_mat] <- NA_real_

  col_fun <- colorRamp2(c(-0.8, 0, 0.8), c(RDBU11[1], "white", RDBU11[11]))

  ds_ann <- HeatmapAnnotation(
    Cohort = DS_LABEL[col_ids$dataset],
    col = list(Cohort = c(Discovery = "#4D4D4D", Validation = "#B3B3B3")),
    # was GEOM$font_axis_tick_pt - 0.4 (a relative-hierarchy offset tuned
    # for the old 6pt base) -- at the new 8pt floor that offset would drop
    # this text to 7.6pt, below the mandatory >=8pt floor. Offset removed.
    annotation_name_gp = gpar(fontsize = GEOM$font_axis_tick_pt, fontfamily = FONT_FAMILY),
    simple_anno_size = unit(3.2, "mm"),
    annotation_legend_param = list(
      Cohort = list(title_gp = gpar(fontsize = GEOM$font_legend_pt + 1, fontface = "bold",
                                     fontfamily = FONT_FAMILY),
                    labels_gp = gpar(fontsize = GEOM$font_legend_pt, fontfamily = FONT_FAMILY))
    )
  )

  # cell_side (mm): single square-cell parameter (figure-aspect-integrity.md),
  # passed in via the function argument -- default 4mm (Fig4's compressed
  # row-4 slot); callers rendering this heatmap at its own larger final size
  # (e.g. Supplementary Figure S1) pass a bigger value here, never rescale
  # an already-fixed-size render.
  ht <- Heatmap(
    disp_mat, name = "rho_q005",
    col = col_fun, na_col = "grey88",
    cluster_rows = FALSE, cluster_columns = FALSE,
    top_annotation = ds_ann,
    # row/column-name offsets below were relative-hierarchy nudges (+0.2 /
    # -0.6) tuned around the old 6pt base; at the new 8pt floor a negative
    # offset would drop column_names_gp to 7.4pt (below floor), so the
    # offsets are removed/kept non-negative -- all three text tiers here are
    # now explicitly >=8pt.
    row_names_gp = gpar(fontsize = GEOM$font_axis_tick_pt + 1, fontfamily = FONT_FAMILY),
    column_labels = col_ids$cell_type,
    column_names_gp = gpar(fontsize = GEOM$font_axis_tick_pt, fontfamily = FONT_FAMILY),
    column_names_rot = 90,
    column_split = factor(DS_LABEL[col_ids$dataset], levels = c("Discovery", "Validation")),
    column_title_gp = gpar(fontsize = GEOM$font_axis_tick_pt + 1, fontface = "bold",
                            fontfamily = FONT_FAMILY),
    width  = unit(cell_side * nrow(col_ids), "mm"),
    height = unit(cell_side * length(ROW_SCORES), "mm"),
    rect_gp = gpar(col = "white", lwd = 0.4),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (!test_mat[i, j]) {
        # was fontsize=4.4 (well below the 8pt floor) -- bumped to 8pt;
        # "NT" (2 characters) fits comfortably inside a cell_side>=7mm cell.
        grid.text("NT", x, y, gp = gpar(fontsize = 8, col = "grey40", fontfamily = FONT_FAMILY))
      }
    },
    heatmap_legend_param = list(
      title = "Spearman rho\n(q<0.05 only)",
      title_gp = gpar(fontsize = GEOM$font_legend_pt + 1, fontface = "bold", fontfamily = FONT_FAMILY),
      labels_gp = gpar(fontsize = GEOM$font_legend_pt, fontfamily = FONT_FAMILY),
      legend_height = unit(12, "mm")
    )
  )

  ht
}

# ComplexHeatmap draws via its own grid calls; wrap in a function that draws
# directly into the currently-pushed viewport (draw(..., newpage = FALSE)),
# mirroring the pattern already validated for the panel-4A pathway legend.
draw_supp_s1 <- function(cell_side = 4, tag = NULL) {
  ht <- build_supp_s1(cell_side = cell_side)
  ComplexHeatmap::draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right",
                        merge_legend = TRUE, padding = unit(c(1, 2, 1, 2), "mm"), newpage = FALSE)
  if (!is.null(tag)) {
    grid::grid.text(tag, x = unit(1, "mm"), y = unit(1, "npc") - unit(1, "mm"),
                     just = c("left", "top"),
                     gp = gpar(fontface = "bold", fontsize = GEOM$font_panel_label_pt, fontfamily = FONT_FAMILY))
  }
}

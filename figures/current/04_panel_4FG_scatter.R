# ============================================================================
# Panels 4F (discovery: TAM + Malignant) and 4G (validation: TAM + CD8 T) --
# BLOC1S1 pseudobulk expression vs ALR (autophagy-lysosome reformation)
# module score, per cell type, with cross-platform Spearman rho/FDR-q
# annotations read directly from the pipeline's FDR-corrected table.
#
# Blueprint literal spec vs data-driven adjustment (disclosed here + caption):
#  1. Blueprint says "points colored by UPR group" -- but the correct
#     per-sample source tables (discovery_pseudobulk_data.csv /
#     validation_pseudobulk_data.csv, confirmed to match the pipeline's own
#     n_cells>=10 QC filter) carry NO per-sample tumor-level UPR-group
#     column; that classification exists only in a separate per-patient table
#     used for Fig2E and cannot be attached here without an unverified join.
#     Cell type is shown via facet + color instead (reusing the Fig1G house
#     style: facet_wrap + geom_smooth(lm) + free scales + per-facet rho/q).
#  2. Blueprint says "matching axis limits" between 4F and 4G for cross-
#     comparability -- but discovery BLOC1S1_mean spans ~0-5.5 (log-normalized
#     RNA-assay pseudobulk) while validation BLOC1S1_mean spans ~0.05-1.3
#     (different assay/normalization; confirmed by direct inspection).
#     Forcing a shared numeric axis would compress the validation cohort into
#     an unreadable sliver and visually misrepresent its (very strong)
#     correlations as weak. Each panel auto-scales to its own cohort's native
#     range; cross-cohort comparability is carried by the reported Spearman
#     rho / FDR q values, not by shared pixel-to-value mapping.
#
# Data source (real, pipeline pseudobulk + FDR-corrected tables; nothing
# recomputed):
#  - results/revision2_bloc1s1_scrna/discovery_pseudobulk_data.csv
#    (n_cells>=10 filter; TAM n=30, Malignant n=38 patients)
#  - results/revision2_bloc1s1_scrna/validation_pseudobulk_data.csv
#    (n_cells>=10 filter; TAM n=40, CD8_T n=40 samples)
#  - results/revision2_bloc1s1_scrna/fdr_corrected/fdr_survivors_q005.csv
#    (rho / q annotation values, gene=BLOC1S1, score=ALR_score rows only)
#
# Verified annotation values (score = ALR_score only):
#  discovery TAM: rho=0.78, q=7.7e-5, n=30
#  discovery Malignant: rho=0.68, q=1.0e-4, n=38
#  validation TAM: rho=0.90, q<1e-4 (source CSV stores literal 0 -- underflow,
#    displayed as "q<1e-4" rather than a fabricated exact zero), n=40
#  validation CD8 T: rho=0.93, q<1e-4 (same underflow note), n=40
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

RESD_SC <- "results/revision2_bloc1s1_scrna"

# cell-type palette: distinct from paper-wide COL key (subtype/IDH), fixed so
# TAM keeps the same color across both 4F and 4G (TAM appears in both panels)
PAL_CELLTYPE <- c(
  "TAM"       = "#332288",  # indigo
  "Malignant" = "#DDCC77",  # sand
  "CD8 T"     = "#882255"   # wine
)

fdr_alr <- read_csv(file.path(RESD_SC, "fdr_corrected/fdr_survivors_q005.csv"),
                     show_col_types = FALSE) %>%
  filter(gene == "BLOC1S1", score == "ALR_score")

qfmt <- function(q) ifelse(q < 1e-4, "q<1e-4", sprintf("q=%.4f", q))

make_stat_label <- function(cell_type, dataset, n) {
  row <- fdr_alr %>% filter(cell_type == !!cell_type, dataset == !!dataset)
  # Split across 2 lines (this session, font-overhaul QC finding): the
  # single-line "rho=X, q=Y, n=Z" string (up to 24 chars, e.g. "rho=0.68,
  # q=0.0001, n=38") was clipped by the panel border at the 8pt floor --
  # confirmed on the actual rendered PDF via pixel-crop zoom ("n=" trailing
  # digits cut off in all 4 facets of 4F/4G). Root cause: each facet's
  # plot-area width (scales="free", ~35-40mm after the axis-label column
  # and margins) is narrower than a 24-char 8pt string (~35-38mm), and this
  # geom_text is NOT set to bleed past the panel border (unlike the 4C/D/E
  # forest annotations), so ggplot2's default clip="on" silently truncates
  # it at the border. Splitting rho/q onto line 1 and n onto line 2 nearly
  # halves the widest single-line footprint (19 chars max, ~28-30mm),
  # comfortably inside the available plot width -- a text-wrap fix, not a
  # font-size or data change.
  sprintf("rho=%.2f, %s\nn=%d", row$spearman_rho, qfmt(row$fdr_q_value), n)
}

scatter_panel <- function(d, x, y, color_var, stat_tab, xlab, ylab, panel_letter) {
  ggplot(d, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(aes(color = .data[[color_var]]), size = 0.8, alpha = 0.7, stroke = 0) +
    geom_smooth(aes(color = .data[[color_var]]), method = "lm", se = TRUE, linewidth = 0.5,
                fill = "grey70", alpha = 0.3) +
    geom_text(data = stat_tab, aes(x = x, y = y, label = label), inherit.aes = FALSE,
              hjust = 0, vjust = 1, lineheight = 0.9, size = pt2mm(8), family = FONT_FAMILY) +
    facet_wrap(vars(.data[[color_var]]), nrow = 1, scales = "free") +
    scale_color_manual(values = PAL_CELLTYPE, guide = "none") +
    labs(x = xlab, y = ylab) +
    theme_frontiers(base_size = GEOM$font_axis_title_pt) +
    theme(plot.margin = margin(6, 4, 3, 3, unit = "mm")) +
    panel_label(panel_letter)
}

# ---- 4F: discovery, TAM + Malignant -----------------------------------------
build_panel_4F <- function() {
  d <- read_csv(file.path(RESD_SC, "discovery_pseudobulk_data.csv"), show_col_types = FALSE) %>%
    filter(celltype %in% c("TAM", "Malignant"), n_cells >= 10) %>%
    mutate(celltype = factor(celltype, levels = c("TAM", "Malignant")))

  n_tab <- table(d$celltype)
  stat_tab <- tibble(
    celltype = factor(names(n_tab), levels = c("TAM", "Malignant")),
    label = c(
      make_stat_label("TAM", "GSE131928_discovery", n_tab[["TAM"]]),
      make_stat_label("Malignant", "GSE131928_discovery", n_tab[["Malignant"]])
    )
  )
  rng <- d %>% group_by(celltype) %>%
    # inset widened 3%->5%: the rho/q/n stat label grew from ~5.3pt to 8pt
    # (bigger footprint) and needs more clearance from the plot corner to
    # avoid crowding data points / the regression ribbon near the inset.
    summarise(x = min(BLOC1S1_mean) + diff(range(BLOC1S1_mean)) * 0.05,
              y = max(ALR_score_mean) - diff(range(ALR_score_mean)) * 0.05, .groups = "drop")
  stat_tab <- left_join(stat_tab, rng, by = "celltype")

  scatter_panel(d, "BLOC1S1_mean", "ALR_score_mean", "celltype", stat_tab,
                "BLOC1S1 (pseudobulk mean expression)", "ALR module score\n(discovery)", "f")
}

# ---- 4G: validation, TAM + CD8 T --------------------------------------------
build_panel_4G <- function() {
  d <- read_csv(file.path(RESD_SC, "validation_pseudobulk_data.csv"), show_col_types = FALSE) %>%
    filter(cell_type %in% c("TAM", "CD8_T"), n_cells >= 10) %>%
    mutate(cell_type = gsub("_", " ", cell_type),
           cell_type = factor(cell_type, levels = c("TAM", "CD8 T")))

  n_tab <- table(d$cell_type)
  stat_tab <- tibble(
    cell_type = factor(names(n_tab), levels = c("TAM", "CD8 T")),
    label = c(
      make_stat_label("TAM", "GSE182109_validation", n_tab[["TAM"]]),
      make_stat_label("CD8_T", "GSE182109_validation", n_tab[["CD8 T"]])
    )
  )
  rng <- d %>% group_by(cell_type) %>%
    # inset widened 3%->5%: the rho/q/n stat label grew from ~5.3pt to 8pt
    # (bigger footprint) and needs more clearance from the plot corner to
    # avoid crowding data points / the regression ribbon near the inset.
    summarise(x = min(BLOC1S1_mean) + diff(range(BLOC1S1_mean)) * 0.05,
              y = max(ALR_score_mean) - diff(range(ALR_score_mean)) * 0.05, .groups = "drop")
  stat_tab <- left_join(stat_tab, rng, by = "cell_type")

  scatter_panel(d, "BLOC1S1_mean", "ALR_score_mean", "cell_type", stat_tab,
                "BLOC1S1 (pseudobulk mean expression)", "ALR module score\n(validation)", "g")
}

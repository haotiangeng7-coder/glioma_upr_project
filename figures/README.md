# Figure generation

The manuscript has five main figures and one supplementary figure. The
scripts that render them live in `current/`. `legacy_eight_figure_layout/`
holds the generators for the earlier eight-figure layout, which no journal
version of this manuscript uses any more; they are kept for provenance.

Run every script from the repository root, e.g. `Rscript figures/current/07_assemble_fig4.R`.

## current/

| Script | Produces |
|---|---|
| `00_theme_setup.R` | Shared theme, palette and geometry. Sourced by the others; not run on its own. |
| `01_panel_4A_circos.R` … `04_panel_4FG_scatter.R`, `06_panel_4H_schematic.R` | The individual panels of Figure 4, lettered 4A through 4H. |
| `05_supp_s1_heatmap.R` | The BLOC1S1-program correlation heatmap. Built as a reusable panel, sourced by `08_supp_fig_s1.R`; not part of the Figure 4 composite. |
| `07_assemble_fig4.R` | Sources panels 01–04 and 06 and assembles `figures/Fig4_BLOC1S1_cellchat.pdf`. |
| `08_supp_fig_s1.R` | Sources `05_supp_s1_heatmap.R` and writes `figures/FigS1_BLOC1S1_program_correlation.pdf`, Supplementary Figure S1. |
| `fig5_render_all.R` | `figures/Fig5_UIRS_validation.pdf`, all panels. Panel 5C reads the 10,000 real permuted concordance indices from `results/revision2_robustness/permutation_10k_distribution.csv`. |

Each assembly script writes a PDF and a PNG companion of the same name.

`00_theme_setup.R` registers Arial from the directory named by the
`GLIOMA_FONT_DIR` environment variable, defaulting to `~/.fonts`. If the four
Arial faces are not found it falls back to the generic sans family. Panel
geometry is identical either way; only the glyphs differ.

## Figures 1, 2 and 3 have no script in this repository

Figures 1, 2 and 3 were composed interactively and the rendering code was not
retained. Their underlying numbers are fully reproducible — every panel's data
source is a result table produced by the analysis scripts in this repository,
and the panel-by-panel mapping from figure panel to source table is recorded in
the figure composition blueprint distributed with the manuscript — but the
composition step itself is not scripted here. Re-running this repository end to
end regenerates every number and every table behind Figures 1–3, and regenerates
Figures 4, 5 and S1 as PDFs, but it does not regenerate the Figure 1–3 PDFs
themselves.

`fig5_render_all.R` draws the Kaplan-Meier and time-dependent ROC panels
from three curve tables in `results/fig5_source_data/`, distributed with the
results because the step that extracted them was run ad hoc rather than as
part of `run_all.R`. That directory's own README records what each table
holds and which pipeline object it came from.

## legacy_eight_figure_layout/

The eight-figure layout of the earlier submissions. `fig4_composite_v3.R`
carries a banner describing two traps in it: panels D–F load the 16-gene
random-survival-forest benchmark rather than the published 15-gene UIRS, and
panel C reads the superseded 1,000-iteration permutation run. Its former
fallback of drawing a Gaussian in place of the permuted null is now a hard
stop. See `results/PROVENANCE_NOTES.md` in the analysis outputs for the full
account.

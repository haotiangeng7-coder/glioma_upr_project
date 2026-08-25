# Unfolded Protein Response Activation Defines an IDH-Independent Immune-Exclusion Program in Glioma, Anchored by the Inflammatory Caspase CASP4

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22090049.svg)](https://doi.org/10.5281/zenodo.22090049)

This repository is archived on Zenodo. The badge above resolves to the latest
archived version; release v1.0.0, the version accompanying the submitted
manuscript, is permanently citable as
[10.5281/zenodo.22090050](https://doi.org/10.5281/zenodo.22090050).

This repository contains the complete analysis code for the manuscript
"Unfolded Protein Response Activation Defines an IDH-Independent
Immune-Exclusion Program in Glioma, Anchored by the Inflammatory Caspase
CASP4." The analysis integrates a single-cell reference landscape of UPR
activity across the glioma tumor microenvironment; bulk transcriptomic
consensus clustering into UPR-driven molecular subtypes; immune
characterization defining an IDH-independent immune-exclusion gene
program; an IDH-stratified meta-analysis anchoring the program to the
inflammatory caspase CASP4; and a 15-gene UPR-immune risk score (UIRS)
built with a two-stage LASSO / 110-combination benchmark and validated
across five external cohorts.

> **Note on scope.** This repository is the full analysis pipeline
> developed over the life of the project and is a *superset* of the
> analyses reported in the current manuscript. Several exploratory
> modules present in the code — immunotherapy-response prediction, drug
> sensitivity, Connectivity-Map analysis, and the clinical nomogram — are
> **not** part of the current manuscript and are retained here only for
> provenance. The manuscript's conclusions rest on the single-cell,
> subtyping, immune-characterization, CASP4 meta-analysis, and
> UIRS-validation analyses.

## Repository structure

```
.
├── 00_setup/                  Environment config, random seeds, package list
├── 01_data_download/          TCGA, CGGA, GEO, and scRNA-seq data download
├── 02_gene_sets/              UPR gene set definitions (three arms + broad)
├── 03_single_cell/            Part 1: scRNA-seq preprocessing, annotation,
│                              UPR scoring, differential analysis, CellChat,
│                              per-cell UPR score export
├── 04_bulk_subtyping/         Part 2: UPR landscape, consensus clustering,
│                              clinical/immune/genomic/pathway characterization
├── 05_ml_model/               Part 3: feature selection, 110-combination
│                              benchmark, risk score, independent prognosis,
│                              nomogram, permutation tests, concordance CIs
├── 06_clinical_translation/   Part 4: immunotherapy prediction, drug
│                              sensitivity, CMap analysis, hub gene analysis
│                              (exploratory; not reported in the manuscript)
├── 07_revision_analyses/      First-round revision analyses: GSE182109 scRNA
│                              validation, published signature comparison,
│                              nomogram calibration, pseudobulk DESeq2, IDHwt
│                              improvement, GSE16011 validation, permutation
│                              tests, TIDE prediction
├── 08_revision2_analyses/     Second-round revision analyses:
│   ├── idh_immune/            IDH-stratified immune re-analysis, purity
│   │                          adjustment, deconvolution agreement check
│   ├── idh_independence/      Schemper-Henderson R², centroid subtype
│   │                          replication, ATF4 dropout, PH-robust metrics
│   ├── bloc1s1_genomic/       Cross-cohort Cox meta-analysis, IDH-stratified
│   │                          meta-analysis and forest plots, GSE43378
│   │                          leave-one-out sensitivity, interaction PI
│   ├── bloc1s1_scrna/         BLOC1S1/CASP4 single-cell analysis and FDR
│   ├── robustness/            UIRS robustness and calibration re-runs
│   ├── tide/                  IPS/TIDE stratified comparison
│   ├── tcga_aliquot_duplicate_sensitivity.R
│   ├── table1_cohort_baseline.R
│   └── table2_effect_sizes.R
├── figures/
│   ├── current/               Figure 4, Figure 5 and Supplementary Figure S1
│   │                          of the current manuscript
│   ├── legacy_eight_figure_layout/  Generators for the earlier eight-figure
│   │                          layout, retained for provenance only
│   └── README.md              Which script produces which figure, and the
│                              Figure 1-3 gap described below
├── run_all.R                  Core pipeline script (stages 00-06)
├── requirements.md            Package versions and dependencies
├── LICENSE                    MIT License
└── .gitignore
```

## What this repository does and does not regenerate

Every number, statistic and result table behind the manuscript is produced
by the scripts here. Figures 4 and 5 and Supplementary Figure S1 are
regenerated as PDFs by `figures/current/`.

Figures 1, 2 and 3 were composed interactively and their rendering code was
not retained, so this repository does not contain a script that redraws
them. The data behind them is fully reproducible — each panel is backed by a
result table produced by the analysis scripts here, and the panel-to-table
mapping is recorded in the figure composition blueprint distributed with the
manuscript. Only the composition step is unscripted.

## Data availability

All datasets analyzed are publicly available. Bulk transcriptomic data:
TCGA-GBM/LGG via the GDC portal (https://portal.gdc.cancer.gov/), CGGA
(http://www.cgga.org.cn/), and GEO accessions GSE16011 and GSE43378.
Single-cell/single-nucleus RNA-seq: GEO GSE131928 and GSE182109. Raw
data are not included in this repository; download via 01_data_download/
before running.

## Requirements

See [requirements.md](requirements.md) for the full list of R and Python
package dependencies with tested versions.

## How to run

1. Download the public datasets using scripts in `01_data_download/`.
2. From the repository root, run the core pipeline:
   ```
   Rscript run_all.R
   ```
   The global seed is set to 42 in `00_setup/config.R` to ensure
   reproducibility.
3. The revision analyses in `07_revision_analyses/` and
   `08_revision2_analyses/`, and the figure scripts in `figures/current/`,
   are standalone entry points. Each was developed and executed as its own
   `Rscript` invocation and each loads the inputs it needs, so `run_all.R`
   lists them rather than sourcing them into a single session. Run them
   individually from the repository root, e.g.
   ```
   Rscript 08_revision2_analyses/bloc1s1_genomic/idh_stratified/01_idh_stratified_cox_meta.R
   Rscript figures/current/fig5_render_all.R
   ```

All paths in this repository are relative to the repository root, which
`00_setup/config.R` resolves with `getwd()`. `figures/current/00_theme_setup.R`
looks for the Arial faces in the directory named by the `GLIOMA_FONT_DIR`
environment variable, defaulting to `~/.fonts`, and falls back to the generic
sans family if they are absent.

## License

MIT. See [LICENSE](LICENSE).

## Citation

Geng H. Unfolded Protein Response Activation Defines an IDH-Independent Immune-Exclusion Program in Glioma, Anchored by the Inflammatory Caspase CASP4. Manuscript in preparation, 2026.

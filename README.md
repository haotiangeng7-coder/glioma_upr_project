# Unfolded Protein Response Activation Defines an IDH-Independent Immune-Exclusion Program in Glioma, Anchored by the Inflammatory Caspase CASP4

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
│                              UPR scoring, differential analysis, CellChat
├── 04_bulk_subtyping/         Part 2: UPR landscape, consensus clustering,
│                              clinical/immune/genomic/pathway characterization
├── 05_ml_model/               Part 3: feature selection, 110-combination
│                              benchmark, risk score, independent prognosis,
│                              nomogram, permutation tests
├── 06_clinical_translation/   Part 4: immunotherapy prediction, drug
│                              sensitivity, CMap analysis, hub gene analysis
│                              (exploratory; not reported in the manuscript)
├── 07_revision_analyses/      Revision analyses: GSE182109 scRNA validation,
│                              published signature comparison, nomogram
│                              calibration, pseudobulk DESeq2, IDHwt
│                              improvement, GSE16011 validation, permutation
│                              tests, TIDE prediction
├── figures/                   Figure generation and composite assembly
├── run_all.R                  Master pipeline script
├── requirements.md            Package versions and dependencies
├── LICENSE                    MIT License
├── .gitignore
└── PATH_NORMALIZATION_LOG.md  Record of path de-hardcoding edits
```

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
2. From the repository root, run:
   ```
   Rscript run_all.R
   ```
   The global seed is set to 42 in `00_setup/config.R` to ensure
   reproducibility.

## License

MIT. See [LICENSE](LICENSE).

## Citation

Geng H. Unfolded Protein Response Activation Defines an IDH-Independent Immune-Exclusion Program in Glioma, Anchored by the Inflammatory Caspase CASP4. Manuscript in preparation, 2026.

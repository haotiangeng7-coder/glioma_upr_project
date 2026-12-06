# Code and derived results for "Beyond IDH Stratification: Unfolded Protein Response Activity Couples to the TGF-β Axis in IDH-Wildtype Glioblastoma Independently of Hypoxia"

Haotian Geng (Department of Neurosurgery, Zhengzhou University, Zhengzhou, China; ORCID 0009-0003-0106-4022) and
Zesong Jiang (School of Clinical Medicine, Jining Medical University, Jining, China; ORCID 0009-0007-3040-2907)

Version 2.0.0 (December 2026). This version accompanies the manuscript submitted to *Current Oncology* and supersedes
v1.0.0 (https://doi.org/10.5281/zenodo.22090050), which archived the first-pass analysis under an earlier title.
All versions: https://doi.org/10.5281/zenodo.22090049

## What the study does

Transcriptomic links between the unfolded protein response (UPR) and immune evasion in glioma usually rest on comparisons
of UPR-defined subtypes, which IDH status, grade, hypoxia and the cellular source of UPR transcripts can confound. The study
removes these confounders in successive layers using bulk transcriptomes from five cohorts (2,022 patients), 223,802 single
cells, 122 laser-microdissected anatomic niches (Ivy GAP), 96 tumor proteomes (CPTAC) and 17 Visium spatial transcriptomic
sections. The subtype-level immune-exclusion contrast does not survive; within IDH-wildtype grade 4 tumors, continuous UPR
activity is coupled to TGFB1–3 across cohorts, anatomic niches and the proteome.

## Contents

```
code/
  analysis/             Analyses reported in the manuscript (run in this order):
    00_*                  TCGA expression download and preparation
    01_tcga_exclusion_confounding.R, 01b_idhwt_gbm_continuous.R, 01c_absolute_sensitivity.R
                          subtype contrast, adjustment ladder, continuous UPR in IDH-wildtype grade 4, ABSOLUTE purity
    02a_load_cohorts.R, 02b_meta78_systematic.R
                          prognostic meta-analysis of the 78 UPR genes (5 cohorts)
    03_cell_of_origin.R   single-cell cell-of-origin attribution (GSE131928)
    04_ivygap_anatomic.R  Ivy GAP anatomic niches (linear mixed models)
    05_cptac_protein.R    CPTAC protein-level analysis
    06_gse121810_pd1.R    neoadjuvant PD-1 cohort
    07_cgga_replication.R three-cohort replication (TCGA, CGGA batches 1 and 2) and random-effects pooling
    08_checkpoint_layers.R checkpoint genes across deconfounding layers
    09_figures.R, 09b_figS2_server.R   main and supplementary figures
    10_supp_tables.R      Supplementary Tables S1–S33
    11_published_signatures.R  sensitivity analysis with published APM and IFN-gamma signatures
    helpers.R             shared gene sets and scoring functions (ssGSEA via GSVA; seed 42)
  server_tasks/         High-memory analyses run on a server:
    T0 package installation; T1 GSE182109 object build; T2 cell-of-origin replication in GSE182109;
    T3 BayesPrism deconvolution; T4 Visium spatial analysis; T5 GSE121810 survival
  first_pass_pipeline/  The original (first-pass) pipeline, kept for provenance. It defines the 78-gene UPR set
                        (02_gene_sets), the single-cell processing (03_single_cell) and the UPR consensus subtypes
                        (04_bulk_subtyping) re-examined in the manuscript. Modules 05–06 (risk score, nomogram,
                        drug sensitivity, CMap) are not part of the manuscript. Code comments in this folder are
                        partly in Chinese.
results/                Output tables of every analysis (CSV), sessionInfo.txt per module, and small R objects.
                        Folder names match the script numbers (T2–T4 = server tasks).
intermediate/           Small derived inputs needed by code/analysis: UPR gene sets, UPR subtype assignments,
                        checkpoint classification, and GSE131928 per-cell annotation.
supplementary/          Supplementary_Tables.xlsx (Tables S1–S33, one sheet per table, with a contents sheet).
MD5SUMS.txt             Checksums of all files.
```

## Data sources (not redistributed here)

All primary data are public and must be obtained from the original repositories:

| Data | Source |
|---|---|
| TCGA lower-grade glioma and glioblastoma RNA-seq, clinical, ABSOLUTE purity | Genomic Data Commons, https://portal.gdc.cancer.gov/ |
| CGGA mRNA-seq batches 1 (325) and 2 (693) | http://www.cgga.org.cn/ |
| GSE16011, GSE43378, GSE121810, GSE131928, GSE182109 | NCBI GEO, https://www.ncbi.nlm.nih.gov/geo/ |
| Ivy Glioblastoma Atlas Project | https://glioblastoma.alleninstitute.org/ |
| CPTAC glioblastoma proteome | LinkedOmics, https://www.linkedomics.org/ |
| Visium glioblastoma sections (Ravi et al., Cancer Cell 2022) | Dryad, https://doi.org/10.5061/dryad.h70rxwdmj |

Processed expression matrices (`data/processed/*.RData`, `*.rds`) and BayesPrism malignant-cell expression matrices are
not included because of their size and because they are re-derivable from the public sources with the scripts here.

## Reproducing the analyses

1. Install R (analyses used R 4.5.2) and the packages in `code/server_tasks/T0_install_packages.R`
   (key packages: GSVA 2.4.4, metafor, lme4, lmerTest, MCPcounter, estimate, survival, ppcor, BayesPrism, Seurat 5).
   Exact package versions are listed in each `results/*/sessionInfo.txt`.
2. Set the working directory to a project root that contains `code/`, `data/` and `results/`, and export
   `R3_ROOT=<project root>`; scripts read inputs relative to that root.
3. Download the public data (`code/first_pass_pipeline/01_data_download/`, `code/analysis/00_*`), then run
   `code/first_pass_pipeline` modules 00–04 to build the processed objects and UPR subtypes (or copy the files in
   `intermediate/` into the same relative paths).
4. Run `code/analysis/01`–`11` in numeric order; server tasks T1–T4 need 32–128 GB of memory.

The random seed is fixed at 42 throughout.

## License

Code: MIT License (see LICENSE). Derived result tables and supplementary tables: Creative Commons Attribution 4.0
International (CC BY 4.0). Users of the primary data must also follow the terms of the original repositories.

## Citation

Please cite the article (details will be added on publication) and this archive: https://doi.org/10.5281/zenodo.22090049

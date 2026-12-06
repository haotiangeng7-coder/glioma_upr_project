#!/usr/bin/env bash
# T1: download GSE182109 (2.5 GB tar) and rebuild the annotated Seurat object with the original
# validation pipeline (07_revision_analyses/gse182109_validation.R). Needs ~64 GB RAM, 8 cores.
# Output used downstream: results/GSE182109_validation/gse182109_seu.rds (meta column `cell_type`)
set -euo pipefail
ROOT="${R3_ROOT:-$(pwd)}"; cd "$ROOT"
RAW=data/raw/GEO/GSE182109/raw_counts; mkdir -p "$RAW"
if [ ! -f "$RAW/.done" ]; then
  curl -L -o "$RAW/GSE182109_RAW.tar" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182109/suppl/GSE182109_RAW.tar"
  tar -xf "$RAW/GSE182109_RAW.tar" -C "$RAW" && rm "$RAW/GSE182109_RAW.tar" && touch "$RAW/.done"
fi
Rscript 07_revision_analyses/gse182109_validation.R 2>&1 | tee logs/T1_gse182109.log

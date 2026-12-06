###############################################################################
# 01_cox_meta_analysis.R
# Multi-cohort RNA prognosis meta-analysis for BLOC1S1, CASP4, SLC7A5
# Cohorts: TCGA, CGGA-b1, CGGA-b2, GSE16011, GSE43378
# Method: Univariate Cox (continuous expression) per cohort, random-effects meta
###############################################################################

set.seed(42)

library(survival)
library(metafor)
library(dplyr)
library(GEOquery)
library(org.Hs.eg.db)

OUT_DIR <- "r3_results/02_meta78"
DATA_DIR <- "data/processed"

target_genes <- c("BLOC1S1", "CASP4", "SLC7A5")

# ============================================================================
# 1. Data preparation
# ============================================================================

# --- TCGA ---
message("Loading TCGA...")
load(file.path(DATA_DIR, "tcga_glioma_expression.RData"))
# R3: restrict to the 845 aliquots of the original analysis (GDC now also serves normals/recurrences)
.asg <- read.csv("delivery_results/Part2_BulkSubtyping/clustering/upr_subtype_assignments.csv")
expr_tpm_symbol <- expr_tpm_symbol[, colnames(expr_tpm_symbol) %in% .asg$barcode]
clinical_valid <- clinical_valid[!duplicated(clinical_valid$patient), ]
tcga_expr <- expr_tpm_symbol  # NOTE: raw TPM despite the original comment (log2 applied in 02b)
tcga_clin <- clinical_valid

# Match expression samples to clinical by patient ID (first 12 chars of barcode)
expr_patients <- substr(colnames(tcga_expr), 1, 12)
# Find primary tumor samples (only -01A) and keep one per patient
tcga_clin$patient_id <- tcga_clin$patient
# For each patient, keep the primary tumor expression sample
keep_idx <- which(expr_patients %in% tcga_clin$patient_id)
tcga_expr <- tcga_expr[, keep_idx, drop = FALSE]
expr_patients <- expr_patients[keep_idx]

# Handle multiple aliquots per patient (take mean)
pat_uniq <- unique(expr_patients)
tcga_expr_dedup <- matrix(NA, nrow = nrow(tcga_expr), ncol = length(pat_uniq))
rownames(tcga_expr_dedup) <- rownames(tcga_expr)
colnames(tcga_expr_dedup) <- pat_uniq
for (p in pat_uniq) {
  cols <- which(expr_patients == p)
  if (length(cols) == 1) {
    tcga_expr_dedup[, p] <- tcga_expr[, cols]
  } else {
    tcga_expr_dedup[, p] <- rowMeans(tcga_expr[, cols, drop = FALSE], na.rm = TRUE)
  }
}

# Build TCGA survival data
tcga_dat <- data.frame(
  sample = pat_uniq,
  OS_time = tcga_clin$OS.time[match(pat_uniq, tcga_clin$patient_id)],
  OS_event = tcga_clin$OS[match(pat_uniq, tcga_clin$patient_id)],
  stringsAsFactors = FALSE
)
tcga_dat <- tcga_dat[!is.na(tcga_dat$OS_time) & !is.na(tcga_dat$OS_event), ]
tcga_dat <- tcga_dat[tcga_dat$OS_time > 0, ]
message(sprintf("  TCGA: %d samples, %d events", nrow(tcga_dat), sum(tcga_dat$OS_event)))

# --- CGGA batch1 ---
message("Loading CGGA...")
load(file.path(DATA_DIR, "cgga_data.RData"))
# NOTE: CGGA expression is raw RSEM counts. log2(x+1) transform for
# cross-platform comparability with TCGA (log2 TPM) and GEO (log2 microarray).
# b1
cgga_b1_expr <- log2(cgga_b1$expr + 1)
cgga_b1_clin <- cgga_b1$clinical
overlap_b1 <- intersect(colnames(cgga_b1_expr), cgga_b1_clin$Sample_ID)
cgga_b1_expr <- cgga_b1_expr[, overlap_b1, drop = FALSE]
cgga_b1_clin <- cgga_b1_clin[match(overlap_b1, cgga_b1_clin$Sample_ID), ]
cgga_b1_dat <- data.frame(
  sample = overlap_b1,
  OS_time = as.numeric(cgga_b1_clin$OS.time),
  OS_event = as.numeric(cgga_b1_clin$OS_status),
  stringsAsFactors = FALSE
)
cgga_b1_dat <- cgga_b1_dat[!is.na(cgga_b1_dat$OS_time) & !is.na(cgga_b1_dat$OS_event), ]
cgga_b1_dat <- cgga_b1_dat[cgga_b1_dat$OS_time > 0, ]
message(sprintf("  CGGA-b1: %d samples, %d events", nrow(cgga_b1_dat), sum(cgga_b1_dat$OS_event)))

# --- CGGA batch2 ---
cgga_b2_expr <- log2(cgga_b2$expr + 1)
cgga_b2_clin <- cgga_b2$clinical
overlap_b2 <- intersect(colnames(cgga_b2_expr), cgga_b2_clin$Sample_ID)
cgga_b2_expr <- cgga_b2_expr[, overlap_b2, drop = FALSE]
cgga_b2_clin <- cgga_b2_clin[match(overlap_b2, cgga_b2_clin$Sample_ID), ]
cgga_b2_dat <- data.frame(
  sample = overlap_b2,
  OS_time = as.numeric(cgga_b2_clin$OS.time),
  OS_event = as.numeric(cgga_b2_clin$OS_status),
  stringsAsFactors = FALSE
)
cgga_b2_dat <- cgga_b2_dat[!is.na(cgga_b2_dat$OS_time) & !is.na(cgga_b2_dat$OS_event), ]
cgga_b2_dat <- cgga_b2_dat[cgga_b2_dat$OS_time > 0, ]
message(sprintf("  CGGA-b2: %d samples, %d events", nrow(cgga_b2_dat), sum(cgga_b2_dat$OS_event)))

# --- GSE43378 ---
message("Loading GSE43378...")
load(file.path(DATA_DIR, "gse43378_data.RData"))
gse43378_expr <- expr_43378_gene
gse43378_clin <- clin_43378
gse43378_dat <- data.frame(
  sample = colnames(gse43378_expr),
  OS_time = as.numeric(gse43378_clin[colnames(gse43378_expr), "survival time (days):ch1"]),
  OS_event = ifelse(gse43378_clin[colnames(gse43378_expr), "outcome:ch1"] == "DEAD", 1, 0),
  stringsAsFactors = FALSE
)
gse43378_dat <- gse43378_dat[!is.na(gse43378_dat$OS_time) & !is.na(gse43378_dat$OS_event), ]
gse43378_dat <- gse43378_dat[gse43378_dat$OS_time > 0, ]
message(sprintf("  GSE43378: %d samples, %d events", nrow(gse43378_dat), sum(gse43378_dat$OS_event)))

# --- GSE16011 ---
message("Loading GSE16011...")
load(file.path(DATA_DIR, "gse16011_data.RData"))
surv_16011 <- read.csv(file.path(DATA_DIR, "gse16011_survival_from_supp.csv"),
                        check.names = FALSE, stringsAsFactors = FALSE)

# Map probes to genes via GPL8542 → ORF → SYMBOL
message("  Mapping GSE16011 probes to gene symbols via GPL8542...")
gpl <- getGEO("GPL8542", destdir = "data/raw/GEO")
gpl_tbl <- Table(gpl)

# GPL8542: ID ("1_at") → ORF (Entrez Gene ID) → SYMBOL
gpl_tbl$probe_no_suffix <- gsub("_at$", "", gpl_tbl$ID)
expr_probes <- rownames(expr_16011_gene)
matched <- match(expr_probes, gpl_tbl$probe_no_suffix)
orf_map <- gpl_tbl$ORF[matched]
names(orf_map) <- expr_probes

orf_ids <- as.character(unique(na.omit(orf_map)))
entrez_keys <- keys(org.Hs.eg.db, keytype = "ENTREZID")
valid_orf <- intersect(orf_ids, entrez_keys)
symbol_map <- AnnotationDbi::select(org.Hs.eg.db, keys = valid_orf,
                                     columns = "SYMBOL", keytype = "ENTREZID")

probe_orf_df <- data.frame(probe = expr_probes, ORF = orf_map, stringsAsFactors = FALSE)
probe_orf_df <- probe_orf_df[!is.na(probe_orf_df$ORF) & probe_orf_df$ORF %in% valid_orf, ]
probe_orf_df$SYMBOL <- symbol_map$SYMBOL[match(probe_orf_df$ORF, symbol_map$ENTREZID)]
probe_orf_df <- probe_orf_df[!is.na(probe_orf_df$SYMBOL), ]

# Max-IQR probe per gene
expr_valid <- expr_16011_gene[probe_orf_df$probe, ]
iqr_vals <- apply(expr_valid, 1, IQR, na.rm = TRUE)
probe_orf_df$iqr <- iqr_vals
probe_df <- probe_orf_df %>%
  dplyr::group_by(SYMBOL) %>%
  dplyr::slice_max(iqr, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

gse16011_expr_symbol <- expr_valid[probe_df$probe, ]
rownames(gse16011_expr_symbol) <- probe_df$SYMBOL
message(sprintf("  GSE16011 gene-level: %d genes x %d samples",
                nrow(gse16011_expr_symbol), ncol(gse16011_expr_symbol)))

# Build survival data: filter to glioma only, match GSM IDs
surv_16011 <- surv_16011[surv_16011$kind == "glioma", ]
surv_16011 <- surv_16011[!is.na(surv_16011$OS_event) & !is.na(surv_16011$OS_days), ]
surv_16011 <- surv_16011[surv_16011$OS_days > 0, ]

gse16011_expr_symbol <- gse16011_expr_symbol[, surv_16011$gsm, drop = FALSE]
gse16011_dat <- data.frame(
  sample = surv_16011$gsm,
  OS_time = surv_16011$OS_days,
  OS_event = surv_16011$OS_event,
  stringsAsFactors = FALSE
)
rownames(gse16011_dat) <- gse16011_dat$sample
message(sprintf("  GSE16011: %d samples, %d events", nrow(gse16011_dat), sum(gse16011_dat$OS_event)))

# Verify target genes present
for (g in target_genes) {
  in_tcga <- g %in% rownames(tcga_expr_dedup)
  in_cgga_b1 <- g %in% rownames(cgga_b1_expr)
  in_cgga_b2 <- g %in% rownames(cgga_b2_expr)
  in_gse43378 <- g %in% rownames(gse43378_expr)
  in_gse16011 <- g %in% rownames(gse16011_expr_symbol)
  cat(sprintf("  %s: TCGA=%s CGGA-b1=%s CGGA-b2=%s GSE43378=%s GSE16011=%s\n",
              g, in_tcga, in_cgga_b1, in_cgga_b2, in_gse43378, in_gse16011))
}

# ============================================================================
# 2. Univariate Cox regression per cohort per gene
# ============================================================================

cohorts <- list(
  TCGA      = list(expr = tcga_expr_dedup,      clin = tcga_dat,      expr_samples = tcga_dat$sample),
  CGGA_b1   = list(expr = cgga_b1_expr,         clin = cgga_b1_dat,   expr_samples = colnames(cgga_b1_expr)),
  CGGA_b2   = list(expr = cgga_b2_expr,         clin = cgga_b2_dat,   expr_samples = colnames(cgga_b2_expr)),
  GSE43378  = list(expr = gse43378_expr,        clin = gse43378_dat,  expr_samples = gse43378_dat$sample),
  GSE16011  = list(expr = gse16011_expr_symbol, clin = gse16011_dat,  expr_samples = gse16011_dat$sample)
)

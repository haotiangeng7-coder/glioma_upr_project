###############################################################################
# 01_bloc1s1_casp4_analysis.R
# BLOC1S1 + CASP4 (SLC7A5 control) — cell-type expression & UPR/ALR correlation
# Revision 2, BLOC1S1 section
#
# Inputs:
#   Discovery:  data/processed/seu_upr_scored.rds
#   Validation: results/GSE182109_validation/gse182109_seu.rds
#   Gene sets:  02_gene_sets/upr_gene_sets.R
#
# Outputs:
#   results/revision2_bloc1s1_scrna/
###############################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(msigdbr)
})

PROJECT_DIR <- getwd()
OUT_DIR     <- file.path(PROJECT_DIR, "results", "revision2_bloc1s1_scrna")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SEED <- 42
set.seed(SEED)

###############################################################################
# 0. Load gene sets
###############################################################################
message("=== Loading gene sets ===")
source(file.path(PROJECT_DIR, "02_gene_sets", "upr_gene_sets.R"))
load(file.path(PROJECT_DIR, "data", "processed", "upr_gene_sets.RData"))

# Define genes of interest
goi <- c("BLOC1S1", "CASP4", "SLC7A5")

###############################################################################
# 1. Construct ALR (autophagy-lysosome) gene set from GO/KEGG consensus
###############################################################################
message("=== Constructing ALR gene set ===")

# GO:BP autophagy terms
msigdb_go <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
go_autophagy <- msigdb_go[grepl("AUTOPHAG|LYSOSOM|MACROAUTOPHAG", msigdb_go$gs_name), ]
go_autophagy_genes <- unique(go_autophagy$gene_symbol)

# KEGG lysosome + autophagy
msigdb_kegg <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
kegg_auto_lyso <- msigdb_kegg[grepl("LYSOSOME|AUTOPHAGY", msigdb_kegg$gs_name), ]
kegg_auto_lyso_genes <- unique(kegg_auto_lyso$gene_symbol)

# Reactome autophagy
msigdb_reactome <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
reactome_auto <- msigdb_reactome[grepl("AUTOPHAG|LYSOSOM|MACROAUTOPHAG", msigdb_reactome$gs_name), ]
reactome_auto_genes <- unique(reactome_auto$gene_symbol)

# Consensus: genes appearing in >=2 sources
alr_all <- c(go_autophagy_genes, kegg_auto_lyso_genes, reactome_auto_genes)
alr_freq <- table(alr_all)
ALR_genes <- names(alr_freq[alr_freq >= 2])

message(sprintf("ALR gene set: GO=%d, KEGG=%d, Reactome=%d, Consensus(>=2)=%d",
                length(go_autophagy_genes), length(kegg_auto_lyso_genes),
                length(reactome_auto_genes), length(ALR_genes)))

# Save ALR gene set
saveRDS(ALR_genes, file.path(OUT_DIR, "ALR_consensus_genes.rds"))
writeLines(ALR_genes, file.path(OUT_DIR, "ALR_consensus_genes.txt"))

###############################################################################
# 2. Define UPR gene sets WITH and WITHOUT circular genes
###############################################################################

# For correlation analysis: create gene set versions that exclude BLOC1S1
# to avoid circularity when correlating BLOC1S1 with UPR scores

upr_pathways_clean <- list(
  IRE1_XBP1_clean = setdiff(IRE1_XBP1_genes, "BLOC1S1"),
  PERK_ATF4_clean  = PERK_ATF4_genes,   # BLOC1S1 not in this arm
  ATF6_clean       = ATF6_genes,         # BLOC1S1 not in this arm
  UPR_broad_clean  = setdiff(UPR_broad_genes, "BLOC1S1")
)

# Also create sets excluding both BLOC1S1 and CASP4 for full non-circular analysis
upr_pathways_nocirc <- list(
  IRE1_XBP1_nc = setdiff(IRE1_XBP1_genes, c("BLOC1S1", "CASP4")),
  PERK_ATF4_nc  = setdiff(PERK_ATF4_genes, "CASP4"),
  ATF6_nc       = setdiff(ATF6_genes, "CASP4"),
  UPR_broad_nc  = setdiff(UPR_broad_genes, c("BLOC1S1", "CASP4"))
)

message("\nCircularity note:")
message(sprintf("  BLOC1S1 ∈ IRE1_XBP1 (%d -> %d genes after removal)",
                length(IRE1_XBP1_genes), length(upr_pathways_clean$IRE1_XBP1_clean)))
message(sprintf("  CASP4 ∈ UPR_additional/UPR_broad (%d -> %d genes after removal)",
                length(UPR_broad_genes), length(upr_pathways_nocirc$UPR_broad_nc)))

###############################################################################
# 3. Process Discovery Set (GSE131928)
###############################################################################
message("\n========================================")
message("=== PROCESSING DISCOVERY SET (GSE131928) ===")
message("========================================")

message("Loading discovery Seurat object...")
seu_disc <- readRDS(file.path(PROJECT_DIR, "data", "processed", "seu_upr_scored.rds"))
DefaultAssay(seu_disc) <- "SCT"

# Extract patient IDs from sample barcode (PATIENTID_CELLINDEX format)
# For samples like "143_7d_1" -> patient = "143_7d", cell index = "1"
# For samples like "MGH105" with no cell index -> patient = "MGH105"
samples <- as.character(seu_disc$sample)
# Strategy: if the barcode ends with _<digits>, split off the last segment
patient_ids <- character(length(samples))
for (i in seq_along(samples)) {
  s <- samples[i]
  parts <- strsplit(s, "_")[[1]]
  # Check if last part is a numeric cell index
  last_part <- parts[length(parts)]
  if (grepl("^[0-9]+$", last_part) && length(parts) > 1) {
    patient_ids[i] <- paste(parts[-length(parts)], collapse = "_")
  } else {
    patient_ids[i] <- s
  }
}
seu_disc$patient <- patient_ids
message(sprintf("Extracted %d unique patients from %d cells",
                length(unique(patient_ids)), ncol(seu_disc)))

# Verify gene presence
for (g in goi) {
  stopifnot(g %in% rownames(seu_disc[["SCT"]]))
}
message(sprintf("All %d genes of interest present in SCT assay", length(goi)))

# --- 3a. AddModuleScore for ALR ---
message("Computing ALR AddModuleScore...")
alr_genes_valid <- intersect(ALR_genes, rownames(seu_disc[["SCT"]]))
message(sprintf("  ALR: %d/%d genes valid in data", length(alr_genes_valid), length(ALR_genes)))
set.seed(SEED)
seu_disc <- AddModuleScore(seu_disc, features = list(alr_genes_valid), name = "ALR_score")
colnames(seu_disc@meta.data)[colnames(seu_disc@meta.data) == "ALR_score1"] <- "ALR_score"

# --- 3b. Cell-type resolved expression stats ---
message("Computing cell-type resolved expression for genes of interest...")

# Get SCT data for genes of interest
expr_data <- GetAssayData(seu_disc[["SCT"]], layer = "data")[goi, , drop = FALSE]

disc_expr_stats <- data.frame()
disc_wilcox_results <- data.frame()
celltypes <- sort(unique(seu_disc$celltype))

for (gene in goi) {
  gene_expr <- as.numeric(expr_data[gene, ])

  for (ct in celltypes) {
    ct_mask <- seu_disc$celltype == ct
    ct_expr <- gene_expr[ct_mask]

    stats_row <- data.frame(
      dataset   = "GSE131928_discovery",
      gene      = gene,
      cell_type = ct,
      n_cells   = sum(ct_mask),
      mean_expr = mean(ct_expr),
      median_expr = median(ct_expr),
      pct_detected = mean(ct_expr > 0) * 100,
      sd_expr   = sd(ct_expr),
      stringsAsFactors = FALSE
    )
    disc_expr_stats <- rbind(disc_expr_stats, stats_row)
  }

  # Pairwise Wilcoxon: each cell type vs all others
  for (ct in celltypes) {
    ct_mask <- seu_disc$celltype == ct
    ct_expr <- gene_expr[ct_mask]
    other_expr <- gene_expr[!ct_mask]

    if (length(ct_expr) >= 5 && length(other_expr) >= 5) {
      wt <- wilcox.test(ct_expr, other_expr)
      wilcox_row <- data.frame(
        dataset   = "GSE131928_discovery",
        gene      = gene,
        cell_type = ct,
        mean_in_ct   = mean(ct_expr),
        mean_in_other = mean(other_expr),
        median_in_ct   = median(ct_expr),
        median_in_other = median(other_expr),
        pct_in_ct      = mean(ct_expr > 0) * 100,
        pct_in_other   = mean(other_expr > 0) * 100,
        log2FC    = log2(mean(ct_expr) + 0.01) - log2(mean(other_expr) + 0.01),
        W_stat    = wt$statistic,
        p_value   = wt$p.value,
        stringsAsFactors = FALSE
      )
      disc_wilcox_results <- rbind(disc_wilcox_results, wilcox_row)
    }
  }
}

# BH correction
disc_wilcox_results$p_adjusted <- p.adjust(disc_wilcox_results$p_value, method = "BH")
disc_wilcox_results$signif <- ifelse(disc_wilcox_results$p_adjusted < 0.001, "***",
                               ifelse(disc_wilcox_results$p_adjusted < 0.01, "**",
                                ifelse(disc_wilcox_results$p_adjusted < 0.05, "*", "ns")))

# --- 3c. Correlation: BLOC1S1/CASP4 vs ALR/UPR scores (single-cell level) ---
message("Computing single-cell correlations (discovery)...")

# UPR score columns to use (AUCell-based as primary)
upr_score_cols <- c(
  "AUCell_IRE1_XBP1", "AUCell_PERK_ATF4", "AUCell_ATF6", "AUCell_UPR_broad",
  "ModuleScore_IRE1_XBP11", "ModuleScore_PERK_ATF41", "ModuleScore_ATF61", "ModuleScore_UPR_broad1",
  "IRE1_XBP1_UCell", "PERK_ATF4_UCell", "ATF6_UCell", "UPR_broad_UCell"
)
upr_score_cols <- upr_score_cols[upr_score_cols %in% colnames(seu_disc@meta.data)]

disc_cor_results <- data.frame()

for (gene in c("BLOC1S1", "CASP4")) {
  gene_expr <- as.numeric(expr_data[gene, ])

  # Correlation with ALR score (non-circular by definition)
  if ("ALR_score" %in% colnames(seu_disc@meta.data)) {
    ct <- cor.test(gene_expr, seu_disc$ALR_score, method = "spearman")
    disc_cor_results <- rbind(disc_cor_results, data.frame(
      dataset = "GSE131928_discovery", level = "single_cell",
      gene = gene, score = "ALR_score",
      spearman_rho = ct$estimate, p_value = ct$p.value,
      circularity_note = "non_circular",
      stringsAsFactors = FALSE
    ))
  }

  # Correlation with UPR scores (handle circularity)
  for (scol in upr_score_cols) {
    # Determine circularity
    is_circular <- FALSE
    circ_note <- "non_circular"
    if (gene == "BLOC1S1" && grepl("IRE1_XBP1|UPR_broad", scol)) {
      is_circular <- TRUE
      circ_note <- "circular: BLOC1S1 in gene set"
    }
    if (gene == "CASP4" && grepl("UPR_broad", scol)) {
      is_circular <- TRUE
      circ_note <- "circular: CASP4 in UPR_broad gene set"
    }

    ct <- cor.test(gene_expr, seu_disc@meta.data[[scol]], method = "spearman")
    disc_cor_results <- rbind(disc_cor_results, data.frame(
      dataset = "GSE131928_discovery", level = "single_cell",
      gene = gene, score = scol,
      spearman_rho = ct$estimate, p_value = ct$p.value,
      circularity_note = circ_note,
      stringsAsFactors = FALSE
    ))
  }
}

# --- 3d. Correlation with non-circular UPR ModuleScores ---
message("Computing non-circular UPR ModuleScores for correlation (discovery)...")
for (nm in names(upr_pathways_nocirc)) {
  valid_genes <- intersect(upr_pathways_nocirc[[nm]], rownames(seu_disc[["SCT"]]))
  if (length(valid_genes) >= 5) {
    set.seed(SEED)
    seu_disc <- AddModuleScore(seu_disc, features = list(valid_genes), name = nm)
    colnames(seu_disc@meta.data)[colnames(seu_disc@meta.data) == paste0(nm, "1")] <- nm

    for (gene in c("BLOC1S1", "CASP4")) {
      gene_expr <- as.numeric(expr_data[gene, ])
      ct <- cor.test(gene_expr, seu_disc@meta.data[[nm]], method = "spearman")
      disc_cor_results <- rbind(disc_cor_results, data.frame(
        dataset = "GSE131928_discovery", level = "single_cell",
        gene = gene, score = nm,
        spearman_rho = ct$estimate, p_value = ct$p.value,
        circularity_note = "non_circular__genes_removed",
        stringsAsFactors = FALSE
      ))
    }
  }
}

# --- 3e. Patient-level pseudobulk correlations ---
message("Computing patient-level pseudobulk correlations (discovery)...")

# Pseudobulk: per patient, per cell type, mean expression and UPR scores
pb_disc <- seu_disc@meta.data %>%
  mutate(BLOC1S1_expr = as.numeric(expr_data["BLOC1S1", ]),
         CASP4_expr   = as.numeric(expr_data["CASP4", ])) %>%
  group_by(patient, celltype) %>%
  summarise(
    n_cells = n(),
    BLOC1S1_mean = mean(BLOC1S1_expr),
    CASP4_mean   = mean(CASP4_expr),
    ALR_score_mean = if ("ALR_score" %in% colnames(seu_disc@meta.data)) mean(ALR_score) else NA_real_,
    UPR_broad_mean = mean(AUCell_UPR_broad),
    IRE1_mean      = mean(AUCell_IRE1_XBP1),
    PERK_mean      = mean(AUCell_PERK_ATF4),
    ATF6_mean      = mean(AUCell_ATF6),
    .groups = "drop"
  )

# Add non-circular UPR module scores to pseudobulk
for (nm in names(upr_pathways_nocirc)) {
  if (nm %in% colnames(seu_disc@meta.data)) {
    tmp <- seu_disc@meta.data %>%
      mutate(p = patient, ct = celltype) %>%
      group_by(p, ct) %>%
      summarise(!!paste0(nm, "_mean") := mean(.data[[nm]], na.rm = TRUE), .groups = "drop")
    pb_disc <- pb_disc %>%
      left_join(tmp, by = c("patient" = "p", "celltype" = "ct"))
  }
}

disc_pb_cor_results <- data.frame()

for (ct in unique(pb_disc$celltype)) {
  ct_pb <- pb_disc %>% filter(celltype == ct & n_cells >= 10)
  if (nrow(ct_pb) < 5) next  # need at least 5 patients

  for (gene in c("BLOC1S1", "CASP4")) {
    gene_col <- paste0(gene, "_mean")

    # ALR
    if (!all(is.na(ct_pb$ALR_score_mean))) {
      ct_res <- cor.test(ct_pb[[gene_col]], ct_pb$ALR_score_mean, method = "spearman")
      disc_pb_cor_results <- rbind(disc_pb_cor_results, data.frame(
        dataset = "GSE131928_discovery", level = "pseudobulk_patient",
        gene = gene, cell_type = ct, score = "ALR_score",
        spearman_rho = ct_res$estimate, p_value = ct_res$p.value,
        n_patients = nrow(ct_pb),
        circularity_note = "non_circular",
        stringsAsFactors = FALSE
      ))
    }

    # UPR scores
    for (scol in c("UPR_broad_mean", "IRE1_mean", "PERK_mean", "ATF6_mean")) {
      if (!scol %in% colnames(ct_pb)) next
      is_circ <- FALSE
      circ_note <- "non_circular"
      if (gene == "BLOC1S1" && grepl("IRE1|UPR_broad", scol)) {
        is_circ <- TRUE
        circ_note <- "circular: BLOC1S1 in gene set"
      }
      if (gene == "CASP4" && grepl("UPR_broad", scol)) {
        is_circ <- TRUE
        circ_note <- "circular: CASP4 in UPR_broad gene set"
      }

      ct_res <- cor.test(ct_pb[[gene_col]], ct_pb[[scol]], method = "spearman")
      disc_pb_cor_results <- rbind(disc_pb_cor_results, data.frame(
        dataset = "GSE131928_discovery", level = "pseudobulk_patient",
        gene = gene, cell_type = ct, score = scol,
        spearman_rho = ct_res$estimate, p_value = ct_res$p.value,
        n_patients = nrow(ct_pb),
        circularity_note = circ_note,
        stringsAsFactors = FALSE
      ))
    }

    # Non-circular UPR scores
    for (nm in names(upr_pathways_nocirc)) {
      nc_col <- paste0(nm, "_mean")
      if (!nc_col %in% colnames(ct_pb)) next
      ct_res <- cor.test(ct_pb[[gene_col]], ct_pb[[nc_col]], method = "spearman")
      disc_pb_cor_results <- rbind(disc_pb_cor_results, data.frame(
        dataset = "GSE131928_discovery", level = "pseudobulk_patient",
        gene = gene, cell_type = ct, score = nc_col,
        spearman_rho = ct_res$estimate, p_value = ct_res$p.value,
        n_patients = nrow(ct_pb),
        circularity_note = "non_circular__genes_removed",
        stringsAsFactors = FALSE
      ))
    }
  }
}

###############################################################################
# 4. Process Validation Set (GSE182109)
###############################################################################
message("\n========================================")
message("=== PROCESSING VALIDATION SET (GSE182109) ===")
message("========================================")

message("Loading validation Seurat object...")
seu_val <- readRDS(file.path(PROJECT_DIR, "results", "GSE182109_validation", "gse182109_seu.rds"))
DefaultAssay(seu_val) <- "SCT"

message(sprintf("Validation set: %d cells, %d genes, %d samples",
                ncol(seu_val), nrow(seu_val), length(unique(seu_val$sample_id))))
message(sprintf("Cell types: %s", paste(sort(unique(seu_val$cell_type)), collapse=", ")))

# Verify gene presence
for (g in goi) {
  stopifnot(g %in% rownames(seu_val[["SCT"]]))
}
message(sprintf("All %d genes of interest present in SCT assay", length(goi)))

# --- 4a. AddModuleScore for ALR ---
message("Computing ALR AddModuleScore (validation)...")
alr_genes_val <- intersect(ALR_genes, rownames(seu_val[["SCT"]]))
message(sprintf("  ALR: %d/%d genes valid in validation data", length(alr_genes_val), length(ALR_genes)))
set.seed(SEED)
seu_val <- AddModuleScore(seu_val, features = list(alr_genes_val), name = "ALR_score")
colnames(seu_val@meta.data)[colnames(seu_val@meta.data) == "ALR_score1"] <- "ALR_score"

# --- 4b. AddModuleScore for UPR three arms (SCT data) ---
# Validation set currently has AUCell UPR scores (IRE1_XBP1, PERK_ATF4, ATF6, UPR_broad)
# Need to add ModuleScore on SCT data for consistency with discovery set
message("Computing UPR three-arm ModuleScores on SCT (validation)...")

# Use the NON-CIRCULAR versions to avoid inflating BLOC1S1 correlation
for (pathway_name in names(upr_pathways_nocirc)) {
  valid_genes <- intersect(upr_pathways_nocirc[[pathway_name]], rownames(seu_val[["SCT"]]))
  if (length(valid_genes) >= 5) {
    set.seed(SEED)
    seu_val <- AddModuleScore(seu_val, features = list(valid_genes), name = pathway_name)
    colnames(seu_val@meta.data)[colnames(seu_val@meta.data) == paste0(pathway_name, "1")] <- pathway_name
    message(sprintf("  %s: %d genes", pathway_name, length(valid_genes)))
  }
}

# Also compute clean UPR three-arm ModuleScores (with BLOC1S1 removed from IRE1)
for (pathway_name in names(upr_pathways_clean)) {
  valid_genes <- intersect(upr_pathways_clean[[pathway_name]], rownames(seu_val[["SCT"]]))
  if (length(valid_genes) >= 5) {
    set.seed(SEED)
    seu_val <- AddModuleScore(seu_val, features = list(valid_genes), name = pathway_name)
    colnames(seu_val@meta.data)[colnames(seu_val@meta.data) == paste0(pathway_name, "1")] <- pathway_name
    message(sprintf("  %s: %d genes", pathway_name, length(valid_genes)))
  }
}

# --- 4c. Cell-type resolved expression stats ---
message("Computing cell-type resolved expression for genes of interest (validation)...")

expr_data_val <- GetAssayData(seu_val[["SCT"]], layer = "data")[goi, , drop = FALSE]

val_expr_stats <- data.frame()
val_wilcox_results <- data.frame()
val_celltypes <- sort(unique(seu_val$cell_type))

for (gene in goi) {
  gene_expr <- as.numeric(expr_data_val[gene, ])

  for (ct in val_celltypes) {
    ct_mask <- seu_val$cell_type == ct
    ct_expr <- gene_expr[ct_mask]

    stats_row <- data.frame(
      dataset   = "GSE182109_validation",
      gene      = gene,
      cell_type = ct,
      n_cells   = sum(ct_mask),
      mean_expr = mean(ct_expr),
      median_expr = median(ct_expr),
      pct_detected = mean(ct_expr > 0) * 100,
      sd_expr   = sd(ct_expr),
      stringsAsFactors = FALSE
    )
    val_expr_stats <- rbind(val_expr_stats, stats_row)
  }

  # Pairwise Wilcoxon
  for (ct in val_celltypes) {
    ct_mask <- seu_val$cell_type == ct
    ct_expr <- gene_expr[ct_mask]
    other_expr <- gene_expr[!ct_mask]

    if (length(ct_expr) >= 5 && length(other_expr) >= 5) {
      wt <- wilcox.test(ct_expr, other_expr)
      wilcox_row <- data.frame(
        dataset   = "GSE182109_validation",
        gene      = gene,
        cell_type = ct,
        mean_in_ct   = mean(ct_expr),
        mean_in_other = mean(other_expr),
        median_in_ct   = median(ct_expr),
        median_in_other = median(other_expr),
        pct_in_ct      = mean(ct_expr > 0) * 100,
        pct_in_other   = mean(other_expr > 0) * 100,
        log2FC    = log2(mean(ct_expr) + 0.01) - log2(mean(other_expr) + 0.01),
        W_stat    = wt$statistic,
        p_value   = wt$p.value,
        stringsAsFactors = FALSE
      )
      val_wilcox_results <- rbind(val_wilcox_results, wilcox_row)
    }
  }
}

val_wilcox_results$p_adjusted <- p.adjust(val_wilcox_results$p_value, method = "BH")
val_wilcox_results$signif <- ifelse(val_wilcox_results$p_adjusted < 0.001, "***",
                              ifelse(val_wilcox_results$p_adjusted < 0.01, "**",
                               ifelse(val_wilcox_results$p_adjusted < 0.05, "*", "ns")))

# --- 4d. Single-cell correlations ---
message("Computing single-cell correlations (validation)...")

val_upr_cols <- c("IRE1_XBP1", "PERK_ATF4", "ATF6", "UPR_broad")
val_upr_cols <- val_upr_cols[val_upr_cols %in% colnames(seu_val@meta.data)]

val_cor_results <- data.frame()

for (gene in c("BLOC1S1", "CASP4")) {
  gene_expr <- as.numeric(expr_data_val[gene, ])

  # ALR
  if ("ALR_score" %in% colnames(seu_val@meta.data)) {
    ct <- cor.test(gene_expr, seu_val$ALR_score, method = "spearman")
    val_cor_results <- rbind(val_cor_results, data.frame(
      dataset = "GSE182109_validation", level = "single_cell",
      gene = gene, score = "ALR_score",
      spearman_rho = ct$estimate, p_value = ct$p.value,
      circularity_note = "non_circular",
      stringsAsFactors = FALSE
    ))
  }

  # AUCell UPR scores
  for (scol in val_upr_cols) {
    is_circ <- FALSE
    circ_note <- "non_circular"
    if (gene == "BLOC1S1" && grepl("IRE1_XBP1|UPR_broad", scol)) {
      is_circ <- TRUE
      circ_note <- "circular: BLOC1S1 in gene set"
    }
    if (gene == "CASP4" && grepl("UPR_broad", scol)) {
      is_circ <- TRUE
      circ_note <- "circular: CASP4 in UPR_broad gene set"
    }

    ct <- cor.test(gene_expr, seu_val@meta.data[[scol]], method = "spearman")
    val_cor_results <- rbind(val_cor_results, data.frame(
      dataset = "GSE182109_validation", level = "single_cell",
      gene = gene, score = scol,
      spearman_rho = ct$estimate, p_value = ct$p.value,
      circularity_note = circ_note,
      stringsAsFactors = FALSE
    ))
  }

  # Non-circular ModuleScore UPR scores
  for (nm in c(names(upr_pathways_nocirc), names(upr_pathways_clean))) {
    if (!nm %in% colnames(seu_val@meta.data)) next
    ct <- cor.test(gene_expr, seu_val@meta.data[[nm]], method = "spearman")
    val_cor_results <- rbind(val_cor_results, data.frame(
      dataset = "GSE182109_validation", level = "single_cell",
      gene = gene, score = nm,
      spearman_rho = ct$estimate, p_value = ct$p.value,
      circularity_note = "non_circular__genes_removed",
      stringsAsFactors = FALSE
    ))
  }
}

# --- 4e. Sample-level pseudobulk correlations ---
message("Computing sample-level pseudobulk correlations (validation)...")

pb_val <- seu_val@meta.data %>%
  mutate(BLOC1S1_expr = as.numeric(expr_data_val["BLOC1S1", ]),
         CASP4_expr   = as.numeric(expr_data_val["CASP4", ])) %>%
  group_by(sample_id, cell_type) %>%
  summarise(
    n_cells = n(),
    BLOC1S1_mean = mean(BLOC1S1_expr),
    CASP4_mean   = mean(CASP4_expr),
    ALR_score_mean = if ("ALR_score" %in% colnames(seu_val@meta.data)) mean(ALR_score) else NA_real_,
    UPR_broad_mean = mean(UPR_broad),
    IRE1_mean      = mean(IRE1_XBP1),
    PERK_mean      = mean(PERK_ATF4),
    ATF6_mean      = mean(ATF6),
    .groups = "drop"
  )

# Add non-circular ModuleScores to pseudobulk
for (nm in c(names(upr_pathways_clean), names(upr_pathways_nocirc))) {
  if (nm %in% colnames(seu_val@meta.data)) {
    tmp <- seu_val@meta.data %>%
      mutate(sid = sample_id, ct = cell_type) %>%
      group_by(sid, ct) %>%
      summarise(!!paste0(nm, "_mean") := mean(.data[[nm]], na.rm = TRUE), .groups = "drop")
    pb_val <- pb_val %>%
      left_join(tmp, by = c("sample_id" = "sid", "cell_type" = "ct"))
  }
}

val_pb_cor_results <- data.frame()

for (ct in unique(pb_val$cell_type)) {
  ct_pb <- pb_val %>% filter(cell_type == ct & n_cells >= 10)
  if (nrow(ct_pb) < 5) next

  for (gene in c("BLOC1S1", "CASP4")) {
    gene_col <- paste0(gene, "_mean")

    # ALR
    if (!all(is.na(ct_pb$ALR_score_mean))) {
      ct_res <- cor.test(ct_pb[[gene_col]], ct_pb$ALR_score_mean, method = "spearman")
      val_pb_cor_results <- rbind(val_pb_cor_results, data.frame(
        dataset = "GSE182109_validation", level = "pseudobulk_sample",
        gene = gene, cell_type = ct, score = "ALR_score",
        spearman_rho = ct_res$estimate, p_value = ct_res$p.value,
        n_samples = nrow(ct_pb),
        circularity_note = "non_circular",
        stringsAsFactors = FALSE
      ))
    }

    # AUCell UPR scores
    for (scol in c("UPR_broad_mean", "IRE1_mean", "PERK_mean", "ATF6_mean")) {
      if (!scol %in% colnames(ct_pb)) next
      is_circ <- FALSE
      circ_note <- "non_circular"
      if (gene == "BLOC1S1" && grepl("IRE1|UPR_broad", scol)) {
        is_circ <- TRUE
        circ_note <- "circular: BLOC1S1 in gene set"
      }
      if (gene == "CASP4" && grepl("UPR_broad", scol)) {
        is_circ <- TRUE
        circ_note <- "circular: CASP4 in UPR_broad gene set"
      }

      ct_res <- cor.test(ct_pb[[gene_col]], ct_pb[[scol]], method = "spearman")
      val_pb_cor_results <- rbind(val_pb_cor_results, data.frame(
        dataset = "GSE182109_validation", level = "pseudobulk_sample",
        gene = gene, cell_type = ct, score = scol,
        spearman_rho = ct_res$estimate, p_value = ct_res$p.value,
        n_samples = nrow(ct_pb),
        circularity_note = circ_note,
        stringsAsFactors = FALSE
      ))
    }

    # Non-circular ModuleScore UPR scores
    for (nm in c(names(upr_pathways_clean), names(upr_pathways_nocirc))) {
      nc_col <- paste0(nm, "_mean")
      if (!nc_col %in% colnames(ct_pb)) next
      ct_res <- cor.test(ct_pb[[gene_col]], ct_pb[[nc_col]], method = "spearman")
      val_pb_cor_results <- rbind(val_pb_cor_results, data.frame(
        dataset = "GSE182109_validation", level = "pseudobulk_sample",
        gene = gene, cell_type = ct, score = nc_col,
        spearman_rho = ct_res$estimate, p_value = ct_res$p.value,
        n_samples = nrow(ct_pb),
        circularity_note = "non_circular__genes_removed",
        stringsAsFactors = FALSE
      ))
    }
  }
}

###############################################################################
# 5. Save all results
###############################################################################
message("\n========================================")
message("=== SAVING RESULTS ===")
message("========================================")

# --- Expression stats ---
disc_expr_stats <- disc_expr_stats %>% arrange(gene, desc(mean_expr))
val_expr_stats  <- val_expr_stats %>% arrange(gene, desc(mean_expr))

write.csv(disc_expr_stats, file.path(OUT_DIR, "discovery_celltype_expression.csv"), row.names = FALSE)
write.csv(val_expr_stats,  file.path(OUT_DIR, "validation_celltype_expression.csv"), row.names = FALSE)

# --- Wilcoxon results ---
write.csv(disc_wilcox_results, file.path(OUT_DIR, "discovery_wilcoxon_celltype.csv"), row.names = FALSE)
write.csv(val_wilcox_results,  file.path(OUT_DIR, "validation_wilcoxon_celltype.csv"), row.names = FALSE)

# --- Single-cell correlations ---
write.csv(disc_cor_results, file.path(OUT_DIR, "discovery_singlecell_correlations.csv"), row.names = FALSE)
write.csv(val_cor_results,  file.path(OUT_DIR, "validation_singlecell_correlations.csv"), row.names = FALSE)

# --- Pseudobulk correlations ---
write.csv(disc_pb_cor_results, file.path(OUT_DIR, "discovery_pseudobulk_correlations.csv"), row.names = FALSE)
write.csv(val_pb_cor_results,  file.path(OUT_DIR, "validation_pseudobulk_correlations.csv"), row.names = FALSE)

# --- Pseudobulk data (for reference) ---
write.csv(pb_disc, file.path(OUT_DIR, "discovery_pseudobulk_data.csv"), row.names = FALSE)
write.csv(pb_val,  file.path(OUT_DIR, "validation_pseudobulk_data.csv"), row.names = FALSE)

# --- ALR gene set ---
message(sprintf("ALR genes: %d total, saved to ALR_consensus_genes.txt", length(ALR_genes)))

###############################################################################
# 6. Print key summary
###############################################################################
message("\n========================================")
message("=== KEY RESULTS SUMMARY ===")
message("========================================")

# Top cell types for each gene
cat("\n--- DISCOVERY: Top 3 cell types by mean expression ---\n")
for (g in goi) {
  cat(sprintf("\n%s:\n", g))
  top3 <- disc_expr_stats %>% filter(gene == g) %>% arrange(desc(mean_expr)) %>% head(3)
  for (i in 1:nrow(top3)) {
    cat(sprintf("  %d. %s: mean=%.3f, median=%.3f, %%detected=%.1f%%\n",
                i, top3$cell_type[i], top3$mean_expr[i], top3$median_expr[i], top3$pct_detected[i]))
  }
}

cat("\n--- VALIDATION: Top 3 cell types by mean expression ---\n")
for (g in goi) {
  cat(sprintf("\n%s:\n", g))
  top3 <- val_expr_stats %>% filter(gene == g) %>% arrange(desc(mean_expr)) %>% head(3)
  for (i in 1:nrow(top3)) {
    cat(sprintf("  %d. %s: mean=%.3f, median=%.3f, %%detected=%.1f%%\n",
                i, top3$cell_type[i], top3$mean_expr[i], top3$median_expr[i], top3$pct_detected[i]))
  }
}

# Key single-cell correlations (non-circular only)
cat("\n--- KEY NON-CIRCULAR SINGLE-CELL CORRELATIONS ---\n")
for (gene in c("BLOC1S1", "CASP4")) {
  cat(sprintf("\n%s (discovery):\n", gene))
  key_rows <- disc_cor_results %>%
    filter(gene == !!gene & circularity_note == "non_circular__genes_removed") %>%
    arrange(desc(abs(spearman_rho)))
  for (i in 1:min(4, nrow(key_rows))) {
    cat(sprintf("  %s: rho=%.3f, p=%.2e\n", key_rows$score[i], key_rows$spearman_rho[i], key_rows$p_value[i]))
  }
}

for (gene in c("BLOC1S1", "CASP4")) {
  cat(sprintf("\n%s (validation):\n", gene))
  key_rows <- val_cor_results %>%
    filter(gene == !!gene & circularity_note == "non_circular__genes_removed") %>%
    arrange(desc(abs(spearman_rho)))
  for (i in 1:min(4, nrow(key_rows))) {
    cat(sprintf("  %s: rho=%.3f, p=%.2e\n", key_rows$score[i], key_rows$spearman_rho[i], key_rows$p_value[i]))
  }
}

# Key pseudobulk correlations
cat("\n--- KEY PSEUDOBULK CORRELATIONS (non-circular, top per gene) ---\n")
for (gene in c("BLOC1S1", "CASP4")) {
  cat(sprintf("\n%s pseudobulk (discovery):\n", gene))
  key_pb <- disc_pb_cor_results %>%
    filter(gene == !!gene & circularity_note == "non_circular__genes_removed") %>%
    arrange(desc(abs(spearman_rho)))
  for (i in 1:min(4, nrow(key_pb))) {
    cat(sprintf("  %s|%s: rho=%.3f, p=%.2e, n=%d\n",
                key_pb$cell_type[i], key_pb$score[i], key_pb$spearman_rho[i], key_pb$p_value[i], key_pb$n_patients[i]))
  }
}

for (gene in c("BLOC1S1", "CASP4")) {
  cat(sprintf("\n%s pseudobulk (validation):\n", gene))
  key_pb <- val_pb_cor_results %>%
    filter(gene == !!gene & circularity_note == "non_circular__genes_removed") %>%
    arrange(desc(abs(spearman_rho)))
  for (i in 1:min(4, nrow(key_pb))) {
    cat(sprintf("  %s|%s: rho=%.3f, p=%.2e, n=%d\n",
                key_pb$cell_type[i], key_pb$score[i], key_pb$spearman_rho[i], key_pb$p_value[i], key_pb$n_samples[i]))
  }
}

message("\n=== ANALYSIS COMPLETE ===")
message(sprintf("All results in: %s", OUT_DIR))

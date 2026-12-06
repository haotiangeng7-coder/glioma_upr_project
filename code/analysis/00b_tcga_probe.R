###############################################################################
# download_tcga.R
# 下载TCGA GBM + LGG数据（RNA-seq, 临床, 突变, CNV）
# 使用TCGAbiolinks从GDC Portal下载
###############################################################################

source("00_setup/config.R")

library(TCGAbiolinks)
library(SummarizedExperiment)
library(dplyr)

tcga_dir <- file.path(DATA_RAW, "TCGA")
dir.create(tcga_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 1. 下载RNA-seq表达数据 (TCGA-GBM)
# =============================================================================
message("=== Downloading TCGA-GBM RNA-seq ===")

query_gbm <- GDCquery(
  project = "TCGA-GBM",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
GDCdownload(query_gbm, directory = file.path(tcga_dir, "GDCdata"))
data_gbm <- GDCprepare(query_gbm, directory = file.path(tcga_dir, "GDCdata"))

# =============================================================================
# 2. 下载RNA-seq表达数据 (TCGA-LGG)
# =============================================================================
message("=== Downloading TCGA-LGG RNA-seq ===")

query_lgg <- GDCquery(
  project = "TCGA-LGG",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
GDCdownload(query_lgg, directory = file.path(tcga_dir, "GDCdata"))
data_lgg <- GDCprepare(query_lgg, directory = file.path(tcga_dir, "GDCdata"))

# =============================================================================
# 3. 合并GBM + LGG数据
# =============================================================================
message("=== Merging GBM and LGG data ===")

# 取共同基因
common_genes <- intersect(rownames(data_gbm), rownames(data_lgg))
data_gbm_sub <- data_gbm[common_genes, ]
data_lgg_sub <- data_lgg[common_genes, ]

# 合并 — 对齐colData列名（GBM和LGG的临床列可能不同）
common_cols <- intersect(colnames(colData(data_gbm_sub)), colnames(colData(data_lgg_sub)))
colData(data_gbm_sub) <- colData(data_gbm_sub)[, common_cols]
colData(data_lgg_sub) <- colData(data_lgg_sub)[, common_cols]
tcga_glioma <- cbind(data_gbm_sub, data_lgg_sub)

# 提取表达矩阵（TPM）
expr_counts <- assay(tcga_glioma, "unstranded")
expr_tpm    <- assay(tcga_glioma, "tpm_unstrand")
expr_fpkm   <- assay(tcga_glioma, "fpkm_unstrand")

# 提取临床数据
clinical <- as.data.frame(colData(tcga_glioma))

# 基因注释
gene_info <- as.data.frame(rowData(tcga_glioma))

# 转换行名为gene symbol（去重）
gene_symbols <- gene_info$gene_name
dup_idx <- duplicated(gene_symbols) | is.na(gene_symbols) | gene_symbols == ""
expr_tpm_symbol <- expr_tpm[!dup_idx, ]
rownames(expr_tpm_symbol) <- gene_symbols[!dup_idx]

expr_counts_symbol <- expr_counts[!dup_idx, ]
rownames(expr_counts_symbol) <- gene_symbols[!dup_idx]

message(sprintf("TCGA glioma: %d genes x %d samples", nrow(expr_tpm_symbol), ncol(expr_tpm_symbol)))

# =============================================================================
# 4. 整理临床数据
# =============================================================================

saveRDS(list(expr_tpm_symbol = expr_tpm_symbol, expr_counts_symbol = expr_counts_symbol, clinical = clinical, gene_info = gene_info),
        file.path(DATA_PROC, "tcga_prepared_raw.rds"))
print(colnames(clinical))

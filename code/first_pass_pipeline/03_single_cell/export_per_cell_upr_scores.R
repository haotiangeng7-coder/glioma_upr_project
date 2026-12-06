#!/usr/bin/env Rscript
# =============================================================================
# Export the per-cell UPR score matrix as the source of Supplementary Table S2.
#
# Why this exists
#   The S2 caption promises a per-cell composite UPR score computed with three
#   independent methods (AUCell, Seurat AddModuleScore, UCell). The file that
#   was shipped, results/Supplementary_Tables/upr_scores_by_celltype.csv, is a
#   nine-row per-cell-type summary of a single score, so it does not match its
#   caption. The three per-cell score sets were never written out, but they are
#   present in the meta.data of the object saved by 03_single_cell/03_upr_scoring.R.
#   This script reads that object and writes them; nothing is recomputed, so the
#   exported values are the ones every downstream analysis already used.
#
# Input:  data/processed/seu_upr_scored.rds   (written by 03_upr_scoring.R)
# Output: results/Supplementary_Tables/upr_scores_per_cell.csv
#         results/Supplementary_Tables/upr_scores_per_cell_columns.csv
# =============================================================================
suppressPackageStartupMessages(library(Seurat))

IN  <- "data/processed/seu_upr_scored.rds"
OUT <- "results/Supplementary_Tables/upr_scores_per_cell.csv"
stopifnot(file.exists(IN))

cat("Reading", IN, "...\n"); flush.console()
seu <- readRDS(IN)
md  <- seu@meta.data
cat(sprintf("Loaded %d cells x %d meta.data columns\n", nrow(md), ncol(md)))
cat("\n=== all meta.data columns ===\n"); print(colnames(md))

aucell <- grep("^AUCell_",      colnames(md), value = TRUE)
module <- grep("^ModuleScore_", colnames(md), value = TRUE)
ucell  <- grep("_UCell$",       colnames(md), value = TRUE)
cat(sprintf("\nAUCell: %d | AddModuleScore: %d | UCell: %d\n",
            length(aucell), length(module), length(ucell)))
stopifnot(length(aucell) > 0, length(module) > 0, length(ucell) > 0)

id_cols <- intersect(c("celltype", "malignant_subtype", "orig.ident", "patient",
                       "UPR_score", "UPR_group_aucell"), colnames(md))
cat("Identifier / grouping columns kept:", paste(id_cols, collapse = ", "), "\n")

src <- c(id_cols, aucell, module, ucell)
out <- data.frame(cell_id = rownames(md), md[, src, drop = FALSE],
                  check.names = FALSE, stringsAsFactors = FALSE)
rownames(out) <- NULL
src <- c("cell_id", src)

# Seurat's AddModuleScore appends the feature-list index to the name it is
# given, so ModuleScore_IRE1_XBP1 is stored as ModuleScore_IRE1_XBP11. Left as
# is, a reader of the supplementary table sees a gene called XBP11. Strip the
# suffix for the published column names and keep the stored name in the
# dictionary, so the table and the object can still be matched up.
clean <- colnames(out)
is_mod <- src %in% module
clean[is_mod] <- sub("1$", "", clean[is_mod])
stopifnot(!anyDuplicated(clean))
colnames(out) <- clean
write.csv(out, OUT, row.names = FALSE)
cat(sprintf("\nWrote %s : %d rows x %d columns\n", OUT, nrow(out), ncol(out)))
cat("Renamed AddModuleScore columns:\n")
print(data.frame(stored = src[is_mod], published = clean[is_mod]), row.names = FALSE)

# a column dictionary, so the workbook sheet is self-describing
meth <- ifelse(src %in% aucell, "AUCell",
        ifelse(src %in% module, "Seurat AddModuleScore",
        ifelse(src %in% ucell,  "UCell", "identifier / grouping")))
write.csv(data.frame(column = clean, method = meth,
                     source_column_in_seurat_object = src),
          "results/Supplementary_Tables/upr_scores_per_cell_columns.csv",
          row.names = FALSE)

# reconcile against the shipped per-cell-type summary
sm <- read.csv("results/Supplementary_Tables/upr_scores_by_celltype.csv",
               stringsAsFactors = FALSE)
if ("celltype" %in% names(out) && "UPR_score" %in% names(out)) {
  chk <- aggregate(out$UPR_score, list(celltype = out$celltype), function(x)
    c(n = length(x), mean = mean(x), median = median(x)))
  chk <- data.frame(celltype = chk$celltype, n = chk$x[, "n"],
                    mean_UPR = chk$x[, "mean"], median_UPR = chk$x[, "median"])
  m <- merge(chk, sm[, c("celltype", "n", "mean_UPR", "median_UPR")],
             by = "celltype", suffixes = c("_recomputed", "_shipped"))
  m$n_match    <- m$n_recomputed == m$n_shipped
  m$mean_absdiff <- abs(m$mean_UPR_recomputed - m$mean_UPR_shipped)
  cat("\n=== reconciliation against upr_scores_by_celltype.csv ===\n")
  print(m[, c("celltype", "n_recomputed", "n_shipped", "n_match", "mean_absdiff")],
        digits = 4, row.names = FALSE)
  cat(sprintf("all cell counts match: %s | max mean abs diff: %.3e\n",
              all(m$n_match), max(m$mean_absdiff)))
}
cat("\nDONE\n")

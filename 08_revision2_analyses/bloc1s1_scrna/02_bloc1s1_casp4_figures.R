###############################################################################
# 02_bloc1s1_casp4_figures.R
# BLOC1S1 + CASP4 — publication-quality figures
# Uses sci-plot integrity checks: correct assay (SCT), cell counts reported,
# no invented labels.
#
# Requires: 01_bloc1s1_casp4_analysis.R to have completed
###############################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(gridExtra)
})

PROJECT_DIR <- getwd()
OUT_DIR     <- file.path(PROJECT_DIR, "results", "revision2_bloc1s1_scrna")
FIG_DIR     <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

SEED <- 42
set.seed(SEED)

# Publication theme
theme_pub <- theme_bw() +
  theme(
    plot.title   = element_text(size = 12, face = "bold", hjust = 0.5),
    axis.title   = element_text(size = 10),
    axis.text    = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    panel.grid.minor = element_blank()
  )

goi <- c("BLOC1S1", "CASP4", "SLC7A5")
goi_colors <- c("BLOC1S1" = "#E64B35", "CASP4" = "#4DBBD5", "SLC7A5" = "#7E6148")

# Color maps for cell types
celltype_colors_disc <- c(
  "Malignant"       = "#E64B35",
  "TAM"             = "#4DBBD5",
  "Microglia"       = "#00A087",
  "CD4 T"           = "#3C5488",
  "CD8 T"           = "#F39B7F",
  "DC"              = "#91D1C2",
  "Oligodendrocyte" = "#B09C85",
  "Astrocyte"       = "#7E6148",
  "Endothelial"     = "#FFDC91"
)

celltype_colors_val <- c(
  "Malignant"       = "#E64B35",
  "TAM"             = "#4DBBD5",
  "Microglia"       = "#00A087",
  "CD4_T"           = "#3C5488",
  "CD8_T"           = "#F39B7F",
  "Oligodendrocyte" = "#B09C85",
  "Astrocyte"       = "#7E6148",
  "Endothelial"     = "#FFDC91"
)

###############################################################################
# 1. Discovery set figures
###############################################################################
message("=== Discovery Set Figures ===")

message("Loading discovery Seurat object...")
seu_disc <- readRDS(file.path(PROJECT_DIR, "data", "processed", "seu_upr_scored.rds"))
DefaultAssay(seu_disc) <- "SCT"

# --- 1a. FeaturePlot: all genes on UMAP ---
message("  FeaturePlot...")
fp_list <- list()
for (g in goi) {
  fp_list[[g]] <- FeaturePlot(seu_disc, features = g, order = TRUE,
                                cols = c("lightgrey", "darkred")) +
    theme_pub +
    ggtitle(g) +
    theme(legend.position = "right")
}

p_fp_discovery <- wrap_plots(fp_list, ncol = 3) +
  plot_annotation(
    title = "GSE131928 Discovery: BLOC1S1, CASP4, SLC7A5 Expression",
    subtitle = sprintf("SCT-normalized, %d cells", ncol(seu_disc)),
    theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
  )

ggsave(file.path(FIG_DIR, "Fig_B1_discovery_featureplot.pdf"), p_fp_discovery,
       width = 18, height = 6)

# --- 1b. Split FeaturePlot (all 3 genes + cell types) ---
# UMAP colored by cell type (for reference)
p_umap_ct <- DimPlot(seu_disc, group.by = "celltype", cols = celltype_colors_disc) +
  theme_pub + ggtitle(sprintf("Cell Types (n=%d cells)", ncol(seu_disc))) +
  theme(legend.position = "right")

ggsave(file.path(FIG_DIR, "Fig_B2_discovery_umap_celltype.pdf"), p_umap_ct,
       width = 10, height = 7)

# --- 1c. Violin plots by cell type ---
message("  Violin plots...")
vln_list <- list()
for (g in goi) {
  expr_df <- data.frame(
    expression = FetchData(seu_disc, vars = g)[, g],
    celltype   = seu_disc$celltype
  )

  # Cell counts per group
  ct_counts <- table(expr_df$celltype)
  ct_labels <- paste0(names(ct_counts), "\n(n=", as.numeric(ct_counts), ")")
  names(ct_labels) <- names(ct_counts)

  vln_list[[g]] <- ggplot(expr_df, aes(x = celltype, y = expression, fill = celltype)) +
    geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
    geom_boxplot(width = 0.08, fill = "white", outlier.size = 0.2, alpha = 0.5) +
    scale_fill_manual(values = celltype_colors_disc, guide = "none") +
    scale_x_discrete(labels = ct_labels) +
    theme_pub +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          legend.position = "none") +
    labs(x = "", y = "SCT Expression", title = g)
}

p_vln_discovery <- wrap_plots(vln_list, ncol = 1) +
  plot_annotation(
    title = "GSE131928 Discovery: Gene Expression by Cell Type",
    subtitle = sprintf("Cell counts: %s",
                       paste(names(ct_counts), "=", as.numeric(ct_counts), collapse = ", ")),
    theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
  )

ggsave(file.path(FIG_DIR, "Fig_B3_discovery_violin.pdf"), p_vln_discovery,
       width = 12, height = 14)

# --- 1d. DotPlot ---
message("  DotPlot...")
p_dot <- DotPlot(seu_disc, features = goi, group.by = "celltype",
                 assay = "SCT", scale = TRUE) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  RotatedAxis() +
  ggtitle(sprintf("GSE131928 Discovery: DotPlot (n=%d cells)", ncol(seu_disc)))

ggsave(file.path(FIG_DIR, "Fig_B4_discovery_dotplot.pdf"), p_dot,
       width = 8, height = 5)

###############################################################################
# 2. Validation set figures
###############################################################################
message("=== Validation Set Figures ===")

message("Loading validation Seurat object...")
seu_val <- readRDS(file.path(PROJECT_DIR, "results", "GSE182109_validation", "gse182109_seu.rds"))
DefaultAssay(seu_val) <- "SCT"

# --- 2a. FeaturePlot ---
message("  FeaturePlot...")
fp_val_list <- list()
for (g in goi) {
  fp_val_list[[g]] <- FeaturePlot(seu_val, features = g, order = TRUE,
                                    cols = c("lightgrey", "darkred")) +
    theme_pub +
    ggtitle(g) +
    theme(legend.position = "right")
}

p_fp_validation <- wrap_plots(fp_val_list, ncol = 3) +
  plot_annotation(
    title = "GSE182109 Validation: BLOC1S1, CASP4, SLC7A5 Expression",
    subtitle = sprintf("SCT-normalized, %d cells, %d samples",
                       ncol(seu_val), length(unique(seu_val$sample_id))),
    theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
  )

ggsave(file.path(FIG_DIR, "Fig_C1_validation_featureplot.pdf"), p_fp_validation,
       width = 18, height = 6)

# --- 2b. Split FeaturePlot per gene ---
for (g in goi) {
  p_split <- FeaturePlot(seu_val, features = g, split.by = "tumor_type",
                          order = TRUE, cols = c("lightgrey", "darkred"), ncol = 2) +
    plot_annotation(
      title = sprintf("GSE182109: %s by Tumor Type", g),
      theme = theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
    ) & theme_pub

  ggsave(file.path(FIG_DIR, sprintf("Fig_C2_validation_%s_split_tumor.pdf", g)),
         p_split, width = 12, height = 6)
}

# --- 2c. UMAP cell type reference ---
p_umap_val <- DimPlot(seu_val, group.by = "cell_type", cols = celltype_colors_val) +
  theme_pub +
  ggtitle(sprintf("GSE182109: Cell Types (n=%d cells)", ncol(seu_val))) +
  theme(legend.position = "right")

ggsave(file.path(FIG_DIR, "Fig_C3_validation_umap_celltype.pdf"), p_umap_val,
       width = 10, height = 7)

# --- 2d. Violin plots by cell type ---
message("  Violin plots...")
vln_val_list <- list()
for (g in goi) {
  expr_df <- data.frame(
    expression = FetchData(seu_val, vars = g)[, g],
    celltype   = seu_val$cell_type
  )

  ct_counts_v <- table(expr_df$celltype)
  ct_labels_v <- paste0(names(ct_counts_v), "\n(n=", format(as.numeric(ct_counts_v), big.mark=","), ")")
  names(ct_labels_v) <- names(ct_counts_v)

  vln_val_list[[g]] <- ggplot(expr_df, aes(x = celltype, y = expression, fill = celltype)) +
    geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
    geom_boxplot(width = 0.08, fill = "white", outlier.size = 0.2, alpha = 0.5) +
    scale_fill_manual(values = celltype_colors_val, guide = "none") +
    scale_x_discrete(labels = ct_labels_v) +
    theme_pub +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          legend.position = "none") +
    labs(x = "", y = "SCT Expression", title = g)
}

p_vln_validation <- wrap_plots(vln_val_list, ncol = 1) +
  plot_annotation(
    title = "GSE182109 Validation: Gene Expression by Cell Type",
    subtitle = sprintf("SCT expression, %d cells across %d samples",
                       ncol(seu_val), length(unique(seu_val$sample_id))),
    theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
  )

ggsave(file.path(FIG_DIR, "Fig_C4_validation_violin.pdf"), p_vln_validation,
       width = 12, height = 14)

# --- 2e. DotPlot ---
message("  DotPlot...")
p_dot_val <- DotPlot(seu_val, features = goi, group.by = "cell_type",
                     assay = "SCT", scale = TRUE) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  RotatedAxis() +
  ggtitle(sprintf("GSE182109 Validation: DotPlot (n=%d cells)", ncol(seu_val)))

ggsave(file.path(FIG_DIR, "Fig_C5_validation_dotplot.pdf"), p_dot_val,
       width = 8, height = 5)

# --- 2f. Violin split by tumor type (ndGBM vs rGBM) ---
message("  Split violin by tumor type...")
for (g in goi) {
  expr_df <- data.frame(
    expression = FetchData(seu_val, vars = g)[, g],
    celltype   = seu_val$cell_type,
    tumor_type = seu_val$tumor_type
  )

  p_split_vln <- ggplot(expr_df, aes(x = celltype, y = expression, fill = tumor_type)) +
    geom_violin(scale = "width", trim = TRUE, alpha = 0.7, position = position_dodge(0.9)) +
    geom_boxplot(width = 0.15, position = position_dodge(0.9),
                 outlier.size = 0.2, alpha = 0.5) +
    scale_fill_manual(values = c("ndGBM" = "#4DBBD5", "rGBM" = "#E64B35")) +
    theme_pub +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
    labs(x = "", y = "SCT Expression",
         title = sprintf("GSE182109: %s by Cell Type and Tumor Type", g),
         fill = "Tumor Type")

  ggsave(file.path(FIG_DIR, sprintf("Fig_C6_validation_%s_split_violin.pdf", g)),
         p_split_vln, width = 12, height = 5)
}

###############################################################################
# 3. UPR/ALR correlation summary figure
###############################################################################
message("=== Correlation Summary Figure ===")

# Read correlation results
disc_cor <- read.csv(file.path(OUT_DIR, "discovery_singlecell_correlations.csv"))
val_cor  <- read.csv(file.path(OUT_DIR, "validation_singlecell_correlations.csv"))

# Filter to key non-circular scores only
score_labels <- c("IRE1_XBP1_nc" = "IRE1-XBP1\n(-BLOC1S1)",
                  "PERK_ATF4_nc"  = "PERK-ATF4",
                  "ATF6_nc"       = "ATF6",
                  "UPR_broad_nc"  = "UPR broad\n(-BLOC1S1,-CASP4)",
                  "ALR_score"     = "ALR")
target_scores <- c("IRE1_XBP1_nc", "PERK_ATF4_nc", "ATF6_nc", "UPR_broad_nc", "ALR_score")

disc_cor_key <- disc_cor %>%
  filter(circularity_note %in% c("non_circular", "non_circular__genes_removed") & score %in% target_scores)
disc_cor_key$score_label <- score_labels[disc_cor_key$score]

val_cor_key <- val_cor %>%
  filter(circularity_note %in% c("non_circular", "non_circular__genes_removed") & score %in% target_scores)
val_cor_key$score_label <- score_labels[val_cor_key$score]

# Combined bar chart of Spearman rho
cor_plot_data <- rbind(
  disc_cor_key %>% mutate(dataset = "Discovery (GSE131928)"),
  val_cor_key %>% mutate(dataset = "Validation (GSE182109)")
)
cor_plot_data$score_label <- factor(cor_plot_data$score_label,
  levels = unname(score_labels[target_scores]))

p_cor_bar <- ggplot(cor_plot_data, aes(x = score_label, y = spearman_rho, fill = gene)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_fill_manual(values = c("BLOC1S1" = "#E64B35", "CASP4" = "#4DBBD5")) +
  facet_wrap(~ dataset, ncol = 1) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  labs(x = "", y = "Spearman rho (single-cell)",
       title = "BLOC1S1 & CASP4 vs UPR/ALR Scores",
       subtitle = "Non-circular scores only (circular genes removed). Correlation is not causation.",
       fill = "Gene")

ggsave(file.path(FIG_DIR, "Fig_D1_correlation_summary.pdf"), p_cor_bar,
       width = 10, height = 7)

# Read pseudobulk correlations
disc_pb <- read.csv(file.path(OUT_DIR, "discovery_pseudobulk_correlations.csv"))
val_pb  <- read.csv(file.path(OUT_DIR, "validation_pseudobulk_correlations.csv"))

# Focus on malignant pseudobulk correlations (most relevant)
pb_score_labels <- c("IRE1_XBP1_nc_mean" = "IRE1-XBP1\n(clean)",
                     "PERK_ATF4_nc_mean"  = "PERK-ATF4",
                     "ATF6_nc_mean"       = "ATF6",
                     "UPR_broad_nc_mean"  = "UPR broad\n(clean)",
                     "ALR_score"          = "ALR")
pb_target_scores <- names(pb_score_labels)

disc_pb_mal <- disc_pb %>%
  filter(cell_type == "Malignant" & circularity_note %in% c("non_circular", "non_circular__genes_removed") &
         score %in% pb_target_scores)
disc_pb_mal$score_label <- pb_score_labels[disc_pb_mal$score]
disc_pb_mal <- disc_pb_mal %>% rename(n_replicates = n_patients)

val_pb_mal <- val_pb %>%
  filter(cell_type == "Malignant" & circularity_note %in% c("non_circular", "non_circular__genes_removed") &
         score %in% pb_target_scores)
val_pb_mal$score_label <- pb_score_labels[val_pb_mal$score]
val_pb_mal <- val_pb_mal %>% rename(n_replicates = n_samples)

pb_plot_data <- rbind(
  disc_pb_mal %>% mutate(dataset = "Discovery (GSE131928)"),
  val_pb_mal %>% mutate(dataset = "Validation (GSE182109)")
)
pb_plot_data$score_label <- factor(pb_plot_data$score_label,
  levels = unname(pb_score_labels[pb_target_scores]))

p_pb_cor <- ggplot(pb_plot_data,
                   aes(x = score_label, y = spearman_rho, fill = gene)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_fill_manual(values = c("BLOC1S1" = "#E64B35", "CASP4" = "#4DBBD5")) +
  facet_wrap(~ dataset, ncol = 1) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  labs(x = "", y = "Spearman rho (pseudobulk, Malignant)",
       title = "Pseudobulk: BLOC1S1 & CASP4 vs UPR/ALR (Malignant cells)",
       subtitle = "Patient/sample-level aggregation. Non-circular scores only.",
       fill = "Gene")

ggsave(file.path(FIG_DIR, "Fig_D2_pseudobulk_correlation_summary.pdf"), p_pb_cor,
       width = 10, height = 7)

###############################################################################
# 4. Cell-type expression heatmap summary
###############################################################################
message("=== Cell-type heatmap ===")

disc_expr <- read.csv(file.path(OUT_DIR, "discovery_celltype_expression.csv"))
val_expr  <- read.csv(file.path(OUT_DIR, "validation_celltype_expression.csv"))

# Merge and plot as comparison
expr_merged <- rbind(
  disc_expr %>% select(gene, cell_type, mean_expr) %>% mutate(dataset = "Discovery"),
  val_expr  %>% select(gene, cell_type, mean_expr) %>% mutate(dataset = "Validation")
)

p_heatmap <- ggplot(expr_merged, aes(x = cell_type, y = gene, fill = mean_expr)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.3f", mean_expr)), size = 2.5) +
  scale_fill_gradient(low = "white", high = "darkred") +
  facet_wrap(~ dataset, ncol = 1) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "", y = "", fill = "Mean SCT\nexpression",
       title = "Cross-dataset Gene Expression by Cell Type")

ggsave(file.path(FIG_DIR, "Fig_D3_expression_heatmap.pdf"), p_heatmap,
       width = 12, height = 6)

message("\n=== All figures saved to: ", FIG_DIR, " ===")

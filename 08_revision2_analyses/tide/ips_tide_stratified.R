###############################################################################
# ips_tide_stratified.R
# IPS (primary) + TIDE (supplementary) stratified by UPR subtype / risk group / IDH.
# Output: results/revision2_tide/
###############################################################################

source("00_setup/config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# ---- Load data ----
load(file.path(DATA_PROC, "consensus_clustering_results.RData"))
load(file.path(DATA_PROC, "risk_model_final.RData"))
load(file.path(DATA_PROC, "clinical_characterization_results.RData"))
load(file.path(DATA_PROC, "tcga_glioma_expression.RData"))

set.seed(SEED)

OUT_DIR <- file.path(RES_DIR, "revision2_tide")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- Build master table ----
rg_df <- data.frame(
  barcode = names(risk_group_train),
  risk_group = as.character(risk_group_train),
  stringsAsFactors = FALSE
)
master <- merge(cluster_df, rg_df, by = "barcode", all = TRUE)
master <- merge(master, heatmap_data[, c("barcode", "IDH_status")], by = "barcode", all.x = TRUE)
master <- master[!is.na(master$IDH_status) & master$IDH_status %in% c("WT", "Mutant"), ]
master <- master[master$barcode %in% colnames(expr_tpm_symbol), ]
master <- master[!is.na(master$risk_group), ]

subtype_vec <- setNames(master$UPR_subtype, master$barcode)
risk_vec    <- setNames(master$risk_group, master$barcode)
idh_vec     <- setNames(master$IDH_status, master$barcode)

cat(sprintf("Master table: %d samples (IDH-WT=%d, IDH-Mut=%d)\n",
  nrow(master), sum(master$IDH_status=="WT"), sum(master$IDH_status=="Mutant")))

# ============================================================================
# READING 1: IPS (Immunophenoscore) — PRE-COMPUTED, stratify only
# ============================================================================
cat("\n============================================================\n")
cat("READING 1: IPS (Immunophenoscore) stratified analysis\n")
cat("============================================================\n")

ips <- read.csv(file.path(RES_DIR, "ips_scores.csv"), stringsAsFactors = FALSE)
ips <- merge(ips, master[, c("barcode", "UPR_subtype", "IDH_status")], by = "barcode", all = FALSE)

cat(sprintf("IPS samples with IDH: %d (WT=%d, Mut=%d)\n",
  nrow(ips), sum(ips$IDH_status=="WT"), sum(ips$IDH_status=="Mutant")))

# Helper: compare IPS by grouping variable within a stratum
ips_compare <- function(data, group_var, stratum_name) {
  data <- data[!is.na(data[[group_var]]), ]
  groups <- unique(data[[group_var]])
  if (length(groups) < 2) return(NULL)

  metrics <- c("IPS", "MHC", "Effector", "Suppressor", "Checkpoint")
  res <- data.frame()
  for (m in metrics) {
    vals <- split(data[[m]], data[[group_var]])
    meds <- sapply(vals, median)
    if (length(groups) == 2 && all(sapply(vals, length) >= 2)) {
      wp <- wilcox.test(vals[[1]], vals[[2]])$p.value
    } else {
      wp <- tryCatch(kruskal.test(data[[m]] ~ as.factor(data[[group_var]]))$p.value,
                     error = function(e) NA_real_)
    }
    row <- data.frame(
      metric = m,
      median_high = ifelse("High" %in% names(meds), meds["High"],
                     ifelse("UPR-high-risk" %in% names(meds), meds["UPR-high-risk"], NA_real_)),
      median_low = ifelse("Low" %in% names(meds), meds["Low"],
                    ifelse("UPR-favorable" %in% names(meds), meds["UPR-favorable"], NA_real_)),
      p_value = wp,
      stringsAsFactors = FALSE
    )
    res <- rbind(res, row)
  }
  res$padj <- p.adjust(res$p_value, method = "BH")
  res$stratum <- stratum_name
  res$group_var <- group_var
  res$n <- nrow(data)
  for (g in groups) {
    res[[paste0("n_", g)]] <- sum(data[[group_var]] == g)
  }
  return(res)
}

ips_list <- list()

# By UPR subtype
for (st in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
  d <- if (st == "Full cohort") ips else ips[ips$IDH_status == ifelse(st == "IDH-WT", "WT", "Mutant"), ]
  r <- ips_compare(d, "UPR_subtype", st)
  if (!is.null(r)) ips_list[[length(ips_list) + 1]] <- r
}

# By risk group
for (st in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
  d <- if (st == "Full cohort") ips else ips[ips$IDH_status == ifelse(st == "IDH-WT", "WT", "Mutant"), ]
  r <- ips_compare(d, "risk_group", st)
  if (!is.null(r)) ips_list[[length(ips_list) + 1]] <- r
}

ips_results <- dplyr::bind_rows(ips_list)

cat("\nIPS results (significant at padj < 0.05):\n")
ips_sig <- ips_results[ips_results$padj < FDR_CUTOFF & !is.na(ips_results$padj), ]
print(ips_sig, row.names = FALSE)

write.csv(ips_results, file.path(OUT_DIR, "ips_stratified_comparison.csv"), row.names = FALSE)

# Focus on composite IPS score
cat("\n--- Composite IPS by UPR subtype ---\n")
ips_up <- ips_results[ips_results$metric == "IPS" & ips_results$group_var == "UPR_subtype", ]
print(ips_up[, c("stratum", "median_high", "median_low", "p_value", "padj", "n")], row.names = FALSE)

cat("\n--- Composite IPS by risk group ---\n")
ips_rg <- ips_results[ips_results$metric == "IPS" & ips_results$group_var == "risk_group", ]
print(ips_rg[, c("stratum", "median_high", "median_low", "p_value", "padj", "n")], row.names = FALSE)

# ============================================================================
# READING 2: TIDE via tidepy (Python) — supplementary
# ============================================================================
cat("\n============================================================\n")
cat("READING 2: TIDE via tidepy v1.3.9 (cancer_type='Other')\n")
cat("============================================================\n")

# TIDE input is already log2(TPM+1) row-mean-centered; use ignore_norm=TRUE
tide_input <- file.path(RES_DIR, "tide_input.txt")

if (!file.exists(tide_input)) {
  cat("ERROR: TIDE input file not found:", tide_input, "\n")
  cat("TIDE computation SKIPPED.\n")
} else {
  cat("Running TIDE via tidepy...\n")

  # Use reticulate to call tidepy
  tide_ok <- FALSE
  tryCatch({
    library(reticulate)

    # Force use of the python3 with tidepy installed
    use_python(Sys.which("python3"), required = TRUE)

    # TIDE function is in tidepy.pred submodule (v1.3.9)
    tidepy_module <- import("tidepy")
    tide_func <- tidepy_module$pred$TIDE
    pd <- import("pandas")

    cat(sprintf("tidepy version: %s\n", tidepy_module$`__version__`))

    # Read input matrix
    tide_mat <- read.table(tide_input, header = TRUE, row.names = 1,
                           sep = "\t", check.names = FALSE)
    cat(sprintf("TIDE input: %d genes x %d samples\n", nrow(tide_mat), ncol(tide_mat)))

    # Convert to pandas DataFrame
    tide_mat_py <- r_to_py(tide_mat)

    # Run TIDE with cancer='Other'
    cat("Running tidepy.pred.TIDE(expression, cancer='Other', ignore_norm=True)...\n")
    tide_result <- tide_func(
      expression = tide_mat_py,
      cancer = "Other",
      ignore_norm = TRUE  # input already log2+1 row-mean-centered
    )

    # Convert back to R
    tide_df <- py_to_r(tide_result)
    cat(sprintf("TIDE results: %d samples x %d columns\n", nrow(tide_df), ncol(tide_df)))
    cat("TIDE columns:", paste(colnames(tide_df), collapse = ", "), "\n")

    # Merge with master metadata
    tide_df$barcode <- rownames(tide_df)
    tide_merged <- merge(tide_df, master[, c("barcode", "UPR_subtype", "risk_group", "IDH_status")],
                          by = "barcode", all = FALSE)

    cat(sprintf("TIDE+metadata merged: %d samples\n", nrow(tide_merged)))

    # Save full TIDE results
    write.csv(tide_merged, file.path(OUT_DIR, "tide_full_results.csv"), row.names = FALSE)

    # ---- Stratified comparison of TIDE scores ----
    tide_metrics <- c("TIDE", "Dysfunction", "Exclusion")

    tide_compare <- function(data, group_var, metric, stratum_name) {
      data <- data[!is.na(data[[group_var]]), ]
      groups <- unique(data[[group_var]])
      if (length(groups) != 2) return(NULL)
      vals <- split(data[[metric]], data[[group_var]])
      if (any(sapply(vals, length) < 2)) return(NULL)

      meds <- sapply(vals, median)
      wp <- wilcox.test(vals[[1]], vals[[2]])$p.value

      data.frame(
        metric = metric,
        median_high = meds[ifelse("High" %in% names(meds), "High", "UPR-high-risk")],
        median_low  = meds[ifelse("Low" %in% names(meds), "Low", "UPR-favorable")],
        p_value = wp,
        stratum = stratum_name,
        group_var = group_var,
        n = nrow(data),
        stringsAsFactors = FALSE
      )
    }

    tide_results <- data.frame()

    for (gv in c("UPR_subtype", "risk_group")) {
      for (st in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
        d <- if (st == "Full cohort") tide_merged else
          tide_merged[tide_merged$IDH_status == ifelse(st == "IDH-WT", "WT", "Mutant"), ]
        for (m in tide_metrics) {
          r <- tide_compare(d, gv, m, st)
          if (!is.null(r)) tide_results <- rbind(tide_results, r)
        }
      }
    }

    # BH correction within each stratum-group_var combination
    tide_results <- tide_results %>%
      group_by(stratum, group_var) %>%
      mutate(padj = p.adjust(p_value, method = "BH")) %>%
      ungroup()

    cat("\nTIDE stratified results (padj < 0.05):\n")
    tide_sig <- tide_results[tide_results$padj < FDR_CUTOFF & !is.na(tide_results$padj), ]
    if (nrow(tide_sig) > 0) {
      print(as.data.frame(tide_sig), row.names = FALSE)
    } else {
      cat("  No significant TIDE differences after BH correction.\n")
    }

    # Full table for reference
    cat("\nAll TIDE comparisons:\n")
    print(as.data.frame(tide_results), row.names = FALSE)

    write.csv(tide_results, file.path(OUT_DIR, "tide_stratified_comparison.csv"), row.names = FALSE)
    tide_ok <- TRUE

  }, error = function(e) {
    cat("TIDE computation ERROR:", e$message, "\n")
  })

  if (!tide_ok) {
    cat("\nTIDE computation failed. See error above. Writing placeholder.\n")
    writeLines(c(
      "TIDE computation failed.",
      paste("Error:", if(exists("e")) e$message else "unknown"),
      "tidepy version: 1.3.9",
      "cancer_type attempted: 'Other'",
      "Input file: results/tide_input.txt"
    ), file.path(OUT_DIR, "TIDE_FAILURE_LOG.txt"))
  }
}

# ============================================================================
# IPS-TIDE consistency check
# ============================================================================
cat("\n============================================================\n")
cat("IPS-TIDE consistency check\n")
cat("============================================================\n")

if (exists("tide_merged") && nrow(tide_merged) > 0) {
  # Merge IPS and TIDE
  ips_tide <- merge(
    ips[, c("barcode", "IPS", "MHC", "Effector", "Suppressor", "Checkpoint", "UPR_subtype", "risk_group", "IDH_status")],
    tide_merged[, c("barcode", "TIDE", "Dysfunction", "Exclusion", "Responder")],
    by = "barcode", all = FALSE
  )

  cat(sprintf("IPS-TIDE merged: %d samples\n", nrow(ips_tide)))

  # Spearman correlation between IPS and TIDE
  ips_tide_cor <- cor.test(ips_tide$IPS, ips_tide$TIDE, method = "spearman")
  cat(sprintf("IPS vs TIDE Spearman rho = %.3f, p = %.2e\n",
    ips_tide_cor$estimate, ips_tide_cor$p.value))

  # Direction check: per UPR subtype group, is IPS higher → TIDE lower (more responsive)?
  for (gv in c("UPR_subtype", "risk_group")) {
    for (st in c("Full cohort", "IDH-WT", "IDH-Mutant")) {
      d <- if (st == "Full cohort") ips_tide else
        ips_tide[ips_tide$IDH_status == ifelse(st == "IDH-WT", "WT", "Mutant"), ]
      if (nrow(d) < 10) next

      grps <- sort(unique(d[[gv]]))
      if (length(grps) != 2) next

      ips_m <- tapply(d$IPS, d[[gv]], median)
      tide_m <- tapply(d$TIDE, d[[gv]], median)

      ips_dir <- if(ips_m[2] > ips_m[1]) "HIGHER" else "LOWER"
      tide_dir <- if(tide_m[2] > tide_m[1]) "HIGHER" else "LOWER"

      # Higher IPS = better response → should have LOWER TIDE (better response)
      consistent <- (ips_dir == "HIGHER" && tide_dir == "LOWER") ||
                     (ips_dir == "LOWER" && tide_dir == "HIGHER")

      cat(sprintf("%s by %s (%s): IPS %s in %s (%.3f vs %.3f), TIDE %s (%.3f vs %.3f) → %s\n",
        st, gv, paste(grps, collapse=" vs "),
        ips_dir, grps[2], ips_m[2], ips_m[1],
        tide_dir, tide_m[2], tide_m[1],
        if(consistent) "CONSISTENT" else "INCONSISTENT"
      ))
    }
  }

  write.csv(ips_tide, file.path(OUT_DIR, "ips_tide_merged.csv"), row.names = FALSE)
} else {
  cat("TIDE data not available for IPS-TIDE consistency check.\n")
}

cat("\n=== All analyses complete. Results saved to:", OUT_DIR, "===\n")

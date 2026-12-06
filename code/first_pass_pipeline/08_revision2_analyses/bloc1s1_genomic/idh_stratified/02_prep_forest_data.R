###############################################################################
# 02_prep_forest_data.R
# Prepare forest plot data for IDH-stratified meta-analysis
###############################################################################
library(dplyr)

OUT_DIR <- "results/revision2_bloc1s1_genomic/idh_stratified"

load(file.path(OUT_DIR, "idh_stratified_meta_objects.RData"))

# Combine per-cohort + meta estimates into one table per gene
# Format: gene, idh, cohort (with "Pooled" as meta row), n, n_events, HR, HR_lower, HR_upper, p
# For forest plot: we need coef (logHR) and SE

forest_data <- per_cohort_out %>%
  dplyr::mutate(
    logHR = log(HR),
    SE = (log(HR_upper) - log(HR_lower)) / (2 * 1.96),
    cohort_label = paste0(cohort, " (n=", n, ", ev=", n_events, ")")
  ) %>%
  dplyr::select(gene, idh, cohort, cohort_label, n, n_events, HR, HR_lower, HR_upper, logHR, SE, p)

# Add meta (pooled) rows
for (i in seq_len(nrow(strat_meta))) {
  r <- strat_meta[i, ]
  forest_data <- rbind(forest_data, data.frame(
    gene = r$gene, idh = r$idh, cohort = "Pooled",
    cohort_label = paste0("Pooled (k=", r$n_cohorts, ", n=", r$n_total, ", ev=", r$n_events, ")"),
    n = r$n_total, n_events = r$n_events,
    HR = r$pooled_HR, HR_lower = r$pooled_HR_lower, HR_upper = r$pooled_HR_upper,
    logHR = log(r$pooled_HR),
    SE = (log(r$pooled_HR_upper) - log(r$pooled_HR_lower)) / (2 * 1.96),
    p = r$pooled_p,
    stringsAsFactors = FALSE
  ))
}

# Sort: Pooled first, then cohorts; Mutant first then Wildtype
forest_data <- forest_data %>%
  dplyr::mutate(sort_order = ifelse(cohort == "Pooled", 0, 1)) %>%
  dplyr::arrange(gene, idh, sort_order, cohort)

write.csv(forest_data,
          file.path(OUT_DIR, "forest_plot_data.csv"),
          row.names = FALSE)

cat("Forest plot data prepared:", nrow(forest_data), "rows\n")
print(forest_data[, c("gene","idh","cohort","HR","HR_lower","HR_upper","p")], row.names=FALSE)

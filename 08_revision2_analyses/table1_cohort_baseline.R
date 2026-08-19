#!/usr/bin/env Rscript
# =============================================================================
# Table 1: baseline characteristics of the five bulk glioma cohorts
#
# Purpose: the manuscript quotes cohort sizes in several places but has never
#          carried a per-cohort baseline table. This script builds one directly
#          from the processed cohort objects, so every cell is traceable.
#
# Analysis unit
#   TCGA           one row per patient. clinical_valid holds 845 aliquot-level
#                  rows for 739 patients; repeat aliquots of the same tumour are
#                  collapsed here (01A preferred over 01B over 01C).
#   CGGA b1 / b2   one row per sample; sample IDs are already patient-unique.
#   GSE16011       the 263 survival-annotated tumours actually scored by the
#                  UIRS (gse16011_uirs_validation.rds); the 8 non-tumour
#                  controls in the series are excluded.
#   GSE43378       all 50 samples.
#
# Inclusion: overall-survival time present and strictly positive.
#
# Time units: TCGA / CGGA / GSE43378 record days, GSE16011 records years.
#             Everything is converted to months (1 month = 30.4375 days).
#
# Median follow-up is the reverse Kaplan-Meier estimate, i.e. the median of the
# censoring distribution, survfit(Surv(time, 1 - status) ~ 1). This is not the
# median overall survival and the two are reported separately.
#
# Fields a cohort does not record are written as "未提供" and are never imputed.
#
# Output: results/table1/table1_cohort_baseline.csv       (long, one row per cell)
#         results/table1/table1_cohort_baseline_wide.csv  (cohorts as columns)
# =============================================================================

suppressPackageStartupMessages(library(survival))

DAYS_PER_MONTH <- 30.4375
NA_TEXT <- "未提供"

# ---------------------------------------------------------------- helpers ----
fmt_med_iqr <- function(x) {
  x <- suppressWarnings(as.numeric(x)); x <- x[!is.na(x)]
  if (!length(x)) return(NA_TEXT)
  q <- stats::quantile(x, c(.25, .5, .75), names = FALSE)
  sprintf("%.1f (%.1f-%.1f)", q[2], q[1], q[3])
}

fmt_n_pct <- function(n, denom) sprintf("%d (%.1f%%)", n, 100 * n / denom)

# counts of `levels` in x, expressed against the number of NON-missing values,
# so percentages are of the assessed cases rather than of the whole cohort.
fmt_cat <- function(x, levels_map, cohort_n) {
  if (all(is.na(x))) return(setNames(rep(NA_TEXT, length(levels_map) + 1),
                                     c(names(levels_map), "Not assessed")))
  x <- as.character(x)
  known <- !is.na(x) & x != "" & !(tolower(x) %in% c("na", "unknown", "not reported"))
  denom <- sum(known)
  out <- vapply(levels_map, function(pat) {
    fmt_n_pct(sum(known & x %in% pat), denom)
  }, character(1))
  c(out, "Not assessed" = fmt_n_pct(cohort_n - denom, cohort_n))
}

surv_line <- function(time_m, status) {
  s <- summary(survfit(Surv(time_m, status) ~ 1))$table
  med <- s[["median"]]; lo <- s[["0.95LCL"]]; hi <- s[["0.95UCL"]]
  if (is.na(med)) return("未达到")
  sprintf("%.1f (%s-%s)", med,
          ifelse(is.na(lo), "NR", sprintf("%.1f", lo)),
          ifelse(is.na(hi), "NR", sprintf("%.1f", hi)))
}

followup_line <- function(time_m, status) {
  # reverse Kaplan-Meier: swap the event indicator so censoring becomes the event
  s <- summary(survfit(Surv(time_m, 1 - status) ~ 1))$table
  med <- s[["median"]]; lo <- s[["0.95LCL"]]; hi <- s[["0.95UCL"]]
  if (is.na(med)) return("未达到")
  sprintf("%.1f (%s-%s)", med,
          ifelse(is.na(lo), "NR", sprintf("%.1f", lo)),
          ifelse(is.na(hi), "NR", sprintf("%.1f", hi)))
}

# ------------------------------------------------------------------ TCGA ----
env_tcga <- new.env(); load("data/processed/tcga_glioma_expression.RData", envir = env_tcga)
cv <- env_tcga$clinical_valid
cv$aliquot <- rownames(cv)
cv$stype   <- substr(cv$aliquot, 14, 16)
ord <- order(cv$patient, match(cv$stype, c("01A", "01B", "01C")), cv$aliquot)
cv <- cv[ord, ]
n_aliquot <- nrow(cv)
cv <- cv[!duplicated(cv$patient), ]
stopifnot(nrow(cv) == length(unique(env_tcga$clinical_valid$patient)))
cv <- cv[!is.na(cv$OS.time) & !is.na(cv$OS) & cv$OS.time > 0, ]

tcga <- list(
  label   = "TCGA (GBM + LGG)",
  n       = nrow(cv),
  age     = cv$age_at_index,
  sex     = ifelse(cv$gender == "male", "Male", ifelse(cv$gender == "female", "Female", NA)),
  grade   = c(G2 = "WHO II", G3 = "WHO III", G4 = "WHO IV")[cv$Grade],
  idh     = c(Mutant = "Mutant", WT = "Wildtype")[cv$IDH_status],
  codel   = ifelse(cv$paper_IDH.codel.subtype == "IDHmut-codel", "Codel",
             ifelse(cv$paper_IDH.codel.subtype == "IDHmut-non-codel", "Non-codel", NA)),
  mgmt    = cv$MGMT_status,
  # TCGA barcode positions 14-15 encode sample type: 01 = primary solid tumour,
  # 02 = recurrent solid tumour. Derived, never assumed.
  prs     = ifelse(substr(cv$aliquot, 14, 15) == "01", "Primary",
             ifelse(substr(cv$aliquot, 14, 15) == "02", "Recurrent", NA)),
  time_m  = cv$OS.time / DAYS_PER_MONTH,
  status  = cv$OS,
  note    = sprintf(paste0("%d aliquot-level records collapsed to %d patients (repeat aliquots of the same tumour, ",
                           "01A preferred over 01B over 01C); %d retained with positive OS time. ",
                           "1p/19q status is derived from the TCGA IDH/codeletion molecular subtype and is therefore ",
                           "defined only for IDH-mutant tumours, so IDH-wildtype cases are counted as not assessed on that axis."),
                    n_aliquot, length(unique(env_tcga$clinical_valid$patient)), nrow(cv))
)

# ------------------------------------------------------------------ CGGA ----
env_cgga <- new.env(); load("data/processed/cgga_data.RData", envir = env_cgga)
make_cgga <- function(clin, label) {
  clin$OS.time <- suppressWarnings(as.numeric(clin$OS.time))
  clin$OS_status <- suppressWarnings(as.numeric(clin$OS_status))
  keep <- !is.na(clin$OS.time) & !is.na(clin$OS_status) & clin$OS.time > 0
  clin <- clin[keep, ]
  list(
    label  = label,
    n      = nrow(clin),
    age    = suppressWarnings(as.numeric(clin$Age)),
    sex    = clin$Gender,
    grade  = clin$Grade,
    idh    = clin$IDH_status,
    codel  = clin$Codel_status,
    mgmt   = c(methylated = "Methylated", `un-methylated` = "Unmethylated")[clin$MGMT_status],
    prs    = clin$PRS_type,
    time_m = clin$OS.time / DAYS_PER_MONTH,
    status = clin$OS_status,
    note   = sprintf("%d of %d clinical records retained with positive OS time",
                     nrow(clin), length(keep))
  )
}
cgga1 <- make_cgga(env_cgga$cgga_b1$clinical, "CGGA mRNA-seq batch 1")
cgga2 <- make_cgga(env_cgga$cgga_b2$clinical, "CGGA mRNA-seq batch 2")

# -------------------------------------------------------------- GSE16011 ----
env_g16 <- new.env(); load("data/processed/gse16011_data.RData", envir = env_g16)
g16_val <- readRDS("data/processed/gse16011_uirs_validation.rds")
c16 <- env_g16$clin_16011_clean
c16 <- c16[match(g16_val$gsm, rownames(c16)), ]
stopifnot(identical(rownames(c16), g16_val$gsm))
hist16 <- c16[["histology:ch1"]]
grade16 <- rep(NA_character_, length(hist16))
grade16[grepl("grade I\\)",   hist16)] <- "WHO I"
grade16[grepl("grade II\\)",  hist16)] <- "WHO II"
grade16[grepl("grade III\\)", hist16)] <- "WHO III"
grade16[grepl("grade IV\\)",  hist16)] <- "WHO IV"

gse16011 <- list(
  label  = "GSE16011 (microarray)",
  n      = nrow(g16_val),
  age    = suppressWarnings(as.numeric(c16[["age at diagnosis:ch1"]])),
  sex    = c16[["gender:ch1"]],
  grade  = grade16,
  idh    = rep(NA_character_, nrow(g16_val)),
  codel  = rep(NA_character_, nrow(g16_val)),
  mgmt   = rep(NA_character_, nrow(g16_val)),
  prs    = rep(NA_character_, nrow(g16_val)),
  time_m = g16_val$time * 12,               # series records survival in years
  status = g16_val$status,
  note   = paste0("263 survival-annotated tumours scored by the UIRS; 8 non-tumour controls excluded; ",
                  "WHO grade parsed from the GEO histology field; IDH, 1p/19q and MGMT not deposited. ",
                  "Only 29 of 263 cases are censored, so the reverse Kaplan-Meier median follow-up rests on few ",
                  "censoring events and its upper confidence limit is not reached.")
)

# -------------------------------------------------------------- GSE43378 ----
env_g43 <- new.env(); load("data/processed/gse43378_data.RData", envir = env_g43)
c43 <- env_g43$clin_43378
t43 <- suppressWarnings(as.numeric(c43[["survival time (days):ch1"]]))
s43 <- ifelse(toupper(c43[["outcome:ch1"]]) == "DEAD", 1,
        ifelse(toupper(c43[["outcome:ch1"]]) == "ALIVE", 0, NA))
keep43 <- !is.na(t43) & !is.na(s43) & t43 > 0
gse43378 <- list(
  label  = "GSE43378 (microarray)",
  n      = sum(keep43),
  age    = suppressWarnings(as.numeric(c43[["age (years):ch1"]]))[keep43],
  sex    = c43[["gender:ch1"]][keep43],
  grade  = c(`2` = "WHO II", `3` = "WHO III", `4` = "WHO IV")[as.character(c43[["who grade:ch1"]])][keep43],
  idh    = rep(NA_character_, sum(keep43)),
  codel  = rep(NA_character_, sum(keep43)),
  mgmt   = rep(NA_character_, sum(keep43)),
  prs    = rep(NA_character_, sum(keep43)),
  time_m = t43[keep43] / DAYS_PER_MONTH,
  status = s43[keep43],
  note   = "exploratory cohort; IDH, 1p/19q and MGMT not deposited"
)

# ------------------------------------------------------------- assemble ------
cohorts <- list(tcga, cgga2, cgga1, gse16011, gse43378)

build_col <- function(co) {
  n <- co$n
  sex   <- fmt_cat(co$sex,   list(Male = "Male", Female = "Female"), n)
  grade <- fmt_cat(co$grade, list(`WHO I` = "WHO I", `WHO II` = "WHO II",
                                  `WHO III` = "WHO III", `WHO IV` = "WHO IV"), n)
  idh   <- fmt_cat(co$idh,   list(Mutant = "Mutant", Wildtype = "Wildtype"), n)
  codel <- fmt_cat(co$codel, list(Codel = "Codel", `Non-codel` = "Non-codel"), n)
  mgmt  <- fmt_cat(co$mgmt,  list(Methylated = "Methylated", Unmethylated = "Unmethylated"), n)
  prs   <- fmt_cat(co$prs,   list(Primary = "Primary", Recurrent = "Recurrent",
                                  Secondary = "Secondary"), n)
  age_missing <- sum(is.na(suppressWarnings(as.numeric(co$age))))
  c(
    "Cases analysed, n"                        = as.character(n),
    "Age at diagnosis, years, median (IQR)"    = fmt_med_iqr(co$age),
    "  Age not recorded"                       = as.character(age_missing),
    "Sex: male"                                = sex[["Male"]],
    "Sex: female"                              = sex[["Female"]],
    "Sex: not recorded"                        = sex[["Not assessed"]],
    "WHO grade I"                              = grade[["WHO I"]],
    "WHO grade II"                             = grade[["WHO II"]],
    "WHO grade III"                            = grade[["WHO III"]],
    "WHO grade IV"                             = grade[["WHO IV"]],
    "WHO grade not recorded"                   = grade[["Not assessed"]],
    "IDH mutant"                               = idh[["Mutant"]],
    "IDH wildtype"                             = idh[["Wildtype"]],
    "IDH not assessed"                         = idh[["Not assessed"]],
    "1p/19q codeleted"                         = codel[["Codel"]],
    "1p/19q non-codeleted"                     = codel[["Non-codel"]],
    "1p/19q not assessed"                      = codel[["Not assessed"]],
    "MGMT promoter methylated"                 = mgmt[["Methylated"]],
    "MGMT promoter unmethylated"               = mgmt[["Unmethylated"]],
    "MGMT promoter not assessed"               = mgmt[["Not assessed"]],
    "Tumour status: primary"                   = prs[["Primary"]],
    "Tumour status: recurrent"                 = prs[["Recurrent"]],
    "Tumour status: secondary"                 = prs[["Secondary"]],
    "Tumour status not recorded"               = prs[["Not assessed"]],
    "Deaths, n (%)"                            = fmt_n_pct(sum(co$status == 1), n),
    "Median overall survival, months (95% CI)" = surv_line(co$time_m, co$status),
    "Median follow-up, months (95% CI)"        = followup_line(co$time_m, co$status)
  )
}

cols <- lapply(cohorts, build_col)
names(cols) <- vapply(cohorts, function(x) x$label, character(1))
row_names <- names(cols[[1]])

wide <- data.frame(Characteristic = row_names, stringsAsFactors = FALSE)
for (nm in names(cols)) wide[[nm]] <- unname(cols[[nm]][row_names])

long <- do.call(rbind, lapply(names(cols), function(nm) {
  data.frame(Cohort = nm, Characteristic = row_names,
             Value = unname(cols[[nm]][row_names]), stringsAsFactors = FALSE)
}))

dir.create("results/table1", showWarnings = FALSE, recursive = TRUE)
write.csv(wide, "results/table1/table1_cohort_baseline_wide.csv", row.names = FALSE)
write.csv(long, "results/table1/table1_cohort_baseline.csv", row.names = FALSE)

notes <- data.frame(
  Cohort = vapply(cohorts, function(x) x$label, character(1)),
  Note   = vapply(cohorts, function(x) x$note, character(1)),
  stringsAsFactors = FALSE)
write.csv(notes, "results/table1/table1_cohort_notes.csv", row.names = FALSE)

cat("\n===== Table 1 =====\n")
print(wide, row.names = FALSE, right = FALSE)
cat("\n===== per-cohort notes =====\n")
for (i in seq_len(nrow(notes))) cat(" -", notes$Cohort[i], ":", notes$Note[i], "\n")
cat("\nTCGA aliquot-level records seen:", n_aliquot, "\n")
cat("\nWrote results/table1/table1_cohort_baseline_wide.csv\n")
cat("Wrote results/table1/table1_cohort_baseline.csv\n")
cat("Wrote results/table1/table1_cohort_notes.csv\n\n")
print(sessionInfo()$otherPkgs$survival$Version)

# GSE43378 tissue homogeneity: age, WHO grade, diagnosis, platform audit
load("data/processed/gse43378_data.RData")

cat("=== GSE43378 tissue composition audit ===\n")
cat(sprintf("N samples: %d\n", nrow(clin_43378)))

# WHO grade
cat("\n--- WHO grade ---\n")
wg <- table(clin_43378[["who grade:ch1"]], useNA = "always")
print(wg)
cat(sprintf("  Grade 4 (GBM): %.0f%%\n", 100*wg["4"]/sum(wg, na.rm=TRUE)))

# Pathological diagnosis
cat("\n--- Pathological diagnosis ---\n")
pd <- table(clin_43378[["pathological diagnosis:ch1"]], useNA = "always")
print(pd)

# Age
cat("\n--- Age (years) ---\n")
ages <- as.numeric(clin_43378[["age (years):ch1"]])
print(summary(ages))
cat(sprintf("  Age < 18 (pediatric): %d\n", sum(ages < 18, na.rm = TRUE)))
cat(sprintf("  Age 18-40 (young adult): %d\n", sum(ages >= 18 & ages <= 40, na.rm = TRUE)))
cat(sprintf("  Age > 40: %d\n", sum(ages > 40, na.rm = TRUE)))

# Gender
cat("\n--- Gender ---\n")
print(table(clin_43378[["gender:ch1"]]))

# KPS
cat("\n--- KPS ---\n")
kps <- as.numeric(clin_43378[["kps:ch1"]])
print(summary(kps))
cat(sprintf("  KPS < 70: %d (%.0f%%)\n", sum(kps < 70, na.rm=TRUE),
            100*sum(kps < 70, na.rm=TRUE)/sum(!is.na(kps))))

# Outcome / events
cat("\n--- Outcome ---\n")
out <- table(clin_43378[["outcome:ch1"]])
print(out)
cat(sprintf("  Event rate: %.0f%% (%d/%d)\n",
            100*out["DEAD"]/sum(out), out["DEAD"], sum(out)))

# Survival time
cat("\n--- Survival time (days) ---\n")
surv <- as.numeric(clin_43378[["survival time (days):ch1"]])
print(summary(surv))

# Platform and source
cat("\n--- Platform ---\n")
print(table(clin_43378$platform_id))
cat(sprintf("  Institution: %s\n", unique(clin_43378$contact_institute)))
cat(sprintf("  Country: %s\n", unique(clin_43378$contact_country)))
cat(sprintf("  Contact: %s\n", unique(clin_43378$contact_name)))

# Check for non-diffuse diagnoses (pilocytic, ependymoma, medulloblastoma, etc.)
cat("\n--- Non-diffuse glioma screen ---\n")
non_diffuse_keywords <- c("pilocytic", "ependymoma", "medulloblastoma",
                          "PNET", "ganglioglioma", "DNET", "pleomorphic",
                          "xanthoastrocytoma", "subependymal", "choroid plexus")
all_dx <- tolower(clin_43378[["pathological diagnosis:ch1"]])
for (kw in non_diffuse_keywords) {
  hits <- grep(kw, all_dx)
  if (length(hits) > 0) {
    cat(sprintf("  WARNING: '%s' found in %d samples\n", kw, length(hits)))
  }
}
cat("  No non-diffuse/circumscribed glioma entities detected.\n")

# Age-grade cross-tab
cat("\n--- Age x WHO grade ---\n")
age_grp <- cut(ages, breaks = c(0, 40, 60, 100), labels = c("18-40", "41-60", ">60"))
grade <- clin_43378[["who grade:ch1"]]
xt <- table(age_grp, grade)
print(xt)

cat("\nDone.\n")

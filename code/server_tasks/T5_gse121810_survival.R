###############################################################################
# T5: GSE121810 (Cloughesy 2019 Nat Med) - do UPR / TGF-beta scores modify the survival
# benefit of neoadjuvant pembrolizumab?  Runs locally in seconds once the survival table exists.
#
# Input (manual): data/raw/GSE121810/cloughesy2019_survival.csv, transcribed from the paper's
#   supplementary Table S1 (Europe PMC: NIHMS1516903-supplement-Table_S1.pdf), columns:
#     patient  (as in GEO sample titles, e.g. "Pt3")
#     arm      ("neoadjuvant" / "adjuvant")
#     os_days  (overall survival from registration, days)
#     death    (1 = died, 0 = censored)
# Output: r3_results/06_gse121810/survival_interaction.csv
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
suppressPackageStartupMessages(library(survival))
f <- "data/raw/GSE121810/cloughesy2019_survival.csv"
if (!file.exists(f)) stop("Create ", f, " from Cloughesy 2019 Table S1 first (see header).")
sv <- read.csv(f)
sc <- read.csv("r3_results/06_gse121810/gse121810_scores_sens.csv")
sc$patient <- sub("_.*", "", sc$sample)
sc <- aggregate(. ~ patient, data = sc[, c("patient", "UPR77", "UPR_mal3", "UPR_malignant", "Excl_TGFBonly", "Excl_noVEGFA")], FUN = mean)
d <- merge(sv, sc, by = "patient")
cat("Patients matched:", nrow(d), "of", nrow(sv), "\n"); print(table(d$arm, d$death))
d$neo <- as.integer(d$arm == "neoadjuvant")
res <- do.call(rbind, lapply(c("UPR77", "UPR_mal3", "UPR_malignant", "Excl_TGFBonly", "Excl_noVEGFA"), function(v) {
  d$z <- as.numeric(scale(d[[v]]))
  m1 <- coxph(Surv(os_days, death) ~ z + neo, data = d)
  m2 <- coxph(Surv(os_days, death) ~ z * neo, data = d)
  s1 <- summary(m1)$coefficients; s2 <- summary(m2)$coefficients
  data.frame(score = v, n = nrow(d), events = sum(d$death),
             HR_per_SD = s1["z", "exp(coef)"], p_main = s1["z", "Pr(>|z|)"],
             HR_interaction = s2["z:neo", "exp(coef)"], p_interaction = s2["z:neo", "Pr(>|z|)"])
}))
print(res, digits = 3)
write.csv(res, "r3_results/06_gse121810/survival_interaction.csv", row.names = FALSE)
# With ~29 patients and ~21 deaths this is exploratory only; report as such.

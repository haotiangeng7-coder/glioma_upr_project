# 01c: TCGA IDH-WT grade 4 continuous-UPR models with DNA-based (ABSOLUTE) purity instead of ESTIMATE
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
d <- read.csv("r3_results/01_tcga_confounding/tcga_sample_level_scores.csv")
x <- d[d$IDH %in% "WT" & d$grade %in% "G4", ]; x$ord <- match(x$sample_code, c("01A","01B","01C","02A","02B"))
x <- x[order(x$patient, x$ord), ]; x <- x[!duplicated(x$patient) & !is.na(x$ABSOLUTE), ]
rk <- function(v) rank(v)/length(v)
r <- do.call(rbind, lapply(c("Excl_original7","Excl_noVEGFA","Excl_TGFBonly","TIDE_Exclusion","Antigen_presentation","IFN_gamma"), function(y) {
  f <- lm(rk(x[[y]]) ~ rk(UPR_broad_noVEGFA) + ABSOLUTE + age + rk(Hypoxia), data = x); s <- summary(f)$coefficients
  data.frame(outcome = y, n = nrow(x), beta = s[2,1], p = s[2,4]) }))
print(r, digits = 3); write.csv(r, "r3_results/01_tcga_confounding/continuous_upr_idhwt_gbm_ABSOLUTE.csv", row.names = FALSE)

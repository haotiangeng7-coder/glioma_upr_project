# 01b: within IDH-WT grade 4 (the subtype is undefined there: 2 favorable vs 304 high-risk),
# test continuous UPR activity against exclusion readouts, raw and partial (purity, hypoxia, age)
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
d <- read.csv("r3_results/01_tcga_confounding/tcga_sample_level_scores.csv")
pick <- function(x){x$ord <- match(x$sample_code, c("01A","01B","01C","02A","02B")); x <- x[order(x$patient,x$ord,x$barcode),]; x[!duplicated(x$patient),]}
pops <- list("IDH-WT G4" = pick(d[d$IDH %in% "WT" & d$grade %in% "G4",]),
             "IDH-mut G2-3" = pick(d[d$IDH %in% "Mutant" & d$grade %in% c("G2","G3"),]))
outs <- c("Excl_ssGSEA","Excl_noVEGFA","Excl_TGFBonly","TIDE_Exclusion","Antigen_presentation","IFN_gamma","MCP_CD8")
res <- do.call(rbind, lapply(names(pops), function(p) do.call(rbind, lapply(outs, function(y) {
  x <- pops[[p]]; x <- x[complete.cases(x[,c(y,"UPR_broad_noVEGFA","ESTIMATE","Hypoxia","age")]),]
  r0 <- cor.test(x$UPR_broad_noVEGFA, x[[y]], method="spearman", exact=FALSE)
  rk <- function(v) rank(v)/length(v)
  f1 <- lm(rk(x[[y]]) ~ rk(UPR_broad_noVEGFA) + rk(ESTIMATE) + age, data=x)
  f2 <- lm(rk(x[[y]]) ~ rk(UPR_broad_noVEGFA) + rk(ESTIMATE) + age + rk(Hypoxia), data=x)
  data.frame(population=p, outcome=y, n=nrow(x), rho=unname(r0$estimate), rho_p=r0$p.value,
             beta_purity_age=coef(f1)[2], p_purity_age=summary(f1)$coefficients[2,4],
             beta_plus_hypoxia=coef(f2)[2], p_plus_hypoxia=summary(f2)$coefficients[2,4])
}))))
rownames(res) <- NULL
write.csv(res, "r3_results/01_tcga_confounding/continuous_upr_idhwt_gbm.csv", row.names=FALSE)
print(res, digits=3)
# add Verhaak subtype (mesenchymal programme) as covariate in IDH-WT G4
x <- pops[["IDH-WT G4"]]; x <- x[!is.na(x$verhaak),]
rk <- function(v) rank(v)/length(v)
v <- do.call(rbind, lapply(outs, function(y) { f <- lm(rk(x[[y]]) ~ rk(UPR_broad_noVEGFA) + rk(ESTIMATE) + age + rk(Hypoxia) + verhaak, data=x)
  data.frame(outcome=y, n=nrow(x), beta_plus_verhaak=coef(f)[2], p=summary(f)$coefficients[2,4]) }))
rownames(v) <- NULL; print(v, digits=3); print(table(x$verhaak))
print(tapply(x$UPR_broad_noVEGFA, x$verhaak, median))
write.csv(v, "r3_results/01_tcga_confounding/continuous_upr_idhwt_gbm_plus_verhaak.csv", row.names=FALSE)

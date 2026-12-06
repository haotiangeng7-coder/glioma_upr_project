# 08: checkpoint genes through successive deconfounding layers
#   L1 full cohort (subtype, KW)  ->  L2 IDH-WT (subtype, KW)  ->  L3 IDH-WT + grade/age/purity (subtype, rank lm)
#   ->  L4 IDH-WT grade 4 patients, continuous UPR (no VEGFA), adjusted for purity + age (+ hypoxia)
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
OUT <- "r3_results/08_checkpoints"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
load("data/processed/tcga_glioma_expression.RData")
d <- read.csv("r3_results/01_tcga_confounding/tcga_sample_level_scores.csv")
d <- d[d$IDH %in% c("WT", "Mutant"), ]
cp <- read.csv("delivery_results/revision2_idh_immune/checkpoint_reclassified.csv")
genes <- cp$Gene
ex <- log2(expr_tpm_symbol[genes, d$barcode] + 1)
rk <- function(v) rank(v) / length(v)
res <- do.call(rbind, lapply(genes, function(g) {
  d$y <- ex[g, d$barcode]
  w <- d[d$IDH == "WT", ]
  l3 <- summary(lm(rk(y) ~ high + rk(ESTIMATE) + age + grade, data = w[complete.cases(w[, c("grade", "age")]), ]))$coefficients["high", ]
  g4 <- w[w$grade %in% "G4", ]; g4$ord <- match(g4$sample_code, c("01A","01B","01C","02A","02B"))
  g4 <- g4[order(g4$patient, g4$ord), ]; g4 <- g4[!duplicated(g4$patient), ]
  l4 <- summary(lm(rk(y) ~ rk(UPR_broad_noVEGFA) + rk(ESTIMATE) + age, data = g4))$coefficients[2, ]
  l4h <- summary(lm(rk(y) ~ rk(UPR_broad_noVEGFA) + rk(ESTIMATE) + age + rk(Hypoxia), data = g4))$coefficients[2, ]
  data.frame(gene = g, L1_full_p = kruskal.test(y ~ UPR_subtype, data = d)$p.value,
             L2_idhwt_p = kruskal.test(y ~ UPR_subtype, data = w)$p.value,
             L3_idhwt_gradeadj_beta = l3[1], L3_p = l3[4], n_G4 = nrow(g4),
             L4_g4_cont_beta = l4[1], L4_p = l4[4], L4h_beta = l4h[1], L4h_p = l4h[4])
}))
for (k in c("L1_full_p", "L2_idhwt_p", "L3_p", "L4_p", "L4h_p")) res[[sub("_p$", "_padj", k)]] <- p.adjust(res[[k]], "BH")
res$original_category <- cp$category[match(res$gene, cp$Gene)]
write.csv(res, file.path(OUT, "checkpoint_layers.csv"), row.names = FALSE)
print(res[, c("gene", "L1_full_padj", "L2_idhwt_padj", "L3_padj", "L4_g4_cont_beta", "L4_padj", "L4h_padj")], digits = 2, row.names = FALSE)
cat("Significant (FDR<0.05) per layer:", sapply(c("L1_full_padj", "L2_idhwt_padj", "L3_padj", "L4_padj", "L4h_padj"), function(k) sum(res[[k]] < 0.05)), "\n")

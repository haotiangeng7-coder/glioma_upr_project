###############################################################################
# T4: spatial test of the UPR - TGF-beta coupling and of CD8 proximity in 10x Visium
# glioblastoma sections (e.g. Ravi et al. 2022 Cancer Cell; Greenwald et al. 2024 Cell).
#
# Input : VISIUM_DIR (env var) containing one sub-directory per section, each a
#         Space Ranger `outs/`-style folder (filtered_feature_bc_matrix.h5 + spatial/).
#         Keep only IDH-wildtype glioblastoma sections.
# Per section:
#   - log-normalize; module scores for UPR77 (VEGFA removed), malignant-derived UPR (7 genes),
#     TGFB1-3, Hallmark hypoxia, CD8/cytotoxic module
#   - spot-level rank regression: TGFB ~ UPR (+ hypoxia)
#   - neighbourhood: mean CD8 score of the 6 nearest spots for top- vs bottom-quintile UPR spots
# Sections are the unit of replication: per-section estimates are pooled by random effects.
# Output: r3_results/T4_visium/
###############################################################################
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
suppressPackageStartupMessages({library(Seurat); library(metafor); library(dplyr)})
source("r3_scripts/helpers.R")
VIS <- Sys.getenv("VISIUM_DIR", "data/raw/visium")
OUT <- "r3_results/T4_visium"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
cls <- read.csv("r3_results/03_cell_of_origin/upr_gene_class.csv")
sets <- list(UPR77 = setdiff(UPR_broad_genes, "VEGFA"),
             UPR_mal = cls$gene[cls$class %in% "Malignant-enriched" & cls$in_UPR78],
             TGFB = c("TGFB1", "TGFB2", "TGFB3"), Hypoxia = HYPOXIA_genes,
             CD8 = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "NKG7", "CD3E"))
secs <- list.dirs(VIS, recursive = FALSE)
cat("Sections:", length(secs), "\n")
rk <- function(v) rank(v) / length(v)
per <- list(); spots <- list()
for (s in secs) {
  so <- tryCatch(Load10X_Spatial(s), error = function(e) { message("skip ", s, ": ", e$message); NULL })
  if (is.null(so)) next
  so <- subset(so, nCount_Spatial > 500)
  MIN_SPOTS <- 200   # added at run time: sections with fewer spots (e.g. UKF256_TC_ST, 26 spots) make the per-section regression degenerate (se = 0, rho = NA)
  if (ncol(so) < MIN_SPOTS) { message("EXCLUDED ", basename(s), ": only ", ncol(so), " spots after nCount_Spatial > 500"); next }
  so <- NormalizeData(so, verbose = FALSE)
  for (n in names(sets)) {
    g <- intersect(sets[[n]], rownames(so))
    so <- AddModuleScore(so, features = list(g), name = n, assay = "Spatial", ctrl = min(100, length(g) * 10))
  }
  md <- so@meta.data; colnames(md) <- sub("1$", "", colnames(md))
  xy <- GetTissueCoordinates(so)[, 1:2]; xy <- as.matrix(xy[rownames(md), ])
  nn <- apply(as.matrix(dist(xy)), 1, function(r) order(r)[2:7])          # 6 nearest neighbours (hex lattice)
  md$CD8_nbr <- sapply(seq_len(nrow(md)), function(i) mean(md$CD8[nn[, i]]))
  f1 <- summary(lm(rk(TGFB) ~ rk(UPR77), data = md))$coefficients
  f2 <- summary(lm(rk(TGFB) ~ rk(UPR77) + rk(Hypoxia), data = md))$coefficients
  f3 <- summary(lm(rk(TGFB) ~ rk(UPR_mal) + rk(Hypoxia), data = md))$coefficients
  q <- quantile(md$UPR77, c(0.2, 0.8))
  hi <- md$CD8_nbr[md$UPR77 >= q[2]]; lo <- md$CD8_nbr[md$UPR77 <= q[1]]
  per[[basename(s)]] <- data.frame(section = basename(s), n_spots = nrow(md),
    rho_UPR_TGFB = cor(md$UPR77, md$TGFB, method = "spearman"),
    b_UPR = f1[2, 1], se_UPR = f1[2, 2], b_UPR_hyp = f2[2, 1], se_UPR_hyp = f2[2, 2],
    b_mal_hyp = f3[2, 1], se_mal_hyp = f3[2, 2],
    CD8nbr_diff_hiUPR_minus_loUPR = mean(hi) - mean(lo),
    CD8nbr_se = sqrt(var(hi) / length(hi) + var(lo) / length(lo)))
  md$section <- basename(s); spots[[basename(s)]] <- md[, c("section", names(sets), "CD8_nbr")]
}
per <- do.call(rbind, per); write.csv(per, file.path(OUT, "per_section.csv"), row.names = FALSE)
saveRDS(do.call(rbind, spots), file.path(OUT, "spot_scores.rds"))
pool <- function(b, se, lab) { m <- rma(yi = b, sei = se, method = "REML")
  data.frame(test = lab, k = length(b), est = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2) }
pooled <- rbind(pool(per$b_UPR, per$se_UPR, "TGFB ~ UPR77"),
                pool(per$b_UPR_hyp, per$se_UPR_hyp, "TGFB ~ UPR77 + hypoxia"),
                pool(per$b_mal_hyp, per$se_mal_hyp, "TGFB ~ malignant UPR + hypoxia"),
                pool(per$CD8nbr_diff_hiUPR_minus_loUPR, per$CD8nbr_se, "CD8 neighbourhood: top - bottom UPR quintile"))
write.csv(pooled, file.path(OUT, "pooled.csv"), row.names = FALSE); print(pooled)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

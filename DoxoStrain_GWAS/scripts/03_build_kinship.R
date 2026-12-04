# 03_build_kinship.R - VanRaden genomic relationship matrix (GRM) from QC-passed autosomal SNPs

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, Matrix, openxlsx, here)

DIR_PROCESSED <- here("data_processed")
DIR_RESULTS   <- here("results")

geno <- readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds"))

M    <- t(as.matrix(geno[, -1]))
p    <- colMeans(M, na.rm = TRUE) / 2
keep <- p > 0 & p < 1
Z    <- sweep(M[, keep], 2, 2 * p[keep])
Z[is.na(Z)] <- 0

grm <- tcrossprod(Z) / (2 * sum(p[keep] * (1 - p[keep])))
grm <- (grm + t(grm)) / 2
saveRDS(grm, file.path(DIR_PROCESSED, "kinship_matrix.rds"))

grm_pd <- as.matrix(nearPD(grm)$mat)
dimnames(grm_pd) <- dimnames(grm)
saveRDS(grm_pd, file.path(DIR_PROCESSED, "kinship_matrix_pd.rds"))

off <- grm[upper.tri(grm)]
write.xlsx(data.frame(
  Metric = c("Samples", "SNPs used", "Mean diagonal", "Min diagonal", "Max diagonal", "Mean off-diagonal", "Min off-diagonal", "Max off-diagonal",
             "Min eigenvalue", "Min eigenvalue (nearPD)", "Max abs difference (GRM vs nearPD)"),
  Value  = c(nrow(grm), sum(keep), mean(diag(grm)), min(diag(grm)), max(diag(grm)), mean(off), min(off), max(off),
             min(eigen(grm, only.values = TRUE)$values), min(eigen(grm_pd, only.values = TRUE)$values), max(abs(grm - grm_pd)))
), file.path(DIR_RESULTS, "GRM_Summary.xlsx"), overwrite = TRUE)
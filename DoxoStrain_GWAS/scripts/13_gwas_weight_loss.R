# 13_gwas_weight_loss.R - Linear mixed-model GWAS (SNP x mitochondrial line, GRM) of DOX-induced weight loss, with within-family permutation thresholds

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, readxl, openxlsx, here)

DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
PATH_PHENO_XLS <- file.path(DIR_PROCESSED, "doxostrain_processed_data.xlsx")
PHENO          <- "delta_weight_dose_4"
COVARIATES     <- c("PC1", "PC2", "PC3", "weeks_at_first_dox_dose", "weight_dose_1")
MIN_MAF_LINE   <- 0.05
N_PERM         <- 1000
FORCE_SCAN     <- FALSE
PATH_RAW       <- file.path(DIR_RESULTS, "GWAS_WeightLoss_Results_Raw.rds")
PATH_PERM      <- file.path(DIR_RESULTS, "GWAS_WeightLoss_Permutation_Thresholds.xlsx")
set.seed(2026)

K  <- readRDS(file.path(DIR_PROCESSED, "kinship_matrix_pd.rds"))
ph <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))

need <- setdiff(c(PHENO, COVARIATES), names(ph))
if (length(need)) {
  extra <- as.data.table(read_excel(PATH_PHENO_XLS, guess_max = 5000))[, c("animal", need), with = FALSE]
  ph <- merge(ph, extra, by = "animal")
}
stopifnot("Phenotype or covariates not found" = all(c(PHENO, COVARIATES) %in% names(ph)))

ph <- ph[animal %in% rownames(K)][complete.cases(ph[animal %in% rownames(K), c(PHENO, COVARIATES), with = FALSE])]
ph <- ph[order(match(animal, rownames(K)))]
ph[, line := as.integer(strain == "F2mCD1")]
K  <- K[ph$animal, ph$animal]
n  <- nrow(ph)

geno <- as.data.table(readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds")))
G    <- as.matrix(geno[, ph$animal, with = FALSE]); rownames(G) <- geno$probeset_id
maf  <- sapply(0:1, function(l) { p <- rowMeans(G[, ph$line == l], na.rm = TRUE) / 2; pmin(p, 1 - p) })
keep <- !is.na(maf[, 1]) & !is.na(maf[, 2]) & apply(maf, 1, min) >= MIN_MAF_LINE
n_excluded <- sum(!keep)
G <- G[keep, ]
G[is.na(G)] <- rowMeans(G, na.rm = TRUE)[row(G)[is.na(G)]]
snp_ids <- rownames(G)
key <- do.call(paste, as.data.frame(G)); uniq <- !duplicated(key); map <- match(key, key[uniq]); G <- G[uniq, ]

X  <- cbind(1, as.matrix(ph[, c(COVARIATES, "line"), with = FALSE]))
y  <- ph[[PHENO]]
e  <- eigen(K, symmetric = TRUE)
Ut <- t(e$vectors)
reml_ll <- function(h) {
  d <- h * e$values + 1 - h; Xt <- (Ut %*% X) / sqrt(d); yt <- drop(Ut %*% y) / sqrt(d)
  W <- crossprod(Xt); r <- yt - Xt %*% solve(W, crossprod(Xt, yt)); m <- n - ncol(X)
  -0.5 * (sum(log(d)) + m * log(sum(r^2) / m) + as.numeric(determinant(W)$modulus))
}
h2 <- optimize(reml_ll, c(0, 0.999), maximum = TRUE)$maximum
d  <- h2 * e$values + 1 - h2
R  <- Ut / sqrt(d)
Xs <- R %*% X
P   <- diag(n) - Xs %*% solve(crossprod(Xs), t(Xs))
A0  <- tcrossprod(sweep(G, 2, ph$line == 0, "*"), R) %*% P
A1  <- tcrossprod(sweep(G, 2, ph$line == 1, "*"), R) %*% P
S00 <- rowSums(A0^2); S11 <- rowSums(A1^2); S01 <- rowSums(A0 * A1)
det <- S00 * S11 - S01^2
dfr <- n - ncol(X) - 2

scan_snps <- function(yv) {
  ys <- drop(P %*% (R %*% yv)); u0 <- drop(A0 %*% ys); u1 <- drop(A1 %*% ys)
  b0 <- (S11 * u0 - S01 * u1) / det; b1 <- (S00 * u1 - S01 * u0) / det
  s2 <- (sum(ys^2) - (b0 * u0 + b1 * u1)) / dfr
  v0 <- s2 * S11 / det; v1 <- s2 * S00 / det; vi <- s2 * (S00 + S11 + 2 * S01) / det
  data.table(beta_c57 = b0, se_c57 = sqrt(v0), p_c57 = 2 * pt(-abs(b0 / sqrt(v0)), dfr),
             beta_cd1 = b1, se_cd1 = sqrt(v1), p_cd1 = 2 * pt(-abs(b1 / sqrt(v1)), dfr),
             beta_int = b1 - b0, se_int = sqrt(vi), p_int = 2 * pt(-abs((b1 - b0) / sqrt(vi)), dfr),
             p_global = pf((b0 * u0 + b1 * u1) / 2 / s2, 2, dfr, lower.tail = FALSE))
}

if (FORCE_SCAN || !file.exists(PATH_RAW)) {
  gwas <- data.table(probeset_id = snp_ids, model_status = "ok", scan_snps(y)[map])
  saveRDS(gwas, PATH_RAW)
} else {
  gwas <- readRDS(PATH_RAW)
}

fit0   <- lm.fit(Xs, drop(R %*% y))
fitted <- drop(X %*% fit0$coefficients)
res0   <- y - fitted
strata <- split(seq_len(n), paste(ph$strain, ph$father))
lambda <- function(p) qchisq(median(p), 1, lower.tail = FALSE) / qchisq(0.5, 1)
tests  <- c("p_global", "p_int", "p_c57", "p_cd1")
perm <- rbindlist(lapply(seq_len(N_PERM), function(k) {
  ord <- seq_len(n); for (i in strata) ord[i] <- i[sample.int(length(i))]
  pp <- scan_snps(fitted + res0[ord])[map]
  data.table(perm = k, test = tests, min_p = sapply(tests, function(t) min(pp[[t]])), lambda = sapply(tests, function(t) lambda(pp[[t]])))
}))

thresholds <- perm[, .(n_perm = .N, thr_genome_wide = quantile(min_p, 0.05), thr_suggestive = quantile(min_p, 0.63),
                       lambda_null_median = median(lambda), lambda_null_95pct = quantile(lambda, 0.95)), by = test]
thresholds[, `:=`(lambda_observed = sapply(test, function(t) lambda(gwas[[t]])), min_p_observed = sapply(test, function(t) min(gwas[[t]])))]
thresholds[, `:=`(perm_pvalue_top_hit = mapply(function(tt, mp) mean(perm$min_p[perm$test == tt] <= mp), test, min_p_observed),
                  lambda_perm_pvalue = mapply(function(tt, l) mean(perm$lambda[perm$test == tt] >= l), test, lambda_observed),
                  bonferroni_ld_pruned = 0.05 / NROW(readRDS(file.path(DIR_PROCESSED, "ld_pruned_snps.rds"))))]

spec <- data.table(Item = c("Phenotype", "Model", "Samples", "SNPs tested", "SNPs excluded by within-line MAF",
                            "Unique genotype patterns", "h2 (null REML)", "Min MAF within each line", "Permutations"),
                   Value = c(PHENO, paste("y ~ SNP x line +", paste(COVARIATES, collapse = " + "), "+ GRM (P3D)"),
                             n, length(snp_ids), n_excluded, nrow(G), round(h2, 3), MIN_MAF_LINE, N_PERM))
write.xlsx(list(Top_Associations = head(gwas[order(pmin(p_global, p_int))], 500), Model_Specification = spec),
           file.path(DIR_RESULTS, "GWAS_WeightLoss_Summary.xlsx"), overwrite = TRUE)
write.xlsx(list(Thresholds = thresholds, Null_Distribution = perm), PATH_PERM, overwrite = TRUE)
# 06_gwas_coxme_permutations.R - Genome-wide Cox mixed-model scan (SNP x mitochondrial strain) with GRM random effect,
# followed by permutation-based significance thresholds and null lambda distribution.
#
# PART 1 (hours) runs the scan and saves GWAS_Coxme_GRM_Results_Raw.rds.
# PART 2 (minutes) reads that file and computes the thresholds.
# Re-running the script skips PART 1 whenever the .rds already exists; set FORCE_SCAN <- TRUE to repeat it.

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, survival, coxme, parallel, openxlsx, here)

DIR_PROCESSED <- here("data_processed")
DIR_RESULTS   <- here("results")
dir.create(DIR_RESULTS, showWarnings = FALSE, recursive = TRUE)

COVARIATES     <- c("PC1", "PC2", "PC3", "weeks_at_first_dox_dose")
N_CORES        <- max(1, detectCores() - 2)
MIN_MAF_STRAIN <- 0.05
MAX_ABS_BETA   <- 10
TOP_P          <- 1e-4
N_PERM         <- 1000
FORCE_SCAN     <- FALSE

PATH_GWAS <- file.path(DIR_RESULTS, "GWAS_Coxme_GRM_Results_Raw.rds")

df     <- readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds"))
geno   <- readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds"))
grm_pd <- readRDS(file.path(DIR_PROCESSED, "kinship_matrix_pd.rds"))

ids <- Reduce(intersect, list(df$animal, names(geno)[-1], rownames(grm_pd)))
df  <- as.data.frame(df[match(ids, df$animal), ])
df$mouse_id <- factor(df$animal, levels = ids)
grm_pd <- grm_pd[ids, ids]

# PART 1. Genome-wide scan ----------------------------------------------------
if (FORCE_SCAN || !file.exists(PATH_GWAS)) {
  
  G <- as.matrix(geno[, ids, with = FALSE])
  rownames(G) <- geno$probeset_id
  stopifnot(identical(colnames(G), as.character(df$mouse_id)), identical(rownames(grm_pd), ids))
  
  maf_strain <- sapply(levels(df$strain), function(s) { p <- rowMeans(G[, df$strain == s], na.rm = TRUE) / 2; pmin(p, 1 - p) })
  pass_maf_strain <- !is.na(apply(maf_strain, 1, min)) & apply(maf_strain, 1, min) >= MIN_MAF_STRAIN
  n_snps_input <- nrow(G)
  G <- G[pass_maf_strain, ]
  
  varlist_grm <- list(coxmeMlist(list(grm_pd)))
  f_int <- as.formula(paste("Surv(time, status) ~ snp * strain +", paste(COVARIATES, collapse = " + "), "+ (1 | mouse_id)"))
  
  run_snp <- function(i) {
    d <- df
    d$snp <- G[i, ]
    pz  <- function(b, v) 2 * pnorm(-abs(b / sqrt(v)))
    out <- data.table(probeset_id = rownames(G)[i], model_status = "convergence_error",
                      beta_c57 = NA_real_, se_c57 = NA_real_, p_c57 = NA_real_, beta_cd1 = NA_real_, se_cd1 = NA_real_, p_cd1 = NA_real_,
                      beta_int = NA_real_, se_int = NA_real_, p_int = NA_real_, p_global = NA_real_)
    fit <- tryCatch(coxme(f_int, data = d, varlist = varlist_grm), error = function(e) NULL)
    if (is.null(fit)) return(out)
    b  <- fit$coefficients
    V  <- as.matrix(vcov(fit)); dimnames(V) <- list(names(b), names(b))
    it <- grep("^snp:strain", names(b), value = TRUE)[1]
    if (is.na(it) || !all(is.finite(b[c("snp", it)]))) return(out)
    bb    <- b[c("snp", it)]
    Vs    <- V[c("snp", it), c("snp", it)]
    v_cd1 <- Vs[1, 1] + Vs[2, 2] + 2 * Vs[1, 2]
    if (max(abs(c(bb, sum(bb)))) > MAX_ABS_BETA || any(diag(Vs) < 1e-8) || v_cd1 < 1e-8) { out[, model_status := "unstable_fit"]; return(out) }
    w <- tryCatch(drop(t(bb) %*% solve(Vs) %*% bb), error = function(e) NA_real_)
    out[, `:=`(model_status = "ok",
               beta_c57 = bb[[1]], se_c57 = sqrt(Vs[1, 1]), p_c57 = pz(bb[[1]], Vs[1, 1]),
               beta_cd1 = sum(bb), se_cd1 = sqrt(v_cd1), p_cd1 = pz(sum(bb), v_cd1),
               beta_int = bb[[2]], se_int = sqrt(Vs[2, 2]), p_int = pz(bb[[2]], Vs[2, 2]),
               p_global = pchisq(w, df = 2, lower.tail = FALSE))]
    out
  }
  
  cl <- makeCluster(N_CORES)
  clusterExport(cl, c("G", "df", "f_int", "varlist_grm", "MAX_ABS_BETA"))
  invisible(clusterEvalQ(cl, { library(survival); library(coxme); library(data.table) }))
  gwas_results <- rbindlist(parLapply(cl, seq_len(nrow(G)), run_snp))
  stopCluster(cl)
  
  gwas_results[, `:=`(hr_c57 = exp(beta_c57), hr_cd1 = exp(beta_cd1), hr_int = exp(beta_int))]
  saveRDS(gwas_results, PATH_GWAS)
  
  fit_audit <- rbind(
    data.table(model_status = sprintf("excluded_MAF_below_%s_in_a_strain", MIN_MAF_STRAIN), N_SNPs = n_snps_input - nrow(G)),
    gwas_results[, .(N_SNPs = .N), by = model_status]
  )[, Percent := round(100 * N_SNPs / n_snps_input, 3)]
  top <- gwas_results[model_status == "ok" & (p_global < TOP_P | p_int < TOP_P)][order(p_int)]
  
  write.xlsx(list(Top_Associations = top, Model_Fit_Audit = fit_audit,
                  Model_Specification = data.frame(
                    Item = c("Model", "Samples", "SNPs tested", "Min MAF within each strain", "Max |beta| before flagging unstable fit", "p threshold for the Top_Associations sheet"),
                    Value = c(deparse1(f_int), length(ids), nrow(G), MIN_MAF_STRAIN, MAX_ABS_BETA, TOP_P))),
             file.path(DIR_RESULTS, "GWAS_Coxme_GRM_Summary.xlsx"), overwrite = TRUE)
  
  rm(G, maf_strain, pass_maf_strain, varlist_grm, run_snp); invisible(gc())
}

# PART 2. Permutation thresholds ----------------------------------------------
set.seed(2026)

ph   <- as.data.table(df)
geno <- as.data.table(geno)
gwas <- readRDS(PATH_GWAS)

geno <- geno[probeset_id %in% gwas[model_status == "ok", probeset_id]]
G <- as.matrix(geno[, ph$animal, with = FALSE])
G[is.na(G)] <- rowMeans(G, na.rm = TRUE)[row(G)[is.na(G)]]
key <- do.call(paste, as.data.frame(G))
uniq <- !duplicated(key)
map <- match(key, key[uniq])
G <- G[uniq, ]

ph[, line := as.integer(strain == "F2mCD1")]
X  <- as.matrix(ph[, .(PC1, PC2, PC3, weeks_at_first_dox_dose, line)])
G0 <- sweep(G, 2, ph$line == 0, "*")
G1 <- sweep(G, 2, ph$line == 1, "*")

score_test <- function(time, status) {
  fit <- coxph(Surv(time, status) ~ X, ties = "breslow")
  w  <- exp(fit$linear.predictors)
  tk <- sort(unique(time[status == 1]))
  dk <- as.numeric(table(factor(time[status == 1], levels = tk)))
  R  <- outer(time, tk, ">=") * w
  A  <- sweep(R, 2, colSums(R), "/")
  Ad <- drop(A %*% dk)
  M  <- status - Ad
  m0 <- G0 %*% A; m1 <- G1 %*% A
  U0 <- drop(G0 %*% M); U1 <- drop(G1 %*% M)
  V00 <- drop(G0^2 %*% Ad) - drop(m0^2 %*% dk)
  V11 <- drop(G1^2 %*% Ad) - drop(m1^2 %*% dk)
  V01 <- -drop((m0 * m1) %*% dk)
  Xb <- crossprod(A, X)
  C0 <- G0 %*% (Ad * X) - m0 %*% (dk * Xb); C1 <- G1 %*% (Ad * X) - m1 %*% (dk * Xb)
  C0v <- C0 %*% fit$var
  V00 <- V00 - rowSums(C0v * C0); V11 <- V11 - rowSums((C1 %*% fit$var) * C1); V01 <- V01 - rowSums(C0v * C1)
  det <- V00 * V11 - V01^2
  b0 <- (V11 * U0 - V01 * U1) / det; b1 <- (V00 * U1 - V01 * U0) / det
  data.table(p_global = pchisq((V11 * U0^2 - 2 * V01 * U0 * U1 + V00 * U1^2) / det, 2, lower.tail = FALSE),
             p_int    = 2 * pnorm(-abs((b1 - b0) / sqrt((V00 + V11 + 2 * V01) / det))),
             p_c57    = 2 * pnorm(-abs(b0 / sqrt(V11 / det))),
             p_cd1    = 2 * pnorm(-abs(b1 / sqrt(V00 / det))))[map]
}

lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
tests  <- c("p_global", "p_int", "p_c57", "p_cd1")

obs <- data.table(probeset_id = geno$probeset_id, score_test(ph$time, ph$status))
cmp <- merge(obs, gwas[, c("probeset_id", tests), with = FALSE], by = "probeset_id", suffixes = c("_fast", "_coxme"))
calibration <- rbindlist(lapply(tests, function(t) data.table(
  test = t,
  spearman_fast_vs_coxme = cor(-log10(cmp[[paste0(t, "_fast")]]), -log10(cmp[[paste0(t, "_coxme")]]), method = "spearman"),
  min_p_fast = min(cmp[[paste0(t, "_fast")]]), min_p_coxme = min(cmp[[paste0(t, "_coxme")]]),
  lambda_fast = lambda(cmp[[paste0(t, "_fast")]]), lambda_coxme = lambda(cmp[[paste0(t, "_coxme")]]))))

strata <- split(seq_len(nrow(ph)), paste(ph$strain, ph$father))
perm <- rbindlist(lapply(seq_len(N_PERM), function(k) {
  ord <- seq_len(nrow(ph))
  for (i in strata) ord[i] <- i[sample.int(length(i))]
  pr <- score_test(ph$time[ord], ph$status[ord])
  data.table(perm = k, test = tests, min_p = sapply(tests, function(t) min(pr[[t]])), lambda = sapply(tests, function(t) lambda(pr[[t]])))
}))

thresholds <- perm[, .(n_perm = .N,
                       thr_genome_wide_5pct = quantile(min_p, 0.05),
                       thr_suggestive_63pct = quantile(min_p, 0.63),
                       lambda_null_median = median(lambda),
                       lambda_null_95pct = quantile(lambda, 0.95)), by = test]
thresholds <- merge(thresholds, calibration[, .(test, lambda_observed_coxme = lambda_coxme, min_p_observed_coxme = min_p_coxme, min_p_fast)], by = "test")
thresholds[, perm_pvalue_top_hit := mapply(function(tt, mp) mean(perm$min_p[perm$test == tt] <= mp), test, min_p_fast)]
thresholds[, lambda_perm_pvalue := mapply(function(tt, l) mean(perm$lambda[perm$test == tt] >= l), test, lambda_observed_coxme)]

cal_fit <- setNames(lapply(tests, function(t) {
  x <- cmp[get(paste0(t, "_fast")) < 1e-3]
  lm(I(-log10(get(paste0(t, "_coxme")))) ~ I(-log10(get(paste0(t, "_fast")))), data = x)
}), tests)
to_coxme <- function(t, thr) unname(10^-(coef(cal_fit[[t]])[1] + coef(cal_fit[[t]])[2] * -log10(thr)))
calibration[, `:=`(n_points_fit   = sapply(tests, function(t) stats::nobs(cal_fit[[t]])),
                   r2_fit         = sapply(tests, function(t) summary(cal_fit[[t]])$r.squared),
                   max_log10p_fit = sapply(tests, function(t) max(-log10(cmp[[paste0(t, "_fast")]][cmp[[paste0(t, "_fast")]] < 1e-3]))))]

thresholds[, `:=`(thr_genome_wide_coxme_scale = mapply(to_coxme, test, thr_genome_wide_5pct),
                  thr_suggestive_coxme_scale  = mapply(to_coxme, test, thr_suggestive_63pct))]
thresholds[, extrapolated_beyond_fit := -log10(thr_genome_wide_5pct) > calibration$max_log10p_fit[match(test, calibration$test)]]
thresholds[, bonferroni_ld_pruned := 0.05 / NROW(readRDS(file.path(DIR_PROCESSED, "ld_pruned_snps.rds")))]

write.xlsx(list(Thresholds = thresholds, Fast_vs_Coxme = calibration,
                Top50_Interaction = cmp[order(p_int_coxme)][1:50], Null_Distribution = perm),
           file.path(DIR_RESULTS, "GWAS_Permutation_Thresholds.xlsx"), overwrite = TRUE)
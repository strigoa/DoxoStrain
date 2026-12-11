# 11_polygenic_prediction.R - Genomic prediction of survival (GBLUP, cross-validated; whole genome and leaving out the locus chromosome)
# and genetic correlation of survival between mitochondrial backgrounds

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, survival, Matrix, readxl, openxlsx, here)

DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
PATH_POSITIONS <- file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx")
COVARIATES     <- c("PC1", "PC2", "PC3", "weeks_at_first_dox_dose")
EXCLUDE_CHR    <- 2
N_REPEATS      <- 20
N_FOLDS        <- 5

K    <- readRDS(file.path(DIR_PROCESSED, "kinship_matrix_pd.rds"))
ph   <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))[match(rownames(K), animal)]
geno <- readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds"))
pos  <- as.data.table(read_excel(PATH_POSITIONS, sheet = "Positions"))[, .(probeset_id = trimws(as.character(probeset_id)),
                                                                           chr = suppressWarnings(as.integer(sub("^chr", "", trimws(as.character(Chr_id)), ignore.case = TRUE))))]
ph[, line := as.integer(strain == "F2mCD1")]
n <- nrow(ph)

# Same construction as script 03, including the nearest-positive-definite adjustment, so that both matrices are comparable
vanraden <- function(snps) {
  M <- t(as.matrix(geno[probeset_id %in% snps, rownames(K), with = FALSE]))
  p <- colMeans(M, na.rm = TRUE) / 2; keep <- p > 0 & p < 1
  Z <- sweep(M[, keep], 2, 2 * p[keep]); Z[is.na(Z)] <- 0
  G <- tcrossprod(Z) / (2 * sum(p[keep] * (1 - p[keep]))); G <- (G + t(G)) / 2
  G <- as.matrix(nearPD(G)$mat); dimnames(G) <- dimnames(K); G
}
K_list <- setNames(list(K, vanraden(setdiff(geno$probeset_id, pos[chr == EXCLUDE_CHR, probeset_id]))),
                   c("All autosomes", sprintf("Without chr%d", EXCLUDE_CHR)))

mart <- function(i) {
  f <- coxph(as.formula(paste("Surv(time, status) ~", paste(c(COVARIATES, "line"), collapse = " + "))), data = ph[i])
  residuals(f, "martingale")
}

reml <- function(y, K) {
  e <- eigen(K, symmetric = TRUE); yt <- drop(crossprod(e$vectors, y - mean(y))); m <- length(y) - 1
  ll <- function(h) { d <- h * e$values + 1 - h; -0.5 * (sum(log(d)) + m * log(sum(yt^2 / d) / m)) }
  o <- optimize(ll, c(0, 0.999), maximum = TRUE)
  list(h2 = o$maximum, ll = o$objective, ll0 = ll(0))
}

gblup <- function(Km, train, test) {
  y <- mart(train); h2 <- max(reml(y, Km[train, train])$h2, 1e-3)
  drop(Km[test, train] %*% solve(Km[train, train] + diag((1 - h2) / h2, length(train)), y - mean(y)))
}

evaluate <- function(gebv, grm, scheme, rep = NA) {
  d <- cbind(ph, gebv = as.numeric(scale(gebv)))
  fit <- summary(coxph(as.formula(paste("Surv(time, status) ~ gebv +", paste(c(COVARIATES, "line"), collapse = " + "))), data = d))
  by_line <- sapply(0:1, function(l) concordance(Surv(time, status) ~ gebv, data = d[line == l], reverse = TRUE)$concordance)
  data.table(grm = grm, scheme = scheme, rep = rep, HR_per_SD = fit$conf.int["gebv", 1], HR_low = fit$conf.int["gebv", 3], HR_high = fit$conf.int["gebv", 4],
             p_value = fit$coefficients["gebv", 5], C_index = concordance(Surv(time, status) ~ gebv, data = d, reverse = TRUE)$concordance,
             C_index_F2mC57 = by_line[1], C_index_F2mCD1 = by_line[2])
}

fam <- as.character(ph$father)
cv <- rbindlist(lapply(names(K_list), function(g) {
  Km <- K_list[[g]]; set.seed(2026)
  rnd <- rbindlist(lapply(seq_len(N_REPEATS), function(r) {
    folds <- sample(rep(seq_len(N_FOLDS), length.out = n)); gebv <- numeric(n)
    for (k in seq_len(N_FOLDS)) gebv[folds == k] <- gblup(Km, which(folds != k), which(folds == k))
    evaluate(gebv, g, sprintf("Random %d-fold", N_FOLDS), r)
  }))
  gebv_fam <- numeric(n)
  for (f in unique(fam)) gebv_fam[fam == f] <- gblup(Km, which(fam != f), which(fam == f))
  rbind(rnd, evaluate(gebv_fam, g, "Leave-one-family-out"))
}))

summary_cv <- rbind(cv[scheme != "Leave-one-family-out", c(list(scheme = sprintf("Random %d-fold (median of %d repeats)", N_FOLDS, N_REPEATS), rep = NA_real_),
                                                           lapply(.SD, median)), by = grm, .SDcols = HR_per_SD:C_index_F2mCD1],
                    cv[scheme == "Leave-one-family-out"], use.names = TRUE)[order(grm, scheme)]

h2_grm <- rbindlist(lapply(names(K_list), function(g) { o <- reml(mart(seq_len(n)), K_list[[g]])
data.table(grm = g, h2 = o$h2, p_lrt = 0.5 * pchisq(max(0, 2 * (o$ll - o$ll0)), 1, lower.tail = FALSE)) }))

y_all <- mart(seq_len(n))
S <- outer(ph$line, ph$line, "==")
prof <- rbindlist(lapply(seq(-1, 1, by = 0.05), function(r) { o <- reml(y_all, K * ifelse(S, 1, r)); data.table(rho = r, h2 = o$h2, logLik = o$ll) }))
rho_hat <- prof[which.max(logLik)]
ci <- prof[2 * (rho_hat$logLik - logLik) <= qchisq(0.95, 1), range(rho)]
rg <- data.table(rg_between_backgrounds = rho_hat$rho, h2 = rho_hat$h2, CI95_low = ci[1], CI95_high = ci[2],
                 p_rg_equal_1 = pchisq(2 * (rho_hat$logLik - prof[rho == 1, logLik]), 1, lower.tail = FALSE),
                 p_rg_equal_0 = pchisq(2 * (rho_hat$logLik - prof[abs(rho) < 1e-9, logLik]), 1, lower.tail = FALSE))

h2_lines <- rbindlist(lapply(0:1, function(l) { i <- which(ph$line == l); o <- reml(mart(i), K[i, i])
data.table(background = c("F2mC57", "F2mCD1")[l + 1], n = length(i), h2 = o$h2, p_lrt = 0.5 * pchisq(max(0, 2 * (o$ll - o$ll0)), 1, lower.tail = FALSE)) }))

write.xlsx(list(CV_Summary = summary_cv, CV_All_Runs = cv, h2_by_GRM = h2_grm, Genetic_Correlation = rg, rho_Profile = prof, h2_by_Background = h2_lines),
           file.path(DIR_RESULTS, "Polygenic_Prediction_Survival.xlsx"), overwrite = TRUE)
# Table 4 ----
fmt_p  <- function(p) fifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
num2   <- function(x) formatC(x, format = "f", digits = 2)
t4 <- copy(summary_cv)[, ord := fifelse(grepl("^Random", scheme), 1L, 2L)][order(grm, ord)]
write.xlsx(t4[, .(GRM = grm, Scheme = sub(" \\(median.*", "", scheme),
                  `HR per SD` = sprintf("%s (%s - %s)", num2(HR_per_SD), num2(HR_low), num2(HR_high)),
                  p = fmt_p(p_value),
                  `C-index` = formatC(C_index, format = "f", digits = 3),
                  `C-index F2mC57` = formatC(C_index_F2mC57, format = "f", digits = 3),
                  `C-index F2mCD1` = formatC(C_index_F2mCD1, format = "f", digits = 3))],
           file.path(DIR_RESULTS, "Table_Polygenic_Prediction.xlsx"), overwrite = TRUE)
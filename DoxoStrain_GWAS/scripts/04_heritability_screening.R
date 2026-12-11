# 04_heritability_screening.R - SNP heritability (REML on the GRM) of candidate GWAS phenotypes and GWAS power by sample size

if (!require("pacman")) install.packages("pacman")
pacman::p_load(readxl, openxlsx, here)

DIR_PROCESSED <- here("data_processed")
DIR_RESULTS   <- here("results")
PATH_PROC     <- file.path(DIR_PROCESSED, "doxostrain_processed_data.xlsx")
BASE_COVS     <- c("PC1", "PC2", "PC3", "weeks_at_first_dox_dose")
POP_SETS      <- 1:10

K  <- readRDS(file.path(DIR_PROCESSED, "kinship_matrix_pd.rds"))
ph <- readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds"))
pr <- as.data.frame(read_excel(PATH_PROC, guess_max = 5000))
ph <- merge(ph, pr[, c("animal", setdiff(names(pr), names(ph)))], by = "animal", all.x = TRUE)
ph <- ph[match(rownames(K), ph$animal), ]
ph$line <- as.numeric(ph$strain == "F2mCD1")
ph$long <- as.numeric(ph$group_snp_array == "long")
ph$log_time <- log(ph$time)
ph$reached_dose4 <- !is.na(ph$weight_dose_4)

int <- function(x) qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))

reml_h2 <- function(y, X, K) {
  e <- eigen(K, symmetric = TRUE)
  yt <- drop(crossprod(e$vectors, y)); Xt <- crossprod(e$vectors, X)
  n <- length(y); p <- ncol(X)
  ll <- function(h) {
    d <- h * e$values + (1 - h)
    W <- crossprod(Xt, Xt / d)
    b <- solve(W, crossprod(Xt, yt / d))
    r <- yt - Xt %*% b
    s2 <- sum(r^2 / d) / (n - p)
    -0.5 * (sum(log(d)) + (n - p) * log(s2) + as.numeric(determinant(W)$modulus) + (n - p))
  }
  hs <- seq(0, 0.999, length.out = 500)
  L <- sapply(hs, ll)
  h <- optimize(ll, c(max(0, hs[which.max(L)] - 0.01), min(0.999, hs[which.max(L)] + 0.01)), maximum = TRUE)$maximum
  Lmax <- ll(h)
  inside <- hs[2 * (Lmax - L) <= qchisq(0.95, 1)]
  lrt <- max(0, 2 * (Lmax - ll(0)))
  c(h2 = h, ci_low = min(inside), ci_high = max(inside), p_lrt = 0.5 * pchisq(lrt, 1, lower.tail = FALSE))
}

fit <- function(trait, covs, subset = TRUE, transform = identity) {
  ok <- subset & complete.cases(ph[, c(trait, covs)])
  y <- transform(ph[ok, trait])
  X <- cbind(1, as.matrix(ph[ok, covs, drop = FALSE]))
  X <- X[, apply(X, 2, function(z) length(unique(z)) > 1) | seq_len(ncol(X)) == 1, drop = FALSE]
  c(n = sum(ok), reml_h2(y, X, K[ok, ok]))
}

traits <- data.frame(
  trait = c("long", "status", "log_time", "weight_dose_1",
            "delta_weight_dose_2", "delta_weight_dose_3", "delta_weight_dose_3", "delta_weight_dose_4", "delta_weight_dose_5",
            "m_mode_lvpw_d_0", "m_mode_lv_mass_corrected_0", "m_mode_stroke_volume_0", "m_mode_lvef_0", "m_mode_fs_0",
            "m_mode_lv_vol_d_0", "m_mode_lv_vol_s_0", "ivrt_0w", "mv_e_0w", "mv_a_0w", "e_a_ratio_0",
            "m_mode_lv_mass_corrected_9", "m_mode_lvef_9", "m_mode_lvpw_d_9", "delta_lv_mass_corrected_9"),
  subset = c(rep("all", 6), "reached_dose4", rep("all", 17)),
  tier = c(rep("reference", 3), "positive_control", rep("weights", 5), rep("baseline_echo", 11), rep("echo_9w_long_only", 4)))

res <- do.call(rbind, lapply(seq_len(nrow(traits)), function(i) {
  tr <- traits$trait[i]; ss <- if (traits$subset[i] == "all") TRUE else ph[[traits$subset[i]]]
  bw <- if (tr == "weight_dose_1") BASE_COVS else c(BASE_COVS, "weight_dose_1")
  m <- rbind(base = fit(tr, BASE_COVS, ss), base_int = fit(tr, BASE_COVS, ss, int),
             base_bw = fit(tr, bw, ss), base_bw_line = fit(tr, c(bw, "line"), ss))
  data.frame(traits[i, ], model = rownames(m), round(m, 4), row.names = NULL)
}))

# Liability-scale transformation with ascertainment correction (Lee et al. 2011):
# the genotyped subset was drawn by extreme phenotype sampling, so the sample
# case proportion P is not the population prevalence K.
pop   <- pr[pr$strain %in% c("F2mC57", "F2mCD1", "GJI", "GJL") & pr$group == "DOX" & pr$set %in% POP_SETS, ]
K_pop <- mean(pop$survival_dox == 1, na.rm = TRUE)
P_smp <- mean(ph$status, na.rm = TRUE)
z     <- dnorm(qnorm(1 - K_pop))
res$h2_liability <- ifelse(res$trait == "status",
                           round(res$h2 * K_pop^2 * (1 - K_pop)^2 / (P_smp * (1 - P_smp) * z^2), 4), NA)

alpha <- 0.05 / NROW(readRDS(file.path(DIR_PROCESSED, "ld_pruned_snps.rds")))
pw <- expand.grid(n = c(130, 160, 190, 250, 300, 400, 500), qtl_var = c(0.05, 0.075, 0.10, 0.15, 0.20))
pw$power <- round(pchisq(qchisq(1 - alpha, 1), 1, ncp = pw$n * pw$qtl_var / (1 - pw$qtl_var), lower.tail = FALSE), 3)
mdq <- data.frame(n = unique(pw$n), alpha = signif(alpha, 3),
                  min_qtl_var_80pct = sapply(unique(pw$n), function(n)
                    round(uniroot(function(q) pchisq(qchisq(1 - alpha, 1), 1, ncp = n * q / (1 - q), lower.tail = FALSE) - 0.8, c(1e-4, 0.9))$root, 3)))

write.xlsx(list(Heritability = res,
                Ascertainment = data.frame(Metric = c("Population prevalence K", "Sample proportion P", "Population n", "Sample n"),
                                           Value = c(round(K_pop, 4), round(P_smp, 4), nrow(pop), sum(!is.na(ph$status)))),
                Power_grid = reshape(pw, idvar = "n", timevar = "qtl_var", direction = "wide"),
                Min_detectable_QTL = mdq),
           file.path(DIR_RESULTS, "heritability_screening.xlsx"), overwrite = TRUE)
# Table 1 ----
# Needs only `res`: run from here if the screening is already in memory.
tab_rows <- data.frame(
  trait  = c("long", "status", "log_time", "weight_dose_1", "delta_weight_dose_2",
             "delta_weight_dose_3", "delta_weight_dose_3", "delta_weight_dose_4", "delta_weight_dose_5"),
  subset = c(rep("all", 6), "reached_dose4", "all", "all"),
  label  = c("Survival group, long vs short", "Death during follow-up", "Log survival time",
             "Body weight at first dose", "Weight change, dose 2", "Weight change, dose 3",
             "Weight change, dose 3, animals reaching dose 4", "Weight change, dose 4", "Weight change, dose 5"),
  stringsAsFactors = FALSE)

num3  <- function(x) formatC(x, format = "f", digits = 3)
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 0), formatC(p, format = "f", digits = 3))

b <- res[res$model == "base", ]
i <- match(paste(tab_rows$trait, tab_rows$subset), paste(b$trait, b$subset))
table1 <- data.frame(
  Trait            = tab_rows$label,
  n                = b$n[i],
  `h2`             = num3(b$h2[i]),
  `95% CI`         = paste(num3(b$ci_low[i]), "-", num3(b$ci_high[i])),
  `p`              = fmt_p(b$p_lrt[i]),
  `h2 (liability)` = ifelse(is.na(b$h2_liability[i]), "", num3(b$h2_liability[i])),
  check.names = FALSE, stringsAsFactors = FALSE)

write.xlsx(table1, file.path(DIR_RESULTS, "Table_Heritability.xlsx"), overwrite = TRUE)

# Annex tables ----
# Need `res`, `pw` and `mdq`: run from here if the screening is already in memory.
model_labels <- c(base = "Base", base_int = "Normal scores", base_bw = "Base + body weight",
                  base_bw_line = "Base + body weight + line")

k <- match(paste(res$trait, res$subset), paste(tab_rows$trait, tab_rows$subset))
table_models <- data.frame(
  Trait    = tab_rows$label[k],
  Model    = unname(model_labels[res$model]),
  n        = as.integer(res$n),
  `h2`     = num3(res$h2),
  `95% CI` = paste(num3(res$ci_low), "-", num3(res$ci_high)),
  `p`      = fmt_p(res$p_lrt),
  check.names = FALSE, stringsAsFactors = FALSE)[!is.na(k), ]
table_models <- table_models[order(match(table_models$Trait, tab_rows$label),
                                   match(table_models$Model, model_labels)), ]

table_power <- data.frame(
  n = as.integer(mdq$n),
  `Power, 5%`   = num3(pw$power[match(paste(mdq$n, 0.05),  paste(pw$n, pw$qtl_var))]),
  `Power, 7.5%` = num3(pw$power[match(paste(mdq$n, 0.075), paste(pw$n, pw$qtl_var))]),
  `Power, 10%`  = num3(pw$power[match(paste(mdq$n, 0.10),  paste(pw$n, pw$qtl_var))]),
  `Power, 15%`  = num3(pw$power[match(paste(mdq$n, 0.15),  paste(pw$n, pw$qtl_var))]),
  `Power, 20%`  = num3(pw$power[match(paste(mdq$n, 0.20),  paste(pw$n, pw$qtl_var))]),
  `Minimum detectable at 80% power` = num3(mdq$min_qtl_var_80pct),
  check.names = FALSE, stringsAsFactors = FALSE)

write.xlsx(table_models, file.path(DIR_RESULTS, "Table_Heritability_Models.xlsx"), overwrite = TRUE)
write.xlsx(table_power, file.path(DIR_RESULTS, "Table_Power.xlsx"), overwrite = TRUE)
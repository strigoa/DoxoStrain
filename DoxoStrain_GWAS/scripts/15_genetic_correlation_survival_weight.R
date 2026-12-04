# 15_genetic_correlation_survival_weight.R - Bivariate GRM model: genetic and residual correlation between survival risk and DOX-induced weight loss

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, survival, readxl, openxlsx, here)

DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
PATH_PHENO_XLS <- file.path(DIR_PROCESSED, "doxostrain_processed_data.xlsx")
COVARIATES     <- c("PC1", "PC2", "PC3", "weeks_at_first_dox_dose")
PHENO_WEIGHT   <- "delta_weight_dose_4"
WEIGHT_COV     <- "weight_dose_1"

K  <- readRDS(file.path(DIR_PROCESSED, "kinship_matrix_pd.rds"))
ph <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))

need <- setdiff(c(PHENO_WEIGHT, WEIGHT_COV), names(ph))
if (length(need)) {
  extra <- as.data.table(read_excel(PATH_PHENO_XLS, guess_max = 5000))[, c("animal", need), with = FALSE]
  ph <- merge(ph, extra, by = "animal", all.x = TRUE)
}
ph <- ph[animal %in% rownames(K)][order(match(animal, rownames(K)))]
ph[, line := as.integer(strain == "F2mCD1")]
K  <- K[ph$animal, ph$animal]

f_cox <- as.formula(paste("Surv(time, status) ~", paste(c(COVARIATES, "line"), collapse = " + ")))
y1 <- as.numeric(scale(residuals(coxph(f_cox, data = ph), "martingale")))
i2 <- which(complete.cases(ph[, c(PHENO_WEIGHT, WEIGHT_COV), with = FALSE]))
y2 <- -ph[[PHENO_WEIGHT]][i2]
y2 <- as.numeric(scale(residuals(lm(y2 ~ ., data = ph[i2, c(COVARIATES, WEIGHT_COV, "line"), with = FALSE]))))
n1 <- length(y1); n2 <- length(y2); y <- c(y1, y2)

Kg  <- rbind(cbind(K, K[, i2]), cbind(K[i2, ], K[i2, i2]))
T11 <- outer(seq_len(n1 + n2) <= n1, seq_len(n1 + n2) <= n1); T22 <- outer(seq_len(n1 + n2) > n1, seq_len(n1 + n2) > n1); T12 <- !(T11 | T22)
E   <- matrix(0, n1 + n2, n1 + n2); E[cbind(i2, n1 + seq_len(n2))] <- 1; E <- E + t(E)

nll <- function(th, rg = NULL) {
  if (!is.null(rg)) th <- c(th[1:2], atanh(rg), th[3:5])
  sg <- exp(th[1:2]); r_g <- tanh(th[3]); se <- exp(th[4:5]); r_e <- tanh(th[6])
  V <- Kg * (T11 * sg[1]^2 + T22 * sg[2]^2 + T12 * r_g * sg[1] * sg[2]) +
    diag(c(rep(se[1]^2, n1), rep(se[2]^2, n2))) + E * r_e * se[1] * se[2]
  L <- tryCatch(chol(V), error = function(e) NULL)
  if (is.null(L)) return(1e10)
  sum(log(diag(L))) + 0.5 * sum(backsolve(L, y, transpose = TRUE)^2)
}

start <- c(log(sqrt(0.3)), log(sqrt(0.3)), 0, log(sqrt(0.7)), log(sqrt(0.7)), 0)
fit <- optim(start, nll, method = "BFGS", control = list(maxit = 1000))
fit <- optim(fit$par, nll, method = "Nelder-Mead", control = list(maxit = 5000))
p <- fit$par
est <- data.table(h2_survival = exp(2 * p[1]) / (exp(2 * p[1]) + exp(2 * p[4])), h2_weight_loss = exp(2 * p[2]) / (exp(2 * p[2]) + exp(2 * p[5])),
                  rg = tanh(p[3]), re = tanh(p[6]), r_phenotypic = cor(y1[i2], y2), n_survival = n1, n_weight_loss = n2,
                  optim_convergence = fit$convergence)

grid <- seq(-0.95, 0.95, by = 0.05)
prof <- rbindlist(lapply(c(grid, 0, 0.999), function(r) {
  o <- optim(p[-3], nll, rg = r, method = "BFGS", control = list(maxit = 1000))
  data.table(rg = r, logLik = -o$value)
}))
prof  <- unique(prof, by = "rg")[order(rg)]
llmax <- max(-fit$value, prof$logLik)
ci    <- prof[2 * (llmax - logLik) <= qchisq(0.95, 1), range(rg)]
est[, `:=`(rg_CI95_low = ci[1], rg_CI95_high = ci[2],
           p_rg_equal_0 = pchisq(2 * (llmax - prof[rg == 0, logLik]), 1, lower.tail = FALSE),
           p_rg_equal_1 = pchisq(2 * (llmax - prof[rg == 0.999, logLik]), 1, lower.tail = FALSE))]

write.xlsx(list(Genetic_Correlation = est, rg_Profile = prof,
                Definitions = data.table(Trait = c("Survival", "Weight loss"),
                                         Definition = c("Standardized martingale residual of the null Cox model (higher = higher risk of death)",
                                                        "Standardized grams lost by dose 4, adjusted for covariates and baseline weight (higher = more loss)"))),
           file.path(DIR_RESULTS, "Genetic_Correlation_Survival_WeightLoss.xlsx"), overwrite = TRUE)
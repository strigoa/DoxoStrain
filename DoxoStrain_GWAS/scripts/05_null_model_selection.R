# 05_null_model_selection.R - Exhaustive null Cox model selection (fixed covariates x random-effect structures, incl. GRM)

if (!require("pacman")) install.packages("pacman")
pacman::p_load(survival, coxme, dplyr, openxlsx, ggplot2, gridExtra, ggpubr, here)

DIR_PROCESSED <- here("data_processed")
DIR_RESULTS   <- here("results")
DIR_OUT_FIG   <- here("figures")

df     <- readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds"))
grm_pd <- readRDS(file.path(DIR_PROCESSED, "kinship_matrix_pd.rds"))

ids    <- intersect(df$animal, rownames(grm_pd))
df     <- df[match(ids, df$animal), ] %>% mutate(mouse_id = factor(animal, levels = ids), set = factor(set), father = factor(father), mother = factor(mother))
grm_pd <- grm_pd[ids, ids]

# 1. Candidate grid
complete_vars <- function(v) length(v) == 0 || (all(v %in% names(df)) && all(complete.cases(df[v])))
pcs      <- intersect(paste0("PC", 1:5), names(df))
pc_sets  <- c(list(None = character(0)), setNames(lapply(seq_along(pcs), function(i) pcs[1:i]), paste0("PC1-", seq_along(pcs))))
cov_sets <- list(None = character(0), Age = "weeks_at_first_dox_dose", Weight = "weight_dose_1", `Age+Weight` = c("weeks_at_first_dox_dose", "weight_dose_1"))
cov_sets <- cov_sets[sapply(cov_sets, complete_vars)]
re_sets  <- list(
  Fixed_only       = character(0),
  `(1|set)`        = "set",
  `(1|father)`     = "father",
  `(1|set)+(1|father)` = c("set", "father"),
  `(1|set)+(1|father)+(1|mother)` = c("set", "father", "mother"),
  `(1|GRM)`        = "mouse_id",
  `(1|set)+(1|GRM)` = c("set", "mouse_id")
)
grid <- expand.grid(re = names(re_sets), cov = names(cov_sets), pc = names(pc_sets), stringsAsFactors = FALSE)

# 2. Fit and evaluate (integrated partial log-likelihood for coxme; k = fixed effects + variance components)
ref_fit <- coxph(Surv(time, status) ~ strain, data = df)
ref_ll  <- ref_fit$loglik[2]

fit_model <- function(i) {
  pcs_i <- pc_sets[[grid$pc[i]]]; cov_i <- cov_sets[[grid$cov[i]]]; re_i <- re_sets[[grid$re[i]]]
  form  <- paste("Surv(time, status) ~", paste(c("strain", pcs_i, cov_i, if (length(re_i)) paste0("(1 | ", re_i, ")")), collapse = " + "))
  fit   <- tryCatch(
    if (length(re_i) == 0) coxph(as.formula(form), data = df)
    else coxme(as.formula(form), data = df, varlist = lapply(re_i, function(r) if (r == "mouse_id") coxmeMlist(list(grm_pd)) else coxmeFull())),
    error = function(e) NULL
  )
  label <- sprintf("M%03d [PC: %s | Cov: %s | RE: %s]", i, grid$pc[i], grid$cov[i], grid$re[i])
  if (is.null(fit)) return(data.frame(Model = label, Formula = form, LogLik = NA, N_Params = NA, AIC = NA, LRT_Stat = NA, LRT_pvalue = NA))
  is_me <- inherits(fit, "coxme")
  ll    <- if (is_me) unname(fit$loglik["Integrated"]) else fit$loglik[2]
  k     <- length(fit$coefficients) + if (is_me) length(unlist(fit$vcoef)) else 0
  lrt   <- 2 * (ll - ref_ll)
  data.frame(Model = label, Formula = form, LogLik = round(ll, 2), N_Params = k, AIC = round(-2 * ll + 2 * k, 2),
             LRT_Stat = round(lrt, 2), LRT_pvalue = if (k > 1) pchisq(lrt, df = k - 1, lower.tail = FALSE) else NA)
}

results_df <- bind_rows(lapply(seq_len(nrow(grid)), fit_model)) %>%
  mutate(Delta_AIC = round(AIC - min(AIC, na.rm = TRUE), 2)) %>%
  arrange(AIC)

completeness <- data.frame(Variable = names(df), Complete = colSums(!is.na(df)), Missing = colSums(is.na(df)))
write.xlsx(list(Model_Ranking = results_df, Variable_Completeness = completeness), file.path(DIR_RESULTS, "systematic_model_selection_results.xlsx"), overwrite = TRUE)

# 3. Top-10 table figure
top10 <- results_df %>% filter(!is.na(AIC)) %>% head(10) %>%
  transmute(Model = Formula, LogLik, AIC, Delta_AIC, LRT_pvalue = formatC(LRT_pvalue, format = "e", digits = 2))

tab_theme <- ttheme_default(
  core    = list(bg_params = list(fill = c("white", "gray96")), fg_params = list(fontsize = 9, hjust = 0, x = 0.03), padding = unit(c(4, 4), "mm")),
  colhead = list(bg_params = list(fill = "gray20"), fg_params = list(col = "white", fontface = "bold", fontsize = 10), padding = unit(c(5, 5), "mm"))
)
fig_table <- as_ggplot(tableGrob(top10, rows = NULL, theme = tab_theme)) +
  labs(title = "Top 10 candidate null Cox models ranked by AIC",
       subtitle = "AIC based on the integrated partial log-likelihood; k = fixed effects + variance components. Lower AIC indicates better fit.") +
  theme(plot.title = element_text(face = "bold", size = 10, margin = margin(t = 12, b = 4)),
        plot.subtitle = element_text(size = 8.5, color = "gray30", margin = margin(b = 12)),
        plot.margin = margin(10, 10, 10, 10))
ggsave(file.path(DIR_OUT_FIG, "Figure_Null_Models_Summary.tiff"), fig_table, width = 12, height = 4.6, dpi = 300, compression = "lzw")
# 4. Table 2 ----
# Needs only `results_df`: run from here if the ranking is already in memory.
pretty_terms <- function(x) {
  x <- sub("^Surv\\(time, status\\) ~ ", "", x)
  x <- gsub("strain", "line", x)
  x <- gsub("weeks_at_first_dox_dose", "age", x)
  gsub("mouse_id", "GRM", x)
}

table2 <- results_df %>%
  filter(!is.na(AIC)) %>%
  head(10) %>%
  transmute(Model = pretty_terms(Formula), k = as.integer(N_Params),
            `Log-likelihood` = LogLik, AIC = AIC, `Delta AIC` = Delta_AIC)

write.xlsx(table2, file.path(DIR_RESULTS, "Table_Null_Models.xlsx"), overwrite = TRUE)
# doxostrain_correlations.R - Within-batch correlation matrices between recorded parameters, and Cox models of survival per SD

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, survival, coxme, readxl, openxlsx, ggplot2, here)

TIME_COL      <- "survival_after_first_dox_dose"
STATUS_COL    <- "survival_dox"       # 1 = found dead, 0 = sacrificed
GROUPS        <- c("C57", "CD1", "F2mC57", "F2mCD1")
COVARIATES    <- "weeks_at_first_dox_dose"
RANDOM        <- "father"             # random intercept by family in Cox models; NA to disable
DOSE_INTERVAL <- 7                    # days between DOX doses (landmark for weight loss at dose k)
MIN_N_PAIR    <- 10
MIN_N_COX     <- 20
MIN_DEATHS    <- 5
DIR_PROCESSED <- here("data_processed")
DIR_FIGURES   <- here("figures", "correlations")
DIR_RESULTS   <- here("results")
for (dd in c(DIR_FIGURES, DIR_RESULTS)) dir.create(dd, showWarnings = FALSE, recursive = TRUE)

d <- as.data.table(read_excel(file.path(DIR_PROCESSED, "doxostrain_processed_data.xlsx"), guess_max = 5000))[group == "DOX" & strain %in% GROUPS]
d[, `:=`(time = as.numeric(get(TIME_COL)), status = as.integer(get(STATUS_COL)), set_f = fifelse(is.na(set), "NA", as.character(set)))]
catalog <- as.data.table(read_excel(file.path(DIR_PROCESSED, "variables_catalog.xlsx")))
vars <- intersect(catalog$v, names(d))

# 1. Within-group Spearman matrices, batch (set) removed by within-set centering ----
center_set <- function(x, s) if (uniqueN(s[!is.na(x)]) < 2) x else x - ave(x, s, FUN = function(z) mean(z, na.rm = TRUE))

cor_group <- function(g) {
  x <- d[strain == g]
  v <- vars[sapply(vars, function(k) sum(!is.na(x[[k]])) >= MIN_N_PAIR && uniqueN(na.omit(x[[k]])) > 2)]
  M <- sapply(v, function(k) center_set(as.numeric(x[[k]]), x$set_f))
  r <- suppressWarnings(cor(M, use = "pairwise.complete.obs", method = "spearman"))
  n <- crossprod(!is.na(M))
  p <- 2 * pt(-abs(r * sqrt(pmax(n - 2, 1) / pmax(1 - r^2, 1e-12))), pmax(n - 2, 1))
  r[n < MIN_N_PAIR] <- NA; p[n < MIN_N_PAIR] <- NA; diag(r) <- NA; diag(p) <- NA
  q <- p; ut <- upper.tri(p) & !is.na(p)
  q[ut] <- p.adjust(p[ut], "BH"); q[lower.tri(q)] <- t(q)[lower.tri(q)]
  list(group = g, n = nrow(x), vars = v, r = r, p = p, q = q, n_pair = n)
}
cors <- setNames(lapply(GROUPS, cor_group), GROUPS)

long <- rbindlist(lapply(cors, function(cg) {
  i <- which(upper.tri(cg$r) & !is.na(cg$r), arr.ind = TRUE)
  data.table(group = cg$group, var1 = cg$vars[i[, 1]], var2 = cg$vars[i[, 2]], rho = cg$r[i], n = cg$n_pair[i], p = cg$p[i], fdr = cg$q[i])
}))
setorder(long, group, p)

for (cg in cors) {
  ord <- factor(cg$vars, cg$vars)
  hm <- data.table(var1 = rep(ord, length(ord)), var2 = rep(ord, each = length(ord)), rho = as.numeric(cg$r), sig = as.numeric(cg$q) < 0.05)
  p <- ggplot(hm, aes(var1, var2, fill = rho)) +
    geom_tile() +
    geom_point(data = hm[sig %in% TRUE], size = 0.4, colour = "black") +
    scale_fill_gradient2(low = "#2B4C7E", mid = "white", high = "#A41E2F", midpoint = 0, limits = c(-1, 1), na.value = "grey92", name = "Spearman") +
    labs(title = sprintf("DOX %s - within-set Spearman correlations (n = %d; dot = FDR < 0.05)", cg$group, cg$n), x = NULL, y = NULL) +
    theme_minimal(base_size = 6) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 10))
  s <- max(7, 0.11 * length(cg$vars))
  ggsave(file.path(DIR_FIGURES, paste0("Correlation_Heatmap_DOX_", cg$group, ".tiff")), p, width = s, height = s, dpi = 300, compression = "lzw", limitsize = FALSE)
}

# 2. Survival: Cox per SD for baseline variables and landmark Cox for weight loss during the DOX cycle ----
fit_cox <- function(f, x) {
  m <- NULL; model <- "coxph"
  if (!is.na(RANDOM) && RANDOM %in% names(x) && uniqueN(na.omit(x[[RANDOM]])) > 2) {
    m <- tryCatch(coxme(update(f, as.formula(paste(". ~ . + (1 |", RANDOM, ")"))), data = x), error = function(e) NULL)
    if (!is.null(m)) model <- "coxme"
  }
  if (is.null(m)) m <- tryCatch(coxph(f, data = x), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  b <- if (model == "coxme") fixef(m) else coef(m)
  list(b = b, se = setNames(sqrt(diag(as.matrix(vcov(m)))), names(b)), model = model)
}

prep_surv <- function(x, v) {
  k  <- suppressWarnings(as.integer(sub("^delta_weight_dose_", "", v)))
  L  <- if (is.na(k)) 0 else DOSE_INTERVAL * (k - 1)
  cv <- unique(c(COVARIATES, if (!is.na(k)) "weight_dose_1"))
  x  <- x[!is.na(get(v)) & time > L & complete.cases(x[, ..cv])]
  if (nrow(x) >= 3 && sd(x[[v]]) > 0) x[, `:=`(z = as.numeric(scale(get(v))), t_lm = time - L)]
  list(x = x, L = L, cv = cv, tp = if (is.na(k)) "Basal" else paste("From dose", k))
}

surv_vars <- intersect(catalog[tp == "w0" | grepl("^delta_weight_dose_", v), v], names(d))

surv <- rbindlist(lapply(GROUPS, function(g) rbindlist(lapply(surv_vars, function(v) {
  s <- prep_surv(d[strain == g], v); x <- s$x
  row <- data.table(group = g, variable = v, timepoint = s$tp, landmark_day = s$L, n = nrow(x), n_deaths = sum(x$status),
                    HR_per_SD = NA_real_, HR_low = NA_real_, HR_high = NA_real_, p = NA_real_, model = NA_character_)
  if (nrow(x) < MIN_N_COX || sum(x$status) < MIN_DEATHS || !"z" %in% names(x)) return(row)
  r <- fit_cox(as.formula(paste("Surv(t_lm, status) ~ z +", paste(s$cv, collapse = " + "))), x)
  if (is.null(r)) return(row)
  b <- r$b[["z"]]; se <- r$se[["z"]]
  row[, `:=`(HR_per_SD = exp(b), HR_low = exp(b - 1.96 * se), HR_high = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)), model = r$model)]
}))))
surv[, fdr := p.adjust(p, "BH"), by = group]

f2_int <- rbindlist(lapply(surv_vars, function(v) {
  s <- prep_surv(d[strain %in% c("F2mC57", "F2mCD1")], v); x <- s$x
  if (nrow(x) < MIN_N_COX || sum(x$status) < MIN_DEATHS || !"z" %in% names(x)) return(data.table(variable = v, p_interaction_line = NA_real_))
  x[, line := factor(strain, c("F2mC57", "F2mCD1"))]
  r <- fit_cox(as.formula(paste("Surv(t_lm, status) ~ z * line +", paste(s$cv, collapse = " + "))), x)
  i <- if (is.null(r)) NA else grep("^z:line", names(r$b))[1]
  data.table(variable = v, p_interaction_line = if (is.na(i)) NA_real_ else 2 * pnorm(-abs(r$b[[i]] / r$se[[i]])))
}))

fp <- surv[!is.na(HR_per_SD)][, `:=`(variable = factor(variable, rev(surv_vars)), group = factor(group, GROUPS), sig = fdr < 0.05)]
p <- ggplot(fp, aes(HR_per_SD, variable, colour = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = HR_low, xmax = HR_high), width = 0.25) +
  geom_point(size = 1.8) +
  facet_wrap(~ group, nrow = 1) +
  scale_x_log10() +
  scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "#A41E2F"), labels = c(`FALSE` = "FDR >= 0.05", `TRUE` = "FDR < 0.05"), na.value = "grey70", name = NULL) +
  labs(x = "Hazard ratio of death per 1 SD (log scale)", y = NULL, title = "DOX survival - baseline and during-cycle predictors") +
  theme_bw(base_size = 9) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave(file.path(DIR_FIGURES, "Survival_Forest_DOX.tiff"), p, width = 12, height = max(4, 0.22 * length(surv_vars) + 1.5), dpi = 300, compression = "lzw")

# 3. Excel ----
wb <- createWorkbook()
st_head  <- createStyle(fontColour = "#FFFFFF", fgFill = "#2C3E50", halign = "center", textDecoration = "bold", fontSize = 9, wrapText = TRUE)
st_title <- createStyle(textDecoration = "bold", fontSize = 12)
st_num   <- createStyle(halign = "center", numFmt = "0.0000")
st_bold  <- createStyle(textDecoration = "bold")
st_green <- createStyle(bgFill = "#D5F5E3")

write_block <- function(sh, title, m, row0) {
  rr <- (row0 + 2):(row0 + 1 + nrow(m)); cc <- 2:(ncol(m) + 1)
  writeData(wb, sh, title, startRow = row0, startCol = 1); addStyle(wb, sh, st_title, rows = row0, cols = 1)
  writeData(wb, sh, data.frame(Variable = rownames(m), round(m, 4), check.names = FALSE), startRow = row0 + 1)
  addStyle(wb, sh, st_head, rows = row0 + 1, cols = c(1, cc), gridExpand = TRUE)
  addStyle(wb, sh, st_head, rows = rr, cols = 1, gridExpand = TRUE)
  addStyle(wb, sh, st_num, rows = rr, cols = cc, gridExpand = TRUE, stack = TRUE)
  list(rows = rr, cols = cc, next_row = max(rr) + 3)
}

for (cg in cors) {
  sh <- paste0("DOX_", cg$group)
  addWorksheet(wb, sh)
  b1 <- write_block(sh, sprintf("DOX %s (n = %d, %d variables) - Spearman rho, within-set | bold = FDR < 0.05", cg$group, cg$n, length(cg$vars)), cg$r, 1)
  conditionalFormatting(wb, sh, cols = b1$cols, rows = b1$rows, style = c("#8B0000", "#FFFFFF", "#006400"), rule = c(-1, 0, 1), type = "colorScale")
  sig <- which(cg$q < 0.05, arr.ind = TRUE)
  if (nrow(sig)) addStyle(wb, sh, st_bold, rows = min(b1$rows) - 1 + sig[, 1], cols = 1 + sig[, 2], gridExpand = FALSE, stack = TRUE)
  b2 <- write_block(sh, "Raw p-value", cg$p, b1$next_row)
  conditionalFormatting(wb, sh, cols = b2$cols, rows = b2$rows, rule = "<0.05", style = st_green)
  b3 <- write_block(sh, "FDR (Benjamini-Hochberg) - green: FDR < 0.05", cg$q, b2$next_row)
  conditionalFormatting(wb, sh, cols = b3$cols, rows = b3$rows, rule = "<0.05", style = st_green)
  setColWidths(wb, sh, cols = 1, widths = 28); setColWidths(wb, sh, cols = b1$cols, widths = 7)
  freezePane(wb, sh, firstActiveRow = 3, firstActiveCol = 2)
}

sig_red <- createStyle(fontColour = "#9C0006", bgFill = "#FFC7CE", textDecoration = "bold")
for (sh in list(list("Correlations_Long", long), list("Survival_Cox", surv), list("F2_Line_Interaction", f2_int))) {
  addWorksheet(wb, sh[[1]]); writeData(wb, sh[[1]], sh[[2]]); freezePane(wb, sh[[1]], firstRow = TRUE)
  for (cl in which(names(sh[[2]]) %in% c("p", "fdr", "p_interaction_line")))
    conditionalFormatting(wb, sh[[1]], cols = cl, rows = 2:(nrow(sh[[2]]) + 1), rule = "<0.05", style = sig_red)
}
addWorksheet(wb, "Parameters")
writeData(wb, "Parameters", data.table(
  Parameter = c("Groups", "Correlation", "Batch control", "Minimum n per pair", "Multiple testing",
                "Survival model", "Survival covariates", "Weight loss during cycle", "Minimum n / deaths for Cox"),
  Value = c(paste("DOX", GROUPS, collapse = ", "), "Spearman, pairwise complete observations",
            "Each variable centered within set before correlating", MIN_N_PAIR, "BH FDR within each group",
            if (is.na(RANDOM)) "Cox (coxph)" else paste("Mixed Cox (coxme), random intercept by", RANDOM, "- coxph if it fails"),
            paste(c(COVARIATES, "+ weight_dose_1 for weight-loss variables"), collapse = " "),
            sprintf("Landmark at dose k (day %d x (k - 1)): animals alive at dose k, survival time counted from that dose", DOSE_INTERVAL),
            paste(MIN_N_COX, "/", MIN_DEATHS))))
saveWorkbook(wb, file.path(DIR_RESULTS, "DoxoStrain_Correlations.xlsx"), overwrite = TRUE)

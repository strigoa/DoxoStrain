# survival_curves.R - Kaplan-Meier curves of the parental strains and the F2 lines, median survival and log-rank tests

if (!require("pacman")) install.packages("pacman")
pacman::p_load(readxl, survminer, survival, dplyr, tidyr, openxlsx, gridExtra, ggpubr, here)

DIR_ROOT    <- dirname(here())
DIR_FIGURES <- here("figures", "survival")
DIR_RESULTS <- here("results")
dir.create(DIR_FIGURES, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_RESULTS, showWarnings = FALSE, recursive = TRUE)

find_root_file <- function(pattern) {
 hits <- list.files(DIR_ROOT, pattern, full.names = TRUE, ignore.case = TRUE)
 stopifnot("Phenotype database not found in the project root" = length(hits) > 0)
 hits[1]
}
PATH_DATA <- find_root_file("^Dox.*Data_tidy\\.xlsx$")

F2_LINES <- c("F2mC57", "F2mCD1")

# Each subset is written with its own suffix: the thesis uses batches 1-10, the full cohort is kept for internal use.
# The batch restriction applies to the F2 cohort only, because the parental strains carry no batch number.
SUBSETS <- list(
 sets1_10 = list(keep = function(d) dplyr::filter(d, !strain %in% F2_LINES | (!is.na(set_num) & set_num <= 10)),
                 suffix = "_sets1_10"),
 all      = list(keep = function(d) d, suffix = "_all_sets")
)

config <- list(
 # The genotyping curves describe the animals as selected, so array QC exclusions are kept in them.
 excluded_animals = character(0),
 palettes = list(strain = c("C57" = "#57564F", "F2mCD1" = "#2C5EAD", "F2mC57" = "#1F6F5F", "CD1" = "#AF1740"),
                 survival_group = list(F2mC57 = c("Long survival" = "#1F7D53", "Short survival" = "#90C67C"),
                                       F2mCD1 = c("Long survival" = "#3A59D1", "Short survival" = "#7AC6D2"))),
 plot = list(break.time.by = 1, xlim = c(0, 20), xlab = "Weeks post-DOX cycle",
             shift = 4, dosing_period = c(0, 4), dosing_fill = "grey70", dosing_alpha = 0.5,
             height = 7.5, width = 8, base_size = 14, censor = TRUE, surv.median.line = "hv",
             risk.table.height = 0.25, risk.table.y.text = FALSE))

# Functions ----
shift_x_axis <- function(gg, break.by, xlim, shift) {
 gg + scale_x_continuous(breaks = seq(xlim[1], xlim[2], by = break.by),
                         labels = seq(xlim[1], xlim[2], by = break.by) - shift, limits = xlim)
}

add_dosing_period <- function(gg, dosing_period, fill, alpha) {
 gg$layers <- append(gg$layers, list(annotate("rect", xmin = dosing_period[1], xmax = dosing_period[2],
                                              ymin = -Inf, ymax = Inf, fill = fill, alpha = alpha)), after = 0)
 gg
}

make_survival_plot <- function(fit, data, legend.labs = NULL, palette = NULL, filename, title = NULL,
                               pval = TRUE, conf.int = TRUE, risk.table = TRUE, legend = "top", plot_cfg = config$plot) {
 sp <- ggsurvplot(fit, data = data, legend = legend, legend.labs = legend.labs, pval = pval, conf.int = conf.int,
                  palette = palette, risk.table = risk.table, censor = plot_cfg$censor,
                  surv.median.line = plot_cfg$surv.median.line, risk.table.height = plot_cfg$risk.table.height,
                  risk.table.y.text = plot_cfg$risk.table.y.text, break.time.by = plot_cfg$break.time.by,
                  xlim = plot_cfg$xlim, xlab = plot_cfg$xlab, title = title,
                  ggtheme = theme_survminer(base_size = plot_cfg$base_size))
 sp$plot <- add_dosing_period(sp$plot, plot_cfg$dosing_period, plot_cfg$dosing_fill, plot_cfg$dosing_alpha)
 sp$plot <- shift_x_axis(sp$plot, plot_cfg$break.time.by, plot_cfg$xlim, plot_cfg$shift) + theme(legend.title = element_blank())
 if (risk.table) sp$table <- shift_x_axis(sp$table, plot_cfg$break.time.by, plot_cfg$xlim, plot_cfg$shift)
 combined <- if (risk.table) arrange_ggsurvplots(list(sp), print = FALSE, ncol = 1, nrow = 1) else sp$plot
 ggsave(file.path(DIR_FIGURES, filename), plot = combined, dpi = 300, bg = "white",
        height = plot_cfg$height, width = plot_cfg$width, compression = "lzw")
 invisible(sp)
}

# Median survival with its confidence interval, plus animals at risk and events per stratum.
median_survival_table <- function(fit, comparison, subset_name, shift = config$plot$shift) {
 tab <- as.data.frame(summary(fit)$table)
 tab$strata <- rownames(tab)
 surv_median(fit) %>%
  left_join(dplyr::select(tab, strata, n = records, events), by = "strata") %>%
  mutate(across(c(median, lower, upper), ~ .x - shift),
         median_reached = !is.na(median), subset = subset_name, comparison = comparison, .before = 1)
}

PARENTAL_GROUPS <- c("C57", "CD1")
F2_GROUPS <- c("F2mC57", "F2mCD1")

tab_theme <- ttheme_default(
 core    = list(bg_params = list(fill = c("white", "gray96")), fg_params = list(fontsize = 9, hjust = 0, x = 0.03), padding = unit(c(4, 4), "mm")),
 colhead = list(bg_params = list(fill = "gray20"), fg_params = list(col = "white", fontface = "bold", fontsize = 10), padding = unit(c(5, 5), "mm"))
)

make_median_table_plot <- function(d, groups, filename, width = 4, height = 1.4) {
 tab <- d %>%
  filter(comparison == "All strains", group %in% groups) %>%
  arrange(match(group, groups)) %>%
  transmute(Group = group, `Median survival (weeks)` = median_from_first_dose_95CI)
 if (nrow(tab) == 0) return(invisible(NULL))
 fig <- as_ggplot(tableGrob(tab, rows = NULL, theme = tab_theme)) + theme(plot.margin = margin(4, 4, 4, 4))
 ggsave(file.path(DIR_FIGURES, filename), fig, width = width, height = height, dpi = 300, compression = "lzw")
}

pw_p <- function(m, a, b) {
 if (is.null(m)) return(NA_real_)
 if (a %in% rownames(m) && b %in% colnames(m)) return(m[a, b])
 if (b %in% rownames(m) && a %in% colnames(m)) return(m[b, a])
 NA_real_
}

# A numeric p is drawn as the Holm-adjusted label; TRUE falls back to the unadjusted test of the panel.
pw_label <- function(p) if (is.na(p)) TRUE else paste0("p = ", formatC(p, format = "e", digits = 1), " (Holm)")

fmt_ci <- function(m, lo, hi) {
 ifelse(is.na(m), "Not reached",
        paste0(formatC(m, format = "f", digits = 2), " (",
               ifelse(is.na(lo), "NR", formatC(lo, format = "f", digits = 2)), " to ",
               ifelse(is.na(hi), "NR", formatC(hi, format = "f", digits = 2)), ")"))
}

logrank_table <- function(data, by, comparison, subset_name) {
 d <- droplevels(data)
 if (nlevels(factor(d[[by]])) < 2) return(NULL)
 sd <- survdiff(as.formula(paste0("Surv(weeks_after_start, survival_dox) ~ ", by)), data = d)
 df <- length(sd$n) - 1
 data.frame(subset = subset_name, comparison = comparison, chisq = unname(sd$chisq), df = df,
            p_value = pchisq(sd$chisq, df, lower.tail = FALSE))
}

# Data ----
doxstrain <- read_excel(PATH_DATA, guess_max = 5000) %>%
 mutate(strain = dplyr::recode(strain, GJI = "F2mC57", GJL = "F2mCD1"),
        weeks_after_start = survival_after_first_dox_dose / 7,
        set_num = suppressWarnings(as.numeric(as.character(set))))

dox_all  <- filter(doxstrain, group == "DOX", strain %in% names(config$palettes$strain))
excluded <- dox_all %>% filter(is.na(weeks_after_start) | is.na(survival_dox)) %>%
 select(animal, set, strain, survival_after_first_dox_dose, survival_dox)
no_batch <- dox_all %>% filter(is.na(set_num)) %>% count(strain, name = "n_without_batch")

# One pass per subset ----
medians <- list(); median_summary <- list(); table_median <- list(); pairwise <- list(); counts <- list(); logrank <- list()

for (sb in names(SUBSETS)) {
 sfx  <- SUBSETS[[sb]]$suffix
 keep <- SUBSETS[[sb]]$keep
 d_dox <- dox_all %>%
  filter(!is.na(weeks_after_start), !is.na(survival_dox)) %>%
  keep() %>%
  mutate(strain = factor(strain, levels = names(config$palettes$strain)))
 if (nrow(d_dox) == 0) next
 
 d_pure <- d_dox %>% filter(strain %in% c("C57", "CD1")) %>% droplevels()
 d_f2   <- d_dox %>% filter(strain %in% F2_LINES) %>% droplevels() %>%
  mutate(strain = factor(strain, levels = F2_LINES))
 d_gji  <- d_dox %>% filter(strain == "F2mC57") %>% mutate(set = factor(set))
 d_gjl  <- d_dox %>% filter(strain == "F2mCD1") %>% mutate(set = factor(set))
 genotyped <- d_dox %>%
  filter(snp_array %in% 1, !animal %in% config$excluded_animals, !is.na(group_snp_array)) %>%
  mutate(grupo = factor(if_else(group_snp_array == "long", "Long survival", "Short survival"),
                        levels = c("Long survival", "Short survival")))
 
 counts[[sb]] <- d_dox %>% count(strain, set_num, name = "n") %>% mutate(subset = sb, .before = 1)
 
 pw_mat <- if (nlevels(droplevels(d_dox$strain)) > 1)
  pairwise_survdiff(Surv(weeks_after_start, survival_dox) ~ strain, data = d_dox, p.adjust.method = "holm")$p.value else NULL
 if (!is.null(pw_mat))
  pairwise[[sb]] <- pw_mat %>% as.table() %>% as.data.frame() %>% filter(!is.na(Freq)) %>%
  rename(group1 = Var1, group2 = Var2, p_adj_holm = Freq) %>% mutate(subset = sb, .before = 1)
 
 # A subset can leave a group empty. survminer re-evaluates the call stored in the fit, so survfit is kept inline
 # and the check is made before calling it rather than inside a wrapper function.
 has_data <- function(x) nrow(x) > 0 && any(!is.na(x$weeks_after_start))
 fit_all  <- if (has_data(d_dox))  survfit(Surv(weeks_after_start, survival_dox) ~ strain, data = d_dox)  else NULL
 fit_pure <- if (has_data(d_pure)) survfit(Surv(weeks_after_start, survival_dox) ~ strain, data = d_pure) else NULL
 fit_f2   <- if (has_data(d_f2))   survfit(Surv(weeks_after_start, survival_dox) ~ strain, data = d_f2)   else NULL
 fit_gji  <- if (has_data(d_gji))  survfit(Surv(weeks_after_start, survival_dox) ~ set,    data = d_gji)  else NULL
 fit_gjl  <- if (has_data(d_gjl))  survfit(Surv(weeks_after_start, survival_dox) ~ set,    data = d_gjl)  else NULL
 
 if (!is.null(fit_all))
  make_survival_plot(fit_all, d_dox, legend.labs = levels(d_dox$strain),
                     palette = unname(config$palettes$strain), filename = paste0("survival_all_strains", sfx, ".tiff"))
 if (!is.null(fit_pure))
  make_survival_plot(fit_pure, d_pure, legend.labs = levels(d_pure$strain),
                     pval = pw_label(pw_p(pw_mat, "C57", "CD1")),
                     palette = unname(config$palettes$strain[levels(d_pure$strain)]), filename = paste0("survival_CD1_C57", sfx, ".tiff"))
 if (!is.null(fit_f2))
  make_survival_plot(fit_f2, d_f2, legend.labs = c("F2mC57", "F2mCD1"),
                     pval = pw_label(pw_p(pw_mat, "F2mC57", "F2mCD1")),
                     palette = unname(config$palettes$strain[F2_LINES]), filename = paste0("survival_F2mC57_F2mCD1", sfx, ".tiff"))
 if (!is.null(fit_gji))
  make_survival_plot(fit_gji, d_gji, filename = paste0("survival_sets_F2mC57dox", sfx, ".tiff"), conf.int = FALSE,
                     legend = "right", plot_cfg = modifyList(config$plot, list(height = 12.5, width = 11)))
 if (!is.null(fit_gjl))
  make_survival_plot(fit_gjl, d_gjl, filename = paste0("survival_sets_F2mCD1dox", sfx, ".tiff"), conf.int = FALSE,
                     legend = "right", plot_cfg = modifyList(config$plot, list(height = 12.5, width = 11)))
 
 extremes <- list()
 for (s in F2_LINES) {
  dd <- filter(genotyped, strain == s)
  if (!has_data(dd)) next
  extremes[[s]] <- survfit(Surv(weeks_after_start, survival_dox) ~ grupo, data = dd)
  make_survival_plot(extremes[[s]], dd, legend.labs = paste(s, levels(dd$grupo)), pval = FALSE,
                     palette = unname(config$palettes$survival_group[[s]]), title = paste(s, "survival"),
                     filename = paste0("survivalplot_", s, "_genotyped", sfx, ".tiff"))
 }
 
 med <- function(fit, label) if (is.null(fit)) NULL else median_survival_table(fit, label, sb)
 medians[[sb]] <- bind_rows(
  med(fit_all,  "All strains"),
  med(fit_pure, "C57 vs CD1"),
  med(fit_f2,   "F2mC57 vs F2mCD1"),
  med(fit_gji,  "F2mC57 sets"),
  med(fit_gjl,  "F2mCD1 sets"),
  med(extremes$F2mC57, "F2mC57 genotyped long vs short"),
  med(extremes$F2mCD1, "F2mCD1 genotyped long vs short"))
 
 median_summary[[sb]] <- medians[[sb]] %>%
  filter(comparison %in% c("All strains", "F2mC57 genotyped long vs short", "F2mCD1 genotyped long vs short")) %>%
  transmute(subset, comparison, group = sub("^(strain|grupo)=", "", strata), n, events,
            median_weeks_post_cycle = median, ci_lower = lower, ci_upper = upper,
            median_weeks_from_first_dose = median + config$plot$shift, median_reached)
 
 table_median[[sb]] <- median_summary[[sb]] %>%
  transmute(subset, comparison, group, n, deaths = events,
            median_from_first_dose_95CI = fmt_ci(median_weeks_from_first_dose,
                                                 ci_lower + config$plot$shift, ci_upper + config$plot$shift),
            median_post_cycle_95CI = fmt_ci(median_weeks_post_cycle, ci_lower, ci_upper))
 
 make_median_table_plot(table_median[[sb]], PARENTAL_GROUPS, paste0("median_survival_parental", sfx, ".tiff"))
 make_median_table_plot(table_median[[sb]], F2_GROUPS, paste0("median_survival_F2", sfx, ".tiff"))
 
 logrank[[sb]] <- bind_rows(
  logrank_table(d_dox,  "strain", "All strains", sb),
  logrank_table(d_pure, "strain", "C57 vs CD1", sb),
  logrank_table(d_f2,   "strain", "F2mC57 vs F2mCD1", sb),
  logrank_table(filter(genotyped, strain == "F2mC57"), "grupo", "F2mC57 genotyped long vs short", sb),
  logrank_table(filter(genotyped, strain == "F2mCD1"), "grupo", "F2mCD1 genotyped long vs short", sb))
 
}

write.xlsx(list(Table_Median_Survival = bind_rows(table_median),
                Median_Survival = bind_rows(median_summary), Animals_per_Subset = bind_rows(counts),
                Animals_without_Batch = no_batch, Median_Survival_Detail = bind_rows(medians),
                LogRank_Global = bind_rows(logrank),
                Pairwise_LogRank = bind_rows(pairwise), Excluded_No_Survival = excluded),
           file.path(DIR_RESULTS, "survival_results.xlsx"), overwrite = TRUE)
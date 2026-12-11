# 09_km_top_locus_carrier.R - Kaplan-Meier curves and per-background Cox HR by carrier status at the top interaction SNP,
# and export of carrier status for plotting with the main DoxoStrain script

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, survival, survminer, ggplot2, openxlsx, here)

DIR_PROCESSED <- here("data_processed")
DIR_RESULTS   <- here("results")
DIR_OUT_FIG   <- here("figures")
dir.create(DIR_OUT_FIG, showWarnings = FALSE, recursive = TRUE)

# Fixed rather than taken as the minimum p-value: the top markers are in complete linkage disequilibrium and
# tie exactly, so every script must name the same one.
LEAD_SNP <- "AX-170453961"

config <- list(
  palettes = list(F2mC57 = c("#90C67C", "#1F7D53"), F2mCD1 = c("#7AC6D2", "#3A59D1")),
  plot = list(break.time.by = 1, xlim = c(0, 20), xlab = "Weeks post-DOX cycle",
              shift = 4, dosing_period = c(0, 4), dosing_fill = "grey70", dosing_alpha = 0.5,
              height = 7, width = 6, base_size = 12, censor = TRUE, surv.median.line = "hv",
              risk.table.height = 0.25, risk.table.y.text = FALSE))

shift_x_axis <- function(gg, break.by, xlim, shift) {
  gg + scale_x_continuous(breaks = seq(xlim[1], xlim[2], by = break.by),
                          labels = seq(xlim[1], xlim[2], by = break.by) - shift, limits = xlim)
}

add_dosing_period <- function(gg, dosing_period, fill, alpha) {
  gg$layers <- append(gg$layers, list(annotate("rect", xmin = dosing_period[1], xmax = dosing_period[2],
                                               ymin = -Inf, ymax = Inf, fill = fill, alpha = alpha)), after = 0)
  gg
}

make_survival_plot <- function(fit, data, legend.labs, palette, filename, title = NULL,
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
  ggsave(file.path(DIR_OUT_FIG, filename), plot = combined, dpi = 300, bg = "white",
         height = plot_cfg$height, width = plot_cfg$width, compression = "lzw")
  invisible(sp)
}

# Data ----
ph   <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))
geno <- as.data.table(readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds")))

ph[, dosage := as.numeric(unlist(geno[probeset_id == LEAD_SNP, ph$animal, with = FALSE]))]
ph[, `:=`(line = factor(strain, c("F2mC57", "F2mCD1")),
          weeks_after_start = time / 7,
          carrier = factor(ifelse(dosage > 0, "Carrier (1-2 copies)", "Non-carrier (0 copies)"),
                           c("Non-carrier (0 copies)", "Carrier (1-2 copies)")))]
d <- ph[!is.na(dosage)]

# Curves and per-background hazard ratios ----
stats <- rbindlist(lapply(levels(d$line), function(l) {
  x  <- d[line == l]
  fit <- survfit(Surv(weeks_after_start, status) ~ carrier, data = x)
  make_survival_plot(fit, x, legend.labs = paste(l, levels(x$carrier)),
                     palette = config$palettes[[l]], title = l,
                     filename = paste0("survival_carrier_", l, ".tiff"))
  cx <- summary(coxph(Surv(weeks_after_start, status) ~ carrier + PC1 + PC2 + PC3 + weeks_at_first_dox_dose, data = x))$conf.int[1, ]
  x[, .(n = .N, deaths = sum(status), pct_dead = round(100 * mean(status)),
        median_survival_weeks_post_cycle = median(weeks_after_start) - config$plot$shift), by = carrier][order(carrier)][, `:=`(
          line = l, logrank_p = 1 - pchisq(survdiff(Surv(weeks_after_start, status) ~ carrier, data = x)$chisq, 1),
          HR_carrier = cx[1], HR_low = cx[3], HR_high = cx[4])]
}))
geno_table <- dcast(d[, .N, by = .(line, dosage)], line ~ dosage, value.var = "N", fill = 0)

write.xlsx(list(KM_Summary = stats, Genotype_Counts = geno_table), file.path(DIR_RESULTS, "KM_top_interaction_locus.xlsx"), overwrite = TRUE)

# Carrier status export (read by the carrier mode of DoxoStrain.R) ----
out    <- d[, .(animal, lead_snp = LEAD_SNP, genotype = dosage, carrier = fifelse(dosage > 0, "Carrier", "Non-carrier"))]
counts <- out[ph[, .(animal, strain)], on = "animal", nomatch = 0][, .N, by = .(strain, genotype, carrier)][order(strain, genotype)]

write.xlsx(list(Carrier = out, Counts = counts,
                Parameters = data.table(Parameter = c("Lead SNP", "Carrier definition", "Animals"),
                                        Value = c(LEAD_SNP, "1-2 copies of the coded allele", nrow(out)))),
           file.path(DIR_RESULTS, "top_locus_carrier.xlsx"), overwrite = TRUE)
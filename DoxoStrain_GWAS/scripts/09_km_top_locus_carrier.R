# 09_km_top_locus_carrier.R - Kaplan-Meier curves and per-background Cox HR by carrier status at the top interaction SNP,
# and export of carrier status for plotting with the main DoxoStrain script

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, survival, ggplot2, openxlsx, here)

DIR_PROCESSED <- here("data_processed")
DIR_RESULTS   <- here("results")
DIR_OUT_FIG   <- here("figures")
LEAD_TEST     <- "p_int"

ph   <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))
geno <- as.data.table(readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds")))
gwas <- readRDS(file.path(DIR_RESULTS, "GWAS_Coxme_GRM_Results_Raw.rds"))
snp  <- gwas[which.min(get(LEAD_TEST)), probeset_id]

ph[, dosage := as.numeric(unlist(geno[probeset_id == snp, ph$animal, with = FALSE]))]
ph[, line := factor(strain, c("F2mC57", "F2mCD1"))]
ph[, carrier := factor(ifelse(dosage > 0, "Carrier (1-2 copies)", "Non-carrier (0 copies)"), c("Non-carrier (0 copies)", "Carrier (1-2 copies)"))]
d <- ph[!is.na(dosage)]

# 1. Kaplan-Meier curves and per-background Cox hazard ratios
km <- rbindlist(lapply(levels(d$line), function(l) {
  s <- summary(survfit(Surv(time, status) ~ carrier, data = d[line == l]))
  data.table(line = l, carrier = sub("carrier=", "", s$strata), time = s$time, surv = s$surv)
}))
km <- rbind(km, unique(km[, .(line, carrier)])[, .(line, carrier, time = 0, surv = 1)])[order(line, carrier, time)]
km[, carrier := factor(carrier, levels(d$carrier))]

stats <- rbindlist(lapply(levels(d$line), function(l) {
  x  <- d[line == l]
  cx <- summary(coxph(Surv(time, status) ~ carrier + PC1 + PC2 + PC3 + weeks_at_first_dox_dose, data = x))$conf.int[1, ]
  x[, .(n = .N, deaths = sum(status), pct_dead = round(100 * mean(status)), median_survival = median(time)), by = carrier][order(carrier)][, `:=`(
    line = l, logrank_p = 1 - pchisq(survdiff(Surv(time, status) ~ carrier, data = x)$chisq, 1),
    HR_carrier = cx[1], HR_low = cx[3], HR_high = cx[4])]
}))
geno_table <- dcast(d[, .N, by = .(line, dosage)], line ~ dosage, value.var = "N", fill = 0)

lab <- stats[, .(lab = sprintf("n = %d vs %d\nLog-rank p = %.2g\nHR = %.2f (%.2f-%.2f)", n[1], n[2], logrank_p[1], HR_carrier[1], HR_low[1], HR_high[1])), by = line]

p <- ggplot(km, aes(time, surv, colour = carrier)) +
  geom_step(linewidth = 0.9) +
  facet_wrap(~ line) +
  geom_text(data = lab, aes(x = 5, y = 0.08, label = lab), inherit.aes = FALSE, hjust = 0, size = 3.5) +
  scale_colour_manual(values = c("grey40", "#A6192E"), name = snp) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = "Days after first DOX dose", y = "Survival") +
  theme_classic(base_size = 13) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold"))

ggsave(file.path(DIR_OUT_FIG, "KM_top_interaction_locus.tiff"), p, width = 10, height = 5, dpi = 600, compression = "lzw")
write.xlsx(list(KM_Summary = stats, Genotype_Counts = geno_table), file.path(DIR_RESULTS, "KM_top_interaction_locus.xlsx"), overwrite = TRUE)

# 2. Carrier status export (read by the carrier mode of DoxoStrain.R)
out <- d[, .(animal, lead_snp = snp, genotype = dosage, carrier = fifelse(dosage > 0, "Carrier", "Non-carrier"))]
counts <- out[ph[, .(animal, strain)], on = "animal", nomatch = 0][, .N, by = .(strain, genotype, carrier)][order(strain, genotype)]

write.xlsx(list(Carrier = out, Counts = counts,
                Parameters = data.table(Parameter = c("Lead SNP", "Selected by", "Carrier definition", "Animals"),
                                        Value = c(snp, LEAD_TEST, "1-2 copies of the coded allele (same as the KM figure)", nrow(out)))),
           file.path(DIR_RESULTS, "top_locus_carrier.xlsx"), overwrite = TRUE)
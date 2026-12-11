# doxostrain_longitudinal.R - Longitudinal trajectories of body weight and cardiac function, with mixed models

if (!require("pacman")) install.packages("pacman")
pacman::p_load(readxl, tidyverse, cowplot, lmerTest, openxlsx, here)

DIR_ROOT    <- dirname(here())
DIR_RESULTS <- here("results")
dir.create(DIR_RESULTS, showWarnings = FALSE, recursive = TRUE)

find_root_file <- function(pattern) {
 hits <- list.files(DIR_ROOT, pattern, full.names = TRUE, ignore.case = TRUE)
 stopifnot("Phenotype database not found in the project root" = length(hits) > 0)
 hits[1]
}
PATH_DATA <- find_root_file("^Dox.*Data_tidy\\.xlsx$")

# Config ----
config <- list(
 fig_path = here("figures", "longitudinal"), dpi = 300, fig_height = 4, fig_width = 8,
 dosing_period = c(-4, 0), dosing_fill = "grey85",
 datasets = list(
  pure = list(strains = c("C57", "CD1"), suffix = "C57_CD1",
              palette = c("CTRL C57" = "#D6CFB4", "DOX C57" = "#57564F", "CTRL CD1" = "#F16D34", "DOX CD1" = "#AF1740")),
  F2 = list(strains = c("F2mC57", "F2mCD1"), suffix = "F2mC57_F2mCD1",
            palette = c("CTRL F2mC57" = "#F7C04A", "DOX F2mC57" = "#1F6F5F", "CTRL F2mCD1" = "#4D55CC", "DOX F2mCD1" = "#2C5EAD"))))
dir.create(config$fig_path, showWarnings = FALSE, recursive = TRUE)

# Time points in weeks relative to the end of the DOX cycle (dose 1 = -4, dose 5 = 0).
# Body weight stops at the end of the cycle: post-cycle weights are available in too few animals and are not used downstream.
weight_times <- c(weight_dose_1 = -4, weight_dose_2 = -3, weight_dose_3 = -2, weight_dose_4 = -1, weight_dose_5 = 0)
at <- function(prefix, suffixes = c("_0", "_9")) setNames(c(-4, 9), paste0(prefix, suffixes))

parameters <- list(
 body_weight              = list(times = weight_times,                            ylabel = "Body weight (g)"),
 m_mode_lvef              = list(times = at("m_mode_lvef"),                       ylabel = "LVEF (%)"),
 m_mode_fs                = list(times = at("m_mode_fs"),                         ylabel = "Fractional shortening (%)"),
 m_mode_lv_mass_corrected = list(times = at("m_mode_lv_mass_corrected"),          ylabel = "LV mass corrected (mg)"),
 m_mode_lv_vol_d          = list(times = at("m_mode_lv_vol_d"),                   ylabel = "Diastolic LV volume (µL)"),
 m_mode_lvpw_d            = list(times = at("m_mode_lvpw_d"),                     ylabel = "Diastolic LV posterior wall thickness (mm)"),
 ivrt                     = list(times = at("ivrt", c("_0w", "_9w")),             ylabel = "IVRT (ms)"))

# Data ----
F2_LINES <- c("F2mC57", "F2mCD1")
MAX_SET  <- 10

raw <- read_excel(PATH_DATA, guess_max = 5000) %>%
 mutate(strain = dplyr::recode(strain, GJI = "F2mC57", GJL = "F2mCD1"),
        set_num = suppressWarnings(as.numeric(as.character(set)))) %>%
 filter(!strain %in% F2_LINES | (!is.na(set_num) & set_num <= MAX_SET))
for (p in c("lvef", "fs", "lv_mass_corrected", "lv_vol_d", "lvpw_d")) for (t in c(0, 9))
 raw[[paste0("m_mode_", p, "_", t)]] <- rowMeans(raw[paste0(t, c("_pslax_", "_sax_"), "m_mode_", p)], na.rm = TRUE)
raw <- mutate(raw, across(where(is.numeric), ~ if_else(is.finite(.x), .x, NA_real_)))

to_long <- function(df, times) df %>%
 select(animal, strain, group, all_of(names(times))) %>%
 pivot_longer(all_of(names(times)), names_to = "col", values_to = "value") %>%
 filter(!is.na(value)) %>%
 mutate(time = unname(times[col]))

# Plot and mixed model per parameter and dataset ----
model_tables <- list(); summaries <- list()
for (prm_name in names(parameters)) for (ds_name in names(config$datasets)) {
 prm <- parameters[[prm_name]]; ds <- config$datasets[[ds_name]]
 df <- raw %>% filter(strain %in% ds$strains, group %in% c("CTRL", "DOX")) %>%
  to_long(prm$times) %>%
  mutate(strain = factor(strain, ds$strains), group = factor(group, c("CTRL", "DOX")),
         strain_group = factor(paste(group, strain), levels = names(ds$palette)))
 if (nrow(df) == 0) next
 
 smry <- df %>% group_by(strain, strain_group, time) %>%
  summarise(n = n(), mean = mean(value), sd = sd(value), sem = sd / sqrt(n), .groups = "drop")
 summaries[[paste(prm_name, ds_name)]] <- mutate(smry, parameter = prm_name, dataset = ds_name, .before = 1)
 
 rng   <- range(df$value, na.rm = TRUE)
 pad   <- 0.07 * diff(rng)
 n_lab <- smry %>% mutate(row = as.integer(factor(sub(" .*", "", strain_group), c("CTRL", "DOX"))),
                          y = rng[1] - pad * row)
 
 p <- ggplot(df, aes(time, value, color = strain_group)) +
  annotate("rect", xmin = config$dosing_period[1], xmax = config$dosing_period[2], ymin = -Inf, ymax = Inf, fill = config$dosing_fill, alpha = 0.5) +
  geom_line(aes(group = animal), linewidth = 0.25, alpha = 0.12) +
  geom_point(position = position_jitter(width = 0.07, height = 0), size = 0.7, alpha = 0.25) +
  geom_errorbar(data = smry, aes(x = time, ymin = mean - sem, ymax = mean + sem, color = strain_group), inherit.aes = FALSE, width = 0.4, linewidth = 0.7) +
  geom_line(data = smry, aes(y = mean, group = strain_group), linewidth = 1.1) +
  geom_point(data = smry, aes(y = mean, fill = strain_group), shape = 21, size = 2.8, color = "black", stroke = 0.6) +
  geom_text(data = n_lab, aes(x = time, y = y, label = n, color = strain_group),
            inherit.aes = FALSE, show.legend = FALSE, size = 2.5) +
  facet_wrap(~ strain, nrow = 1) +
  coord_cartesian(ylim = c(rng[1] - pad * 2.7, rng[2]), clip = "off") +
  scale_color_manual(values = ds$palette) + scale_fill_manual(values = ds$palette) +
  scale_x_continuous(breaks = sort(unique(prm$times))) +
  labs(x = "Weeks post-DOX cycle", y = prm$ylabel, color = NULL, fill = NULL) +
  theme_cowplot(font_size = 12) +
  theme(legend.position = "top", strip.background = element_blank(), strip.text = element_text(face = "bold"))
 ggsave(file.path(config$fig_path, paste0(prm_name, "_longitudinal_", ds$suffix, ".tiff")), p,
        dpi = config$dpi, height = config$fig_height, width = config$fig_width, compression = "lzw")
 
 fit <- tryCatch(lmer(value ~ strain * group * factor(time) + (1 | animal), data = df,
                      contrasts = list(strain = contr.sum, group = contr.sum)), error = function(e) NULL)
 if (!is.null(fit)) model_tables[[paste(prm_name, ds_name)]] <- as.data.frame(anova(fit, type = 3)) %>%
  rownames_to_column("term") %>% mutate(term = sub("factor\\(time\\)", "time", term), parameter = prm_name, dataset = ds_name, .before = 1)
}

# Excel ----
wb <- createWorkbook()
sig_style <- createStyle(fontColour = "#9C0006", bgFill = "#FFC7CE", textDecoration = "bold")
for (sh in list(list("Mixed_Model_ANOVA", bind_rows(model_tables)), list("Summary_by_Timepoint", bind_rows(summaries)))) {
 addWorksheet(wb, sh[[1]]); writeData(wb, sh[[1]], sh[[2]]); freezePane(wb, sh[[1]], firstRow = TRUE)
}
conditionalFormatting(wb, "Mixed_Model_ANOVA", cols = which(names(bind_rows(model_tables)) == "Pr(>F)"),
                      rows = 2:(nrow(bind_rows(model_tables)) + 1), rule = "<0.05", style = sig_style)
saveWorkbook(wb, file.path(DIR_RESULTS, "DoxoStrain_longitudinal_Stats.xlsx"), overwrite = TRUE)
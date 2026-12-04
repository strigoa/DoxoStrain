# 01_genomic_qc.R - Sample-level genotyping QC and probe-intensity PCA

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, dplyr, stringr, readxl, ggplot2, cowplot, scales, openxlsx, here)

DIR_EXTERNAL <- here("data_external")
DIR_PROC     <- here("data_processed")
DIR_OUT_FIG  <- here("figures")
DIR_RESULTS  <- here("results")
for (d in c(DIR_OUT_FIG, DIR_RESULTS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

find_file <- function(pattern, dir = DIR_EXTERNAL) {
  hits <- list.files(dir, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  stopifnot("File not found under data_external" = length(hits) > 0)
  hits[1]
}

PATH_QC_SAMPLE <- find_file("^Axiom_QC_Sample_Table\\.txt$")
PATH_SUMMARY   <- find_file("^AxiomGT1\\.summary\\.txt$")
PATH_PHENO     <- here("data_processed", "doxostrain_processed_data.xlsx")
stopifnot("Run DoxoStrain.R first to generate the processed phenotype file" = file.exists(PATH_PHENO))

THR_DQC  <- 0.82
THR_CR   <- 97
col_pass <- "#7B9660"
col_fail <- "#A41E2F"

# 1. Sample QC table
qc_raw <- fread(PATH_QC_SAMPLE, colClasses = "character", check.names = TRUE)
setnames(qc_raw, make.names(names(qc_raw)))
col_barcode <- grep("plate.barcode", names(qc_raw), value = TRUE, ignore.case = TRUE)[1]
col_well    <- grep("wellposition",  names(qc_raw), value = TRUE, ignore.case = TRUE)[1]
col_cr      <- grep("call_rate|call.rate", names(qc_raw), value = TRUE, ignore.case = TRUE)[1]

well <- if (!is.na(col_well)) qc_raw[[col_well]] else str_extract(qc_raw$Cel.File, "[A-H]\\d{2}")

df_qc <- qc_raw %>%
  transmute(
    Sample_ID     = str_extract(Sample.Filename, "^[^_.]+"),
    Plate_Barcode = .data[[col_barcode]],
    Subline       = factor(ifelse(str_detect(Sample_ID, "^GJI"), "F2mC57", "F2mCD1"), levels = c("F2mC57", "F2mCD1")),
    Row           = substr(well, 1, 1),
    Column        = as.integer(substr(well, 2, 3)),
    DQC_val       = as.numeric(DQC),
    CallRate_val  = as.numeric(.data[[col_cr]]),
    Pass_QC       = DQC_val >= THR_DQC & CallRate_val >= THR_CR
  )

stopifnot("Expected exactly two plate barcodes; check that the barcode column was read as character" =
            n_distinct(df_qc$Plate_Barcode) == 2)
df_qc$Plate <- factor(paste("Plate", match(df_qc$Plate_Barcode, sort(unique(df_qc$Plate_Barcode)))))
stopifnot("Each plate should contain a single subline" =
            all(table(df_qc$Plate, df_qc$Subline) %in% c(0, 96)))

plate_summary <- df_qc %>%
  group_by(Plate, Plate_Barcode, Subline) %>%
  summarise(
    N_samples       = n(),
    N_pass          = sum(Pass_QC),
    Pct_pass        = round(100 * mean(Pass_QC), 2),
    Mean_CR_passing = round(mean(CallRate_val[Pass_QC]), 3),
    Plate_QC_pass   = Pct_pass >= 95 & Mean_CR_passing > 98.5,
    .groups = "drop"
  )

write.xlsx(list(Sample_QC = df_qc, Plate_QC = plate_summary),
           file.path(DIR_RESULTS, "QC_Sample_Plate_Summary.xlsx"), overwrite = TRUE)

# 2. QC figures
scale_pass <- scale_color_manual(values = c("TRUE" = col_pass, "FALSE" = col_fail), labels = c("TRUE" = "PASS", "FALSE" = "FAIL"), name = "Quality Filters Status")
theme_qc   <- theme_cowplot() + theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12), plot.subtitle = element_text(hjust = 0.5, size = 10), legend.position = "bottom")
fail_lab   <- function(size) geom_text(data = filter(df_qc, !Pass_QC), aes(label = Sample_ID), vjust = -1, color = col_fail, fontface = "bold", size = size)

p_scatter <- ggplot(df_qc, aes(DQC_val, CallRate_val)) +
  geom_point(aes(color = Pass_QC), alpha = 0.7, size = 3) +
  fail_lab(3.8) + scale_pass +
  geom_vline(xintercept = THR_DQC, linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = THR_CR, linetype = "dashed", color = "gray40") +
  labs(title = "Genomic Quality Control: QC Call Rate vs DQC",
       subtitle = sprintf("Dashed lines indicate quality thresholds: DQC >= %s and Call Rate >= %s%%", THR_DQC, THR_CR),
       x = "Dish Quality Control (DQC)", y = "QC Call Rate (%)") +
  theme_qc
ggsave(file.path(DIR_OUT_FIG, "QC_Scatter_Plot.tiff"), p_scatter, width = 8, height = 6, dpi = 300, compression = "lzw")

plot_box <- function(var, thr, ylab, title) {
  ggplot(df_qc, aes(Plate, .data[[var]], fill = Plate)) +
    geom_boxplot(width = 0.35, outlier.shape = NA, alpha = 0.6, color = "gray20", linewidth = 0.8) +
    geom_jitter(aes(color = Pass_QC), size = 2, position = position_jitter(width = 0.08, seed = 42)) +
    fail_lab(3.2) +
    scale_fill_manual(values = c("gray40", "gray50"), guide = "none") + scale_pass +
    geom_hline(yintercept = thr, linetype = "dashed", color = "gray40") +
    labs(title = title, subtitle = sprintf("Dashed line indicates quality threshold: %s >= %s", ylab, thr), x = "Plate", y = ylab) +
    theme_qc
}
ggsave(file.path(DIR_OUT_FIG, "QC_Boxplot_CallRate.tiff"), plot_box("CallRate_val", THR_CR, "Call Rate (%)", "Distribution of QC Call Rate per plate"), width = 7, height = 6, dpi = 300, compression = "lzw")
ggsave(file.path(DIR_OUT_FIG, "QC_Boxplot_DQC.tiff"), plot_box("DQC_val", THR_DQC, "DQC", "Distribution of Dish QC (DQC) per plate"), width = 7, height = 6, dpi = 300, compression = "lzw")

plot_plate <- function(var, brks, lims, name, title) {
  ggplot(df_qc, aes(factor(Column), factor(Row, levels = rev(LETTERS[1:8])))) +
    geom_tile(aes(fill = .data[[var]]), color = "white", linewidth = 0.5) +
    scale_fill_gradientn(colors = c(col_fail, "#f59e0b", col_pass, col_pass), values = rescale(brks), limits = lims, oob = squish, breaks = brks, name = name) +
    facet_wrap(~ Plate, ncol = 1) +
    labs(title = title, subtitle = "Spatial distribution in the 96-well matrix", x = "Column", y = "Row") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 13), plot.subtitle = element_text(hjust = 0.5, size = 10),
          panel.grid = element_blank(), strip.text = element_text(face = "bold", size = 11)) +
    coord_fixed()
}
ggsave(file.path(DIR_OUT_FIG, "QC_Heatmap_CallRate.tiff"), plot_plate("CallRate_val", c(85, 95, 97, 100), c(85, 100), "Call Rate (%)", "Plate View QC Heatmap - Call Rate"), width = 5, height = 6, dpi = 300, compression = "lzw")
ggsave(file.path(DIR_OUT_FIG, "QC_Heatmap_DQC.tiff"), plot_plate("DQC_val", c(0.80, 0.82, 0.85, 1), c(0.80, 1), "DQC", "Plate View QC Heatmap - DQC"), width = 5, height = 6, dpi = 300, compression = "lzw")

# 3. PCA on raw probe intensities (technical batch assessment)
df_pheno <- read_excel(PATH_PHENO, guess_max = 5000) %>%
  transmute(
    animal          = str_trim(as.character(animal)),
    strain          = factor(recode(str_trim(as.character(strain)), GJI = "F2mC57", GJL = "F2mCD1"), levels = c("F2mC57", "F2mCD1")),
    set             = factor(set),
    father          = factor(father),
    mother          = factor(mother_1),
    group_snp_array = factor(str_trim(as.character(group_snp_array)), levels = c("long", "short")),
    age_weeks       = as.numeric(weeks_at_first_dox_dose)
  )

int_raw <- fread(PATH_SUMMARY, skip = "probeset_id")
mat_int <- t(as.matrix(int_raw[, -1]))
mat_int <- mat_int[, colSums(!is.finite(mat_int)) == 0]
mat_int <- mat_int[, matrixStats::colVars(mat_int) > 0]
pca_int <- prcomp(mat_int, center = TRUE, scale. = TRUE)
var_int <- summary(pca_int)$importance[2, 1:2] * 100

df_pca_int <- data.frame(animal = str_extract(basename(rownames(mat_int)), "^[^_.]+"), PC1 = pca_int$x[, 1], PC2 = pca_int$x[, 2]) %>%
  left_join(df_pheno, by = "animal") %>%
  left_join(select(df_qc, animal = Sample_ID, Plate), by = "animal")

plot_pca_int <- function(var, label) {
  scl <- if (is.numeric(df_pca_int[[var]])) scale_color_viridis_c(option = "plasma", name = label) else scale_color_viridis_d(option = "turbo", name = label, na.value = "grey50")
  ggplot(df_pca_int, aes(PC1, PC2, color = .data[[var]])) +
    geom_point(alpha = 0.85, size = 2.5) + scl +
    labs(title = paste("Probe signal intensity PCA -", label),
         subtitle = sprintf("Raw fluorescence intensities of %s probes; each point is one array (sample)", comma(ncol(mat_int))), x = sprintf("PC1 (%.2f%%)", var_int[1]), y = sprintf("PC2 (%.2f%%)", var_int[2])) +
    theme_cowplot(font_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), plot.subtitle = element_text(hjust = 0.5, size = 8.5), legend.position = "bottom")
}

pca_vars <- c(Strain = "strain", Plate = "Plate", Set = "set", Father = "father", Mother = "mother", Survival_Group = "group_snp_array", Age = "age_weeks")
pca_labs <- c(Strain = "Strain", Plate = "Plate", Set = "Set", Father = "Sire", Mother = "Dam", Survival_Group = "Survival", Age = "Age (weeks)")
for (nm in names(pca_vars)) {
  ggsave(file.path(DIR_OUT_FIG, paste0("PCA_Intensities_by_", nm, ".tiff")), plot_pca_int(pca_vars[[nm]], pca_labs[[nm]]), width = 7, height = 5.5, dpi = 300, compression = "lzw")
}
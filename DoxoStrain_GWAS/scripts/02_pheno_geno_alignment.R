# 02_pheno_geno_alignment.R - Phenotype-genotype alignment, SNP QC, autosomal LD pruning and genomic PCA

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, dplyr, stringr, readxl, ggplot2, patchwork, scales, cowplot, openxlsx, SNPRelate, here)

DIR_EXTERNAL  <- here("data_external")
DIR_PROCESSED <- here("data_processed")
DIR_OUT_FIG   <- here("figures")
DIR_RESULTS   <- here("results")
for (d in c(DIR_PROCESSED, DIR_OUT_FIG, DIR_RESULTS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

find_file <- function(pattern, dir = DIR_EXTERNAL) {
  hits <- list.files(dir, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  stopifnot("File not found under data_external" = length(hits) > 0)
  hits[1]
}

PATH_CALLS     <- find_file("^AxiomGT1\\.calls\\.txt$")
PATH_PERF      <- find_file("^Ps\\.performance\\.txt$")
PATH_PHENO     <- file.path(DIR_PROCESSED, "doxostrain_processed_data.xlsx")
PATH_POSITIONS <- file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx")
PATH_SAMPLE_QC <- file.path(DIR_RESULTS, "QC_Sample_Plate_Summary.xlsx")
stopifnot("Run DoxoStrain.R first" = file.exists(PATH_PHENO),
          "Run 00_axiom_positions.R first" = file.exists(PATH_POSITIONS),
          "Run 01_genomic_qc.R first" = file.exists(PATH_SAMPLE_QC))

MIN_SNP_CALL_RATE <- 0.95
MIN_MAF           <- 0.05
LD_R2             <- 0.2
LD_WINDOW         <- 50

# 1. Phenotype
df_pheno <- read_excel(PATH_PHENO, guess_max = 5000) %>%
  mutate(
    animal          = str_trim(as.character(animal)),
    strain          = factor(recode(str_trim(as.character(strain)), GJI = "F2mC57", GJL = "F2mCD1"), levels = c("F2mC57", "F2mCD1")),
    set             = factor(set),
    father          = factor(father),
    mother          = factor(mother_1),
    group_snp_array = factor(str_trim(as.character(group_snp_array)), levels = c("long", "short")),
    weeks_at_first_dox_dose = as.numeric(weeks_at_first_dox_dose),
    weight_dose_1   = as.numeric(weight_dose_1),
    status          = as.numeric(survival_dox),
    time            = as.numeric(survival_after_first_dox_dose)
  ) %>%
  dplyr::select(-mother_1) %>%
  filter(!is.na(animal), !is.na(time), !is.na(status))
stopifnot(!anyDuplicated(df_pheno$animal))

# 2. Genotypes, SNPolisher classes and sample alignment (phenotype row order = genotype column order)
geno_raw <- fread(PATH_CALLS, skip = "probeset_id")
setnames(geno_raw, c("probeset_id", str_extract(basename(names(geno_raw)[-1]), "^[^_.]+")))

perf     <- fread(PATH_PERF, skip = "probeset_id")
snps_rec <- perf[ConversionType %in% c("PolyHighResolution", "NoMinorHom"), probeset_id]

qc_pass  <- read_excel(PATH_SAMPLE_QC, sheet = "Sample_QC") %>% filter(Pass_QC) %>% pull(Sample_ID)
samples  <- intersect(df_pheno$animal, intersect(qc_pass, names(geno_raw)[-1]))
df_pheno <- df_pheno[match(samples, df_pheno$animal), ]
geno     <- geno_raw[probeset_id %in% snps_rec, c("probeset_id", samples), with = FALSE]

# 3. Marker QC (call rate, MAF) and autosomal restriction (Chr 1-19)
df_pos <- as.data.table(read_excel(PATH_POSITIONS, sheet = "Positions"))[, .(
  probeset_id = trimws(as.character(probeset_id)),
  chr         = suppressWarnings(as.integer(sub("^chr", "", trimws(as.character(Chr_id)), ignore.case = TRUE))),
  bp          = as.numeric(Start)
)][chr %in% 1:19 & !is.na(bp)]
df_pos <- unique(df_pos, by = "probeset_id")

mat <- as.matrix(geno[, -1])
mat[mat == -1] <- NA
rownames(mat) <- geno$probeset_id

snp_cr   <- rowMeans(!is.na(mat))
p_alt    <- rowMeans(mat, na.rm = TRUE) / 2
maf      <- pmin(p_alt, 1 - p_alt)
pass_cr  <- snp_cr >= MIN_SNP_CALL_RATE
pass_maf <- !is.na(maf) & maf >= MIN_MAF
pass_aut <- rownames(mat) %in% df_pos$probeset_id

mat_ready <- mat[pass_cr & pass_maf & pass_aut, ]
idx_pos   <- match(rownames(mat_ready), df_pos$probeset_id)
ord       <- order(df_pos$chr[idx_pos], df_pos$bp[idx_pos])
mat_ready <- mat_ready[ord, ]
snp_chr   <- df_pos$chr[idx_pos][ord]
snp_bp    <- df_pos$bp[idx_pos][ord]

attrition <- data.frame(
  Step = c("Raw Axiom probesets", "SNPolisher recommended (PolyHighResolution + NoMinorHom)",
           "Excluded: MonoHighResolution", "Excluded: UnexpectedHeterozygosity", "Excluded: Off-target variants",
           "Excluded: other SNPolisher classes", "Excluded: SNP call rate < 95%", "Excluded: MAF < 0.05",
           "Excluded: non-autosomal or unmapped", "Final autosomal SNP set (GWAS and GRM)"),
  N = c(nrow(perf), length(snps_rec),
        sum(perf$ConversionType == "MonoHighResolution"), sum(perf$ConversionType == "UnexpectedHeterozygosity"),
        sum(perf$ConversionType %in% c("OTV", "OffTargetVariant")), NA,
        sum(!pass_cr), sum(pass_cr & !pass_maf), sum(pass_cr & pass_maf & !pass_aut), nrow(mat_ready))
)
attrition$N[6] <- nrow(perf) - length(snps_rec) - sum(attrition$N[3:5])

saveRDS(data.table(probeset_id = rownames(mat_ready), mat_ready), file.path(DIR_PROCESSED, "genotype_filtered.rds"))

# 4. Variant attrition flowchart
n <- setNames(attrition$N, c("raw", "rec", "mono", "unexp", "otv", "other", "cr", "maf", "aut", "final"))
df_nodes <- data.frame(
  x = c(1, 1, 1, 1, 2.7, 2.7, 2.7),
  y = c(7, 5, 3, 1, 6, 4, 2),
  h = c(0.9, 1, 0.9, 0.9, 1.3, 0.8, 0.8),
  type = c("Main", "Main", "Main", "Final", "Exclusion", "Exclusion", "Exclusion"),
  label = c(
    sprintf("Raw Axiom array probesets\nn = %s", comma(n[["raw"]])),
    sprintf("SNPolisher recommended SNPs\n(PolyHighResolution & NoMinorHom)\nn = %s", comma(n[["rec"]])),
    sprintf("Call Rate ≥ 95%% & MAF ≥ 0.05\nn = %s", comma(n[["rec"]] - n[["cr"]] - n[["maf"]])),
    sprintf("Final autosomal SNP set (Chr 1-19)\nfor GRM and GWAS\nn = %s", comma(n[["final"]])),
    sprintf("Excluded by SNPolisher (n = %s):\n• MonoHighResolution: %s\n• UnexpectedHet: %s\n• Off-Target (OTV): %s\n• Other noisy clusters: %s",
            comma(n[["raw"]] - n[["rec"]]), comma(n[["mono"]]), comma(n[["unexp"]]), comma(n[["otv"]]), comma(n[["other"]])),
    sprintf("Excluded by Call Rate < 95%%: n = %s\nExcluded by MAF < 0.05: n = %s", comma(n[["cr"]]), comma(n[["maf"]])),
    sprintf("Excluded non-autosomal / unmapped\n(Chr X, Y, MT, unplaced): n = %s", comma(n[["aut"]]))
  )
)
df_arrows <- data.frame(x = c(1, 1, 1, 1, 1, 1), xend = c(1, 1, 1, 2.25, 2.25, 2.25), y = c(6.55, 4.5, 2.55, 6, 4, 2), yend = c(5.5, 3.45, 1.45, 6, 4, 2))

p_flow <- ggplot() +
  geom_tile(data = df_nodes, aes(x, y, height = h, fill = type, color = type), width = 0.9, linewidth = 0.8) +
  geom_text(data = df_nodes, aes(x, y, label = label), size = 3.1, fontface = "bold", lineheight = 0.9) +
  geom_segment(data = df_arrows, aes(x = x, y = y, xend = xend, yend = yend), arrow = arrow(length = unit(0.2, "cm"), type = "closed"), linewidth = 0.7, color = "grey30") +
  scale_fill_manual(values = c(Main = "#E8F1F5", Final = "#E2F0D9", Exclusion = "#FDF0F0")) +
  scale_color_manual(values = c(Main = "#1F4E78", Final = "#385723", Exclusion = "#A41E2F")) +
  coord_cartesian(xlim = c(0.45, 3.25), ylim = c(0.4, 7.6)) +
  labs(title = "Variant Quality Control & Selection Pipeline", subtitle = sprintf("Attrition diagram across filters (Cohort: n = %d mice)", length(samples))) +
  theme_void() +
  theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5), plot.subtitle = element_text(size = 9.5, hjust = 0.5, color = "grey30"), legend.position = "none", plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(DIR_OUT_FIG, "QC_Variant_Filtering_PRISMA.tiff"), p_flow, width = 9.5, height = 7.5, dpi = 300, compression = "lzw")

# 5. LD pruning (SNPRelate; r2 < 0.2 within 50-SNP sliding windows, PLINK standard) and PCA (Patterson standardization)
gds_file <- file.path(DIR_PROCESSED, "genotype_autosomal.gds")
snpgdsCreateGeno(gds_file, genmat = mat_ready, sample.id = colnames(mat_ready), snp.id = rownames(mat_ready),
                 snp.chromosome = snp_chr, snp.position = snp_bp, snpfirstdim = TRUE)
gds <- snpgdsOpen(gds_file)
set.seed(1000)
pruned_ids <- unlist(snpgdsLDpruning(gds, autosome.only = FALSE, method = "corr", ld.threshold = sqrt(LD_R2),
                                     slide.max.n = LD_WINDOW, slide.max.bp = 1e9, verbose = FALSE), use.names = FALSE)
pca_pre  <- snpgdsPCA(gds, autosome.only = FALSE, verbose = FALSE)
pca_post <- snpgdsPCA(gds, snp.id = pruned_ids, autosome.only = FALSE, verbose = FALSE)
snpgdsClose(gds)
saveRDS(pruned_ids, file.path(DIR_PROCESSED, "ld_pruned_snps.rds"))

pc_table <- function(pca) setNames(data.frame(pca$sample.id, pca$eigenvect[, 1:5]), c("animal", paste0("PC", 1:5)))
var_pre  <- 100 * pca_pre$varprop
var_post <- 100 * pca_post$varprop
n_pre    <- length(pca_pre$snp.id)

df_pheno_aligned <- left_join(df_pheno, pc_table(pca_post), by = "animal")
saveRDS(df_pheno_aligned, file.path(DIR_PROCESSED, "phenotype_aligned.rds"))

write.xlsx(list(
  SNP_Attrition = attrition,
  PCA_Variance  = data.frame(PC = paste0("PC", 1:10), Pre_LD_pct = round(var_pre[1:10], 3), Post_LD_pct = round(var_post[1:10], 3)),
  PCA_SNPs      = data.frame(Set = c("Pre-LD pruning (all autosomal QC SNPs)", "Post-LD pruning (r2 < 0.2, 50-SNP windows)"), N_SNPs = c(n_pre, length(pruned_ids)))
), file.path(DIR_RESULTS, "SNP_QC_PCA_Summary.xlsx"), overwrite = TRUE)

# 6. PCA figures (pre vs post LD pruning)
df_pre  <- left_join(pc_table(pca_pre), df_pheno, by = "animal")
df_post <- left_join(pc_table(pca_post), df_pheno, by = "animal")

plot_pca <- function(df, ve, n_snps, title, var, label) {
  scl <- if (is.numeric(df[[var]])) scale_color_viridis_c(option = "plasma", name = label) else scale_color_viridis_d(option = "turbo", name = label, na.value = "grey50")
  ggplot(df, aes(PC1, PC2, color = .data[[var]])) +
    geom_point(size = 2.8, alpha = 0.85) + scl +
    labs(title = sprintf("%s (n = %s SNPs)", title, comma(n_snps)), x = sprintf("PC1 (%.2f%%)", ve[1]), y = sprintf("PC2 (%.2f%%)", ve[2])) +
    theme_cowplot()
}
pca_compare <- function(var, label) {
  (plot_pca(df_pre, var_pre, n_pre, "Pre-LD Pruning", var, label) + plot_pca(df_post, var_post, length(pruned_ids), "Post-LD Pruning", var, label)) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5, size = 12))
}

pca_vars <- c(Strain = "strain", Father = "father", Mother = "mother", Set = "set", Age = "weeks_at_first_dox_dose", Survival = "group_snp_array")
pca_labs <- c(Strain = "Strain", Father = "Sire", Mother = "Dam", Set = "Set", Age = "Age (weeks)", Survival = "Survival")
for (nm in names(pca_vars)) {
  ggsave(file.path(DIR_OUT_FIG, paste0("PCA_Pre_vs_Post_Pruning_", nm, ".tiff")), pca_compare(pca_vars[[nm]], pca_labs[[nm]]), width = 11, height = 5, dpi = 300, compression = "lzw")
}
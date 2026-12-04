# 16_gene_aggregation.R - SNP-to-gene mapping (+/- 10 kb), Simes and ACAT gene-level tests, FDR and method concordance

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, readxl, openxlsx, GenomicRanges, rtracklayer, ggplot2, patchwork, cowplot, scales, here)

DIR_EXTERNAL   <- here("data_external")
DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
DIR_OUT_FIG    <- here("figures")
PATH_POSITIONS <- file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx")
PATH_MAP       <- file.path(DIR_RESULTS, "snp_gene_map.rds")
FLANK          <- 10000

find_file <- function(pattern, dir = DIR_EXTERNAL) {
  hits <- list.files(dir, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  stopifnot("File not found under data_external" = length(hits) > 0)
  hits[1]
}

gwas <- readRDS(file.path(DIR_RESULTS, "GWAS_Coxme_GRM_Results_Raw.rds"))

if (file.exists(PATH_MAP)) {
  snp_gene <- as.data.table(readRDS(PATH_MAP))
} else {
  pos <- as.data.table(read_excel(PATH_POSITIONS, sheet = "Positions"))[, .(
    probeset_id = trimws(as.character(probeset_id)),
    chr         = suppressWarnings(as.integer(sub("^chr", "", trimws(as.character(Chr_id)), ignore.case = TRUE))),
    bp          = as.numeric(Start)
  )][chr %in% 1:19 & !is.na(bp)]
  dt    <- merge(gwas, unique(pos, by = "probeset_id"), by = "probeset_id")
  gtf   <- import(find_file("^gencode\\..*\\.annotation\\.gtf(\\.gz)?$"))
  genes <- suppressWarnings(trim(gtf[gtf$type == "gene"] + FLANK))
  rm(gtf); invisible(gc())
  hits  <- findOverlaps(GRanges(paste0("chr", dt$chr), IRanges(dt$bp, width = 1)), genes)
  snp_gene <- data.table(
    gene_id   = genes$gene_id[subjectHits(hits)],
    gene_name = genes$gene_name[subjectHits(hits)],
    gene_type = genes$gene_type[subjectHits(hits)],
    chr       = as.character(seqnames(genes))[subjectHits(hits)],
    dt[queryHits(hits), .(probeset_id, snp_chr = paste0("chr", chr), bp, p_global, p_int, beta_c57, beta_cd1, beta_int)]
  )
  saveRDS(snp_gene, PATH_MAP)
}

simes <- function(p) {
  p <- sort(p[!is.na(p) & p > 0 & p <= 1])
  if (!length(p)) return(NA_real_)
  min(p * length(p) / seq_along(p))
}
acat <- function(p) {
  p <- p[!is.na(p) & p > 0 & p <= 1]
  if (!length(p)) return(NA_real_)
  p <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  min(1, max(0, 0.5 - atan(mean(tan((0.5 - p) * pi))) / pi))
}

gene_summary <- snp_gene[, .(
  n_snps_total      = .N,
  n_snps_sig_global = sum(p_global < 0.05, na.rm = TRUE),
  n_snps_sig_int    = sum(p_int < 0.05, na.rm = TRUE),
  p_simes_global    = simes(p_global),
  p_simes_int       = simes(p_int),
  p_acat_global     = acat(p_global),
  p_acat_int        = acat(p_int),
  min_p_global      = if (all(is.na(p_global))) NA_real_ else min(p_global, na.rm = TRUE),
  min_p_int         = if (all(is.na(p_int))) NA_real_ else min(p_int, na.rm = TRUE),
  lead_snp_global   = probeset_id[which.min(p_global)][1],
  lead_beta_c57     = beta_c57[which.min(p_global)][1],
  lead_beta_cd1     = beta_cd1[which.min(p_global)][1],
  lead_snp_int      = probeset_id[which.min(p_int)][1],
  lead_beta_int     = beta_int[which.min(p_int)][1]
), by = .(gene_id, gene_name, gene_type, chr)]

gene_summary[, `:=`(
  fdr_simes_global = p.adjust(p_simes_global, "BH"), fdr_simes_int = p.adjust(p_simes_int, "BH"),
  fdr_acat_global  = p.adjust(p_acat_global, "BH"),  fdr_acat_int  = p.adjust(p_acat_int, "BH"),
  lead_HR_c57 = exp(lead_beta_c57), lead_HR_cd1 = exp(lead_beta_cd1), lead_HR_int = exp(lead_beta_int),
  ratio_sig_global = round(n_snps_sig_global / n_snps_total, 3), ratio_sig_int = round(n_snps_sig_int / n_snps_total, 3)
)]
gene_summary[, `:=`(fdr_global = fdr_simes_global, fdr_int = fdr_simes_int)]

crit <- data.table(Filtering_Criterion = c("Nominal p < 0.05", "Nominal p < 0.01", "Nominal p < 0.001", "FDR q < 0.20", "FDR q < 0.10", "FDR q < 0.05"),
                   col = rep(c("p", "fdr"), each = 3), thr = c(0.05, 0.01, 0.001, 0.20, 0.10, 0.05))
n_genes <- function(method, test) mapply(function(cl, th) sum(gene_summary[[paste(cl, method, test, sep = "_")]] < th, na.rm = TRUE), crit$col, crit$thr)
df_fdr_comparison <- crit[, .(Filtering_Criterion, Global_Simes = n_genes("simes", "global"), Global_ACAT = n_genes("acat", "global"),
                              Interaction_Simes = n_genes("simes", "int"), Interaction_ACAT = n_genes("acat", "int"))]

top_set <- function(method, test, type, thr) {
  if (type == "top_n") gene_summary[order(gene_summary[[paste("p", method, test, sep = "_")]])][seq_len(thr), gene_id]
  else gene_summary[gene_summary[[paste("fdr", method, test, sep = "_")]] < thr, gene_id]
}
overlap_row <- function(type, thr) {
  res <- unlist(lapply(c(Global = "global", Int = "int"), function(t) {
    a <- top_set("simes", t, type, thr); b <- top_set("acat", t, type, thr); u <- length(union(a, b))
    c(Simes_Count = length(a), ACAT_Count = length(b), Overlap = length(intersect(a, b)), Jaccard = if (u) round(length(intersect(a, b)) / u, 3) else NA)
  }))
  data.table(Threshold = if (type == "top_n") paste("Top", thr) else paste("FDR <", thr), t(res))
}
df_sensitivity <- rbind(overlap_row("top_n", 50), overlap_row("top_n", 100), overlap_row("top_n", 200), overlap_row("fdr", 0.05), overlap_row("fdr", 0.10))

plot_pair <- function(x, y, title, col, xlab, ylab, hlines = NULL) {
  d   <- gene_summary[!is.na(get(x)) & !is.na(get(y))]
  rho <- cor(d[[x]], d[[y]], method = "spearman")
  ggplot(d, aes(-log10(.data[[x]]), -log10(.data[[y]]))) +
    geom_point(alpha = 0.4, color = col) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray30") +
    { if (!is.null(hlines)) geom_hline(yintercept = -log10(hlines), linetype = "dotted", color = c("orange", "purple")[seq_along(hlines)], linewidth = 0.7) } +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, label = sprintf("Spearman ρ = %.3f", rho), fontface = "bold") +
    labs(title = title, x = bquote(.(xlab) ~ -log[10](p)), y = bquote(.(ylab) ~ -log[10](.(if (is.null(hlines)) "p" else "q")))) +
    theme_cowplot() + theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5))
}

p_sens <- plot_pair("p_simes_global", "p_acat_global", "Global Effect: Simes vs ACAT", "#1565C0", "Simes", "ACAT") +
  plot_pair("p_simes_int", "p_acat_int", "Mitonuclear Interaction: Simes vs ACAT", "#2E7D32", "Simes", "ACAT")
p_fdr  <- plot_pair("p_simes_global", "fdr_simes_global", "Global Effect: Simes p vs FDR q", "#A41E2F", "Nominal Simes", "BH FDR", c(0.10, 0.20)) +
  plot_pair("p_simes_int", "fdr_simes_int", "Mitonuclear Interaction: Simes p vs FDR q", "#1F4E3D", "Nominal Simes", "BH FDR", c(0.10, 0.20))
ggsave(file.path(DIR_OUT_FIG, "Sensitivity_Simes_vs_ACAT_Scatter.tiff"), p_sens, width = 11, height = 5, dpi = 300, compression = "lzw")
ggsave(file.path(DIR_OUT_FIG, "FDR_vs_Nominal_Pvalues_Simes.tiff"), p_fdr, width = 11, height = 5, dpi = 300, compression = "lzw")

genes_global_top <- gene_summary[fdr_simes_global < 0.05 | p_simes_global < 0.001 | min_p_global < 0.001][order(fdr_simes_global, p_simes_global)]
genes_int_top    <- gene_summary[fdr_simes_int < 0.05 | p_simes_int < 0.001 | min_p_int < 0.001][order(fdr_simes_int, p_simes_int)]

write.xlsx(list(
  Global_Effect_Genes           = genes_global_top,
  Mitonuclear_Interaction_Genes = genes_int_top,
  FDR_Comparison_Summary        = df_fdr_comparison,
  Sensitivity_Jaccard_Metrics   = df_sensitivity
), file.path(DIR_RESULTS, "Genes_Coxme_Model_Simes_ACAT_Sensitivity.xlsx"), overwrite = TRUE)
saveRDS(gene_summary, file.path(DIR_RESULTS, "gene_summary_simes.rds"))
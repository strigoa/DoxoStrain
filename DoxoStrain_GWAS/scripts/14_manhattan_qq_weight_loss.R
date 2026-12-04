# 14_manhattan_qq_weight_loss.R - Manhattan and Q-Q plots, genomic inflation and permutation thresholds (weight-loss GWAS)

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, readxl, ggplot2, cowplot, patchwork, openxlsx, here)

DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
DIR_OUT_FIG    <- here("figures")
PATH_POSITIONS <- file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx")
THIN_FRACTION  <- 0.2
THIN_ABOVE_P   <- 0.05

gwas       <- readRDS(file.path(DIR_RESULTS, "GWAS_WeightLoss_Results_Raw.rds"))
pruned_ids <- readRDS(file.path(DIR_PROCESSED, "ld_pruned_snps.rds"))
perm_thr   <- as.data.table(read.xlsx(file.path(DIR_RESULTS, "GWAS_WeightLoss_Permutation_Thresholds.xlsx"), "Thresholds"))
thr <- function(p_col, type) perm_thr[test == p_col][[paste0("thr_", type)]]

pos <- as.data.table(read_excel(PATH_POSITIONS, sheet = "Positions"))[, .(
  probeset_id = trimws(as.character(probeset_id)),
  chr         = suppressWarnings(as.integer(sub("^chr", "", trimws(as.character(Chr_id)), ignore.case = TRUE))),
  bp          = as.numeric(Start)
)][chr %in% 1:19 & !is.na(bp)]

dt <- merge(gwas, unique(pos, by = "probeset_id"), by = "probeset_id")
setorder(dt, chr, bp)
offsets <- dt[, .(max_bp = max(bp)), by = chr][, bp_add := data.table::shift(cumsum(as.numeric(max_bp)), fill = 0)]
dt <- merge(dt, offsets[, .(chr, bp_add)], by = "chr")[, bp_cum := bp + bp_add]
axis_df <- dt[, .(center = (min(bp_cum) + max(bp_cum)) / 2), by = chr]

calc_lambda <- function(p) {
  p <- p[!is.na(p) & p > 0 & p <= 1]
  median(qchisq(p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
}
lambda_ci <- function(p, block = 1000, B = 1000) {
  chi    <- qchisq(p[!is.na(p) & p > 0 & p <= 1], df = 1, lower.tail = FALSE)
  blocks <- split(seq_along(chi), ceiling(seq_along(chi) / block))
  set.seed(123)
  quantile(replicate(B, median(chi[unlist(blocks[sample(length(blocks), replace = TRUE)])])) / qchisq(0.5, df = 1), c(0.025, 0.975))
}

plot_manhattan <- function(p_col, title, cols, sub) {
  thr_s <- thr(p_col, "suggestive"); thr_g <- thr(p_col, "genome_wide")
  d <- dt[!is.na(get(p_col)) & get(p_col) > 0][, log_p := -log10(get(p_col))]
  set.seed(123)
  d <- rbind(d[get(p_col) <= THIN_ABOVE_P], d[get(p_col) > THIN_ABOVE_P][sample(.N, floor(.N * THIN_FRACTION))])
  ggplot(d, aes(bp_cum, log_p, color = factor(chr))) +
    geom_point(alpha = 0.5, size = 0.7) +
    geom_hline(yintercept = -log10(thr_s), linetype = "dashed", color = "gray20", linewidth = 0.6) +
    geom_hline(yintercept = -log10(thr_g), linetype = "solid", color = "gray20", linewidth = 0.6) +
    scale_color_manual(values = rep(cols, length.out = 19), guide = "none") +
    scale_x_continuous(labels = axis_df$chr, breaks = axis_df$center, expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, max(d$log_p, -log10(c(thr_s, thr_g))) * 1.1), expand = expansion(mult = c(0.02, 0.05))) +
    labs(title = sprintf("Manhattan Plot - %s (λ = %.3f)", title, calc_lambda(dt[[p_col]])), x = "Chromosome", y = bquote(-log[10](p[.(sub)])),
         caption = sprintf("Permutation-based thresholds (%d within-family permutations): solid = genome-wide 5%%, dashed = suggestive.\nAll markers with p <= %.2f are shown; markers above that value are randomly thinned to %d%% for rendering.",
                           perm_thr$n_perm[1], THIN_ABOVE_P, round(THIN_FRACTION * 100))) +
    theme_cowplot() +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5), axis.text.x = element_text(size = 8), plot.caption = element_text(size = 7.5, color = "gray30"))
}

plot_qq <- function(p_col, title, col) {
  p  <- sort(dt[[p_col]][!is.na(dt[[p_col]]) & dt[[p_col]] > 0])
  qq <- data.table(observed = -log10(p), expected = -log10(ppoints(length(p))))
  set.seed(123)
  qq <- rbind(qq[observed > 1.3], qq[observed <= 1.3][sample(.N, min(.N, 2000))])
  ggplot(qq, aes(expected, observed)) +
    geom_point(color = col, alpha = 0.5, size = 0.8) +
    geom_abline(intercept = 0, slope = 1, color = "gray20", linetype = "dashed", linewidth = 0.7) +
    labs(title = paste("Q-Q Plot -", title), subtitle = sprintf("Genomic Inflation Factor λ = %.3f", calc_lambda(dt[[p_col]])),
         x = expression("Expected -log"[10]*"(p)"), y = expression("Observed -log"[10]*"(p)"),
         caption = "All points above -log10(p) = 1.3 are shown; points below that value are randomly thinned for rendering.") +
    theme_cowplot() +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5), plot.subtitle = element_text(size = 9.5, hjust = 0.5),
          plot.caption = element_text(size = 7.5, color = "gray30"))
}

tests <- list(
  global = list(col = "p_global", title = "Global Effect",           pal = c("#A41E2F", "#B8A98E"), qq = "#A41E2F", sub = "global"),
  int    = list(col = "p_int",    title = "Mitonuclear Interaction", pal = c("#A41E2F", "#B8A98E"), qq = "#A41E2F", sub = "int"),
  c57    = list(col = "p_c57",    title = "C57 Background",          pal = c("#1F4E3D", "#7BB298"), qq = "#1F4E3D", sub = "C57"),
  cd1    = list(col = "p_cd1",    title = "CD1 Background",          pal = c("#2B4C7E", "#748CAB"), qq = "#2B4C7E", sub = "CD1")
)
man <- lapply(tests, function(t) plot_manhattan(t$col, t$title, t$pal, t$sub))
qqs <- lapply(tests, function(t) plot_qq(t$col, t$title, t$qq))

ggsave(file.path(DIR_OUT_FIG, "GWAS_WeightLoss_Manhattan_Main.tiff"),          man$global + man$int, width = 14, height = 5.5, dpi = 300, compression = "lzw")
ggsave(file.path(DIR_OUT_FIG, "GWAS_WeightLoss_QQ_Main.tiff"),                 qqs$global + qqs$int, width = 12, height = 5.5, dpi = 300, compression = "lzw")
ggsave(file.path(DIR_OUT_FIG, "GWAS_WeightLoss_Manhattan_Supplementary.tiff"), man$c57 + man$cd1,    width = 14, height = 5.5, dpi = 300, compression = "lzw")
ggsave(file.path(DIR_OUT_FIG, "GWAS_WeightLoss_QQ_Supplementary.tiff"),        qqs$c57 + qqs$cd1,    width = 12, height = 5.5, dpi = 300, compression = "lzw")

summary_tab <- rbindlist(lapply(tests, function(t) { ci <- lambda_ci(dt[[t$col]]); data.table(
  Test = t$title, P_column = t$col, N_tested = sum(!is.na(dt[[t$col]])),
  Lambda = round(calc_lambda(dt[[t$col]]), 4),
  Lambda_CI95_low = round(ci[[1]], 4), Lambda_CI95_high = round(ci[[2]], 4),
  Lambda_LD_pruned = round(calc_lambda(dt[probeset_id %in% pruned_ids][[t$col]]), 4),
  Lambda_null_median = round(perm_thr[test == t$col, lambda_null_median], 4), Lambda_null_95pct = round(perm_thr[test == t$col, lambda_null_95pct], 4),
  Lambda_perm_p = perm_thr[test == t$col, lambda_perm_pvalue], Top_SNP_genomewide_perm_p = perm_thr[test == t$col, perm_pvalue_top_hit],
  N_suggestive = sum(dt[[t$col]] < thr(t$col, "suggestive"), na.rm = TRUE), N_genome_wide = sum(dt[[t$col]] < thr(t$col, "genome_wide"), na.rm = TRUE)
)}))
thresholds <- perm_thr[, .(Test = test, N_permutations = n_perm, Suggestive = thr_suggestive, Genome_wide = thr_genome_wide, Bonferroni_LD_pruned = bonferroni_ld_pruned)]
sel_sugg <- Reduce(`|`, lapply(tests, function(t) !is.na(dt[[t$col]]) & dt[[t$col]] < thr(t$col, "suggestive")))
top_snps <- dt[sel_sugg][order(pmin(p_global, p_int, na.rm = TRUE))][, !c("bp_add", "bp_cum")]

ph   <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))
geno <- as.data.table(readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds")))
lead_ids <- unique(c(dt[which.min(p_int), probeset_id], dt[which.min(p_global), probeset_id], head(top_snps$probeset_id, 10)))
Gl <- as.matrix(geno[probeset_id %in% lead_ids, intersect(ph$animal, names(geno)), with = FALSE])
rownames(Gl) <- geno[probeset_id %in% lead_ids, probeset_id]
cells <- rbindlist(lapply(rownames(Gl), function(sid) {
  g <- Gl[sid, ]; s <- ph$strain[match(colnames(Gl), ph$animal)]
  rbindlist(lapply(unique(na.omit(s)), function(ln) {
    t <- table(factor(g[s == ln], levels = 0:2))
    data.table(probeset_id = sid, line = ln, n_0 = t[["0"]], n_1 = t[["1"]], n_2 = t[["2"]], n_missing = sum(is.na(g[s == ln])))
  }))
}))

write.xlsx(list(Inflation_Summary = summary_tab, Thresholds = thresholds, Suggestive_SNPs = top_snps, Genotype_Cells = cells),
           file.path(DIR_RESULTS, "GWAS_WeightLoss_Inflation_TopSNPs.xlsx"), overwrite = TRUE)
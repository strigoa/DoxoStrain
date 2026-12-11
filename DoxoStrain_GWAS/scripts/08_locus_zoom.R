# 08_locus_zoom.R - Regional association plot of the top interaction locus (LD with lead SNP, per-background effects and gene track)

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, readxl, ggplot2, patchwork, openxlsx, here)

DIR_EXTERNAL   <- here("data_external")
DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
DIR_OUT_FIG    <- here("figures")
PATH_POSITIONS <- file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx")
WINDOW_MB      <- 2

find_file <- function(pattern, dir = DIR_EXTERNAL) {
  hits <- list.files(dir, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  stopifnot("File not found under data_external" = length(hits) > 0)
  hits[1]
}
PATH_GTF <- find_file("^gencode\\..*\\.annotation\\.gtf(\\.gz)?$")

gwas <- readRDS(file.path(DIR_RESULTS, "GWAS_Coxme_GRM_Results_Raw.rds"))
geno <- as.data.table(readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds")))
pos  <- as.data.table(read_excel(PATH_POSITIONS, sheet = "Positions"))[, .(
  probeset_id = trimws(as.character(probeset_id)),
  chr = suppressWarnings(as.integer(sub("^chr", "", trimws(as.character(Chr_id)), ignore.case = TRUE))),
  bp  = as.numeric(Start))][chr %in% 1:19 & !is.na(bp)]

dt   <- merge(gwas[model_status == "ok"], unique(pos, by = "probeset_id"), by = "probeset_id")
lead <- dt[order(p_int, chr, bp)][1]
reg  <- dt[chr == lead$chr & abs(bp - lead$bp) <= WINDOW_MB * 1e6][order(bp)]

G  <- as.matrix(geno[match(reg$probeset_id, probeset_id), -1])
rr <- suppressWarnings(cor(t(G), G[reg$probeset_id == lead$probeset_id, ], use = "pairwise.complete.obs"))
reg[, `:=`(r2 = as.numeric(rr)^2, phase = sign(as.numeric(rr)), Mb = bp / 1e6)]
reg[, `:=`(logHR_c57 = beta_c57 * phase, logHR_cd1 = beta_cd1 * phase)]
reg[, r2_bin := cut(r2, c(-Inf, 0.2, 0.5, 0.8, Inf), c("<0.2", "0.2-0.5", "0.5-0.8", ">0.8"))]
block <- reg[r2 >= 0.8, .(xmin = min(Mb), xmax = max(Mb))]

gtf <- fread(PATH_GTF, sep = "\t", header = FALSE, skip = "chr1\t", select = c(1, 3:5, 9),
             col.names = c("seq", "feature", "start", "end", "attr"))[feature == "gene" & seq == paste0("chr", lead$chr)]
gtf[, `:=`(gene_name = sub('.*gene_name "([^"]+)".*', "\\1", attr), gene_type = sub('.*gene_type "([^"]+)".*', "\\1", attr))]
genes <- gtf[gene_type == "protein_coding" & end >= min(reg$bp) & start <= max(reg$bp), .(gene_name, start, end)][order(start)]
genes[, `:=`(s = start / 1e6, e = end / 1e6, lab_end = pmax(end / 1e6, start / 1e6 + (nchar(gene_name) + 2) * WINDOW_MB * 0.017))]
genes[gene_name == "a", gene_name := "a (agouti)"]
row_end <- numeric(0)
genes[, row := sapply(seq_len(.N), function(i) {
  r <- which(row_end < s[i])[1]
  if (is.na(r)) r <- length(row_end) + 1
  row_end[r] <<- lab_end[i]; r })]
genes <- merge(genes, rbindlist(lapply(seq_len(nrow(genes)), function(i)
  reg[bp >= genes$start[i] & bp <= genes$end[i], .(gene_name = genes$gene_name[i], n_snps = .N, min_p_int = min(p_int), min_p_global = min(p_global))])),
  by = "gene_name", all.x = TRUE)[order(start)]
genes[, top := !is.na(min_p_int) & min_p_int < 1e-4]

xl  <- range(reg$Mb)
shd <- if (nrow(block) && is.finite(block$xmin)) annotate("rect", xmin = block$xmin, xmax = block$xmax, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) else NULL
r2_cols <- c("<0.2" = "#2C4A7A", "0.2-0.5" = "#7FB3D5", "0.5-0.8" = "#F0A35E", ">0.8" = "#A6192E")
th <- theme_classic(base_size = 12) + theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())

assoc <- function(col, ttl) ggplot(reg, aes(Mb, -log10(.data[[col]]), colour = r2_bin)) + shd +
  geom_point(size = 1.6, alpha = 0.85) +
  geom_point(data = reg[probeset_id == lead$probeset_id], shape = 23, size = 3.5, fill = "#A6192E", colour = "black") +
  scale_colour_manual(values = r2_cols, name = bquote(r^2 ~ "with" ~ .(lead$probeset_id)), drop = FALSE) +
  coord_cartesian(xlim = xl) + labs(y = bquote(-log[10](p[.(ttl)]))) + th

p_int <- assoc("p_int", "int")
p_glb <- assoc("p_global", "global")
p_eff <- ggplot(melt(reg, id.vars = "Mb", measure.vars = c("logHR_c57", "logHR_cd1"), variable.name = "line"), aes(Mb, value, colour = line)) + shd +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") + geom_point(size = 1.2, alpha = 0.7) +
  scale_colour_manual(values = c(logHR_c57 = "#1E4D3A", logHR_cd1 = "#2C4A7A"), labels = c("F2mC57", "F2mCD1"), name = "Background") +
  coord_cartesian(xlim = xl) + labs(y = "log(HR)") + th
p_gen <- ggplot(genes) + shd +
  geom_segment(aes(x = s, xend = e, y = -row, yend = -row, colour = top), linewidth = 2.5) +
  geom_text(aes(x = s, y = -row - 0.45, label = gene_name, colour = top), hjust = 0, size = 2.4, fontface = "italic") +
  scale_colour_manual(values = c(`FALSE` = "grey35", `TRUE` = "#A6192E"), guide = "none") +
  coord_cartesian(xlim = xl) + labs(x = sprintf("Chromosome %d position (Mb, mm10)", lead$chr)) +
  theme_classic(base_size = 12) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank(), axis.line.y = element_blank())

fig <- p_int / p_glb / p_eff / p_gen + plot_layout(heights = c(1, 1, 0.8, 0.25 * max(genes$row) + 0.4), guides = "collect")
ggsave(file.path(DIR_OUT_FIG, "Locus_Zoom_Top_Interaction.tiff"), fig, width = 11, height = 4.5 + 0.35 * max(genes$row), dpi = 600, compression = "lzw")
write.xlsx(list(Region_SNPs = reg[, .(probeset_id, chr, bp, r2, p_int, p_global, p_c57, p_cd1, hr_c57, hr_cd1, hr_int, phase)],
                Region_Genes = genes[, .(gene_name, start, end, n_snps, min_p_int, min_p_global)],
                LD_Block_r2_0.8 = block[, .(chr = lead$chr, start_Mb = xmin, end_Mb = xmax, lead = lead$probeset_id)]),
           file.path(DIR_RESULTS, "Locus_Zoom_Top_Interaction.xlsx"), overwrite = TRUE)
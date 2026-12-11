# 03_build_kinship.R - VanRaden genomic relationship matrix (GRM) from QC-passed autosomal SNPs

if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, Matrix, ggplot2, scales, openxlsx, here)

DIR_PROCESSED <- here("data_processed")
DIR_RESULTS   <- here("results")
DIR_FIGURES   <- here("figures")
dir.create(DIR_FIGURES, showWarnings = FALSE, recursive = TRUE)

LINE_OF <- function(ids) ifelse(startsWith(ids, "GJI"), "F2mC57", "F2mCD1")
LINE_COLORS <- c(F2mC57 = "#1F6F5F", F2mCD1 = "#2C5EAD")

geno <- readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds"))

M    <- t(as.matrix(geno[, -1]))
p    <- colMeans(M, na.rm = TRUE) / 2
keep <- p > 0 & p < 1
Z    <- sweep(M[, keep], 2, 2 * p[keep])
Z[is.na(Z)] <- 0

grm <- tcrossprod(Z) / (2 * sum(p[keep] * (1 - p[keep])))
grm <- (grm + t(grm)) / 2
saveRDS(grm, file.path(DIR_PROCESSED, "kinship_matrix.rds"))

grm_pd <- as.matrix(nearPD(grm)$mat)
dimnames(grm_pd) <- dimnames(grm)
saveRDS(grm_pd, file.path(DIR_PROCESSED, "kinship_matrix_pd.rds"))

off <- grm[upper.tri(grm)]
write.xlsx(data.frame(
  Metric = c("Samples", "SNPs used", "Mean diagonal", "Min diagonal", "Max diagonal", "Mean off-diagonal", "Min off-diagonal", "Max off-diagonal",
             "Min eigenvalue", "Min eigenvalue (nearPD)", "Max abs difference (GRM vs nearPD)"),
  Value  = c(nrow(grm), sum(keep), mean(diag(grm)), min(diag(grm)), max(diag(grm)), mean(off), min(off), max(off),
             min(eigen(grm, only.values = TRUE)$values), min(eigen(grm_pd, only.values = TRUE)$values), max(abs(grm - grm_pd)))
), file.path(DIR_RESULTS, "GRM_Summary.xlsx"), overwrite = TRUE)
# Figures ----
line <- LINE_OF(rownames(grm))
ord  <- order(line, rownames(grm))
g    <- grm[ord, ord]
n1   <- sum(line == "F2mC57")
diag(g) <- NA

cells <- data.table(i = rep(seq_len(nrow(g)), times = ncol(g)), j = rep(seq_len(ncol(g)), each = nrow(g)), value = as.vector(g))
lim   <- unname(quantile(abs(cells$value), 0.99, na.rm = TRUE))
mids  <- c(n1 / 2, n1 + (nrow(g) - n1) / 2)

heatmap_plot <- ggplot(cells, aes(i, j, fill = value)) +
  geom_raster() +
  geom_hline(yintercept = n1 + 0.5, linewidth = 0.3) +
  geom_vline(xintercept = n1 + 0.5, linewidth = 0.3) +
  scale_fill_gradient2(low = "#2C5EAD", mid = "white", high = "#AF1740", midpoint = 0,
                       limits = c(-lim, lim), oob = squish, na.value = "grey92", name = "Relatedness") +
  scale_x_continuous(breaks = mids, labels = c("F2mC57", "F2mCD1"), expand = c(0, 0)) +
  scale_y_continuous(breaks = mids, labels = c("F2mC57", "F2mCD1"), expand = c(0, 0)) +
  coord_fixed() + labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) + theme(panel.grid = element_blank())
ggsave(file.path(DIR_FIGURES, "GRM_Heatmap.tiff"), heatmap_plot, dpi = 300, width = 6, height = 5, compression = "lzw")

pairs_dt <- data.table(value = grm[upper.tri(grm)],
                       type = factor(ifelse(outer(line, line, "==")[upper.tri(grm)], "Within line", "Between lines"),
                                     levels = c("Within line", "Between lines")))
histogram_plot <- ggplot(pairs_dt, aes(value, fill = type)) +
  geom_histogram(bins = 60, alpha = 0.55, position = "identity") +
  scale_fill_manual(values = c(`Within line` = "#1F6F5F", `Between lines` = "#AF1740"), name = NULL) +
  labs(x = "Genomic relatedness", y = "Number of pairs") +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "top")
ggsave(file.path(DIR_FIGURES, "GRM_Relatedness_Histogram.tiff"), histogram_plot, dpi = 300, width = 6, height = 4, compression = "lzw")

write.xlsx(pairs_dt[, .(n_pairs = .N, mean = mean(value), sd = sd(value), min = min(value), max = max(value)), by = type],
           file.path(DIR_RESULTS, "GRM_Relatedness_by_Line.xlsx"), overwrite = TRUE)
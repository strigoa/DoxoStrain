# 12_gene_set_enrichment.R - SNP-to-gene mapping (+/- 10 kb) and competitive gene-set enrichment
# (MitoCarta3.0, doxorubicin pathway, optional Hallmark) with LD-preserving within-family permutation

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, survival, readxl, openxlsx, parallel, GenomicRanges, rtracklayer, here)

DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
DIR_EXTERNAL   <- here("data_external")
PATH_POSITIONS <- file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx")
FLANK          <- 10000
N_PERM         <- 1000
N_CORES        <- max(1, detectCores() - 2)
MIN_SET_SIZE   <- 5
INCLUDE_HALLMARK <- FALSE
set.seed(2026)

find_file <- function(pattern, dir = DIR_EXTERNAL) {
  hits <- list.files(dir, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  stopifnot("File not found under data_external" = length(hits) > 0)
  hits[1]
}
PATH_GTF  <- find_file("^gencode\\..*\\.annotation\\.gtf(\\.gz)?$")
mito_file <- find_file("MitoCarta")

# Literature-derived gene set: human symbols from a published list, mapped to mouse orthologs
if (!requireNamespace("babelgene", quietly = TRUE)) install.packages("babelgene")
PATH_AIC  <- find_file("^AIC_genes.*\\.(xlsx|xls)$")
SET_LABEL <- "Anthracycline cardiotoxicity (Fonoudi 2024)"
NOT_SIG   <- "P-value not|not significant|Did not replicate|data not sufficent"

aic <- as.data.table(read_excel(PATH_AIC, sheet = 1))
setnames(aic, make.names(names(aic)))
AIC_TABLE <- aic[!grepl(NOT_SIG, Selected.for.KO, ignore.case = TRUE), Gene]
AIC_TABLE <- unique(toupper(trimws(unlist(strsplit(gsub("\\(([^)]*)\\)", ",\\1", AIC_TABLE), ",")))))
AIC_TABLE <- AIC_TABLE[grepl("^[A-Z][A-Z0-9-]+$", AIC_TABLE)]
AIC_EXTRA <- c("GSTM1", "CBR1", "ERBB2")  # added by the authors on mechanistic grounds, not from a significant association
AIC_HUMAN <- union(AIC_TABLE, AIC_EXTRA)

orth <- as.data.table(babelgene::orthologs(genes = AIC_HUMAN, species = "mouse", human = TRUE))[, .(human = human_symbol, mouse = symbol)]
AIC_MAP <- unique(rbind(orth, data.table(human = setdiff(AIC_HUMAN, orth$human))[
  , .(human, mouse = paste0(substr(human, 1, 1), tolower(substring(human, 2))))]))
AIC_MAP[, origin := fifelse(human %in% AIC_TABLE, "Significant variant", "Added by the authors")]
DOX_GENES <- sort(unique(AIC_MAP$mouse))

ph   <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))
geno <- as.data.table(readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds")))
gwas <- readRDS(file.path(DIR_RESULTS, "GWAS_Coxme_GRM_Results_Raw.rds"))

# 1. SNP-to-gene mapping (gene body +/- 10 kb); also used by the gene-level aggregation script
pos <- as.data.table(read_excel(PATH_POSITIONS, sheet = "Positions"))[, .(
  probeset_id = trimws(as.character(probeset_id)),
  chr         = suppressWarnings(as.integer(sub("^chr", "", trimws(as.character(Chr_id)), ignore.case = TRUE))),
  bp          = as.numeric(Start))][chr %in% 1:19 & !is.na(bp)]
dt <- merge(gwas, unique(pos, by = "probeset_id"), by = "probeset_id")

gtf_obj <- import(PATH_GTF)
genes_gr <- suppressWarnings(trim(gtf_obj[gtf_obj$type == "gene"] + FLANK))
rm(gtf_obj); invisible(gc())
hits <- findOverlaps(GRanges(paste0("chr", dt$chr), IRanges(dt$bp, width = 1)), genes_gr)
snp_gene <- data.table(
  gene_id   = genes_gr$gene_id[subjectHits(hits)],
  gene_name = genes_gr$gene_name[subjectHits(hits)],
  gene_type = genes_gr$gene_type[subjectHits(hits)],
  chr       = as.character(seqnames(genes_gr))[subjectHits(hits)],
  dt[queryHits(hits), .(probeset_id, snp_chr = paste0("chr", chr), bp, p_global, p_int, beta_c57, beta_cd1, beta_int)])
saveRDS(snp_gene, file.path(DIR_RESULTS, "snp_gene_map.rds"))
rm(genes_gr, hits); invisible(gc())

smap <- snp_gene[gene_type == "protein_coding", .(gene_id, gene_name, probeset_id)]

# 2. Genotypes and fast score test (same construction as the permutation thresholds)
geno <- geno[probeset_id %in% intersect(gwas[model_status == "ok", probeset_id], smap$probeset_id)]
G <- as.matrix(geno[, ph$animal, with = FALSE])
G[is.na(G)] <- rowMeans(G, na.rm = TRUE)[row(G)[is.na(G)]]
key <- do.call(paste, as.data.frame(G)); uniq <- !duplicated(key); map <- match(key, key[uniq]); G <- G[uniq, ]
ph[, line := as.integer(strain == "F2mCD1")]
X  <- as.matrix(ph[, .(PC1, PC2, PC3, weeks_at_first_dox_dose, line)])
G0 <- sweep(G, 2, ph$line == 0, "*"); G1 <- sweep(G, 2, ph$line == 1, "*")
smap <- smap[probeset_id %in% geno$probeset_id][, snp_idx := match(probeset_id, geno$probeset_id)]

sheets    <- excel_sheets(mito_file)
mito_all  <- as.data.table(read_excel(mito_file, sheet = grep("^A ", sheets, value = TRUE)[1]))
mito_path <- as.data.table(read_excel(mito_file, sheet = grep("^C ", sheets, value = TRUE)[1]))
sets <- c(list(`MitoCarta3.0 (all)` = unique(mito_all$Symbol)),
          setNames(lapply(strsplit(mito_path$Genes, ",\\s*"), unique), paste0("MitoPathway: ", mito_path$MitoPathway)),
          setNames(list(DOX_GENES), SET_LABEL))
source_of <- c("MitoCarta", rep("MitoCarta pathways", nrow(mito_path)), "Anthracycline cardiotoxicity")
if (INCLUDE_HALLMARK) {
  pacman::p_load(msigdbr)
  h <- as.data.table(msigdbr(species = "Mus musculus", category = "H"))
  hs <- split(h$gene_symbol, h$gs_name); sets <- c(sets, hs); source_of <- c(source_of, rep("Hallmark", length(hs)))
}
genes <- unique(smap[, .(gene_id, gene_name)])
set_idx <- lapply(sets, function(s) which(genes$gene_name %in% s))
keep <- lengths(set_idx) >= MIN_SET_SIZE
set_idx <- set_idx[keep]; source_of <- source_of[keep]
smap[, gene_idx := match(gene_id, genes$gene_id)]
setorder(smap, gene_idx)

score_test <- function(time, status) {
  fit <- coxph(Surv(time, status) ~ X, ties = "breslow")
  w <- exp(fit$linear.predictors); tk <- sort(unique(time[status == 1]))
  dk <- as.numeric(table(factor(time[status == 1], levels = tk)))
  A <- sweep(outer(time, tk, ">=") * w, 2, colSums(outer(time, tk, ">=") * w), "/"); Ad <- drop(A %*% dk); M <- status - Ad
  m0 <- G0 %*% A; m1 <- G1 %*% A; Xb <- crossprod(A, X)
  C0 <- G0 %*% (Ad * X) - m0 %*% (dk * Xb); C1 <- G1 %*% (Ad * X) - m1 %*% (dk * Xb); C0v <- C0 %*% fit$var
  U0 <- drop(G0 %*% M); U1 <- drop(G1 %*% M)
  V00 <- drop(G0^2 %*% Ad) - drop(m0^2 %*% dk) - rowSums(C0v * C0)
  V11 <- drop(G1^2 %*% Ad) - drop(m1^2 %*% dk) - rowSums((C1 %*% fit$var) * C1)
  V01 <- -drop((m0 * m1) %*% dk) - rowSums(C0v * C1)
  det <- V00 * V11 - V01^2; b0 <- (V11 * U0 - V01 * U1) / det; b1 <- (V00 * U1 - V01 * U0) / det
  cbind(p_global = pchisq((V11 * U0^2 - 2 * V01 * U0 * U1 + V00 * U1^2) / det, 2, lower.tail = FALSE),
        p_int    = 2 * pnorm(-abs((b1 - b0) / sqrt((V00 + V11 + 2 * V01) / det))),
        p_c57    = 2 * pnorm(-abs(b0 / sqrt(V11 / det))),
        p_cd1    = 2 * pnorm(-abs(b1 / sqrt(V00 / det))))[map, ]
}

gene_z <- function(P) apply(P, 2, function(p) {
  d <- data.table(g = smap$gene_idx, p = p[smap$snp_idx])[order(g, p)]
  s <- d[, .(simes = min(p * .N / seq_len(.N))), by = g]
  z <- rep(NA_real_, nrow(genes)); z[s$g] <- qnorm(pmin(s$simes, 1 - 1e-12), lower.tail = FALSE); z })

set_stat <- function(Z) sapply(set_idx, function(i) colMeans(Z[i, , drop = FALSE], na.rm = TRUE)) - matrix(colMeans(Z, na.rm = TRUE), ncol(Z), length(set_idx))

Z_obs  <- gene_z(score_test(ph$time, ph$status))
obs    <- set_stat(Z_obs)
strata <- split(seq_len(nrow(ph)), paste(ph$strain, ph$father))
perm_seeds <- sample.int(1e8, N_PERM)

cl <- makeCluster(N_CORES)
clusterExport(cl, c("ph", "X", "G0", "G1", "map", "smap", "genes", "set_idx", "strata", "score_test", "gene_z", "set_stat"))
invisible(clusterEvalQ(cl, { library(survival); library(data.table) }))
null <- parLapply(cl, perm_seeds, function(s) {
  set.seed(s); ord <- seq_len(nrow(ph)); for (i in strata) ord[i] <- i[sample.int(length(i))]
  set_stat(gene_z(score_test(ph$time[ord], ph$status[ord])))
})
stopCluster(cl)

tests <- colnames(Z_obs)
res <- rbindlist(lapply(seq_along(set_idx), function(j) rbindlist(lapply(seq_along(tests), function(t) {
  nv <- sapply(null, function(m) m[t, j])
  data.table(gene_set = names(set_idx)[j], source = source_of[j], n_genes_tested = length(set_idx[[j]]), test = tests[t],
             mean_z_minus_genome = obs[t, j], perm_p = (1 + sum(nv >= obs[t, j])) / (1 + N_PERM))
}))))
res[, fdr := p.adjust(perm_p, "BH"), by = .(source, test)]
setorder(res, perm_p)

top_genes <- rbindlist(lapply(res[perm_p < 0.05, unique(gene_set)], function(s) {
  i <- set_idx[[s]]
  data.table(gene_set = s, gene_name = genes$gene_name[i], gene_id = genes$gene_id[i],
             p_gene_global = pnorm(Z_obs[i, "p_global"], lower.tail = FALSE), p_gene_int = pnorm(Z_obs[i, "p_int"], lower.tail = FALSE))[order(pmin(p_gene_global, p_gene_int))]
}))

write.xlsx(list(Enrichment = res, Genes_in_Nominal_Sets = top_genes,
                Set_Sizes = data.table(gene_set = names(set_idx), source = source_of, n_genes_tested = lengths(set_idx)),
                AIC_Gene_Set = AIC_MAP[order(human)][, on_array := mouse %in% genes$gene_name][],
                Parameters = data.table(Parameter = c("Permutations", "Permutation scheme", "Gene score", "Set statistic", "Gene universe", "Min set size", "SNP-to-gene window", "MitoCarta file", "AIC gene list", "AIC genes from the table", "AIC genes added by the authors", "AIC genes on array"),
                                        Value = c(N_PERM, "Within strain x father families", "Simes over SNPs within +/-10 kb (fast Cox score test)",
                                                  "Mean gene z in set minus genome-wide mean z (competitive)", sprintf("%d protein-coding genes with array SNPs", nrow(genes)),
                                                  MIN_SET_SIZE, sprintf("gene body +/- %d bp", FLANK), basename(mito_file), basename(PATH_AIC), length(AIC_TABLE),
                                                  length(setdiff(AIC_EXTRA, AIC_TABLE)), sum(AIC_MAP$mouse %in% genes$gene_name)))),
           file.path(DIR_RESULTS, "Gene_Set_Enrichment_Survival.xlsx"), overwrite = TRUE)

# Table A4 ----
fmt_p <- function(p) fifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
TEST_LAB <- c(p_global = "Global", p_int = "Interaction", p_c57 = "F2mC57", p_cd1 = "F2mCD1")
ta4 <- rbind(res[source != "MitoCarta pathways"], head(res[source == "MitoCarta pathways"][order(perm_p)], 10))
write.xlsx(ta4[order(perm_p), .(`Gene set` = gene_set, Source = source, Genes = n_genes_tested, Test = TEST_LAB[test],
                                `Mean z difference` = formatC(mean_z_minus_genome, format = "f", digits = 3),
                                `Permutation p` = fmt_p(perm_p), FDR = formatC(fdr, format = "f", digits = 3))],
           file.path(DIR_RESULTS, "Table_Gene_Set_Enrichment.xlsx"), overwrite = TRUE)
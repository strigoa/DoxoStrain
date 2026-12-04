# 17_gene_prioritization.R - Multi-evidence prioritization of GWAS candidate genes with Robust Rank Aggregation (RRA)
# Evidence layers: gene-level GWAS p (Simes), lead-SNP effect size, CD-1 vs C57 (mm10) sequence variants (GSE209815),
# heart/liver expression (Bgee) and STRING network proximity to the GWAS candidates (random walk with restart)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, R.utils, GenomicRanges, rtracklayer, GenomicFeatures, txdbmaker, VariantAnnotation,
               STRINGdb, igraph, RobustRankAggreg, openxlsx, ggplot2, patchwork, scales, here)

DIR_EXTERNAL  <- here("data_external")
DIR_RESULTS   <- here("results")
DIR_OUT_FIG   <- here("figures")
DIR_STRING    <- file.path(DIR_EXTERNAL, "STRING")
dir.create(DIR_STRING, showWarnings = FALSE, recursive = TRUE)

find_file <- function(pattern, dir = DIR_EXTERNAL, several = FALSE) {
  hits <- list.files(dir, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  stopifnot("File not found under data_external" = length(hits) > 0)
  if (several) hits else hits[1]
}
PATH_GTF  <- find_file("^gencode\\..*\\.annotation\\.gtf(\\.gz)?$")
PATH_BGEE <- find_file("^Mus_musculus_expr_advanced\\.tsv(\\.gz)?$")
PATHS_VCF <- find_file("^GSE209815_Cd1_.*\\.vcf(\\.gz)?$", several = TRUE)

TISSUE_IDS    <- c(heart = "UBERON:0000948", liver = "UBERON:0002107")
STRING_SCORE  <- 400
RWR_RESTART   <- 0.7
PROMOTER_UP   <- 2000
PROMOTER_DOWN <- 200

gs       <- as.data.table(readRDS(file.path(DIR_RESULTS, "gene_summary_simes.rds")))
snp_gene <- as.data.table(readRDS(file.path(DIR_RESULTS, "snp_gene_map.rds")))
gs[, ensembl := sub("\\..*$", "", gene_id)]

gs[, `:=`(
  cand_global   = (!is.na(fdr_simes_global) & fdr_simes_global < 0.05) | (!is.na(p_simes_global) & p_simes_global < 0.001),
  cand_int      = (!is.na(fdr_simes_int) & fdr_simes_int < 0.20) | (!is.na(p_simes_int) & p_simes_int < 0.001),
  effect_global = pmax(abs(lead_beta_c57), abs(lead_beta_cd1)),
  effect_int    = abs(lead_beta_int)
)]

gtf  <- import(PATH_GTF)
txdb <- makeTxDbFromGRanges(gtf)
rm(gtf); invisible(gc())

read_vcf_sites <- function(f) {
  v <- fread(f, skip = "#CHROM", select = c(1, 2, 4, 7), col.names = c("chr", "pos", "ref", "filter"))
  v[filter %in% c("PASS", ".")][, .(chr = ifelse(grepl("^chr", chr), chr, paste0("chr", chr)), start = pos, end = pos + nchar(ref) - 1L)]
}
cd1    <- rbindlist(lapply(PATHS_VCF, read_vcf_sites))
cd1_gr <- GRanges(cd1$chr, IRanges(cd1$start, cd1$end))
rm(cd1); invisible(gc())

cds_by_gene <- reduce(cdsBy(txdb, by = "gene"))
prom        <- promoters(genes(txdb), upstream = PROMOTER_UP, downstream = PROMOTER_DOWN)
cd1_tab <- merge(
  data.table(gene_id = names(cds_by_gene), n_cd1_cds = countOverlaps(cds_by_gene, cd1_gr), cds_kb = sum(width(cds_by_gene)) / 1000),
  data.table(gene_id = names(prom), n_cd1_prom = countOverlaps(prom, cd1_gr), prom_kb = width(prom) / 1000),
  by = "gene_id", all = TRUE
)
for (j in setdiff(names(cd1_tab), "gene_id")) cd1_tab[is.na(get(j)), (j) := 0]
cd1_tab[, cd1_var_per_kb := (n_cd1_cds + n_cd1_prom) / (cds_kb + prom_kb)]
gs <- merge(gs, cd1_tab, by = "gene_id", all.x = TRUE)

bgee_cols <- names(fread(PATH_BGEE, nrows = 0))
use_score <- "Expression score" %in% bgee_cols
bgee <- fread(PATH_BGEE, select = intersect(c("Gene ID", "Anatomical entity ID", "Anatomical entity name", "Expression", "Expression score", "Expression rank"), bgee_cols))
bgee <- bgee[Expression == "present" & (`Anatomical entity ID` %in% TISSUE_IDS | grepl("^heart|^liver|cardiac muscle", `Anatomical entity name`, ignore.case = TRUE))]
bgee[, value := if (use_score) as.numeric(`Expression score`) else -as.numeric(`Expression rank`)]
bgee[, tissue := ifelse(grepl("liver|hepat", `Anatomical entity name`, ignore.case = TRUE), "liver", "heart")]
expr <- dcast(bgee[, .(value = max(value, na.rm = TRUE)), by = .(ensembl = `Gene ID`, tissue)], ensembl ~ tissue, value.var = "value")
expr[, expr_target := do.call(pmax, c(.SD, na.rm = TRUE)), .SDcols = intersect(c("heart", "liver"), names(expr))]
setnames(expr, intersect(c("heart", "liver"), names(expr)), paste0("expr_", intersect(c("heart", "liver"), names(expr))))
gs <- merge(gs, expr, by = "ensembl", all.x = TRUE)
rm(bgee); invisible(gc())

string_db  <- STRINGdb$new(version = "12.0", species = 10090, score_threshold = STRING_SCORE, network_type = "full", input_directory = DIR_STRING)
string_map <- unique(as.data.table(string_db$map(data.frame(gene_name = unique(gs$gene_name)), "gene_name", removeUnmappedRows = TRUE)), by = "gene_name")
g <- simplify(as.undirected(string_db$get_graph(), mode = "collapse", edge.attr.comb = list(combined_score = "max")), edge.attr.comb = list(combined_score = "max"))

rwr <- function(seed_genes) {
  seeds <- intersect(string_map[gene_name %in% seed_genes, STRING_id], V(g)$name)
  if (!length(seeds)) return(setNames(rep(NA_real_, nrow(string_map)), string_map$gene_name))
  restart <- setNames(as.numeric(V(g)$name %in% seeds), V(g)$name)
  score <- page_rank(g, damping = 1 - RWR_RESTART, personalized = restart / sum(restart), weights = E(g)$combined_score)$vector
  setNames(score[string_map$STRING_id], string_map$gene_name)
}
rwr_global <- rwr(gs[cand_global == TRUE, gene_name])
rwr_int    <- rwr(gs[cand_int == TRUE, gene_name])
gs[, `:=`(network_global = rwr_global[gene_name], network_int = rwr_int[gene_name])]

ranked <- function(d, col, decreasing = TRUE, positive_only = FALSE) {
  d <- d[!is.na(get(col)) & (!positive_only | get(col) > 0)]
  d[order(get(col), decreasing = decreasing), gene_id]
}
layer_lists <- function(d, test) list(
  GWAS         = ranked(d, paste0("p_simes_", test), decreasing = FALSE),
  Effect_size  = ranked(d, paste0("effect_", test)),
  CD1_variants = ranked(d, "cd1_var_per_kb", positive_only = TRUE),
  Expression   = ranked(d, "expr_target"),
  Network      = ranked(d, paste0("network_", test))
)
run_rra <- function(d, test) {
  if (nrow(d) < 2) return(d)
  lists <- layer_lists(d, test)
  rra   <- as.data.table(aggregateRanks(glist = lists, N = nrow(d)))
  setnames(rra, c("gene_id", "rra_score"))
  layer_ranks <- as.data.table(lapply(lists, function(l) match(d$gene_id, l)))
  setnames(layer_ranks, paste0("rank_", names(lists)))
  merge(cbind(d, layer_ranks), rra, by = "gene_id", all.x = TRUE)[order(rra_score)][, rra_rank := seq_len(.N)][]
}

cols_keep <- c("gene_id", "gene_name", "gene_type", "chr", "n_snps_total",
               "p_simes_global", "fdr_simes_global", "p_acat_global", "p_simes_int", "fdr_simes_int", "p_acat_int",
               "lead_snp_global", "lead_HR_c57", "lead_HR_cd1", "lead_snp_int", "lead_HR_int",
               "effect_global", "effect_int", "n_cd1_cds", "n_cd1_prom", "cd1_var_per_kb",
               intersect(c("expr_heart", "expr_liver"), names(gs)), "expr_target", "network_global", "network_int")

prioritized_global <- run_rra(gs[cand_global == TRUE, ..cols_keep], "global")
prioritized_int    <- run_rra(gs[cand_int == TRUE, ..cols_keep], "int")
genomewide_global  <- run_rra(gs[, ..cols_keep], "global")
genomewide_int     <- run_rra(gs[, ..cols_keep], "int")

layer_coverage <- data.table(
  Layer = c("GWAS (Simes)", "Lead-SNP effect", "CD-1 variants (CDS + promoter)", "Heart/liver expression (Bgee)", "STRING network"),
  Genes_with_evidence = c(sum(!is.na(gs$p_simes_global)), sum(!is.na(gs$effect_global)), sum(gs$cd1_var_per_kb > 0, na.rm = TRUE),
                          sum(!is.na(gs$expr_target)), sum(!is.na(gs$network_global))),
  Genes_total = nrow(gs)
)

snp_cand <- unique(snp_gene[gene_id %in% c(prioritized_global$gene_id, prioritized_int$gene_id)], by = c("probeset_id", "gene_id"))
snp_cand[, QUERYID := .I]
loc <- as.data.table(locateVariants(GRanges(snp_cand$snp_chr, IRanges(snp_cand$bp, width = 1)), txdb, AllVariants()))
loc <- loc[, .(Functional_Location = paste(sort(unique(as.character(LOCATION))), collapse = ", ")), by = QUERYID]
snp_annot <- merge(snp_cand, loc, by = "QUERYID", all.x = TRUE)[, QUERYID := NULL]
snp_annot[is.na(Functional_Location) | Functional_Location == "", Functional_Location := "Flanking_10kb"]

write.xlsx(list(
  Global_Effect_Prioritized  = prioritized_global,
  Interaction_Prioritized    = prioritized_int,
  Genomewide_RRA_Global      = genomewide_global,
  Genomewide_RRA_Interaction = genomewide_int,
  Candidate_SNP_Annotation   = snp_annot,
  Evidence_Layer_Coverage    = layer_coverage,
  Parameters = data.table(Parameter = c("STRING version", "STRING score threshold", "RWR restart probability", "Promoter window", "Bgee tissues", "Bgee metric", "CD-1 VCF files"),
                          Value = c("12.0", STRING_SCORE, RWR_RESTART, sprintf("-%d/+%d bp from TSS", PROMOTER_UP, PROMOTER_DOWN),
                                    paste(TISSUE_IDS, collapse = ", "), if (use_score) "Expression score (max)" else "Expression rank (min)", paste(basename(PATHS_VCF), collapse = "; ")))
), file.path(DIR_RESULTS, "Prioritized_Genes_RRA.xlsx"), overwrite = TRUE)

cols_region <- c(coding = "#D95F02", promoter = "#7570B3", fiveUTR = "#E7298A", threeUTR = "#66A61E", intron = "#1B9E77",
                 spliceSite = "#666666", intergenic = "#E6AB02", Flanking_10kb = "#A6CEE3")
snp_long <- snp_annot[, .(Functional_Location = trimws(unlist(strsplit(Functional_Location, ",")))), by = .(probeset_id, gene_id, gene_name)]
snp_long[, Functional_Location := factor(Functional_Location, levels = names(cols_region))]

loc_profile <- rbind(
  snp_long[gene_id %in% prioritized_global$gene_id][, List := "Global Effect (candidates)"],
  snp_long[gene_id %in% prioritized_int$gene_id][, List := "Interaction Effect (candidates)"]
)
p_profile <- ggplot(loc_profile, aes(List, fill = Functional_Location)) +
  geom_bar(position = "fill", color = "black", width = 0.55, linewidth = 0.3) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_manual(values = cols_region, name = "Genomic Location", drop = FALSE) +
  labs(title = "Location of tested array SNPs in candidate gene windows", x = NULL, y = "Percentage of SNPs") +
  theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold"), panel.grid.major.x = element_blank())

plot_evidence <- function(d, title) {
  if (!any(grepl("^rank_", names(d)))) return(ggplot() + labs(title = paste(title, "(fewer than 2 candidates)")) + theme_void())
  top <- head(d, 20)
  rk  <- melt(top[, c("gene_name", grep("^rank_", names(top), value = TRUE)), with = FALSE], id.vars = "gene_name", variable.name = "Layer", value.name = "rank")
  rk[, `:=`(Layer = sub("rank_", "", Layer), pct = 100 * (1 - (rank - 1) / nrow(d)), gene_name = factor(gene_name, levels = rev(top$gene_name)))]
  ggplot(rk, aes(Layer, gene_name, fill = pct)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "#F2EDE4", high = "#A41E2F", na.value = "grey85", limits = c(0, 100), name = "Rank percentile\n(100 = best)") +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank())
}

ggsave(file.path(DIR_OUT_FIG, "Distribution_SNPs_top_genes.tiff"), p_profile, width = 8, height = 6, dpi = 300, compression = "lzw")
ggsave(file.path(DIR_OUT_FIG, "Evidence_Layers_Top20.tiff"),
       plot_evidence(prioritized_global, "Top 20 genes: Global Effect") + plot_evidence(prioritized_int, "Top 20 genes: Interaction Effect") + plot_layout(guides = "collect"),
       width = 12, height = 7, dpi = 300, compression = "lzw")
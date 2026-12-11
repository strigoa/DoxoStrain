# 10_cd1_variants_locus.R - CD-1 variation (GSE209815, vs mm10/C57BL/6J) at the chr2 interaction locus:
# alleles at the array SNPs of the peak, and all sequence variants in its protein-coding genes with predicted consequences

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, R.utils, readxl, openxlsx, GenomicRanges, rtracklayer, GenomicFeatures, txdbmaker,
               VariantAnnotation, BSgenome.Mmusculus.UCSC.mm10, here)

DIR_EXTERNAL   <- here("data_external")
DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
PATH_POSITIONS <- file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx")
GENOME         <- BSgenome.Mmusculus.UCSC.mm10
MIN_R2         <- 0.5
FLANK          <- 50000
PROMOTER_UP    <- 2000
PROMOTER_DOWN  <- 200
ALLELE_COLS    <- c("Allele_A", "Allele_B")

find_file <- function(pattern, dir = DIR_EXTERNAL, several = FALSE) {
  hits <- list.files(dir, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  stopifnot("File not found under data_external" = length(hits) > 0)
  if (several) hits else hits[1]
}
PATH_GTF  <- find_file("^gencode\\..*\\.annotation\\.gtf(\\.gz)?$")
PATH_BGEE <- find_file("^Mus_musculus_expr_advanced\\.tsv(\\.gz)?$")
VCF_FILES <- find_file("^GSE209815_Cd1_.*\\.vcf(\\.gz)?$", several = TRUE)

reg  <- as.data.table(read.xlsx(file.path(DIR_RESULTS, "Locus_Zoom_Top_Interaction.xlsx"), "Region_SNPs"))
rgen <- as.data.table(read.xlsx(file.path(DIR_RESULTS, "Locus_Zoom_Top_Interaction.xlsx"), "Region_Genes"))
core <- as.data.table(read.xlsx(file.path(DIR_RESULTS, "Locus_Zoom_Top_Interaction.xlsx"), "LD_Block_r2_0.8"))
peak <- reg[r2 >= MIN_R2]
chr  <- paste0("chr", reg$chr[1])
win  <- GRanges(chr, IRanges(min(peak$bp) - FLANK, max(peak$bp) + FLANK))

# 1. CD-1 variants in the window, read once from all VCF files
raw <- rbindlist(lapply(VCF_FILES, function(f) {
  x <- fread(f, skip = "#CHROM", sep = "\t", header = TRUE)
  setnames(x, 1:7, c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"))
  x <- x[paste0("chr", sub("^chr", "", CHROM)) == chr & POS >= start(win) & POS <= end(win)]
  if (!nrow(x)) return(NULL)
  gt <- if (ncol(x) >= 10) sub(":.*", "", as.matrix(x[, 10:ncol(x)])) else matrix(NA_character_, nrow(x), 0)
  x[, .(file = basename(f), POS, REF, ALT, FILTER, n_cd1_samples = ncol(gt),
        n_hom_alt = rowSums(matrix(gt %in% c("1/1", "1|1"), nrow(gt))),
        n_het = rowSums(matrix(gt %in% c("0/1", "1/0", "0|1", "1|0"), nrow(gt))))]
}), fill = TRUE)
n_raw <- nrow(raw)
raw <- raw[FILTER %in% c("PASS", ".")]
raw[, cd1_status := fifelse(grepl("Nonuniform", file, ignore.case = TRUE), "Segregating in CD-1", "Fixed in CD-1")]

# 2. Array SNPs of the peak: coded-allele frequency per line and CD-1 allele status
ph   <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))
geno <- as.data.table(readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds")))[probeset_id %in% peak$probeset_id]
pos  <- as.data.table(read_excel(PATH_POSITIONS, sheet = "Positions"))
pos  <- pos[, c("probeset_id", intersect(ALLELE_COLS, names(pos))), with = FALSE][, probeset_id := trimws(as.character(probeset_id))]

G <- as.matrix(geno[, ph$animal, with = FALSE])
freq <- data.table(probeset_id = geno$probeset_id,
                   freq_coded_F2mC57 = rowMeans(G[, ph$strain == "F2mC57"], na.rm = TRUE) / 2,
                   freq_coded_F2mCD1 = rowMeans(G[, ph$strain == "F2mCD1"], na.rm = TRUE) / 2)

peak_tab <- Reduce(function(a, b) merge(a, b, by = "probeset_id", all.x = TRUE),
                   list(peak[, .(probeset_id, chr, bp, r2, p_int, p_global, phase)], freq, pos))
peak_tab <- merge(peak_tab, raw[, .(bp = POS, file, REF, ALT, n_cd1_samples, n_hom_alt, n_het, cd1_status)], by = "bp", all.x = TRUE)[order(bp)]
peak_tab[is.na(file), cd1_status := "No CD-1 variant (CD-1 = C57/mm10 allele or not covered)"]
peak_summary <- peak_tab[, .N, by = cd1_status]

# 3. All variants in the window: location and predicted protein consequences, gene by gene
gtf  <- import(PATH_GTF)
gtf  <- gtf[overlapsAny(gtf, win)]
txdb <- makeTxDbFromGRanges(gtf)
genes_gr  <- gtf[gtf$type == "gene" & gtf$gene_type == "protein_coding"]
gene_info <- data.table(GENEID = genes_gr$gene_id, gene_name = genes_gr$gene_name, start = start(genes_gr), end = end(genes_gr))

v <- raw[, .(ALT = unlist(strsplit(ALT, ","))), by = .(file, POS, REF, n_cd1_samples, n_hom_alt, n_het, cd1_status)]
v <- v[grepl("^[ACGTN]+$", REF) & grepl("^[ACGTN]+$", ALT)]
v[, `:=`(type = fifelse(nchar(REF) == 1 & nchar(ALT) == 1, "SNP", "Indel"), QUERYID = .I)]
vgr <- GRanges(chr, IRanges(v$POS, width = nchar(v$REF)))

loc <- as.data.table(locateVariants(vgr, txdb, AllVariants(promoter = PromoterVariants(upstream = PROMOTER_UP, downstream = PROMOTER_DOWN))))
loc <- unique(loc[!is.na(GENEID), .(QUERYID, GENEID, LOCATION = as.character(LOCATION))])
cod <- as.data.table(predictCoding(vgr, txdb, GENOME, DNAStringSet(v$ALT)))
cod <- unique(cod[, .(QUERYID, GENEID, CONSEQUENCE = as.character(CONSEQUENCE),
                      aa_change = paste0(as.character(REFAA), sapply(PROTEINLOC, `[`, 1), as.character(VARAA)))])

var_tab <- merge(loc, v[, .(QUERYID, POS, REF, ALT, type, cd1_status, n_cd1_samples, n_hom_alt, n_het)], by = "QUERYID")
var_tab <- merge(var_tab, cod, by = c("QUERYID", "GENEID"), all.x = TRUE)
var_tab <- merge(var_tab, gene_info[, .(GENEID, gene_name)], by = "GENEID")
var_tab[LOCATION != "coding", c("CONSEQUENCE", "aa_change") := NA_character_]
var_tab[LOCATION == "coding" & is.na(CONSEQUENCE), CONSEQUENCE := "not_translated"]
var_tab[CONSEQUENCE == "frameshift", aa_change := "frameshift"]
var_tab <- unique(var_tab, by = c("QUERYID", "GENEID", "LOCATION", "aa_change"))

count_loc <- function(l) var_tab[LOCATION == l, uniqueN(QUERYID), by = GENEID]
count_csq <- function(cq) var_tab[CONSEQUENCE %in% cq, uniqueN(QUERYID), by = GENEID]
gs <- copy(gene_info)
for (nm in c("promoter", "fiveUTR", "threeUTR", "spliceSite", "coding", "intron"))
  gs <- merge(gs, setnames(count_loc(nm), "V1", paste0("n_", nm)), by = "GENEID", all.x = TRUE)
csq <- c(synonymous = "synonymous", missense = "nonsynonymous", nonsense = "nonsense", frameshift = "frameshift")
for (nm in names(csq)) gs <- merge(gs, setnames(count_csq(csq[[nm]]), "V1", paste0("n_", nm)), by = "GENEID", all.x = TRUE)
num <- grep("^n_", names(gs), value = TRUE)
gs[, (num) := lapply(.SD, function(x) fifelse(is.na(x), 0L, as.integer(x))), .SDcols = num]
aa <- var_tab[CONSEQUENCE %in% c("nonsynonymous", "nonsense", "frameshift"),
              .(protein_changes = paste(unique(sprintf("%s (%s)", fifelse(CONSEQUENCE == "frameshift", "frameshift", aa_change), sub(" in CD-1", "", cd1_status))), collapse = "; ")), by = GENEID]
gs <- merge(gs, aa, by = "GENEID", all.x = TRUE)
gs <- merge(gs, rgen[, .(gene_name, n_array_snps = n_snps, min_p_int, min_p_global)], by = "gene_name", all.x = TRUE)
gs[, `:=`(in_core_block = end >= core$start_Mb * 1e6 & start <= core$end_Mb * 1e6,
          protein_altering = n_missense + n_nonsense + n_frameshift > 0)]

# 4. Tissue expression of the genes in the locus (Bgee)
use_score <- "Expression score" %in% names(fread(PATH_BGEE, nrows = 0))
bgee <- fread(PATH_BGEE, select = c("Gene ID", "Anatomical entity name", "Expression", if (use_score) "Expression score" else "Expression rank"))[Expression == "present" & `Gene ID` %in% sub("\\..*$", "", gs$GENEID)]
bgee[, value := if (use_score) as.numeric(`Expression score`) else -as.numeric(`Expression rank`)]
tissues <- c(expr_heart = "^heart|cardiac muscle", expr_liver = "^liver", expr_intestine = "intestin|colon|duoden|jejun|ileum", expr_bone_marrow = "bone marrow")
for (t in names(tissues)) {
  tb <- bgee[grepl(tissues[[t]], `Anatomical entity name`, ignore.case = TRUE), .(v = max(value, na.rm = TRUE)), by = `Gene ID`]
  gs[, (t) := tb$v[match(sub("\\..*$", "", GENEID), tb$`Gene ID`)]]
}
setorder(gs, -protein_altering, -in_core_block, min_p_int, na.last = TRUE)

write.xlsx(list(Gene_Summary = gs,
                Functional_Variants = var_tab[LOCATION %in% c("coding", "promoter", "fiveUTR", "threeUTR", "spliceSite")][order(gene_name, POS)],
                Peak_SNPs_CD1 = peak_tab, Peak_SNPs_Summary = peak_summary,
                Region = data.table(chr = chr, start = start(win), end = end(win), min_r2 = MIN_R2, flank = FLANK,
                                    n_variants_raw = n_raw, n_variants_pass = nrow(raw), n_variant_alleles = nrow(v),
                                    n_protein_coding_genes = nrow(gene_info), vcf_files = paste(basename(VCF_FILES), collapse = "; "),
                                    bgee_file = basename(PATH_BGEE))),
           file.path(DIR_RESULTS, "CD1_Variants_chr2_Locus.xlsx"), overwrite = TRUE)
# 5. Table 3 ----
fmt_p <- function(p) fifelse(is.na(p), "", fifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3)))
splice <- unique(var_tab[LOCATION == "spliceSite", .(GENEID, splice_changes = sprintf("splice site (%s)", sub(" in CD-1", "", cd1_status)))])
t3 <- merge(gs, splice, by = "GENEID", all.x = TRUE)[in_core_block | protein_altering | !is.na(splice_changes)]
t3[, changes := sub("^; ", "", trimws(paste0(fifelse(is.na(protein_changes), "", protein_changes),
                                             fifelse(is.na(splice_changes), "", paste0("; ", splice_changes)))))]
setorder(t3, -in_core_block, min_p_int, na.last = TRUE)
write.xlsx(t3[, .(Gene = gene_name,
                  `Position (Mb)` = sprintf("%.2f-%.2f", start / 1e6, end / 1e6),
                  `Core block` = fifelse(in_core_block, "Yes", "No"),
                  `Array markers` = fifelse(is.na(n_array_snps), 0L, as.integer(n_array_snps)),
                  `Lowest interaction p` = fmt_p(min_p_int),
                  `Protein-altering and splice variants` = changes)],
           file.path(DIR_RESULTS, "Table_CD1_Candidate_Genes.xlsx"), overwrite = TRUE)
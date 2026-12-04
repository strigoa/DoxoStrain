# 18_lead_snp_alleles_taqman.R - Alleles, genotype counts and TaqMan design windows for the SNPs of the top interaction locus

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, readxl, openxlsx, GenomicRanges, BSgenome.Mmusculus.UCSC.mm10, Biostrings, here)

DIR_EXTERNAL   <- here("data_external")
DIR_PROCESSED  <- here("data_processed")
DIR_RESULTS    <- here("results")
PATH_POSITIONS <- file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx")
GENOME         <- BSgenome.Mmusculus.UCSC.mm10
MIN_R2         <- 0.8
DESIGN_FLANK   <- 500

find_file <- function(pattern, dir = DIR_EXTERNAL, several = FALSE) {
  hits <- list.files(dir, pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  stopifnot("File not found under data_external" = length(hits) > 0)
  if (several) hits else hits[1]
}
VCF_FILES <- find_file("^GSE209815_Cd1_.*\\.vcf(\\.gz)?$", several = TRUE)

reg  <- as.data.table(read.xlsx(file.path(DIR_RESULTS, "Locus_Zoom_Top_Interaction.xlsx"), "Region_SNPs"))[r2 >= MIN_R2][order(-r2, p_int)]
ph   <- as.data.table(readRDS(file.path(DIR_PROCESSED, "phenotype_aligned.rds")))
geno <- as.data.table(readRDS(file.path(DIR_PROCESSED, "genotype_filtered.rds")))[probeset_id %in% reg$probeset_id]
pos  <- as.data.table(read_excel(PATH_POSITIONS, sheet = "Positions"))[, probeset_id := trimws(as.character(probeset_id))]
stopifnot("Allele_A/Allele_B missing: re-run 00_axiom_positions.R" = all(c("Allele_A", "Allele_B") %in% names(pos)))

out <- merge(reg[, .(probeset_id, chr, bp, r2, p_int, p_global, phase)], pos[, .(probeset_id, Strand, Allele_A, Allele_B, Flank)], by = "probeset_id")
chr_name <- paste0("chr", out$chr[1])

# 1. Which letter is the C57 allele: mm10 is C57BL/6J, so the allele matching the reference base is the C57 one
out[, ref_base := as.character(getSeq(GENOME, GRanges(chr_name, IRanges(bp, bp))))]
out[, `:=`(allele_C57 = fifelse(Allele_A == ref_base, Allele_A, fifelse(Allele_B == ref_base, Allele_B, NA_character_)),
           allele_CD1 = fifelse(Allele_A == ref_base, Allele_B, fifelse(Allele_B == ref_base, Allele_A, NA_character_)))]

# 2. Genotype counts per mitochondrial line (0/1/2 copies of the coded allele)
G <- as.matrix(geno[match(out$probeset_id, probeset_id), ph$animal, with = FALSE])
counts <- rbindlist(lapply(seq_len(nrow(out)), function(i) {
  g <- G[i, ]
  rbindlist(lapply(levels(factor(ph$strain)), function(s) {
    t <- table(factor(g[ph$strain == s], levels = 0:2))
    data.table(probeset_id = out$probeset_id[i], line = s, n_0 = t[["0"]], n_1 = t[["1"]], n_2 = t[["2"]],
               n_missing = sum(is.na(g[ph$strain == s])),
               p_hwe_1_2_1 = tryCatch(chisq.test(as.numeric(t), p = c(0.25, 0.5, 0.25))$p.value, error = function(e) NA_real_))
  }))
}))

# 3. CD-1 variants in the design window: every variant is masked, whatever its FILTER value, because an unmasked
#    mismatch under the probe may make the assay fail on CD-1 haplotypes
win <- range(out$bp) + c(-DESIGN_FLANK, DESIGN_FLANK)
vcf <- rbindlist(lapply(VCF_FILES, function(f) {
  x <- fread(f, skip = "#CHROM", sep = "\t", header = TRUE)
  setnames(x, 1:7, c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"))
  x[sub("^chr", "", CHROM) == as.character(out$chr[1]) & POS >= win[1] & POS <= win[2], .(POS, REF, ALT, FILTER)]
}), fill = TRUE)

design <- rbindlist(lapply(seq_len(nrow(out)), function(i) {
  s <- out$bp[i] - DESIGN_FLANK; e <- out$bp[i] + DESIGN_FLANK
  sq <- DNAString(as.character(getSeq(GENOME, GRanges(chr_name, IRanges(s, e)))))
  m  <- vcf[POS >= s & POS <= e & POS != out$bp[i], POS]
  if (length(m)) sq[m - s + 1] <- "N"
  sq <- as.character(sq)
  data.table(probeset_id = out$probeset_id[i], chr = out$chr[i], bp = out$bp[i], n_cd1_variants_masked = length(m),
             design_sequence = paste0(substr(sq, 1, DESIGN_FLANK), "[", out$allele_C57[i], "/", out$allele_CD1[i], "]", substr(sq, DESIGN_FLANK + 2, nchar(sq))))
}))

notes <- data.table(
  Item = c("Allele letters", "C57 allele", "Coded allele direction", "Flank in the array annotation", "Design window", "Masking", "Core block r2"),
  Value = c("Allele_A / Allele_B from the Axiom na32 annotation database",
            "The allele equal to the mm10 reference base (mm10 is C57BL/6J)",
            "Whether the 0/1/2 coding counts the C57 or the CD-1 allele is NOT established by these data: genotype pure C57 and CD-1 controls to anchor it",
            "Only 75 bp (35 bp each side): too short for assay design, so the window below is taken from mm10",
            sprintf("%d bp each side of the SNP", DESIGN_FLANK),
            "All CD-1 variants (GSE209815) inside the window replaced by N, regardless of their FILTER value",
            MIN_R2))

write.xlsx(list(Lead_Locus_Alleles = out, Genotype_Counts = counts, TaqMan_Design = design, Masked_Variants = vcf, Notes = notes),
           file.path(DIR_RESULTS, "Lead_SNP_Alleles_TaqMan.xlsx"), overwrite = TRUE)
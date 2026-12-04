# 00_axiom_positions.R - SNP positions, alleles and flanking sequence from the Axiom MouseHD annotation database

if (!require("pacman")) install.packages("pacman")
pacman::p_load(RSQLite, DBI, data.table, openxlsx, here)

DIR_EXTERNAL  <- here("data_external")
DIR_PROCESSED <- here("data_processed")
dir.create(DIR_PROCESSED, showWarnings = FALSE, recursive = TRUE)

path_db <- list.files(DIR_EXTERNAL, "annot\\.db\\.sqlite$", full.names = TRUE, recursive = TRUE)[1]
stopifnot("Axiom annotation database not found under data_external" = !is.na(path_db))

con <- dbConnect(SQLite(), path_db)
pos <- as.data.table(dbGetQuery(con, "
  SELECT a.ProbeSet_ID AS probeset_id, c.name AS chr_name, a.Chr_id AS chr_key, a.Start,
         a.Strand, a.Allele_A, a.Allele_B, a.Flank, a.ChrX_PAR, a.Affy_SNP_ID, a.Associated_Gene, a.Genetic_Map
  FROM Annotations a LEFT JOIN Chromosome c ON c.key = a.Chr_id
  WHERE a.Chr_id IS NOT NULL AND a.Start IS NOT NULL"))
dbDisconnect(con)

pos[, `:=`(probeset_id = trimws(probeset_id), Chr_id = fcoalesce(chr_name, paste0("chr", chr_key)), Start = as.numeric(Start))]
pos <- pos[!is.na(Start), .(probeset_id, Chr_id, Start, Strand, Allele_A, Allele_B, Flank, ChrX_PAR, Affy_SNP_ID, Associated_Gene, Genetic_Map)]

write.xlsx(list(Positions = pos,
                Summary = pos[, .N, by = Chr_id][order(factor(Chr_id, c(paste0("chr", 1:19), "chrX", "chrY", "chrMT")))],
                Source = data.table(Item = c("Database", "Probes", "Chromosome names", "Flank length", "dbSNP IDs"),
                                    Value = c(basename(path_db), nrow(pos),
                                              "From the Chromosome table (keys 24, 25 and 26 are X, Y and MT, not chr24-26)",
                                              "75 bp (35 each side): too short for TaqMan design, take the window from mm10",
                                              "Empty in this na32 annotation"))),
           file.path(DIR_PROCESSED, "posiciones_axiom_completo.xlsx"), overwrite = TRUE)

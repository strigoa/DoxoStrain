library(openxlsx)

dirs <- c("S:/LAB_BI/LAB/Sofia/DoxoStrain/DoxoStrain_Phenotyping/scripts",
          "S:/LAB_BI/LAB/Sofia/DoxoStrain/DoxoStrain_GWAS/scripts")

files <- list.files(dirs, "\\.R$", full.names = TRUE)
pkgs <- unique(unlist(lapply(files, function(f) {
 txt    <- paste(readLines(f, warn = FALSE), collapse = " ")
 inside <- unlist(regmatches(txt, gregexpr("(?<=p_load\\()[^)]*", txt, perl = TRUE)))
 single <- unlist(regmatches(txt, gregexpr("(?<=library\\(|require\\()[^)]*", txt, perl = TRUE)))
 colons <- unlist(regmatches(txt, gregexpr("[A-Za-z][A-Za-z0-9.]*(?=::)", txt, perl = TRUE)))
 c(gsub("[\"' ]", "", unlist(strsplit(c(inside, single), ","))), setdiff(colons, rownames(installed.packages(priority = "base"))))
})))

pkgs <- pkgs[nzchar(pkgs) & !grepl("[^A-Za-z0-9._]", pkgs)]
pkgs <- sort(union(pkgs, c("pacman", "BiocManager")))

versions <- data.frame(
 Package = pkgs,
 Version = sapply(pkgs, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) NA)),
 row.names = NULL)
versions <- versions[!is.na(versions$Version), ]
versions <- rbind(data.frame(Package = "R", Version = paste(R.version$major, R.version$minor, sep = ".")), versions)

base_pkgs <- rownames(installed.packages(priority = "base"))
versions$Note <- ifelse(versions$Package == "R", "",
                        ifelse(versions$Package %in% base_pkgs, "Base R package",
                               ifelse(versions$Package == "tidyverse", "Meta-package; component versions listed individually",
                                      ifelse(versions$Package %in% c("pacman", "BiocManager"), "Used only to install and load dependencies", ""))))

write.xlsx(versions, "S:/LAB_BI/LAB/Sofia/DoxoStrain/DoxoStrain_Phenotyping/results/Package_Versions.xlsx", overwrite = TRUE)
print(versions)
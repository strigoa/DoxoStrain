# select_animals_for_genotyping.R - Selection of the extreme survivors within each experimental batch and F2 line,
# which defines the animals sent for SNP-array genotyping

if (!require("pacman")) install.packages("pacman")
pacman::p_load(readxl, dplyr, openxlsx, here)

DIR_ROOT    <- dirname(here())
DIR_RESULTS <- here("results")
N_EXTREME   <- 5
LINES       <- c(GJI = "F2mC57", GJL = "F2mCD1")
PEDIGREE    <- c("father", "mother_1", "mother_2", "paternal_grandfather", "paternal_grandmother",
                 "maternal_grandfather_1", "maternal_grandmother_1", "maternal_grandfather_2", "maternal_grandmother_2")
dir.create(DIR_RESULTS, showWarnings = FALSE, recursive = TRUE)

find_root_file <- function(pattern) {
  hits <- list.files(DIR_ROOT, pattern, full.names = TRUE, ignore.case = TRUE)
  stopifnot("Phenotype database not found in the project root" = length(hits) > 0)
  hits[1]
}

d <- read_excel(find_root_file("^Dox.*Data_tidy\\.xlsx$"), guess_max = 5000) %>%
  mutate(line = dplyr::recode(strain, !!!LINES)) %>%
  filter(group == "DOX", line %in% LINES, !is.na(survival_after_first_dox_dose))

# The N_EXTREME longest and shortest survivors of each batch, so that selection is balanced across batches
select_extremes <- function(x) x %>%
  group_by(set) %>%
  mutate(rank_high = rank(-survival_after_first_dox_dose, ties.method = "first"),
         rank_low  = rank(survival_after_first_dox_dose,  ties.method = "first")) %>%
  filter(rank_high <= N_EXTREME | rank_low <= N_EXTREME) %>%
  arrange(set, desc(survival_after_first_dox_dose)) %>%
  ungroup() %>%
  select(set, animal, line, survival_after_first_dox_dose, rank_high, rank_low, any_of(PEDIGREE))

selected <- lapply(setNames(LINES, LINES), function(l) select_extremes(filter(d, line == l)))

write.xlsx(c(selected, list(Per_Batch = bind_rows(selected) %>% count(line, set, name = "n_selected"))),
           file.path(DIR_RESULTS, "selected_animals_for_genotyping.xlsx"), overwrite = TRUE)

# outlier_check.R - Interactive check of an extreme value: Rosner test, z scores within group and full profile of the animal

if (!require("pacman")) install.packages("pacman")
pacman::p_load(readxl, tidyverse, EnvStats, here)
options(width = 200)

target  <- "ivrt_9w"
strains <- c("F2mC57", "F2mCD1")
n_show  <- 5
min_n   <- 5

show <- function(x, n = Inf) print(as.data.frame(head(x, n)))

d <- read_excel(here("data_processed", "doxostrain_processed_data.xlsx"), guess_max = 5000) %>%
 filter(strain %in% strains) %>%
 mutate(cell = paste(group, strain))

x <- filter(d, !is.na(.data[[target]]))

cat("\n== Rosner test for up to 3 outliers in", target, "==\n")
show(rosnerTest(x[[target]], k = 3)$all.stats)

z <- x %>%
 group_by(cell) %>%
 mutate(z = (.data[[target]] - mean(.data[[target]])) / sd(.data[[target]])) %>%
 ungroup() %>%
 arrange(desc(abs(z)))

cat("\n== Most extreme", target, "values, with survival context ==\n")
show(z %>% select(animal, set, cell, value = all_of(target), z,
                  any_of(c("survival_after_first_dox_dose", "survival_dox", "survival_control",
                           "weight_9w", "heart_weight_9w", "group_snp_array"))), n_show)

cat("\n== Non-numeric fields of the", n_show, "most extreme animals ==\n")
show(d %>% filter(animal %in% head(z$animal, n_show)) %>% select(animal, where(is.character)))

id  <- z$animal[1]
g   <- z$cell[1]
ref <- filter(d, cell == g)

profile <- map_dfr(select(d, where(is.numeric)) %>% names(), \(v)
                   tibble(variable = v, value = d[[v]][d$animal == id],
                          group_mean = mean(ref[[v]], na.rm = TRUE), group_sd = sd(ref[[v]], na.rm = TRUE),
                          n = sum(!is.na(ref[[v]])))) %>%
 mutate(z = (value - group_mean) / group_sd) %>%
 filter(is.finite(z), n >= min_n) %>%
 arrange(desc(abs(z)))

cat("\n== Profile of", id, "within", g, "- top 40 by |z| ==\n")
show(profile, 40)

cat("\n== Variables with |z| > 2 for", id, "==\n")
show(filter(profile, abs(z) > 2))
# doxostrain_phenotypes.R - Phenotype curation, group comparisons and figures for every recorded parameter
# Modes: "full" (parental strains and F2 lines), "F2joined", "snparray" (long vs short survivors) and "carrier"

if (!require("pacman")) install.packages("pacman")
pacman::p_load(readxl, tidyverse, cowplot, car, emmeans, ARTool, ggpubr, ggdist, EnvStats, sdamr, openxlsx, officer, here)

mode <- "full"  # "full", "F2joined", "snparray" or "carrier"

DIR_ROOT      <- dirname(here())
DIR_GWAS      <- file.path(DIR_ROOT, "DoxoStrain_GWAS")
DIR_PROCESSED <- here("data_processed")
DIR_RESULTS   <- here("results")
PATH_TEMPLATE <- here("scripts", "plantilla_16_9.pptx")
for (dd in c(DIR_PROCESSED, DIR_RESULTS)) dir.create(dd, showWarnings = FALSE, recursive = TRUE)

find_root_file <- function(pattern) {
 hits <- list.files(DIR_ROOT, pattern, full.names = TRUE, ignore.case = TRUE)
 stopifnot("Phenotype database not found in the project root" = length(hits) > 0)
 hits[1]
}
PATH_DATA <- find_root_file("^Dox.*Data_tidy\\.xlsx$")

# Config ----
config <- list(
 fig_path = here(c(full = "figures", F2joined = "figures/F2joined", snparray = "figures/snparray", carrier = "figures/carrier")[[mode]]),
 carrier_file = file.path(DIR_GWAS, "results", "top_locus_carrier.xlsx"), excluded_animals = "GJI21", include_w15 = FALSE, max_set = 10,
 covariate = list(pattern = "^delta_(weight_dose|body_weight)_", var = "weight_dose_1"),
 dpi = 300, fig_height = 3, fig_width = 5,
 palettes = list(
  pure = list(
   w0  = c("CTRL C57" = "#D6CFB4", "DOX C57" = "#57564F", "CTRL CD1" = "#F16D34", "DOX CD1" = "#AF1740"),
   w1  = c("CTRL C57" = "#FFF8E6", "DOX C57" = "#7A7A73", "CTRL CD1" = "#FF986A", "DOX CD1" = "#CC2B52"),
   w9  = c("CTRL C57" = "#F9F8F6", "DOX C57" = "#C5C7BC", "CTRL CD1" = "#F7B980", "DOX CD1" = "#D34E4E"),
   w15 = c("CTRL C57" = "#FAF9F8", "DOX C57" = "#D9D8CE", "CTRL CD1" = "#F4AB8B", "DOX CD1" = "#D56281")),
  F2 = list(
   w0  = c("CTRL F2mC57" = "#F7C04A", "DOX F2mC57" = "#1F6F5F", "CTRL F2mCD1" = "#4D55CC", "DOX F2mCD1" = "#2C5EAD"),
   w1  = c("CTRL F2mC57" = "#FFD966", "DOX F2mC57" = "#2FA084", "CTRL F2mCD1" = "#8E8FFA", "DOX F2mCD1" = "#1591DC"),
   w9  = c("CTRL F2mC57" = "#FFEA6C", "DOX F2mC57" = "#6FCF97", "CTRL F2mCD1" = "#C9BEFF", "DOX F2mCD1" = "#4BB8FA"),
   w15 = c("CTRL F2mC57" = "#FFF3A8", "DOX F2mC57" = "#A3E4D7", "CTRL F2mCD1" = "#E2DAFF", "DOX F2mCD1" = "#9BE3FF")),
  F2joined = list(
   w0  = c("CTRL F2" = "#F7C04A", "DOX F2" = "#1F6F5F"),
   w1  = c("CTRL F2" = "#FFD966", "DOX F2" = "#2FA084"),
   w9  = c("CTRL F2" = "#FFEA6C", "DOX F2" = "#6FCF97"),
   w15 = c("CTRL F2" = "#FFF3A8", "DOX F2" = "#A3E4D7")),
  snparray = c("long F2mC57" = "#1F7D53", "short F2mC57" = "#90C67C", "long F2mCD1" = "#3A59D1", "short F2mCD1" = "#7AC6D2"),
  carrier = c("Non-carrier F2mC57" = "#90C67C", "Carrier F2mC57" = "#1F7D53", "Non-carrier F2mCD1" = "#7AC6D2", "Carrier F2mCD1" = "#3A59D1")))

tp_prefix <- c(w0 = "Basal", dosing = "During DOX cycle", w1 = "1 week post DOX", w9 = "9 weeks post DOX", w15 = "15 weeks post DOX", oro = "")

# Variables to analyze ----
variables <- tribble(
 ~cat,                         ~v,                                         ~l,                                            ~tp,      ~hline,
 "weights",                    "weight_dose_1",                            "Body weight (g)",                             "w0",     NA,
 "weights",                    "delta_weight_dose_2",                      "Delta weight, dose 2 vs. dose 1 (g)", "dosing", 0,
 "weights",                    "delta_weight_dose_3",                      "Delta weight, dose 3 vs. dose 1 (g)", "dosing", 0,
 "weights",                    "delta_weight_dose_4",                      "Delta weight, dose 4 vs. dose 1 (g)", "dosing", 0,
 "weights",                    "delta_weight_dose_5",                      "Delta weight, dose 5 vs. dose 1 (g)", "dosing", 0,
 "weights",                    "weight_1w",                                "Body weight (g)",                             "w1",     NA,
 "weights",                    "weight_9w",                                "Body weight (g)",                             "w9",     NA,
 "weights",                    "weight_15w",                               "Body weight (g)",                             "w15",    NA,
 "weights",                    "delta_body_weight_1",                      "Delta body weight vs. basal (g)",             "w1",     0,
 "weights",                    "delta_body_weight_9",                      "Delta body weight vs. basal (g)",             "w9",     0,
 "weights",                    "delta_body_weight_15",                     "Delta body weight vs. basal (g)",             "w15",    0,
 "weights",                    "heart_weight_1w",                          "Heart weight (mg)",                           "w1",     NA,
 "weights",                    "heart_weight_9w",                          "Heart weight (mg)",                           "w9",     NA,
 "weights",                    "heart_weight_15w",                         "Heart weight (mg)",                           "w15",    NA,
 "weights",                    "skm_weight_1w",                            "SKM weight (mg)",                             "w1",     NA,
 "weights",                    "skm_weight_9w",                            "SKM weight (mg)",                             "w9",     NA,
 "weights",                    "skm_weight_15w",                           "SKM weight (mg)",                             "w15",    NA,
 "weights",                    "liver_weight_1w",                          "Liver weight (mg)",                           "w1",     NA,
 "weights",                    "hwtl_1w",                                  "Heart weight / Tibia length (mg/mm)",         "w1",     NA,
 "weights",                    "hwtl_9w",                                  "Heart weight / Tibia length (mg/mm)",         "w9",     NA,
 "weights",                    "hwtl_15w",                                 "Heart weight / Tibia length (mg/mm)",         "w15",    NA,
 "weights",                    "hwbw_1w",                                  "Heart weight / Body weight (mg/g)",           "w1",     NA,
 "weights",                    "hwbw_9w",                                  "Heart weight / Body weight (mg/g)",           "w9",     NA,
 "weights",                    "hwbw_15w",                                 "Heart weight / Body weight (mg/g)",           "w15",    NA,
 "weights",                    "skmtl_1w",                                 "SKM weight / Tibia length (mg/mm)",           "w1",     NA,
 "weights",                    "skmtl_9w",                                 "SKM weight / Tibia length (mg/mm)",           "w9",     NA,
 "weights",                    "skmtl_15w",                                "SKM weight / Tibia length (mg/mm)",           "w15",    NA,
 "weights",                    "skmbw_1w",                                 "SKM weight / Body weight (mg/g)",             "w1",     NA,
 "weights",                    "skmbw_9w",                                 "SKM weight / Body weight (mg/g)",             "w9",     NA,
 "weights",                    "skmbw_15w",                                "SKM weight / Body weight (mg/g)",             "w15",    NA,
 "weights",                    "livertl_1w",                               "Liver weight / Tibia length (mg/mm)",         "w1",     NA,
 "weights",                    "liverbw_1w",                               "Liver weight / Body weight (mg/g)",           "w1",     NA,
 "bq_cardiac_function",        "ck_1w",                                    "Creatine kinase (U/L)",                       "w1",     NA,
 "bq_cardiac_function",        "ck_mb_1w",                                 "Creatine kinase MB (U/L)",                    "w1",     NA,
 "bq_cardiac_function",        "ldh_1w",                                   "Lactate dehydrogenase (U/L)",                 "w1",     NA,
 "bq_hepatic_biliar_function", "alt_gpt_1w",                               "ALT/GPT (U/L)",                               "w1",     NA,
 "bq_hepatic_biliar_function", "ast_got_1w",                               "AST/GOT (U/L)",                               "w1",     NA,
 "bq_hepatic_biliar_function", "alp_1w",                                   "Alkaline phosphatase (U/L)",                  "w1",     NA,
 "bq_hepatic_biliar_function", "bilirrubin_1w",                            "Total bilirubin (mg/dL)",                     "w1",     NA,
 "bq_hepatic_biliar_function", "albumin_1w",                               "Albumin (g/dL)",                              "w1",     NA,
 "bq_hepatic_biliar_function", "globulins_1w",                             "Globulins (g/dL)",                            "w1",     NA,
 "bq_hepatic_biliar_function", "serum_total_protein_1w",                   "Total protein (g/dL)",                        "w1",     NA,
 "bq_hepatic_biliar_function", "serum_total_protein_9w",                   "Total protein (g/dL)",                        "w9",     NA,
 "bq_hepatic_biliar_function", "albumin_totalprotein_1w",                  "Albumin / Total serum proteins",              "w1",     NA,
 "bq_hepatic_biliar_function", "albumin_globulins_1w",                     "Albumin / Globulins",                         "w1",     NA,
 "bq_cholesterol",             "free_cholesterol_1w",                      "Free cholesterol (mg/dL)",                    "w1",     NA,
 "bq_cholesterol",             "total_cholesterol_1w",                     "Total cholesterol (mg/dL)",                   "w1",     NA,
 "bq_renal_function",          "creatinin_1w",                             "Creatinine (mg/dL)",                          "w1",     NA,
 "bq_renal_function",          "ureic_nitrogen_1w",                        "Urea nitrogen (mg/dL)",                       "w1",     NA,
 "bq_renal_function",          "bun_creatinin_1w",                         "BUN / Creatinine",                            "w1",     NA,
 "bq_renal_function",          "sodium_1w",                                "Sodium (mmol/L)",                             "w1",     NA,
 "bq_renal_function",          "calcium_1w",                               "Calcium (mg/dL)",                             "w1",     NA,
 "bq_renal_function",          "phosphorus_1w",                            "Phosphorus (mg/dL)",                          "w1",     NA,
 "bq_renal_function",          "potassium_1w",                             "Potassium (mmol/L)",                          "w1",     NA,
 "bq_pancreatic_function",     "lipase_1w",                                "Lipase (U/L)",                                "w1",     NA,
 "bq_pancreatic_function",     "lipase_9w",                                "Lipase (U/L)",                                "w9",     NA,
 "bq_energetics",              "glucose_1w",                               "Glucose (mg/dL)",                             "w1",     NA,
 "bq_energetics",              "glucose_9w",                               "Glucose (mg/dL)",                             "w9",     NA,
 "bq_energetics",              "nefa_1w",                                  "Non-esterified fatty acids (mmol/L)",         "w1",     NA,
 "bq_energetics",              "nefa_9w",                                  "Non-esterified fatty acids (mmol/L)",         "w9",     NA,
 "metabolic_cages",            "food_intake_1w",                           "Food intake (g food/day/g)",                  "w1",     NA,
 "metabolic_cages",            "food_intake_9w",                           "Food intake (g food/day/g)",                  "w9",     NA,
 "metabolic_cages",            "drink_intake_1w",                          "Drink intake (mL drink/day/g)",               "w1",     NA,
 "metabolic_cages",            "drink_intake_9w",                          "Drink intake (mL drink/day/g)",               "w9",     NA,
 "metabolic_cages",            "activity_1w",                              "Activity",                                    "w1",     NA,
 "metabolic_cages",            "activity_9w",                              "Activity",                                    "w9",     NA,
 "metabolic_cages",            "rearing_1w",                               "Rearing",                                     "w1",     NA,
 "metabolic_cages",            "rearing_9w",                               "Rearing",                                     "w9",     NA,
 "echocardiography",           "m_mode_lvef_0",                            "LVEF (%)",                                    "w0",     NA,
 "echocardiography",           "m_mode_lvef_9",                            "LVEF (%)",                                    "w9",     NA,
 "echocardiography",           "m_mode_lvef_15",                           "LVEF (%)",                                    "w15",    NA,
 "echocardiography",           "m_mode_lv_mass_corrected_0",               "LV mass corrected (mg)",                      "w0",     NA,
 "echocardiography",           "m_mode_lv_mass_corrected_9",               "LV mass corrected (mg)",                      "w9",     NA,
 "echocardiography",           "m_mode_lv_mass_corrected_15",              "LV mass corrected (mg)",                      "w15",    NA,
 "echocardiography",           "m_mode_lv_vol_d_0",                        "Diastolic LV volume (µL)",                    "w0",     NA,
 "echocardiography",           "m_mode_lv_vol_d_9",                        "Diastolic LV volume (µL)",                    "w9",     NA,
 "echocardiography",           "m_mode_lv_vol_d_15",                       "Diastolic LV volume (µL)",                    "w15",    NA,
 "echocardiography",           "m_mode_lv_vol_s_0",                        "Systolic LV volume (µL)",                     "w0",     NA,
 "echocardiography",           "m_mode_lv_vol_s_9",                        "Systolic LV volume (µL)",                     "w9",     NA,
 "echocardiography",           "m_mode_lv_vol_s_15",                       "Systolic LV volume (µL)",                     "w15",    NA,
 "echocardiography",           "m_mode_lvpw_d_0",                          "Diastolic LV posterior wall thickness (mm)",  "w0",     NA,
 "echocardiography",           "m_mode_lvpw_d_9",                          "Diastolic LV posterior wall thickness (mm)",  "w9",     NA,
 "echocardiography",           "m_mode_lvpw_d_15",                         "Diastolic LV posterior wall thickness (mm)",  "w15",    NA,
 "echocardiography",           "m_mode_fs_0",                              "Fractional shortening (%)",                   "w0",     NA,
 "echocardiography",           "m_mode_fs_9",                              "Fractional shortening (%)",                   "w9",     NA,
 "echocardiography",           "m_mode_fs_15",                             "Fractional shortening (%)",                   "w15",    NA,
 "echocardiography",           "lvmassindexedtibia_9",                     "LV mass / Tibia length (mg/mm)",              "w9",     NA,
 "echocardiography",           "lvmassindexedtibia_15",                    "LV mass / Tibia length (mg/mm)",              "w15",    NA,
 "echocardiography",           "m_mode_stroke_volume_0",                   "Stroke volume (µL)",                          "w0",     NA,
 "echocardiography",           "m_mode_stroke_volume_9",                   "Stroke volume (µL)",                          "w9",     NA,
 "echocardiography",           "m_mode_stroke_volume_15",                  "Stroke volume (µL)",                          "w15",    NA,
 "echocardiography",           "delta_lvef_9",                             "Delta LVEF vs. basal (%)",                    "w9",     0,
 "echocardiography",           "delta_lvef_15",                            "Delta LVEF vs. basal (%)",                    "w15",    0,
 "echocardiography",           "delta_lv_mass_corrected_9",                "Delta LV mass corrected vs. basal (mg)",      "w9",     0,
 "echocardiography",           "delta_lv_mass_corrected_15",               "Delta LV mass corrected vs. basal (mg)",      "w15",    0,
 "echocardiography",           "delta_lv_vol_d_9",                         "Delta diastolic LV volume vs. basal (µL)",    "w9",     0,
 "echocardiography",           "delta_lv_vol_d_15",                        "Delta diastolic LV volume vs. basal (µL)",    "w15",    0,
 "echocardiography",           "delta_lv_vol_s_9",                         "Delta systolic LV volume vs. basal (µL)",     "w9",     0,
 "echocardiography",           "delta_lv_vol_s_15",                        "Delta systolic LV volume vs. basal (µL)",     "w15",    0,
 "echocardiography",           "delta_lvpw_d_9",                           "Delta diastolic LVPW thickness vs. basal (mm)", "w9",   0,
 "echocardiography",           "delta_lvpw_d_15",                          "Delta diastolic LVPW thickness vs. basal (mm)", "w15",  0,
 "echocardiography",           "delta_fs_9",                               "Delta fractional shortening vs. basal (%)",   "w9",     0,
 "echocardiography",           "delta_fs_15",                              "Delta fractional shortening vs. basal (%)",   "w15",    0,
 "echocardiography",           "delta_stroke_volume_9",                    "Delta stroke volume vs. basal (µL)",          "w9",     0,
 "echocardiography",           "delta_stroke_volume_15",                   "Delta stroke volume vs. basal (µL)",          "w15",    0,
 "echocardiography",           "mv_a_0w",                                  "A wave (mm/s)",                               "w0",     NA,
 "echocardiography",           "mv_a_9w",                                  "A wave (mm/s)",                               "w9",     NA,
 "echocardiography",           "mv_a_15w",                                 "A wave (mm/s)",                               "w15",    NA,
 "echocardiography",           "mv_e_0w",                                  "E wave (mm/s)",                               "w0",     NA,
 "echocardiography",           "mv_e_9w",                                  "E wave (mm/s)",                               "w9",     NA,
 "echocardiography",           "mv_e_15w",                                 "E wave (mm/s)",                               "w15",    NA,
 "echocardiography",           "ivrt_0w",                                  "IVRT (ms)",                                   "w0",     NA,
 "echocardiography",           "ivrt_9w",                                  "IVRT (ms)",                                   "w9",     NA,
 "echocardiography",           "ivrt_15w",                                 "IVRT (ms)",                                   "w15",    NA,
 "echocardiography",           "e_a_ratio_0",                              "E/A",                                         "w0",     NA,
 "echocardiography",           "e_a_ratio_9",                              "E/A",                                         "w9",     NA,
 "echocardiography",           "e_a_ratio_15",                             "E/A",                                         "w15",    NA,
 "echocardiography",           "delta_e_a_ratio_9",                        "Delta E/A vs. basal",                         "w9",     0,
 "echocardiography",           "delta_e_a_ratio_15",                       "Delta E/A vs. basal",                         "w15",    0,
 "echocardiography",           "delta_mv_e_9w",                            "Delta E wave vs. basal (mm/s)",               "w9",     0,
 "echocardiography",           "delta_mv_e_15w",                           "Delta E wave vs. basal (mm/s)",               "w15",    0,
 "echocardiography",           "delta_mv_a_9w",                            "Delta A wave vs. basal (mm/s)",               "w9",     0,
 "echocardiography",           "delta_mv_a_15w",                           "Delta A wave vs. basal (mm/s)",               "w15",    0,
 "echocardiography",           "delta_ivrt_9w",                            "Delta IVRT vs. basal (ms)",                   "w9",     0,
 "echocardiography",           "delta_ivrt_15w",                           "Delta IVRT vs. basal (ms)",                   "w15",    0,
 "echocardiography",           "m_mode_lvid_d_0",                          "Diastolic LV internal diameter (mm)",         "w0",     NA,
 "echocardiography",           "m_mode_lvid_d_9",                          "Diastolic LV internal diameter (mm)",         "w9",     NA,
 "echocardiography",           "m_mode_lvid_d_15",                         "Diastolic LV internal diameter (mm)",         "w15",    NA,
 "echocardiography",           "delta_lvid_d_9",                           "Delta diastolic LV internal diameter vs. basal (mm)",  "w9",  0,
 "echocardiography",           "delta_lvid_d_15",                          "Delta diastolic LV internal diameter vs. basal (mm)",  "w15", 0,
 "echocardiography",           "rwt_0",                                    "Relative wall thickness (RWT)",               "w0",     NA,
 "echocardiography",           "rwt_9",                                    "Relative wall thickness (RWT)",               "w9",     NA,
 "echocardiography",           "rwt_15",                                   "Relative wall thickness (RWT)",               "w15",    NA,
 "echocardiography",           "delta_rwt_9",                              "Delta RWT vs. basal",                         "w9",     0,
 "echocardiography",           "delta_rwt_15",                             "Delta RWT vs. basal",                         "w15",    0,
 "echocardiography",           "mass_volume_ratio_0",                      "LV mass / diastolic LV volume (mg/\u00b5L)",      "w0",     NA,
 "echocardiography",           "mass_volume_ratio_9",                      "LV mass / diastolic LV volume (mg/\u00b5L)",      "w9",     NA,
 "echocardiography",           "mass_volume_ratio_15",                     "LV mass / diastolic LV volume (mg/\u00b5L)",      "w15",    NA,
 "echocardiography",           "delta_mass_volume_ratio_9",                "Delta LV mass / volume vs. basal (mg/\u00b5L)",   "w9",     0,
 "echocardiography",           "delta_mass_volume_ratio_15",               "Delta LV mass / volume vs. basal (mg/\u00b5L)",   "w15",    0,
 "cardiac_histology",          "fibrosis_1w",                              "Fibrosis area (%)",                           "w1",     NA,
 "cardiac_histology",          "mpo_1w",                                   "MPO",                                         "w1",     NA,
 "liver_histology",            "total_liver_inflamatory_foci_1w",          "Hepatic inflammatory foci",                   "w1",     NA,
 "liver_histology",            "total_liver_inflamatory_foci_per_mm2_1w",  "Hepatic inflammatory foci/mm²",               "w1",     NA,
 "liver_histology",            "liver_inflamatory_foci_int_per_mm2_1w",    "Interstitial hepatic inflammatory foci/mm²",  "w1",     NA,
 "liver_histology",            "liver_inflamatory_foci_pv_per_vase_1w",    "Perivascular hepatic inflammatory foci/vessel", "w1",   NA,
 "tem",                        "mito_number_1w",                           "Number of mitochondria",                      "w1",     NA,
 "tem",                        "mito_number_9w",                           "Number of mitochondria",                      "w9",     NA,
 "tem",                        "mito_number_micron_1w",                    "Number of mitochondria/µm²",                  "w1",     NA,
 "tem",                        "mito_number_micron_9w",                    "Number of mitochondria/µm²",                  "w9",     NA,
 "tem",                        "mito_area_1w",                             "Mitochondrial area (µm²)",                    "w1",     NA,
 "tem",                        "mito_area_9w",                             "Mitochondrial area (µm²)",                    "w9",     NA,
 "oroboros",                   "oxphos",                                   "OXPHOS CI (pmol/(s·mg protein))",             "oro",    NA,
 "oroboros",                   "adp_ros",                                  "OXPHOS CI ROS production (no ROX-corr.)",     "oro",    NA,
 "oroboros",                   "fccp",                                     "Maximum ETC capacity (pmol/(s·mg protein))",  "oro",    NA,
 "oroboros",                   "fccp_ros",                                 "Maximum ETC capacity ROS production (no ROX-corr.)", "oro", NA,
 "oroboros",                   "rcr",                                      "Respiratory control ratio (RCR)",             "oro",    NA,
 "oroboros",                   "ce",                                       "Coupling efficiency (CE)",                    "oro",    NA,
 "oroboros",                   "total_oxphos",                             "Total OXPHOS",                                "oro",    NA,
 "oroboros",                   "maximum_etc",                              "Maximum ETC",                                 "oro",    NA,
 "oroboros",                   "OM_integrity",                             "Mitochondrial outer membrane integrity",      "oro",    0.15,
 "oroboros_fao",               "f_pathway_capacity",                       "OXPHOS F-pathway capacity",                   "oro",    NA,
 "oroboros_fao",               "fn_pathway_capacity",                      "OXPHOS FN-pathway capacity",                  "oro",    NA,
 "oroboros_fao",               "n_pathway_contribution",                   "N-pathway contribution",                      "oro",    NA,
 "oroboros_fao",               "fns_pathway_capacity",                     "OXPHOS FNS-pathway capacity",                 "oro",    NA,
 "oroboros_fao",               "s_pathway_contribution",                   "S-pathway contribution",                      "oro",    NA) %>%
 filter(config$include_w15 | tp != "w15") %>%
 mutate(hline = as.numeric(hline),
        family = case_when(v == "weight_dose_1" ~ "weight", str_starts(v, "delta_weight_dose_") ~ "delta_weight_dose",
                           TRUE ~ sub("_(15|9|1|0)w?$", "", v)),
        label = if_else(tp_prefix[tp] == "", str_wrap(l, 34), paste0(tp_prefix[tp], "\n", str_wrap(l, 34))))

slide_titles <- c(
 bq_cardiac_function = "Biochemistry - Cardiac Function", bq_hepatic_biliar_function = "Biochemistry - Hepatic and Biliary Function",
 bq_cholesterol = "Biochemistry - Cholesterol", bq_renal_function = "Biochemistry - Renal Function",
 bq_pancreatic_function = "Biochemistry - Pancreatic Function", bq_energetics = "Biochemistry - Energetics & Metabolism",
 oroboros = "High-Resolution Respirometry (Oroboros)", oroboros_fao = "High-Resolution Respirometry - FAO Pathways (Oroboros)",
 weight = "Body Weight (g)", delta_weight_dose = "Delta Body Weight During DOX Cycle vs. Dose 1", delta_body_weight = "Delta Body Weight vs. Basal",
 heart_weight = "Heart Weight (mg)", liver_weight = "Liver Weight (mg)", skm_weight = "Skeletal Muscle Weight (mg)",
 hwtl = "Heart Weight / Tibia Length (mg/mm)", hwbw = "Heart Weight / Body Weight (mg/g)",
 skmtl = "Skeletal Muscle Weight / Tibia Length (mg/mm)", skmbw = "Skeletal Muscle Weight / Body Weight (mg/g)",
 livertl = "Liver Weight / Tibia Length (mg/mm)", liverbw = "Liver Weight / Body Weight (mg/g)",
 food_intake = "Metabolic Cages - Food Intake", drink_intake = "Metabolic Cages - Drink Intake",
 activity = "Metabolic Cages - Activity", rearing = "Metabolic Cages - Rearing",
 m_mode_lvef = "Left Ventricular Ejection Fraction - LVEF (%)", m_mode_fs = "Fractional Shortening - FS (%)",
 m_mode_lv_mass_corrected = "LV Mass Corrected (mg)", m_mode_lv_vol_d = "Diastolic LV Volume (µL)", m_mode_lv_vol_s = "Systolic LV Volume (µL)",
 m_mode_lvpw_d = "Diastolic LV Posterior Wall Thickness (mm)", m_mode_stroke_volume = "Stroke Volume (µL)",
 lvmassindexedtibia = "LV Mass / Tibia Length (mg/mm)", delta_lvef = "Delta LVEF vs. Basal",
 delta_lv_mass_corrected = "Delta LV Mass Corrected vs. Basal", delta_lv_vol_d = "Delta Diastolic LV Volume vs. Basal",
 delta_lv_vol_s = "Delta Systolic LV Volume vs. Basal", delta_lvpw_d = "Delta Diastolic LV Posterior Wall Thickness vs. Basal",
 delta_fs = "Delta FS vs. Basal", delta_stroke_volume = "Delta Stroke Volume vs. Basal",
 mv_a = "A Wave (mm/s)", mv_e = "E Wave (mm/s)", e_a_ratio = "E/A", ivrt = "Isovolumetric Relaxation Time - IVRT (ms)",
 m_mode_lvid_d = "Diastolic LV Internal Diameter (mm)", delta_lvid_d = "Delta Diastolic LV Internal Diameter vs. Basal",
 rwt = "Relative Wall Thickness - RWT", delta_rwt = "Delta RWT vs. Basal",
 mass_volume_ratio = "LV Mass / Diastolic LV Volume (mg/\u00b5L)", delta_mass_volume_ratio = "Delta LV Mass / Volume vs. Basal",
 delta_e_a_ratio = "Delta E/A vs. Basal", delta_mv_e = "Delta E Wave vs. Basal", delta_mv_a = "Delta A Wave vs. Basal", delta_ivrt = "Delta IVRT vs. Basal",
 fibrosis = "Cardiac Interstitial Fibrosis (%)", mpo = "Cardiac Myeloperoxidase (MPO)",
 total_liver_inflamatory_foci = "Total Hepatic Inflammatory Foci", mito_number = "Mitochondria Count",
 mito_number_micron = "Mitochondria per µm²", mito_area = "Mitochondrial Area (µm²)")

# Data loading and derived variables ----
load_and_prepare_data <- function() {
 d <- read_excel(PATH_DATA, guess_max = 5000) %>%
  mutate(strain = dplyr::recode(strain, GJI = "F2mC57", GJL = "F2mCD1"),
         across(matches("^(heart|skm|liver)_weight_"), ~ .x * 1000),
         ureic_nitrogen_1w = coalesce(ureic_nitrogen_1w, urea_1w / 2.14))
 
 for (k in 2:5) d[[paste0("delta_weight_dose_", k)]] <- d[[paste0("weight_dose_", k)]] - d$weight_dose_1
 for (t in c(1, 9, 15)) d[[paste0("delta_body_weight_", t)]] <- d[[paste0("weight_", t, "w")]] - d$weight_dose_1
 organs <- c(hw = "heart_weight", skm = "skm_weight", liver = "liver_weight")
 for (t in c("1w", "9w", "15w")) for (pre in names(organs)) {
  org <- paste0(organs[[pre]], "_", t)
  if (!org %in% names(d)) next
  d[[paste0(pre, "tl_", t)]] <- d[[org]] / d[[paste0("tibia_length_", t)]]
  d[[paste0(pre, "bw_", t)]] <- d[[org]] / d[[paste0("weight_", t)]]
 }
 for (p in c("lvef", "lv_mass_corrected", "lv_vol_d", "lv_vol_s", "lvpw_d", "fs", "lvid_d")) for (t in c(0, 9, 15)) {
  cols <- intersect(paste0(t, c("_pslax_", "_sax_"), "m_mode_", p), names(d))
  if (length(cols)) d[[paste0("m_mode_", p, "_", t)]] <- rowMeans(d[cols], na.rm = TRUE)
 }
 for (t in c(0, 9, 15)) {
  d[[paste0("m_mode_stroke_volume_", t)]] <- d[[paste0("m_mode_lv_vol_d_", t)]] - d[[paste0("m_mode_lv_vol_s_", t)]]
  d[[paste0("e_a_ratio_", t)]] <- d[[paste0("mv_e_", t, "w")]] / d[[paste0("mv_a_", t, "w")]]
  d[[paste0("mass_volume_ratio_", t)]] <- d[[paste0("m_mode_lv_mass_corrected_", t)]] / d[[paste0("m_mode_lv_vol_d_", t)]]
  if (paste0("m_mode_lvid_d_", t) %in% names(d))
   d[[paste0("rwt_", t)]] <- 2 * d[[paste0("m_mode_lvpw_d_", t)]] / d[[paste0("m_mode_lvid_d_", t)]]
 }
 for (t in c(9, 15)) {
  d[[paste0("lvmassindexedtibia_", t)]] <- d[[paste0("m_mode_lv_mass_corrected_", t)]] / d[[paste0("tibia_length_", t, "w")]]
  for (p in c("lvef", "lv_mass_corrected", "lv_vol_d", "lv_vol_s", "lvpw_d", "fs", "stroke_volume", "lvid_d"))
   if (paste0("m_mode_", p, "_", t) %in% names(d)) d[[paste0("delta_", p, "_", t)]] <- d[[paste0("m_mode_", p, "_", t)]] - d[[paste0("m_mode_", p, "_0")]]
  for (p in c("mass_volume_ratio", "rwt"))
   if (paste0(p, "_", t) %in% names(d)) d[[paste0("delta_", p, "_", t)]] <- d[[paste0(p, "_", t)]] - d[[paste0(p, "_0")]]
  d[[paste0("delta_e_a_ratio_", t)]] <- d[[paste0("e_a_ratio_", t)]] - d$e_a_ratio_0
  for (p in c("mv_e", "mv_a", "ivrt")) d[[paste0("delta_", p, "_", t, "w")]] <- d[[paste0(p, "_", t, "w")]] - d[[paste0(p, "_0w")]]
 }
 
 d %>%
  mutate(total_liver_inflamatory_foci_1w         = liver_inflamatory_foci_pv_1w + liver_inflamatory_foci_int_1w,
         total_liver_inflamatory_foci_per_mm2_1w = total_liver_inflamatory_foci_1w / liver_area_1w,
         liver_inflamatory_foci_int_per_mm2_1w   = liver_inflamatory_foci_int_1w / liver_area_1w,
         liver_inflamatory_foci_pv_per_vase_1w   = liver_inflamatory_foci_pv_1w / liver_vascular_1w,
         bun_creatinin_1w        = ureic_nitrogen_1w / creatinin_1w,
         globulins_1w            = serum_total_protein_1w - albumin_1w,
         albumin_totalprotein_1w = albumin_1w / serum_total_protein_1w,
         albumin_globulins_1w    = albumin_1w / globulins_1w,
         rcr = adp / pm, ce = 1 - (1 / rcr), oxphos = adp - pm,
         f_pathway_capacity = c_fao - M1_fao, fn_pathway_capacity = G_fao, n_pathway_contribution = fn_pathway_capacity - c_fao,
         fns_pathway_capacity = S_fao, s_pathway_contribution = fns_pathway_capacity - G_fao,
         total_oxphos = Gp_fao, maximum_etc = U_fao, OM_integrity = (c_fao - Oct_fao) / c_fao,
         across(where(is.numeric), ~ if_else(is.finite(.x), .x, NA_real_)))
}

my_data <- load_and_prepare_data()
write.xlsx(my_data, file.path(DIR_PROCESSED, "doxostrain_processed_data.xlsx"), overwrite = TRUE)
write.xlsx(select(variables, v, l, cat, tp, family), file.path(DIR_PROCESSED, "variables_catalog.xlsx"), overwrite = TRUE)
# A copy of the phenotype table is written into the GWAS project, which consumes it
dir.create(file.path(DIR_GWAS, "data_processed"), showWarnings = FALSE, recursive = TRUE)
write.xlsx(my_data, file.path(DIR_GWAS, "data_processed", "doxostrain_processed_data.xlsx"), overwrite = TRUE)

data_snp <- my_data %>% filter(snp_array %in% 1, !animal %in% config$excluded_animals)

data_carrier <- if (mode == "carrier")
 data_snp %>%
 left_join(read_excel(config$carrier_file, sheet = "Carrier") %>% select(animal, carrier), by = "animal") %>%
 filter(!is.na(carrier))

# Datasets per mode ----
prep <- function(df, f1, f2, f1_lv, f2_lv) df %>%
 filter(.data[[f1]] %in% f1_lv, .data[[f2]] %in% f2_lv) %>%
 mutate(fa = factor(.data[[f1]], f1_lv), fb = factor(.data[[f2]], f2_lv),
        cell = factor(paste(fb, fa), levels = as.vector(sapply(f1_lv, \(a) paste(f2_lv, a)))))

planned_pairs <- function(f1_lv, f2_lv) {
 p <- c(lapply(f1_lv, \(a) paste(f2_lv, a)), if (length(f1_lv) > 1) lapply(f2_lv, \(b) paste(b, f1_lv)))
 tibble(group1 = map_chr(p, 1), group2 = map_chr(p, 2))
}

make_ds <- function(df, f1, f2, f1_lv, f2_lv, pal, suffix, f_labels = c("strain", "group"), merge_check = FALSE)
 list(df = prep(df, f1, f2, f1_lv, f2_lv), pairs = planned_pairs(f1_lv, f2_lv), pal = pal, suffix = suffix,
      f_labels = f_labels, merge_check = merge_check)

# Figures and statistics use the study cohort (F2 batches 1 to max_set); the exported tables keep every animal.
in_cohort <- function(d) { s <- suppressWarnings(as.numeric(as.character(d$set)))
filter(d, !strain %in% c("F2mC57", "F2mCD1") | (!is.na(s) & s <= config$max_set)) }

pure_ds <- make_ds(in_cohort(my_data), "strain", "group", c("C57", "CD1"), c("CTRL", "DOX"), config$palettes$pure, "C57_CD1")
datasets <- switch(mode,
                   full     = list(pure = pure_ds,
                                   F2 = make_ds(in_cohort(my_data), "strain", "group", c("F2mC57", "F2mCD1"), c("CTRL", "DOX"), config$palettes$F2, "F2mC57_F2mCD1")),
                   F2joined = list(pure = pure_ds,
                                   F2 = make_ds(filter(in_cohort(my_data), strain %in% c("F2mC57", "F2mCD1")) %>% mutate(line = "F2"), "line", "group", "F2",
                                                c("CTRL", "DOX"), config$palettes$F2joined, "F2joined", merge_check = TRUE)),
                   snparray = list(F2 = make_ds(data_snp, "strain", "group_snp_array", c("F2mC57", "F2mCD1"), c("long", "short"),
                                                config$palettes$snparray, "F2mC57_F2mCD1_survival", f_labels = c("strain", "survival"))),
                   carrier  = list(F2 = make_ds(data_carrier, "strain", "carrier", c("F2mC57", "F2mCD1"), c("Non-carrier", "Carrier"),
                                                config$palettes$carrier, "F2mC57_F2mCD1_carrier", f_labels = c("strain", "carrier"))))

age_groups <- list(basal   = list(keep = \(d) filter(d, weeks_oroboros < 14),  label = "Basal (<14w)"),
                   postdox = list(keep = \(d) filter(d, weeks_oroboros >= 14), label = "Post-DOX (\u226514w)"))

# Statistics ----
skew <- function(x) { x <- x[is.finite(x)]; if (length(x) < 3 || sd(x) == 0) NA_real_ else mean((x - mean(x))^3) / sd(x)^3 }
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3f", p)))
stars <- function(p) case_when(is.na(p) ~ "ns", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")

planned_emmeans <- function(d, pairs, cov = FALSE) {
 lv <- levels(d$cell)
 coefs <- setNames(map(seq_len(nrow(pairs)), \(i) (lv == pairs$group1[i]) - (lv == pairs$group2[i])), paste(pairs$group1, pairs$group2, sep = " vs "))
 as.data.frame(contrast(emmeans(lm(if (cov) y ~ cell + x else y ~ cell, d), "cell"), coefs, adjust = "holm"))$p.value
}

planned_art <- function(m, d, pairs) {
 con <- as.data.frame(art.con(m, "fa:fb", adjust = "none"))
 key <- distinct(d, cell, fa, fb) %>% mutate(k = paste(fa, fb, sep = ","))
 k1 <- key$k[match(pairs$group1, key$cell)]; k2 <- key$k[match(pairs$group2, key$cell)]
 p <- coalesce(con$p.value[match(paste(k1, "-", k2), con$contrast)], con$p.value[match(paste(k2, "-", k1), con$contrast)])
 p.adjust(p, "holm")
}

analyze <- function(df, v, pairs) {
 d <- df %>% filter(!is.na(.data[[v]])) %>% mutate(y = .data[[v]])
 out <- list(method = "None", p_f1 = NA, p_f2 = NA, p_int = NA, p_global = NA, p_cov = NA, skewness = NA, sd_ratio = NA, posthoc = NULL, data = droplevels(d))
 d <- d %>% group_by(cell) %>% filter(n() >= 2) %>% ungroup() %>% droplevels()
 k <- nlevels(d$cell)
 if (k < 2) return(out)
 sds <- tapply(d$y, d$cell, sd); sds <- sds[is.finite(sds) & sds > 0]
 out$skewness <- skew(residuals(lm(y ~ cell, d)))
 out$sd_ratio <- if (length(sds) >= 2) max(sds) / min(sds) else NA
 normal <- is.na(out$skewness) || abs(out$skewness) < 1
 homo   <- is.na(out$sd_ratio) || out$sd_ratio < 2
 pairs  <- filter(pairs, group1 %in% levels(d$cell), group2 %in% levels(d$cell))
 p_pairs <- rep(NA_real_, nrow(pairs))
 
 cv <- config$covariate
 use_cov <- FALSE
 if (str_detect(v, cv$pattern) && cv$var %in% names(d)) {
  dc <- d %>% filter(!is.na(.data[[cv$var]])) %>% mutate(x = .data[[cv$var]])
  out$p_cov <- tryCatch(summary(lm(y ~ cell + x, dc))$coefficients["x", 4], error = function(e) NA_real_)
  use_cov <- isTRUE(out$p_cov < 0.05)
  if (use_cov) {
   d <- dc
   out$skewness <- skew(residuals(lm(y ~ cell + x, d)))
   normal <- is.na(out$skewness) || abs(out$skewness) < 1
  }
 }
 
 res <- tryCatch({
  if (use_cov) {
   if (!(normal && homo)) d <- mutate(d, y = rank(y), x = rank(x))
   if (k == 4) {
    a <- car::Anova(lm(y ~ fa * fb + x, d, contrasts = list(fa = contr.sum, fb = contr.sum)), type = 3)
    out[c("p_f1", "p_f2", "p_int")] <- as.list(a[c("fa", "fb", "fa:fb"), "Pr(>F)"])
   } else out$p_global <- car::Anova(lm(y ~ cell + x, d, contrasts = list(cell = contr.sum)), type = 3)["cell", "Pr(>F)"]
   out$method <- paste0(if (normal && homo) "ANCOVA" else "Rank ANCOVA", " (type III, adj. ", cv$var, ")")
   p_pairs <- planned_emmeans(d, pairs, cov = TRUE)
  } else if (k == 4 && normal && homo) {
   a <- car::Anova(lm(y ~ fa * fb, d, contrasts = list(fa = contr.sum, fb = contr.sum)), type = 3)
   out[c("p_f1", "p_f2", "p_int")] <- as.list(a[c("fa", "fb", "fa:fb"), "Pr(>F)"])
   out$method <- "ANOVA (type III)"; p_pairs <- planned_emmeans(d, pairs)
  } else if (k == 4) {
   m <- art(y ~ fa * fb, data = d); a <- as.data.frame(anova(m))
   out[c("p_f1", "p_f2", "p_int")] <- as.list(a$`Pr(>F)`[match(c("fa", "fb", "fa:fb"), a$Term)])
   out$method <- "ART ANOVA (type III)"; p_pairs <- planned_art(m, d, pairs)
  } else if (k == 3 && normal && homo) {
   out$p_global <- anova(lm(y ~ cell, d))$`Pr(>F)`[1]
   out$method <- "One-way ANOVA"; p_pairs <- planned_emmeans(d, pairs)
  } else if (k == 3) {
   out$p_global <- kruskal.test(y ~ cell, d)$p.value
   out$method <- "Kruskal-Wallis"
   p_pairs <- p.adjust(map_dbl(seq_len(nrow(pairs)), \(i) wilcox.test(y ~ cell, droplevels(filter(d, cell %in% c(pairs$group1[i], pairs$group2[i]))), exact = FALSE)$p.value), "holm")
  } else {
   tst <- if (normal) t.test(y ~ cell, d) else wilcox.test(y ~ cell, d, exact = FALSE)
   out$p_global <- tst$p.value
   out$method <- if (normal) "Welch t-test" else "Wilcoxon"
   p_pairs <- rep(tst$p.value, nrow(pairs))
  }
  out
 }, error = function(e) { out$method <- paste("Failed:", conditionMessage(e)); out })
 if (!startsWith(res$method, "Failed")) res$posthoc <- mutate(pairs, p.adj = p_pairs, p.adj.signif = stars(p_pairs))
 res
}

stat_text <- function(s, f_labels) {
 if (is.na(s$p_f1) && is.na(s$p_global)) return(NULL)
 ps <- if (!is.na(s$p_f1)) sprintf("p %s=%s, p %s=%s, p int=%s", f_labels[1], fmt_p(s$p_f1), f_labels[2], fmt_p(s$p_f2), fmt_p(s$p_int))
 else sprintf("p=%s", fmt_p(s$p_global))
 paste(str_wrap(s$method, 52), str_wrap(ps, 52), sep = "\n")
}

# Jobs: one per variable x dataset (x age group for Oroboros) ----
jobs <- list()
for (i in seq_len(nrow(variables))) {
 it <- variables[i, ]
 ages <- if (str_starts(it$cat, "oroboros")) names(age_groups) else NA_character_
 for (ds_name in names(datasets)) for (age in ages) {
  ds <- datasets[[ds_name]]
  df <- if (is.na(age)) ds$df else age_groups[[age]]$keep(ds$df)
  if (!it$v %in% names(df) || all(is.na(df[[it$v]]))) next
  key <- paste(c(it$v, ds_name, if (!is.na(age)) age), collapse = "_")
  jobs[[key]] <- list(key = key, item = it, ds_name = ds_name, ds = ds, age = age, df = df, order = i,
                      ylabel = if (is.na(age)) it$label else paste0(it$label, "\n", age_groups[[age]]$label))
 }
}

for (key in names(jobs)) {
 j <- jobs[[key]]
 jobs[[key]]$stats <- analyze(j$df, j$item$v, j$ds$pairs)
 if (j$ds$merge_check) {
  mc <- analyze(prep(j$df, "strain", "group", c("F2mC57", "F2mCD1"), c("CTRL", "DOX")), j$item$v, planned_pairs(c("F2mC57", "F2mCD1"), c("CTRL", "DOX")))
  jobs[[key]]$merge <- c(p_mt = mc$p_f1, p_mt_x_group = mc$p_int)
 }
}

# Shared y-axis limits per family (same parameter across time points and datasets) ----
family_limits <- map_dfr(jobs, \(j) tibble(family = j$item$family, lo = min(j$stats$data[[j$item$v]]), hi = max(j$stats$data[[j$item$v]]),
                                           hline = j$item$hline, n_sig = sum(j$stats$posthoc$p.adj < 0.1, na.rm = TRUE))) %>%
 group_by(family) %>%
 summarise(lo = min(lo, hline, na.rm = TRUE), hi = max(hi, hline, na.rm = TRUE), n_sig = max(n_sig)) %>%
 mutate(r = if_else(hi > lo, hi - lo, pmax(abs(hi), 1)),
        ymin = lo - 0.18 * r, ny = lo - 0.10 * r, base = hi + 0.05 * r, ymax = hi + (0.08 + 0.08 * n_sig) * r)

# Plots ----
create_plot <- function(d, v, stats, pal, ylabel, hline, lim, f_labels) {
 ph <- if (is.null(stats$posthoc)) tibble() else filter(stats$posthoc, p.adj < 0.1)
 if (nrow(ph) > 0) ph <- ph %>% arrange(p.adj) %>%
   mutate(y.position = lim$base + (row_number() - 1) * 0.08 * lim$r,
          label = if_else(p.adj < 0.05, p.adj.signif, paste0("p=", sprintf("%.3f", p.adj))))
 p <- ggplot(d, aes(x = cell, y = .data[[v]], fill = cell)) +
  theme_cowplot(font_size = 12) +
  stat_halfeye(adjust = 0.5, width = 0.5, justification = -0.25, .width = 0, point_colour = NA, alpha = 0.5) +
  stat_boxplot(geom = "errorbar", width = 0.1) +
  geom_boxplot(width = 0.2, outlier.color = NA) +
  geom_point(shape = 21, position = position_jitternudge(jitter.width = 0.1, nudge.x = -0.2), size = 2, alpha = 0.7) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = expansion(0)) +
  scale_x_discrete(labels = \(x) if_else(nchar(x) > 12, sub(" ", "\n", x), x)) +
  coord_cartesian(ylim = c(lim$ymin, lim$ymax)) +
  stat_n_text(y.pos = lim$ny, size = 3) +
  labs(subtitle = stat_text(stats, f_labels), y = ylabel, x = NULL) +
  theme(legend.position = "none", plot.subtitle = element_text(hjust = 0.5, size = 8))
 if (!is.na(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed")
 if (any(ph$p.adj < 0.05)) p <- p + stat_pvalue_manual(filter(ph, p.adj < 0.05), label = "label", size = 4.5, tip.length = 0.01, inherit.aes = FALSE)
 if (any(ph$p.adj >= 0.05)) p <- p + stat_pvalue_manual(filter(ph, p.adj >= 0.05), label = "label", size = 2.8, color = "grey55", tip.length = 0.01, inherit.aes = FALSE)
 p
}

for (key in names(jobs)) {
 j <- jobs[[key]]
 pal <- if (is.list(j$ds$pal)) j$ds$pal[[if (j$item$tp %in% names(j$ds$pal)) j$item$tp else if (j$item$tp == "oro") "w1" else "w0"]] else j$ds$pal
 p <- create_plot(j$stats$data, j$item$v, j$stats, pal, j$ylabel, j$item$hline, filter(family_limits, family == j$item$family), j$ds$f_labels)
 out_dir <- file.path(config$fig_path, j$item$cat)
 dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
 jobs[[key]]$filepath <- file.path(out_dir, paste0(paste(c(j$item$v, if (!is.na(j$age)) j$age, j$ds$suffix), collapse = "_"), ".tiff"))
 ggsave(jobs[[key]]$filepath, p, dpi = config$dpi, height = config$fig_height, width = config$fig_width, compression = "lzw")
}

# Statistics Excel ----
f_labels <- datasets[[1]]$f_labels
global <- map_dfr(jobs, \(j) tibble(
 key = j$key, variable = j$item$v, category = j$item$cat, dataset = j$ds_name, age_group = j$age, method = j$stats$method,
 p_f1 = j$stats$p_f1, p_f2 = j$stats$p_f2, p_interaction = j$stats$p_int, p_global = j$stats$p_global,
 p_covariate = j$stats$p_cov, residual_skewness = j$stats$skewness, sd_ratio = j$stats$sd_ratio,
 p_mt = if (is.null(j$merge)) NULL else j$merge[["p_mt"]], p_mt_x_group = if (is.null(j$merge)) NULL else j$merge[["p_mt_x_group"]])) %>%
 rename_with(~ paste0("p_", f_labels[1]), p_f1) %>% rename_with(~ paste0("p_", f_labels[2]), p_f2)
if ("p_mt" %in% names(global))
 global <- mutate(global, merge_supported = case_when(is.na(p_mt) | is.na(p_mt_x_group) ~ NA, p_mt >= 0.05 & p_mt_x_group >= 0.05 ~ "yes", TRUE ~ "no"))

planned <- map_dfr(jobs, \(j) if (is.null(j$stats$posthoc)) NULL else mutate(j$stats$posthoc, key = j$key, .before = 1))

descriptives <- map_dfr(jobs, \(j) j$df %>%
                         group_by(cell) %>%
                         summarise(n = sum(!is.na(.data[[j$item$v]])), n_total = n(),
                                   mean = mean(.data[[j$item$v]], na.rm = TRUE), sd = sd(.data[[j$item$v]], na.rm = TRUE),
                                   median = median(.data[[j$item$v]], na.rm = TRUE),
                                   q1 = quantile(.data[[j$item$v]], 0.25, na.rm = TRUE), q3 = quantile(.data[[j$item$v]], 0.75, na.rm = TRUE), .groups = "drop") %>%
                         filter(n > 0) %>% mutate(key = j$key, .before = 1) %>% rename(group = cell)) %>%
 mutate(across(where(is.numeric), ~ if_else(is.finite(.x), .x, NA_real_)))

wb <- createWorkbook()
sig_style <- createStyle(fontColour = "#9C0006", bgFill = "#FFC7CE", textDecoration = "bold")
for (sh in list(list("Global_Stats", global), list("Planned_Comparisons", planned), list("Descriptives", descriptives))) {
 addWorksheet(wb, sh[[1]]); writeData(wb, sh[[1]], sh[[2]]); freezePane(wb, sh[[1]], firstRow = TRUE)
 p_cols <- which(names(sh[[2]]) %in% c(grep("^p_", names(sh[[2]]), value = TRUE), "p.adj"))
 for (cl in p_cols) conditionalFormatting(wb, sh[[1]], cols = cl, rows = 2:(nrow(sh[[2]]) + 1), rule = "<0.05", style = sig_style)
}
saveWorkbook(wb, file.path(DIR_RESULTS, paste0("DoxoStrain", if (mode != "full") paste0("_", mode), "_Stats.xlsx")), overwrite = TRUE)

# Phenotype screening and GWAS phenotype table (snparray mode) ----
if (mode == "snparray") {
 meta_cols <- c("set", "snp_array", "survival_after_first_dox_dose", "survival_dox", "survival_control", "weeks_at_first_dox_dose", "weeks_oroboros")
 candidates <- my_data %>% select(where(is.numeric), -any_of(meta_cols), -matches("pslax|sax")) %>% names()
 candidates <- candidates[colSums(!is.na(data_snp[candidates])) > 0]
 f2_all <- filter(my_data, strain %in% c("F2mC57", "F2mCD1"))
 
 safe_p <- function(expr) tryCatch(expr, error = function(e) NA_real_)
 screening <- map_dfr(candidates, function(v) {
  x <- data_snp[[v]]; ok <- !is.na(x)
  ctrl <- f2_all[[v]][f2_all$group == "CTRL"]; dox <- f2_all[[v]][f2_all$group == "DOX"]
  ctrl <- ctrl[!is.na(ctrl)]; dox <- dox[!is.na(dox)]
  sp <- sqrt(((length(ctrl) - 1) * var(ctrl) + (length(dox) - 1) * var(dox)) / (length(ctrl) + length(dox) - 2))
  g <- if (length(ctrl) >= 2 && length(dox) >= 2 && sp > 0) (mean(dox) - mean(ctrl)) / sp * (1 - 3 / (4 * (length(ctrl) + length(dox)) - 9)) else NA
  by_surv <- split(x[ok], data_snp$group_snp_array[ok]); by_mt <- split(x[ok], data_snp$strain[ok])
  sp_test <- if (sum(ok) >= 5) safe_p(cor.test(x, data_snp$survival_after_first_dox_dose, method = "spearman", exact = FALSE)) else NULL
  tibble(variable = v, n_genotyped = sum(ok), pct_missing = round(100 * mean(!ok), 1),
         n_long = length(by_surv$long), n_short = length(by_surv$short),
         mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE),
         cv = if (all(x[ok] > 0)) sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE) else NA, skewness = skew(x),
         n_f2_ctrl = length(ctrl), n_f2_dox = length(dox), dox_hedges_g = g,
         p_dox_vs_ctrl = if (is.na(g)) NA else safe_p(t.test(dox, ctrl)$p.value),
         rho_survival = if (is.list(sp_test)) unname(sp_test$estimate) else NA,
         p_rho_survival = if (is.list(sp_test)) sp_test$p.value else NA,
         p_long_vs_short = if (min(lengths(by_surv[c("long", "short")])) >= 3) safe_p(wilcox.test(by_surv$long, by_surv$short, exact = FALSE)$p.value) else NA,
         p_mt_line = if (min(lengths(by_mt[c("F2mC57", "F2mCD1")])) >= 3) safe_p(wilcox.test(by_mt$F2mC57, by_mt$F2mCD1, exact = FALSE)$p.value) else NA)
 }) %>%
  mutate(p_dox_vs_ctrl_adj = p.adjust(p_dox_vs_ctrl, "BH"), .after = p_dox_vs_ctrl) %>%
  left_join(select(variables, variable = v, category = cat), by = "variable") %>%
  relocate(category, .after = variable) %>%
  arrange(desc(abs(dox_hedges_g)))
 
 dir.create(file.path(DIR_GWAS, "results"), showWarnings = FALSE, recursive = TRUE)
 wb <- createWorkbook(); addWorksheet(wb, "Screening"); writeData(wb, "Screening", screening); freezePane(wb, "Screening", firstRow = TRUE, firstCol = TRUE)
 for (cl in grep("^p_", names(screening))) conditionalFormatting(wb, "Screening", cols = cl, rows = 2:(nrow(screening) + 1), rule = "<0.05", style = sig_style)
 saveWorkbook(wb, file.path(DIR_GWAS, "results", "Phenotype_Screening.xlsx"), overwrite = TRUE)
 saveRDS(select(data_snp, -matches("pslax|sax")), file.path(DIR_GWAS, "data_processed", "phenotypes_snparray.rds"))
}

# PowerPoint ----
tp_order <- c("w0", "dosing", "w1", "w9", "w15", "oro")
slide_data <- map_dfr(jobs, \(j) tibble(var_name = j$item$v, cat = j$item$cat, tp = factor(j$item$tp, tp_order), family = j$item$family,
                                        dataset = j$ds_name, age = j$age, order = j$order, filepath = j$filepath)) %>%
 mutate(group_key = case_when(str_starts(cat, "bq_") ~ cat,
                              str_starts(cat, "oroboros") ~ paste0(cat, "_", age),
                              TRUE ~ family))

if (nrow(slide_data) > 0) {
 ppt <- read_pptx(PATH_TEMPLATE)
 sz <- slide_size(ppt)
 margin_x <- 0.5; margin_top <- 0.7; margin_bottom <- 0.4
 grid_w <- sz$width - 2 * margin_x; grid_h <- sz$height - margin_top - margin_bottom
 img_ratio <- config$fig_width / config$fig_height
 title_format <- fp_text(font.size = 18, bold = TRUE, color = "#2C3E50", font.family = "Arial")
 
 for (grp in unique(slide_data$group_key)) {
  grp_df <- filter(slide_data, group_key == grp)
  row_order <- intersect(names(datasets), grp_df$dataset)
  cols <- grp_df %>% distinct(var_name, tp, order) %>% arrange(tp, order) %>% pull(var_name)
  chunks <- split(cols, ceiling(seq_along(cols) / 4))
  age_tag <- str_extract(grp, "(basal|postdox)$")
  base_title <- coalesce(slide_titles[str_remove(grp, "_(basal|postdox)$")], tools::toTitleCase(gsub("_", " ", grp)))
  title <- if (is.na(age_tag)) base_title else paste(base_title, "-", age_groups[[age_tag]]$label)
  
  for (ci in seq_along(chunks)) {
   col_order <- chunks[[ci]]
   cell_w <- grid_w / length(col_order); cell_h <- grid_h / length(row_order)
   w <- min(cell_w * 0.92, cell_h * 0.92 * img_ratio); h <- w / img_ratio
   ppt <- add_slide(ppt, layout = "Blank", master = "Office Theme")
   ppt <- ph_with(ppt, fpar(ftext(if (length(chunks) > 1) paste0(title, " (Part ", ci, ")") else title, prop = title_format)),
                  location = ph_location(left = margin_x, top = 0.2, width = grid_w, height = 0.4))
   for (i in seq_along(row_order)) for (jj in seq_along(col_order)) {
    img <- filter(grp_df, dataset == row_order[i], var_name == col_order[jj])
    if (nrow(img) != 1) next
    ppt <- ph_with(ppt, external_img(img$filepath, width = w, height = h),
                   location = ph_location(left = margin_x + (jj - 1) * cell_w + (cell_w - w) / 2,
                                          top = margin_top + (i - 1) * cell_h + (cell_h - h) / 2, width = w, height = h))
   }
  }
 }
 if (length(ppt) > 1) ppt <- remove_slide(ppt, index = 1)
 officer:::print.rpptx(ppt, target = file.path(DIR_RESULTS, paste0("DoxoStrain", if (mode != "full") paste0("_", mode), "_All_Figures.pptx")))
}
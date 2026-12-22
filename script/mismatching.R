##### Effect of mismatched controls on normative-model z-scores #####
#
# 1. Z-score one individual against the normative model (NM) and against a
#    conventional control-comparison (CC) regression, using a small HC sample.
# 2. For age, sex and site: z-score the same patients twice with the normative
#    model, once calibrated with matched and once with mismatched healthy
#    controls (HC), and save the z-score tables.
# 3. Compare matched vs mismatched: patient z-scores (all patients, all
#    regions), regional case-control effect sizes (Cohen's d), and their
#    agreement (r and MAD).
# 4. Plot individual z-score brain maps on a common scale.
#
# Inputs : IDEAS data and metadata (data/), always needed to select the subjects
#          run_model <- TRUE : also the normative model + training data
#          run_model <- FALSE: also the saved z-score tables (no model needed):
#              results/zscores_NM_20HC.csv, results/zscores_CC_20HC.csv
#              results/mismatch/zscores_<matched|mismatched>_*.csv  (6 tables,
#              names in `precomputed`)
# Outputs: data/mismatch/<comparison>/<comparison>_<matched|mismatched>_IDEAS_*.csv
#                                 (selected subjects: metadata + thickness;
#                                  only if `save_selection_tables` is TRUE)
#          results/zscores_NM_20HC.csv, results/zscores_CC_20HC.csv
#          results/mismatch/zscores_<matched|mismatched>_*.csv  (z-score tables)
#          results/mismatch/mismatch_effect_agreement.csv  (r and MAD of the
#                                  regional effect sizes, per comparison)
#          results/mismatch/mismatch_zscore_agreement.csv  (r and MAD of the
#                                  patient z-scores, per comparison)
#          figures/mismatch/mismatch_zscatter_<comparison>.pdf   (patient z-scores)
#          figures/mismatch/mismatch_dscatter_<comparison>.pdf   (regional effect sizes)
#          figures/mismatch/mismatch_zmap_<matched|mismatched>_<id>.pdf
#
# ---- Running without access to the normative model -------------------------
# The normative model and its training data are not distributed with these
# scripts. The analysis can still be run from the saved z-score tables:
#   1. Set  run_model <- FALSE  below.
#   2. Make sure the z-score tables listed under "Outputs" are present
#      (names in `nm_cc_files` and `precomputed`).
#   3. Run the script: it reads the tables instead of computing them and
#      creates the same figures and agreement table.
# With run_model <- TRUE the tables are computed, saved, and then read back, so
# the results are identical either way.
#
# Recreating the z-score tables from the IDEAS data with the web app
# (https://cnnplab.shinyapps.io/BrainMoNoCle/):
#   The IDEAS data used in the paper (data/IDEAS_CT_lh.csv, IDEAS_CT_rh.csv and
#   IDEAS_metadata.csv) are provided with these scripts. The script selects the
#   patients and controls of each comparison from them and (with
#   `save_selection_tables <- TRUE`) saves one set of tables per comparison in
#   data/mismatch/<comparison>/, e.g.
#   data/mismatch/age/age_matched_IDEAS_CT_lh.csv, ..._CT_rh.csv and ..._metadata.csv.
#   - For each comparison, upload its tables to the app and download the
#     resulting table of z-scores.
#   - Save the downloads in results/mismatch/ under the names listed in
#     `precomputed`.
#   - For the site comparison, the mismatched controls come from another site;
#     they are calibrated as if they belonged to the patients' site.
#   - The NM table (zscores_NM_20HC.csv) is the same kind of table, calibrated
#     with the 20 controls of the example (random sample, seed set below). The
#     CC table comes from a regression on age and sex in those same controls
#     (see the run_model block) and is not produced by the app, so it has to be
#     taken from results/.
#
# Table format (one row per individual, saved as CSV):
#   SubjectID, group, ... identifying columns; `group` must use the labels set
#   in `control_group` and `patient_group` below, and SubjectID must match
#   `selected_id` for the individual shown in the brain maps
#   <hemisphere>_<region>_thickness   one column per region, e.g.
#   lh_entorhinal_thickness, rh_insula_thickness (z-scores); the
#   lh/rh_MeanThickness_thickness columns are ignored
#
# Set the path below to point to the project folder.

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(ggseg)
library(effsize)

# ---- Configuration ---------------------------------------------------------

# Paths
project_dir <- "path/to/project/directory" # path to project directory

data_dir    <- file.path(project_dir, "data")
figure_dir  <- file.path(project_dir, "figures/mismatch")
results_dir  <- file.path(project_dir, "results")
mismatch_dir <- file.path(results_dir, "mismatch")
model_dir <- "path/to/saved/models" # path to normative model directory. Can be omitted if run_model is set to FALSE
gamlss_fun  <- file.path(project_dir, "script", "apply_model.R")

# Input files (names inside data_dir)
tle_lh <- "IDEAS_CT_lh.csv"
tle_rh <- "IDEAS_CT_rh.csv"
meta_file        <- "IDEAS_metadata.csv"

# z-scores of the NM vs CC comparison (in results_dir)
nm_cc_files <- c(NM = "zscores_NM_20HC.csv", CC = "zscores_CC_20HC.csv")

# z-scores for the matched / mismatched control comparisons (in mismatch_dir)
precomputed <- list(
  age  = c(matched    = "zscores_matched_youngHC_youngP.csv",
           mismatched = "zscores_mismatched_oldHC_youngP.csv"),
  sex  = c(matched    = "zscores_matchedSex.csv",
           mismatched = "zscores_mismatchedSex.csv"),
  site = c(matched    = "zscores_matched_site.csv",
           mismatched = "zscores_mismatched_site.csv")
)

# Set to FALSE if you do not have the normative model: the script then reads
# all z-score tables from results_dir / mismatch_dir instead of computing them.
run_model <- FALSE

# Write the selected subjects of every condition to data/mismatch/<comparison>/
# (the tables for the web app). This overwrites existing files of the same name.
save_selection_tables <- FALSE

seed        <- 20
set.seed(seed)

# Data selection
site_id           <- 3
other_site_id     <- 1
control_group     <- "HC"
patient_group     <- "MTLE_left"
selected_id       <- "sub-208"   # individual shown in the brain maps

# HC sample for the NM vs CC comparison
n_hc_sample <- 20

# Mismatch
age_cut <- 40
n_age_patients <- 15
n_age_hc <- 34
n_sex_pat_f    <- 15
n_sex_pat_m    <- 5
sex_hc_matched    <- c(female = 25, male = 8)
sex_hc_mismatched <- c(female = 8,  male = 25)
n_site_hc      <- 30

# Plotting
point_colour      <- "grey80"    # z-score scatter: all patients
example_colour    <- "#7B3294"   # z-score scatter: example subject (purple)
scatter_text_size <- 12
scatter_size      <- 5
map_size          <- 4

# ---- Helper functions ------------------------------------------------------

# Read SubjectID as text (e.g. "sub-208"), guess all other columns
id_col <- cols(SubjectID = col_character(), .default = col_guess())

# Wide z-scores -> long format with columns Region and z.
# Keeps all non-thickness columns (SubjectID, age, ...) and drops mean thickness.
to_long <- function(df) {
  pivot_longer(
    df,
    cols         = ends_with("_thickness") & !contains("MeanThickness"),
    names_to     = "Region",
    names_pattern = "(.*)_thickness",
    values_to    = "z"
  )
}

# Regional Cohen's d, patients minus controls (negative = patients lower).
regional_effects <- function(z_long, patient = patient_group, control = control_group) {
  stopifnot(all(c(patient, control) %in% z_long$group))
  z_long %>%
    group_by(Region) %>%
    summarise(
      d = cohen.d(z[group == patient], z[group == control])$estimate,
      .groups = "drop"
    )
}

# Brain map of z-scores for one individual (long format: Region, z).
plot_zscore_brain_map <- function(data, title, limit, metric_name = "z-score") {
  data %>%
    rename(label = Region) %>%
    mutate(
      label = case_when(
        label == "lh_entorhil"    ~ "lh_entorhinal",
        label == "rh_entorhil"    ~ "rh_entorhinal",
        label == "rh_supramargil" ~ "rh_supramarginal",
        TRUE ~ label
      )
    ) %>%
    ggseg(mapping = aes(fill = z), position = "stacked") +
    labs(title = title, fill = metric_name) +
    scale_fill_gradient2(
      high = "#b2182b", mid = "white", low = "#2166ac",
      limits = c(-limit, limit)
    ) +
    guides(fill = guide_colourbar(barheight = 8)) +
    theme_minimal() +
    theme(
      text         = element_text(size = 11),
      plot.title   = element_text(size = 12, face = "bold", hjust = 0.5),
      axis.text    = element_text(size = 11, face = "bold", colour = "black"),
      legend.title = element_text(size = 12, face = "bold"),
      legend.text  = element_text(size = 11),
      axis.line    = element_blank(),
      panel.grid   = element_blank()
    )
}

# Matched vs mismatched controls for one factor (e.g. "age").
# `files` is a named vector with entries `matched` and `mismatched` (tables in
# mismatch_dir). Returns two scatter plots (patient z-scores, regional effect
# sizes), the selected individual's z-scores per condition, and the agreement
# (r and MAD) between matched and mismatched, for the effect sizes and for the
# patient z-scores.
compare_conditions <- function(label, files, y_breaks = waiver()) {
  z <- lapply(files, function(f) {
    to_long(read_csv(file.path(mismatch_dir, f), col_types = id_col))
  })

  # Patient z-scores (the same patients in both conditions)
  z_patients <- inner_join(
    z$matched    %>% filter(group == patient_group) %>% select(SubjectID, Region, z),
    z$mismatched %>% filter(group == patient_group) %>% select(SubjectID, Region, z),
    by = c("SubjectID", "Region"), suffix = c("_matched", "_mismatched")
  )

  scatter_z <- ggplot(z_patients, aes(x = z_matched, y = z_mismatched)) +
    geom_abline(colour = "grey") +
    geom_hline(yintercept = 0, colour = "grey") +
    geom_vline(xintercept = 0, colour = "grey") +
    geom_point(colour = point_colour, shape = 16) +   # shape 16: no outline
    geom_point(data = filter(z_patients, SubjectID == selected_id),   # example subject on top
               colour = example_colour, shape = 16) +
    coord_fixed(ratio = 1) +
    labs(x = sprintf("z-score (%s-matched controls)", label),
         y = sprintf("z-score (%s-mismatched controls)", label)) +
    theme_classic() +
    theme(text = element_text(size = scatter_text_size))

  # Regional case-control effect sizes
  effects <- inner_join(
    regional_effects(z$matched), regional_effects(z$mismatched),
    by = "Region", suffix = c("_matched", "_mismatched")
  )

  scatter <- ggplot(effects, aes(x = d_matched, y = d_mismatched)) +
    geom_abline(colour = "grey") +
    geom_hline(yintercept = 0, colour = "grey") +
    geom_vline(xintercept = 0, colour = "grey") +
    geom_point() +
    coord_fixed(ratio = 1) +
    scale_y_continuous(breaks = y_breaks) +
    labs(x = sprintf("regional effect size (%s-matched controls)", label),
         y = sprintf("regional effect size (%s-mismatched controls)", label)) +
    theme_classic() +
    theme(text = element_text(size = scatter_text_size))

  maps <- lapply(c("matched", "mismatched"), function(cond) {
    list(name  = paste0(label, "_", cond),
         title = paste(label, cond),
         data  = filter(z[[cond]], SubjectID == selected_id))
  })

  # Agreement between the effect sizes with matched and mismatched controls:
  # Pearson correlation and mean absolute difference (MAD) over regions
  agreement <- tibble(
    comparison = label,
    n_regions  = nrow(effects),
    r          = cor(effects$d_matched, effects$d_mismatched),
    MAD        = mean(abs(effects$d_matched - effects$d_mismatched))
  )

  # The same for the patient z-scores (all patients and regions pooled)
  agreement_z <- tibble(
    comparison = label,
    n_values   = nrow(z_patients),
    r          = cor(z_patients$z_matched, z_patients$z_mismatched),
    MAD        = mean(abs(z_patients$z_matched - z_patients$z_mismatched))
  )

  list(scatter_z = scatter_z, scatter = scatter, maps = maps,
       agreement = agreement, agreement_z = agreement_z)
}

# Sample n rows; rows in `must` (SubjectIDs) are always included
pick <- function(df, n, must = character(0)) {
  if (nrow(df) < n) stop("Only ", nrow(df), " subjects available, ", n, " needed")
  kept <- filter(df, SubjectID %in% must)
  rest <- filter(df, !SubjectID %in% must)
  bind_rows(kept, slice_sample(rest, n = n - nrow(kept)))
}

# ---- Data ------------------------------------------------------------------

for (d in c(results_dir, mismatch_dir, figure_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

meta      <- read_csv(file.path(data_dir, meta_file), col_types = id_col)
ct_lh_raw <- read_csv(file.path(data_dir, tle_lh),    col_types = id_col)
ct_rh_raw <- read_csv(file.path(data_dir, tle_rh),    col_types = id_col)

# Left- and right-hemisphere thickness are separate files. Both contain the
# volume covariates (not needed here), which are dropped so that only
# SubjectID is used to combine them.
drop_volumes <- function(df) select(df, -any_of(c("BrainSegVolNotVent", "eTIV")))
ct <- inner_join(drop_volumes(ct_lh_raw), drop_volumes(ct_rh_raw), by = "SubjectID")

# Cortical thickness columns, excluding the hemisphere means
brain_regions <- grep("_thickness$", names(ct), value = TRUE)
brain_regions <- brain_regions[!grepl("MeanThickness", brain_regions)]

print(table(site = meta$site, group = meta$group))
stopifnot(selected_id %in% meta$SubjectID)

# Input for the normative model: metadata + thickness, log10-transformed
# (the normative model was fitted on log10-transformed values)
prepare_input <- function(controls_df, patients_df) {
  bind_rows(controls_df, patients_df) %>%
    inner_join(ct, by = "SubjectID") %>%
    mutate(across(all_of(brain_regions), log10))
}

# ---- NM vs CC for one individual: sample ------------------------------------

# Small HC calibration sample plus all patients, at the patients' site.
# Drawn even if run_model is FALSE, so that the random selections below are
# the same either way.
new_data <- inner_join(ct, filter(meta, site == site_id), by = "SubjectID")
controls_sample <- new_data %>%
  filter(group == control_group) %>%
  sample_n(n_hc_sample, replace = FALSE)
data_sample <- bind_rows(controls_sample, filter(new_data, group == patient_group)) %>%
  mutate(across(all_of(brain_regions), log10))

# ---- Matched vs mismatched controls: who is used -----------------------------

set.seed(seed)

controls       <- filter(meta, site == site_id, group == control_group)
patients       <- filter(meta, site == site_id, group == patient_group)
other_controls <- filter(meta, site == other_site_id, group == control_group)

# age: young patients; young HC (matched) vs old HC (mismatched)
age_patients   <- pick(filter(patients, age < age_cut), n_age_patients, selected_id)
age_matched    <- pick(filter(controls, age <  age_cut), n_age_hc)
age_mismatched <- pick(filter(controls, age >= age_cut), n_age_hc)

# sex: mostly female patients; HC mostly female (matched) vs mostly male (mismatched)
# (patients are never filled in from other sites: if there are fewer female patients
#  than needed, the 20 patients are completed with male patients)
pat_f   <- filter(patients, sex == "Female")
sex_patients <- bind_rows(pick(pat_f, n_sex_pat_f, selected_id),
                          pick(filter(patients, sex == "Male"), n_sex_pat_m))
hc_f <- filter(controls, sex == "Female")
hc_m <- filter(controls, sex == "Male")
sex_matched    <- bind_rows(pick(hc_f, sex_hc_matched[["female"]]),
                            pick(hc_m, sex_hc_matched[["male"]]))
sex_mismatched <- bind_rows(pick(hc_f, sex_hc_mismatched[["female"]]),
                            pick(hc_m, sex_hc_mismatched[["male"]]))

# site: HC from this site (matched) vs HC from another site (mismatched)
site_matched    <- pick(controls, n_site_hc)
site_mismatched <- pick(other_controls, n_site_hc)

conditions <- list(
  age  = list(patients = age_patients, matched = age_matched,  mismatched = age_mismatched),
  sex  = list(patients = sex_patients, matched = sex_matched,  mismatched = sex_mismatched),
  site = list(patients = patients,     matched = site_matched, mismatched = site_mismatched)
)

for (label in names(conditions)) {
  if (!selected_id %in% conditions[[label]]$patients$SubjectID) {
    stop("selected_id (", selected_id, ") is not among the ", label, " patients")
  }
}

# ---- Save the input tables of every condition --------------------------------

# One metadata table and one left / right thickness table per condition, in the
# same format as the IDEAS files (data/mismatch/<comparison>/<comparison>_<condition>_...).
# These are the tables to upload to the web app. The patients are the same in
# the matched and mismatched condition; only the controls differ.
if (save_selection_tables) {
  for (label in names(conditions)) {
    dir.create(file.path(data_dir, "mismatch", label), showWarnings = FALSE, recursive = TRUE)

    for (cond in c("matched", "mismatched")) {
      meta_cond <- bind_rows(conditions[[label]][[cond]], conditions[[label]]$patients)
      stub      <- file.path(data_dir, "mismatch", label, paste0(label, "_", cond, "_"))

      write_csv(meta_cond, paste0(stub, meta_file))
      write_csv(filter(ct_lh_raw, SubjectID %in% meta_cond$SubjectID), paste0(stub, tle_lh))
      write_csv(filter(ct_rh_raw, SubjectID %in% meta_cond$SubjectID), paste0(stub, tle_rh))
    }
  }
}

# ---- Compute the z-scores (needs the normative model) ------------------------

if (run_model) {
  source(gamlss_fun)

  model         <- readRDS(file.path(model_dir, "model.rds"))
  training_data <- read.csv(file.path(model_dir, "model_data.csv"))
  stopifnot(all(brain_regions %in% names(training_data)))
  training_data <- training_data %>% mutate(across(all_of(brain_regions), log10))

  # NM vs CC (20 HC): normative model z-scores
  z_NM <- run_gamlss_new_all_zscore(model, data_sample, brain_regions, training_data,
                                    return_NM_zscores = FALSE)$zscores
  write_csv(z_NM, file.path(results_dir, nm_cc_files[["NM"]]))

  # Control-comparison z-scores: regress thickness on age + sex in the HC sample,
  # then standardise the residuals by the HC residual mean and SD
  train_CC <- filter(data_sample, group == control_group)
  is_hc    <- data_sample$group == control_group

  z_CC <- select(data_sample, SubjectID, age, sex, group)
  z_CC[brain_regions] <- lapply(brain_regions, function(region) {
    fit      <- lm(reformulate(c("age", "sex"), response = region), data = train_CC)
    residual <- data_sample[[region]] - predict(fit, data_sample)
    (residual - mean(residual[is_hc])) / sd(residual[is_hc])
  })
  write_csv(z_CC, file.path(results_dir, nm_cc_files[["CC"]]))

  # Matched and mismatched controls: same patients, different calibration HC
  for (label in names(conditions)) {
    for (cond in c("matched", "mismatched")) {
      hc <- conditions[[label]][[cond]]
      # mismatched site: calibrate as if the HC belonged to the patients' site
      if (label == "site" && cond == "mismatched") hc$site <- site_id

      z <- run_gamlss_new_all_zscore(
        model, prepare_input(hc, conditions[[label]]$patients),
        brain_regions, training_data, return_NM_zscores = FALSE
      )$zscores
      write_csv(z, file.path(mismatch_dir, precomputed[[label]][[cond]]))
    }
  }
}

# ---- Read the z-score tables ---------------------------

z_scores_NM <- read_csv(file.path(results_dir, nm_cc_files[["NM"]]), col_types = id_col)
z_scores_CC <- read_csv(file.path(results_dir, nm_cc_files[["CC"]]), col_types = id_col)

individual <- function(z_scores) {
  z_scores %>% filter(SubjectID == selected_id) %>% to_long()
}

# ---- Matched vs mismatched controls (age, sex, site) -----------------------

comparisons <- list(
  age  = compare_conditions("age",  precomputed$age),
  sex  = compare_conditions("sex",  precomputed$sex, y_breaks = c(-0.5, 0, 0.5)),
  site = compare_conditions("site", precomputed$site)
)

for (comparison in names(comparisons)) {
  ggsave(file.path(figure_dir, paste0("mismatch_zscatter_", comparison, ".pdf")),
         comparisons[[comparison]]$scatter_z,
         height = scatter_size, width = scatter_size)
  ggsave(file.path(figure_dir, paste0("mismatch_dscatter_", comparison, ".pdf")),
         comparisons[[comparison]]$scatter,
         height = scatter_size, width = scatter_size)
}

# Agreement of regional effect sizes (matched vs mismatched controls)
agreement <- bind_rows(lapply(comparisons, `[[`, "agreement"))
print(agreement)
write_csv(agreement, file.path(mismatch_dir, "mismatch_effect_agreement.csv"))

# Agreement of patient z-scores (matched vs mismatched controls)
agreement_z <- bind_rows(lapply(comparisons, `[[`, "agreement_z"))
print(agreement_z)
write_csv(agreement_z, file.path(mismatch_dir, "mismatch_zscore_agreement.csv"))

# ---- Individual brain maps, all on the same colour scale -------------------

zmaps <- c(
  list(list(name = "NM_20HC",           title = "NM",                 data = individual(z_scores_NM)),
       list(name = "CCregression_20HC", title = "CC with regression", data = individual(z_scores_CC))),
  unlist(lapply(comparisons, `[[`, "maps"), recursive = FALSE)
)

limit <- max(abs(unlist(lapply(zmaps, function(m) m$data$z))))

for (m in zmaps) {
  ggsave(file.path(figure_dir, sprintf("mismatch_zmap_%s_%s.pdf", m$name, selected_id)),
         plot_zscore_brain_map(m$data, m$title, limit),
         height = map_size, width = map_size)
}

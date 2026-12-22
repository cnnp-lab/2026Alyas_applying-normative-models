##### Subsampling analysis: effect of site-calibration sample size #####
#
# For every calibration sample size, healthy controls (HC) are bootstrapped
# (sampling WITH replacement) `n_boot` times, pooled with all patients, and
# z-scored against the normative model. Two analyses use the results:
#   1. Effect size: the case-control Cohen's d of every bootstrap sample. The
#      figures show the % of estimates within the reference 95% CI and the
#      distribution of d for three example sample sizes.
#   2. Individual z-scores: the z-score of every patient is kept. Each patient's
#      reference interval is the 2.5th to 97.5th percentile of their z-scores at
#      the largest sample size (all HC of the site). The figure shows, for every
#      sample size, the % of z-scores within these intervals, per patient.
#
# Inputs : run_simulation <- TRUE : normative model + training data, and the
#              IDEAS site CT data and metadata (data/)
#          run_simulation <- FALSE: the saved tables in results/subsample/
#              (no model or raw data needed):
#              subsampling_<region>_effects.csv
#              subsampling_<region>/zscores_n<NNNN>.csv  (one per sample size)
# Outputs: results/subsample/subsampling_<region>_effects.csv   (Cohen's d per bootstrap)
#          results/subsample/subsampling_<region>/zscores_n<NNNN>.csv
#                                  (patients' z-scores per bootstrap, one file per sample size)
#          results/subsample/individual_pct_within_<region>.csv
#                                  (% of z-scores within the interval, mean over patients)
#          figures/subsample/individual_zscore_stability_<region>.pdf
#          figures/subsample/subsampling_cohensd_proportions_<region>.pdf
#          figures/subsample/subsampling_density_n<N>_<trimmed|fullrange>_<region>.pdf
#
# ---- Running without access to the normative model -------------------------
# The normative model and its training data are not distributed with these
# scripts, so the simulation itself (run_simulation <- TRUE) cannot be repeated
# from scratch.
#
# Instead, start from the saved result tables in results/subsample/:
#   1. Set  run_simulation <- FALSE  below.
#   2. Make sure these files are present:
#      - subsampling_<region>_effects.csv has one row per bootstrap sample with
#        the columns
#          sample_n    number of controls used for site calibration
#          iteration   bootstrap repetition
#          cohend_all  case-control Cohen's d (patients minus controls)
#      - subsampling_<region>/zscores_n<NNNN>.csv (one file per sample size) has
#        one row per patient and bootstrap sample with the columns
#          sample_n, iteration, SubjectID, z (z-score of the patient)
#   3. Run the script: it skips the model and only creates the figures.
#
# Set the path below to point to the project folder.

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(effsize)

# ---- Configuration ---------------------------------------------------------

# Paths
project_dir <- "path/to/project/directory" # path to project directory
model_dir <- "path/to/saved/models" # path to normative model directory. Can be omitted if run_simulation is set to FALSE

data_dir    <- file.path(project_dir, "data")
figure_dir  <- file.path(project_dir, "figures/subsample")
subsample_dir <- file.path(project_dir, "results/subsample")
gamlss_fun  <- file.path(project_dir, "script", "apply_model.R")

# Data selection
site_id       <- 3
control_group <- "HC"
patient_group <- "MTLE_left"
region        <- "lh_entorhinal_thickness"

# written by the simulation, starting point for the figures
effects_file <- file.path(subsample_dir, paste0("subsampling_", region, "_effects.csv"))

# Simulation
run_simulation <- FALSE   # FALSE = skip the model; start from the saved effects table
seed     <- 2024
n_boot   <- 1000
n_min    <- 10

# Reference effect size: ENIGMA 95% CI of Cohen's d for lh_entorhinal_thickness
ci_limits <- c(lower = -0.5865, upper = -0.303)

# Plotting
text_size   <- 14
fig_size    <- 5
palette_n   <- c("#D55E00", "#0072B2", "#009E73")
labels <- list(
  x_n       = "Sample size used for site calibration",
  y_zscore = "% of individual z-scores within 95% CI",
  y_prop    = "% of estimates within 95% CI",
  x_d       = "Estimated case-control effect size (Cohen's d)",
  y_density = "Density"
)

dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Simulation (needs the normative model) --------------------------------

if (run_simulation) {
  source(gamlss_fun)

  model         <- readRDS(file.path(model_dir, "model.rds"))
  training_data <- read.csv(file.path(model_dir, "model_data.csv"))

  meta     <- read_csv(file.path(data_dir, "IDEAS_metadata.csv"), show_col_types = FALSE) %>%
    filter(site == site_id)
  new_data <- read_csv(file.path(data_dir, "IDEAS_CT_lh.csv"), show_col_types = FALSE) %>%
    inner_join(meta, by = "SubjectID")

  # The normative model was fitted on log10-transformed values
  training_data[[region]] <- log10(training_data[[region]])
  new_data[[region]]      <- log10(new_data[[region]])

  controls <- filter(new_data, group == control_group)
  patients <- filter(new_data, group == patient_group)

  sample_sizes <- n_min:nrow(controls)

  # One bootstrap iteration for a given control sample size: returns Cohen's d
  # and the individual z-scores of the patients
  run_one <- function(n) {
    boot_controls <- slice_sample(controls, n = n, replace = TRUE)
    z <- run_gamlss_new_all_zscore(
      model, bind_rows(boot_controls, patients), region, training_data,
      return_NM_zscores = FALSE
    )$zscores
    z_patients <- z[z$group == patient_group, ]
    list(
      d = cohen.d(z_patients[[region]], z[[region]][z$group == control_group])$estimate,
      z = tibble(SubjectID = z_patients$SubjectID, z = z_patients[[region]])
    )
  }

  # Results are saved after every sample size (the z-scores in one file per
  # size, the effect sizes in the combined effects table), so finished sizes are
  # kept if the run is interrupted (the loop recomputes every size when started again)
  sim_dir <- file.path(subsample_dir, paste0("subsampling_", region))
  dir.create(sim_dir, showWarnings = FALSE, recursive = TRUE)

  effects_list <- list()
  t_start <- Sys.time()

  for (n in sample_sizes) {
    z_file <- file.path(sim_dir, sprintf("zscores_n%04d.csv", n))

    set.seed(seed + n)
    boot   <- lapply(seq_len(n_boot), function(i) run_one(n))
    cohend <- vapply(boot, function(b) b$d, numeric(1))

    # Effect-size table that the rest of the script starts from: rewritten with
    # all sample sizes finished so far
    effects_list[[length(effects_list) + 1]] <-
      tibble(sample_n = n, iteration = seq_len(n_boot), cohend_all = cohend)
    write_csv(bind_rows(effects_list), effects_file)

    # Individual patient z-scores of every bootstrap iteration at this sample size
    bind_rows(lapply(seq_along(boot), function(i) {
      mutate(boot[[i]]$z, sample_n = n, iteration = i, .before = 1)
    })) %>%
      write_csv(z_file)

    message(sprintf("n = %d done (%d of %d) | elapsed %.1f min",
                    n, match(n, sample_sizes), length(sample_sizes),
                    as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
}

# ---- z-score files (starting point without the model) ----------------------

zscore_files <- list.files(paste0(subsample_dir, "/subsampling_", region), pattern = "^zscores_n[0-9]+\\.csv$",
                           full.names = TRUE)
stopifnot(length(zscore_files) > 0)

zscores_all <- bind_rows(lapply(zscore_files, read.csv))

n_max <- max(zscores_all$sample_n)

# ---- Summaries -------------------------------------------------------------

# Reference interval of every patient: 2.5th to 97.5th percentile of the
# z-scores at the largest sample size
reference <- zscores_all %>%
  filter(sample_n == n_max) %>%
  group_by(SubjectID) %>%
  summarise(lower = quantile(z, 0.025, na.rm = TRUE),
            upper = quantile(z, 0.975, na.rm = TRUE),
            .groups = "drop")

# % of the z-scores within the reference interval, per patient and sample size,
# then averaged over the patients
pct_patient <- zscores_all %>%
  inner_join(reference, by = "SubjectID") %>%
  group_by(sample_n, SubjectID) %>%
  summarise(props = 100 * mean(between(z, lower, upper), na.rm = TRUE),
            .groups = "drop")

pct_within <- pct_patient %>%
  group_by(sample_n) %>%
  summarise(props = mean(props), .groups = "drop")

write_csv(pct_within, file.path(subsample_dir, paste0("individual_pct_within_", region, ".csv")))

# ----  zscore figure ----------------------------------------------------------------

plot_theme <- theme(text = element_text(size = text_size))

p_individual <- ggplot(pct_patient, aes(x = sample_n, y = props)) +
  geom_point(colour = "grey50") +
  labs(x = labels$x_n, y = labels$y_zscore) +
  theme_minimal() + plot_theme

ggsave(file.path(figure_dir, paste0("individual_zscore_stability_", region, ".pdf")),
       p_individual, height = fig_size, width = fig_size)


# ---- Effect-size table (starting point without the model) -------------------

effects_all <- read_csv(effects_file, show_col_types = FALSE)

n_max     <- max(effects_all$sample_n)
example_n <- c(10, 30, n_max)

# ---- Summaries -------------------------------------------------------------

proportion_within <- effects_all %>%
  group_by(sample_n) %>%
  summarise(
    props = 100 * mean(between(cohend_all, ci_limits[["lower"]], ci_limits[["upper"]]),
                       na.rm = TRUE),
    .groups = "drop"
  )

# Per-sample-size mean +/- 3 SD, used to trim extreme outliers in the density plot
mean_estimates <- effects_all %>%
  group_by(sample_n) %>%
  summarise(mean = mean(cohend_all, na.rm = TRUE),
            std  = sd(cohend_all,   na.rm = TRUE),
            .groups = "drop") %>%
  mutate(min = mean - 3 * std, max = mean + 3 * std)

# ---- Effect figures ---------------------------------------------------------------

plot_theme <- theme(text = element_text(size = text_size))

p_proportion <- ggplot(proportion_within, aes(x = sample_n, y = props)) +
  geom_point() +
  stat_smooth(method = "loess", formula = y ~ x, colour = "black") +
  labs(x = labels$x_n, y = labels$y_prop) +
  theme_minimal() + plot_theme

ggsave(file.path(figure_dir, paste0("subsampling_cohensd_proportions_", region, ".pdf")),
       p_proportion, height = fig_size, width = fig_size)

# One density plot per example sample size, all on the same x- and y-axis.
# y_limits = NULL lets ggplot choose the range (used to find the common maximum).
density_plot <- function(n, colour, x_limits, y_limits = NULL) {
  effects_all %>%
    filter(sample_n == n) %>%
    ggplot(aes(x = cohend_all)) +
    geom_density(fill = colour, alpha = 0.3) +
    geom_vline(xintercept = ci_limits) +
    scale_x_continuous(limits = x_limits) +
    scale_y_continuous(limits = y_limits,
                       breaks = function(limits) seq(0, floor(limits[2]))) +  # whole numbers only
    labs(title = paste("n =", n), x = labels$x_d, y = labels$y_density) +
    theme_classic() + plot_theme
}

# Two versions of the x-axis:
#   trimmed   - drops extreme outliers (> 3 SD from the mean at the respective
#               sample size, taken over all sample sizes)
#   fullrange - spans all estimates of the example sample sizes
x_limits <- list(
  trimmed   = c(min(mean_estimates$min), max(mean_estimates$max)),
  fullrange = range(effects_all$cohend_all[effects_all$sample_n %in% example_n], na.rm = TRUE)
)

for (version in names(x_limits)) {
  # Common y-axis: the highest density over the three plots, rounded up
  peak <- sapply(seq_along(example_n), function(i) {
    p <- density_plot(example_n[i], palette_n[i], x_limits[[version]])
    max(suppressWarnings(ggplot_build(p))$data[[1]]$y)
  })
  y_limits <- c(0, ceiling(max(peak)))

  for (i in seq_along(example_n)) {
    ggsave(
      file.path(figure_dir, sprintf("subsampling_density_n%d_%s_%s.pdf",
                                    example_n[i], version, region)),
      density_plot(example_n[i], palette_n[i], x_limits[[version]], y_limits),
      height = fig_size, width = fig_size
    )
  }
}

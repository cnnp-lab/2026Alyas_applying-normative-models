##### Comparison of normative modelling platforms: 7 separate figures #####
#
# A) Regional z-scores of one individual (sub-208) as brain maps, one per platform
#    (PCN Toolkit, Brain MoNoCle, Centile Brain), on a common colour scale
# B) Regional z-scores of this individual: PCN Toolkit and Centile Brain against
#    Brain MoNoCle (2 figures)
# C) Regional case-control effect sizes (Cohen's d, one per region, computed from the
#    z-scores): PCN Toolkit and Centile Brain against Brain MoNoCle, left MTLE
#    patient group (the group of the example individual) vs healthy controls (2 figures)
#
# Inputs : platform tables in results/platform_comparison/
#            PNCToolkit_processed.csv, BrainMonocle_new_processed.csv,
#            CentileBrain_processed.csv   (z-scores of all subjects)
# Outputs: figures/platform_comparison/*.pdf (7 separate figures)
#            brainmap_<platform>.pdf                  (A, 3 figures)
#            zscores_<platform>_vs_MoNoCle.pdf        (B, 2 figures)
#            effectsizes_<platform>_vs_MoNoCle.pdf    (C, 2 figures)
#
# Where the input tables come from: the IDEAS data (data/IDEAS_CT_lh.csv,
# IDEAS_CT_rh.csv, IDEAS_metadata.csv) were run through each of the three online
# platforms (PCN Toolkit, Brain MoNoCle, Centile Brain), and the z-scores they
# returned were processed into one table per platform, with one row per subject
# (SubjectID, group, ...) and one column per region (lh_/rh_<region>).
# These tables are provided in results/platform_comparison/, so the figures can be
# made without running any platform.
#
# Set the path below to point to the project folder.


library(dplyr)
library(tidyr)
library(ggplot2)
library(ggseg)
library(effsize)

# ---- Configuration ---------------------------------------------------------

# Paths
project_dir <- "path/to/project/directory" # path to project directory

results_dir <- file.path(project_dir, "results/platform_comparison")
figure_dir  <- file.path(project_dir, "figures/platform_comparison")
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)

# Input files
z_files <- c(PNC     = "PNCToolkit_processed.csv",
             Monocle = "BrainMonocle_new_processed.csv",
             Centile = "CentileBrain_processed.csv")

# Group labels for the effect sizes (patients minus controls)
patient_group <- "MTLE_left"
control_group <- "HC"

# Example individual
selected_id <- "sub-208"

# Plotting
platform_names <- c(PNC = "PCN Toolkit", Monocle = "Brain MoNoCle", Centile = "Centile Brain")
file_names     <- c(PNC = "PCNToolkit",  Monocle = "BrainMoNoCle",  Centile = "CentileBrain")
z_limit      <- 3      # colour scale of the brain maps and the z-score scatter plots
text_size    <- 12
fig_size     <- 5
point_size   <- 2.5



# ---- Helper functions ------------------------------------------------------

# z-scores of the selected individual in long format: Region, z
individual_z <- function(file) {
  z <- read.csv(file.path(results_dir, file), check.names = FALSE) %>%
    filter(SubjectID == selected_id)
  stopifnot(nrow(z) == 1)
  z %>%
    select(matches("^(lh|rh)_"), -contains("Mean")) %>%
    pivot_longer(everything(), names_to = "Region", values_to = "z")
}

# Regional Cohen's d of one platform's z-score table: patient group minus control
# group (negative = patients lower), one value per region.
regional_effects <- function(file) {
  z <- read.csv(file.path(results_dir, file), check.names = FALSE)
  z %>%
    filter(group %in% c(patient_group, control_group)) %>%
    select(group, matches("^(lh|rh)_"), -contains("Mean")) %>%
    pivot_longer(-group, names_to = "Region", values_to = "z") %>%
    group_by(Region) %>%
    summarise(d = cohen.d(z[group == patient_group], z[group == control_group],
                          na.rm = TRUE)$estimate,
              .groups = "drop")
}

# Brain map of z-scores for one individual (long format: Region, z).
# Same function as in mismatching.R (ggseg 1.x: ggseg() with stacked hemispheres).
plot_zscore_brain_map <- function(data, title, limit = z_limit, metric_name = "z-score") {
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

# Scatter plot of one platform against Brain MoNoCle: lines at 0, dashed identity
# line and the correlation. With `fill = TRUE` the points are coloured by the
# x value on the z-score scale (used for the z-score plots).
plot_comparison <- function(data, x_lab, y_lab, limit, breaks, fill = FALSE) {
  r <- cor(data$x, data$y)
  
  p <- ggplot(data, aes(x = x, y = y)) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    geom_abline(linetype = "longdash", colour = "darkgrey", linewidth = 0.5)
  
  if (fill) {
    p <- p +
      geom_point(aes(fill = x), shape = 21, colour = "grey30", size = point_size, stroke = 0.4) +
      scale_fill_gradient2(high = "#b2182b", mid = "white", low = "#2166ac",
                           limits = c(-z_limit, z_limit), oob = scales::squish, guide = "none")
  } else {
    p <- p + geom_point(shape = 16, colour = "black", size = point_size)
  }
  
  p +
    annotate("text", x = -Inf, y = Inf, hjust = -0.3, vjust = 1.6,
             label = sprintf("r = %.2f", r), size = 4.2) +
    scale_x_continuous(breaks = breaks) +
    scale_y_continuous(breaks = breaks) +
    coord_equal(xlim = c(-limit, limit), ylim = c(-limit, limit)) +
    labs(x = x_lab, y = y_lab) +
    theme_classic() +
    theme(text = element_text(size = text_size),
          axis.text = element_text(colour = "black"))
}


# ---- A) Brain maps of the example individual -------------------------------

z_long <- lapply(z_files, individual_z)

# regions present in all three platforms
regions <- Reduce(intersect, lapply(z_long, `[[`, "Region"))
message(length(regions), " regions in common")
z_long <- lapply(z_long, function(z) filter(z, Region %in% regions))

plots_A <- lapply(names(z_long), function(platform) {
  plot_zscore_brain_map(z_long[[platform]], paste0(platform_names[[platform]], ": Subject 1"))
})
names(plots_A) <- names(z_long)

for (platform in names(plots_A)) {
  ggsave(file.path(figure_dir, paste0("brainmap_", file_names[[platform]], ".pdf")),
         plots_A[[platform]], height = fig_size, width = fig_size)
}


# ---- B) Regional z-scores of the individual, platform vs Brain MoNoCle -----

z_range <- ceiling(max(abs(unlist(lapply(z_long, `[[`, "z")))))
limit_z <- max(z_range, 3)

plots_B <- lapply(c(PNC = "PNC", Centile = "Centile"), function(platform) {
  data <- inner_join(z_long$Monocle, z_long[[platform]], by = "Region",
                     suffix = c("_x", "_y")) %>%
    rename(x = z_x, y = z_y)
  
  plot_comparison(data,
                  x_lab = "Brain MoNoCle regional z-scores",
                  y_lab = paste(platform_names[[platform]], "regional z-scores"),
                  limit = limit_z, breaks = seq(-limit_z, limit_z, by = 1), fill = TRUE)
})

for (platform in names(plots_B)) {
  ggsave(file.path(figure_dir, paste0("zscores_", file_names[[platform]], "_vs_MoNoCle.pdf")),
         plots_B[[platform]], height = fig_size, width = fig_size)
}


# ---- C) Regional effect sizes, platform vs Brain MoNoCle -------------------

# one Cohen's d per region and platform, computed from the z-scores
effects <- lapply(z_files, regional_effects)

limit_d <- ceiling(max(abs(unlist(lapply(effects, `[[`, "d")))) / 0.2) * 0.2

plots_C <- lapply(c(PNC = "PNC", Centile = "Centile"), function(platform) {
  # regions present in both platforms
  data <- inner_join(effects$Monocle, effects[[platform]], by = "Region",
                     suffix = c("_x", "_y")) %>%
    rename(x = d_x, y = d_y)

  plot_comparison(data,
                  x_lab = "Brain MoNoCle regional effect sizes",
                  y_lab = paste(platform_names[[platform]], "regional effect sizes"),
                  limit = limit_d, breaks = c(-0.4, 0, 0.4))
})

for (platform in names(plots_C)) {
  ggsave(file.path(figure_dir, paste0("effectsizes_", file_names[[platform]], "_vs_MoNoCle.pdf")),
         plots_C[[platform]], height = fig_size, width = fig_size)
}



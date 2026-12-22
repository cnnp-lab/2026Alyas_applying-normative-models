# Applying Normative Models in Structural Neuroimaging: A Practical Guide for Researchers

Code to reproduce the analyses of "Applying Normative Models in Structural Neuroimaging: A Practical Guide for Researchers" (2026, 
https://doi.org/10.48550/arXiv.2509.07237).

The analyses use a normative model of cortical thickness (GAMLSS, SHASHo2 family),
applied to the IDEAS dataset (patients with left mesial temporal lobe epilepsy,
`MTLE_left`, and healthy controls, `HC`). The model is also available as
a web app, Brain MoNoCle: <https://cnnplab.shinyapps.io/BrainMoNoCle/>.

Three analyses are included:

| Script | Question |
|---|---|
| `script/mismatching.R` | How much do z-scores and effect sizes change when the calibration controls are mismatched to the patients in age, sex, or site? |
| `script/subsampling.R` | How does the number of healthy controls used for site calibration affect the estimated case-control effect size and the individual z-scores? |
| `script/platform_comparing.R` | How do z-scores and effect sizes compare between three platforms (PCN Toolkit, Brain MoNoCle, Centile Brain)? |

`script/apply_model.R` holds the function that calibrates the model to a site and returns
z-scores. It is used by the first two scripts only when the model is available (see below).

## Running the code without the normative model

**The normative model and its training data are not distributed with this code.**
Every script can nevertheless be run from the saved result tables in `results/`, and
gives the same figures and tables as when the model is run:

- `subsampling.R`: set `run_simulation <- FALSE` (default).
- `mismatching.R`: set `run_model <- FALSE` (default).
- `platform_comparing.R`: always runs from the saved tables.

The header of each script lists exactly which files it needs in each mode, and how
the tables were made. New data can be z-scored with the web app linked above. For the
mismatch analysis, the tables to upload for each condition are in `data/mismatch/`;
the header of `mismatching.R` explains how to recreate the result tables with the app.

The subsampling simulation itself (1000 bootstrap repetitions for every sample size)
needs the model and is not practical in the web app.

## Requirements

- R version 4.4.1 with the packages `dplyr`, `readr`, `tidyr`, `ggplot2`, `effsize` and `ggseg`.
- `ggseg` version 1.6.5: the brain maps use `ggseg(mapping = ..., position = "stacked")`
  and fail with ggseg 2.x.
- Only with the model: `gamlss` and `gamlss.dist`.

## How to run

1. Set `project_dir` at the top of each script to the path of this folder.
2. Run the scripts in any order; they are independent.

## Reproducibility

- Seeds are set in the scripts (the bootstrap iterations within a sample size follow one random
  stream, so they differ from each other but are reproducible).
- The tables in `results/` were made with the full run of the scripts, and the figures are
  made from them.
- `mismatching.R` has `save_selection_tables`, which rewrites the tables in
  `data/mismatch/`. It is `FALSE` by default.

## Data

Data used is the publicly released IDEAS (Imaging Database for Epilepsy And Surgery) dataset 
of individuals with medically refractory focal epilepsy and healthy controls.
They are not covered by the licence of the code in this repository. If you use them, please 
follow the terms of the IDEAS release (https://www.cnnp-lab.com/ideas-data) and cite 
Taylor et al. (2025), Epilepsia 66(2):471–481, https://doi.org/10.1111/epi.18192.

We use regional cortical thickness estimates and focus on individuals diagnosed with left-onset mesial temporal lobe epilepsy.
Ages are given in 5-year bins in the public release.

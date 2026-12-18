# Testing the Multivariate Observer Effects Framework
## Collaborators
The primary author(s) responsible for maintaining this repository are:
* Craig H. Faunce (craig.faunce@noaa.gov)
* Geoff Mayhew (geoff.mayhew@noaa.gov)
* Debra Duarte (debra.duarte@noaa.gov)


# Description
Addressing observer effects, wherein the act of observation has influence on the phenomenon being observed, is of great importance to science because its presence indicates that the results from data collected from observation (the sample) are biased and cannot be used to infer the properties of unobserved nature (the population). The presence of an observer effect in partial coverage fisheries means that the data from monitored trips (the sample) are not representative of the entire fleet (the population), and this bias can have broad implications to catch accounting and stock assessments.

Analysts of the Fisheries Monitoring and Analysis Division (AFSC) have developed a model-based method to test for observer effects in the catch of multiple species from the partial coverage fleet (Appendix A; NMFS and AKRO, [2025](https://meetings.npfmc.org/CommentReview/DownloadFile?p=0fbf1a38-b5bf-4029-9dbc-6c009dc7ab38.pdf&fileName=2024%20Observer%20Program%20Annual%20Report.pdf). The method tests different multivariate generalized linear models (MvGLM) with permutation to evaluate the similarity of species abundances from landed catch between trips that were monitored with EM or observers and those that were not. Because the method employs a MvGLM to detect observer effects, it is abbreviated for convenience as MOE (Multivariate Observer Effects), and the model as mvglm_obs.

Despite its development, the relative performance of the method has not been tested. Its relative gains over other methods are based solely on reported advantages from other sources used in its development (Wharton et al. [2012](https://besjournals.onlinelibrary.wiley.com/doi/10.1111/j.2041-210X.2011.00127.x)).  

# Purpose
The work aims to iterate the work of Duerte and Cadrin [(2004)](https://doi.org/10.1016/j.fishres.2024.107000) to include MOE in its evalution of the relative performance of methods used to measure observer effects in fisheries.

The repo [mvobservr](https://github.com/noaa-afsc/mvglm-obs#) associated with conducting MOE will be used to source the most up to date code for this project.

# Installing required packages

Install the following R packages before running the scripts. Note that `R.utils` is not part of base R and is not installed as a dependency of the other packages. It is used by `functions/MvGLMgllvm.R` (via `R.utils::withTimeout()`), which is sourced by `false_positive_test.R`, `final_comparisons_simulations.R` and `six_panel_plot.R`. If it is missing, every gllvm result silently comes back as `NA`.  Similarly `pak` is used to install the mvobservr package.

```r
install.packages(c("pak", "tidyverse", "mgcv", "glmmTMB", "gllvm", "lme4", "tweedie", "future", "furrr", "progressr", "vegan", "R.utils", "broom", "flextable", "officer", "ggbreak", "readxl"))
pak::pak("noaa-afsc/mvobservr")
```

# Repository contents

All scripts are run from the project root (open `mvobservr-testbench.Rproj`, or set the working directory to the repository folder) because file paths are relative. Outputs are written to `output_data/` (intermediate `.Rdata` files) and `figures/` (figures and tables). Neither folder contains results in a fresh clone, because these file types are excluded by `.gitignore`.

| File | What it does | Manuscript output |
|---|---|---|
| [final_comparisons_simulations.R](final_comparisons_simulations.R) | Simulates two-species trip-sets across five Berger-Parker dominance levels at one observer-effect (bias) level, runs all ten tests, and saves `output_data/alltests_2spp_oe{bias}_cov25_set{set}.Rdata`. | Input to Figure 1 |
| [final_comparisons.Rmd](final_comparisons.Rmd) | Loads every `alltests_2spp_oe*` file in `output_data/`, summarizes how far simulated dominance drifted from the target, and plots the power of each test. | Figure 1 |
| [false_positive_test.R](false_positive_test.R) | Simulates trip-sets with no bias (false positive test, BP = 0.5), runs all tests including the latent-variable variants, records run times, and saves `output_data/alltests_falsepos_set_{set}.Rdata`. | Input to Figure 2 and Table 1 |
| [false_positive_test_tables_figures.R](false_positive_test_tables_figures.R) | Loads every `alltests_falsepos_set_*` file, calculates false positive rates (exact binomial tests and a bootstrap), and builds the false positive figure and the run time table. | Figure 2 (`figures/false_positive_plot.png`) and Table 1 (`figures/Runtime_Table.docx`). `figures/ci_plot.png` is also created but is not used in the manuscript. |
| [six_panel_plot.R](six_panel_plot.R) | Sensitivity analysis. Varies six simulation parameters one at a time, tests PERMANOVA and the three MvGLMs, and plots the power for each. See "Figure 3" below for the file name and how to run it. | Figure 3 (`figures/power_analysis_plot.png`) |
| [permutation_investigation.R](permutation_investigation.R) | Fits the mvobservr model to simulated trip-sets using 15 to 5,000 permutations to show how the p-value stabilizes as the number of permutations increases. Self-contained. | Figure S2 |
| [tweedie_glm_for_real_data.Rmd](tweedie_glm_for_real_data.Rmd) | Fits Tweedie GLMs to total trip biomass from real fisheries data to estimate the power (p), dispersion (phi), and mean (mu) parameters used to choose the simulation values. **Cannot be run by reviewers; see "Confidential data" below.** | Figure S1 |
| `functions/` | Helper functions sourced by the scripts above (details below). | |
| `output_data/` | Receives all `.Rdata` outputs of the scripts. | |
| `figures/` | Receives all figures and tables. | |

The helper functions in `functions/` are: `runTandFtests.R` (t-test and F-test), `perm_fxn.R` (univariate permutation test), `runGLM.R` (univariate Tweedie GLM with a likelihood ratio test), `TripletAnalysis.R` and `triplet_stats.R` (Kolmogorov-Smirnov and bootstrapped median tests on triplets of trips), `MvGLMglmm.R` (MvGLM with glmmTMB), and `MvGLMgllvm.R` (MvGLM with gllvm). The mvobservr MvGLM is called directly from the `mvobservr` package. `functions/README_functions.md` is an earlier copy of this README. Other files in the repository are housekeeping: `.gitignore`, `LICENSE`, the `.Rproj` file, and the secret scanning configuration (`.github/workflows/secretScan.yml`, `.gitleaks.toml`).

## How the files relate

The simulation scripts write their results to `output_data/`, and a separate script or notebook reads those files to make the figure. The last two scripts do not depend on the others.

```mermaid
flowchart LR
  A[final_comparisons_simulations.R] --> B[(output_data: alltests_2spp_oe*)] --> C[final_comparisons.Rmd] --> F1[Figure 1]
  D[false_positive_test.R] --> E[(output_data: alltests_falsepos_set_*)] --> G[false_positive_test_tables_figures.R] --> F2[Figure 2 and Table 1]
  H[six_panel_plot.R] --> I[(output_data: param_plot_set*)] --> H
  H --> F3[Figure 3]
  K[tweedie_glm_for_real_data.Rmd] --> F4[Figure S1]
  J[permutation_investigation.R] --> F5[Figure S2]
```

All of the simulation and test scripts use the functions in `functions/`, and all of them need the `mvobservr` package.

# Replicating the results

The full analyses are computationally heavy. We ran them on Google Cloud Workstations (16 vCPUs, 64 GB RAM). The mvobservr model alone averaged about 31 seconds per trip-set when run on 14 cores (Table 1), so a single batch of 500 trip-sets takes several hours. To check that the code runs from start to finish, reduce `n_samples_per_level` (and, if you wish, `nperm`) at the top of each simulation script. Results will then differ from the manuscript.

## Figure 1: power by observer effect and dominance

`final_comparisons_simulations.R` was **not** run once. It was run six separate times, each on its own Google Cloud Workstation, once for every combination of `set_number` (1 or 2, which selects the random seed) and bias level (`bias <- c(0, -0.10)`, `c(0, -0.25)`, and `c(0, -0.40)`, which reduce species 2 on observed trips by 10%, 25%, and 40%; species 1 is never biased). Each run simulates 100 trip-sets for each of five dominance levels. To replicate what we did:

1. Set `set_number <- 1` and `bias <- c(0, -0.10)` at the top of the script and run it.
2. Repeat for the other five combinations (set 1 with -0.25 and -0.40; set 2 with -0.10, -0.25, and -0.40).
3. Knit or run `final_comparisons.Rmd`. It reads every `alltests_2spp_oe*` file it finds in `output_data/`, so it will also work (with fewer trip-sets per point) if only some of the six runs are available. With all six files, there are 200 trip-sets per dominance and bias level, which is what the manuscript shows.

## Figure 2 and Table 1: false positive rate and run times

Run `false_positive_test.R` for `set_number` 1 to 6 (500 trip-sets each, 3,000 in total), then run `false_positive_test_tables_figures.R`. `set_number` only changes the random seed and the output file names; it does not change how many cores are used. The glmmTMB and gllvm run times in Table 1 come from two configurations, and the run time script labels them from the file names (`alltests_falsepos_set_1.Rdata` and `_2` are "multi core", sets 3 to 6 are "single core"):

- **Sets 1 and 2 (multi core):** trip-sets were fitted one at a time and TMB used its default multithreading within each model fit.
- **Sets 3 to 6 (single core):** TMB was limited to one thread per fit (`TMB::openmp(n = 1)`), and trip-sets were spread across parallel workers (`future`/`furrr`, `multisession`) for the glmmTMB model with a latent variable and both gllvm models.

The script as shipped is the sets 3 to 6 configuration. To reproduce sets 1 and 2, follow the two "Configuration switch" comments in `false_positive_test.R`: comment out the two `TMB::openmp` lines, and use `plan(sequential)` in place of `plan(multisession)`. The mvobservr permutation test uses multiple cores (`nCores = parallel::detectCores() - 2`) for every set. In the manuscript the Word table was reordered by hand after it was exported.

## Figure 3: six-panel sensitivity plot

The file is named `six_panel_plot.R` because the figure it makes has six panels, one for each simulation parameter that was varied: the number of observed trips, the Tweedie mean multiplier (mu), the total number of trips, the Tweedie dispersion (phi), the total biomass, and the Tweedie power (p).

Run the whole script from top to bottom. The first part simulates one batch (`set_number`) and saves `output_data/param_plot_set{set_number}.Rdata`. The part beginning "Quick load and figure generation" then reads in every `param_plot_set*.Rdata` file in `output_data/` and draws the figure, so the figure is built from the saved files, not from the objects in memory. One run gives 50 trip-sets for each parameter level. The manuscript combines four batches (200 per level), made by running the script four times with `set_number <- 1`, `2`, `3`, and `4` (the script ships with `set_number <- 1`; change it to each of 2, 3, and 4 for the remaining runs). The set number determines the random seed, so using the same values reproduces our batches.

Once at least one full run has been completed, the saved files make a "quick load" possible. You can redraw the figure without simulating again by running the packages and settings at the top of the script (down to the definition of `params_to_test`), skipping to "Quick load and figure generation", and running from there to the end. A new user will not have these files until the full script has been run once.

## Figure S2: number of permutations

Run `permutation_investigation.R`. It runs the mvobservr model 900 times (100 trip-sets at each of nine numbers of permutations), saves the results to `output_data/SUPPL_pvals_by_perm.Rdat`, and draws the figure (`suppl_fig_pval`).

## Confidential data: Figure S1 cannot be reproduced by reviewers

`tweedie_glm_for_real_data.Rmd` makes Figure S1. It reads the data from a `source_data/` folder, which is not part of this repository: observer program trip data from Alaska (`1_mvglm_obs_data_segmented.Rdata`) and Northeast landings data (`cams_land_202407_202506.xlsx`). These data are confidential, so we have not provided them. The master copy is stored on Google Drive, and the notebook was run on a local copy of it. Consequently, this notebook will stop with a file-not-found error for a reviewer. It is included so that the method (fitting a Tweedie GLM to total trip biomass for each fishery stratum and extracting p, phi, and mu) can be inspected. The values it produced are the basis for the baseline simulation parameters (p = 1.6, phi = 3). None of the other scripts need these data.
 
# Disclaimer

This repository is a scientific product and is not official communication of the National Oceanic and Atmospheric Administration, or the United States Department of Commerce. All NOAA GitHub project content is provided on an "as is" basis and the user assumes responsibility for its use. Any claims against the Department of Commerce or Department of Commerce bureaus stemming from the use of this GitHub project will be governed by all applicable Federal law. Any reference to specific commercial products, processes, or services by service mark, trademark, manufacturer, or otherwise, does not constitute or imply their endorsement, recommendation or favoring by the Department of Commerce. The Department of Commerce seal and logo, or the seal and logo of a DOC bureau, shall not be used in any manner to imply endorsement of any commercial product or activity by DOC or the United States Government.

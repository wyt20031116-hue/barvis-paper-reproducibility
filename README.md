# Reproducibility materials for barvis

This repository contains the R scripts, saved model results, and figures for the paper on bar-based visualizations of treatment ranking probabilities in network meta-analysis (NMA), by Yutong Wu, Audrey Béliveau, and Matthias Schonlau.

The paper compares bar-based ridgeline and violin plots with rankograms and stacked bar charts using two published NMA examples. The `barvis` R package is maintained separately at [wyt20031116-hue/barvis](https://github.com/wyt20031116-hue/barvis).

## Repository structure

```text
data/
  gemtc_model_result.rds
  gemtc_treatments.rds
scripts/
  generate_Ramsberg2012_model_data.R
  Figure_Comparison.R
figures/
  LuAdes/
  Ramsberg/
results/
  Figure_Dimensions.csv
  MCMC_diagnostics.csv
  model_session_info.txt
```

- [data/](data/) contains the fitted Ramsberg model (including its input network and posterior samples) and the treatment ID-to-name mapping used in the figures.
- [scripts/](scripts/) contains the model-fitting and figure-generation code.
- [figures/](figures/) contains the four PDF figures for each dataset.
- [results/](results/) records the MCMC diagnostics, model-fitting software versions, and figure dimensions.

## Software requirements

Install [R](https://www.r-project.org/) and [JAGS](https://mcmc-jags.sourceforge.io/) before installing the R packages below. JAGS is required for fitting the Bayesian NMA model with `gemtc`.

```r
install.packages(c("gemtc", "netmeta", "ggplot2", "gridExtra", "coda", "remotes"))

# Additional packages for refitting the Ramsberg model from the source data:
install.packages(c("nmadb", "tidyverse"))
```

Install the development version of `barvis` from its separate GitHub repository. The following command pins installation to the current package snapshot at the time this README was prepared; the exact snapshot originally used to generate the committed figures was not recorded separately.

```r
remotes::install_github(
  "wyt20031116-hue/barvis",
  ref = "30fbac5e68b4abfe6c577adcfb6af4a2ee21dbcc",
  upgrade = "never"
)
```

Access to private repositories requires GitHub authorization.

The original Ramsberg model-fitting session used R 4.6.0, gemtc 1.1-2, coda 0.19-4.1, nmadb 1.2.0, and rjags 4-17. The full session record is available in [model_session_info.txt](results/model_session_info.txt). This session also recorded netmeta 3.7-0 and ggplot2 4.0.3. Matching software versions is recommended when refitting models or comparing output.

## Data sources

### Lu-Ades smoking cessation dataset

The Lu-Ades example contains four treatments. The figure-generation script uses the posterior samples distributed with the `gemtc` package:

```r
result_luades <- readRDS(
  system.file("extdata/luades-smoking-samples.rds", package = "gemtc")
)
```

No model refitting or separate data download is needed for this example.

### Ramsberg et al. (2012) antidepressant dataset

The Ramsberg remission dataset contains 87 studies and 17 treatments. The model-fitting script retrieves the NMA database record using `nmadb::readByID(501376)`, constructs arm-level remission data, and checks the treatment mapping and network structure.

A copy of the previously fitted model and the treatment mapping is supplied in [data/](data/), so the figures can be generated without downloading the database or rerunning MCMC.

## Reproducing the figures from the saved posterior samples

Clone or download this repository and open R in its root directory. This is the recommended route for reproducing the figures from the original posterior draws.

The current scripts retain the authors' local output paths. Before running [Figure_Comparison.R](scripts/Figure_Comparison.R), replace the definitions of `output_dir` (Section 1) and `ramsberg_source` (Section 11) with:

```r
output_dir <- file.path("reproduced", "figures")
ramsberg_source <- "data"
```

Keep each definition in its original section. Remove the trailing comma after `spacing = 0.75` in the Lu-Ades `bar_ridge()` call (Section 9). On systems other than macOS, omit the final `system2("open", ...)` command, which only opens the output folder.

Then run:

```r
source("scripts/Figure_Comparison.R")
```

The script computes posterior ranking probabilities, orders the treatments by decreasing SUCRA (surface under the cumulative ranking curve), and generates four figures for each dataset. Rank 1 denotes the most favorable treatment rank. The Ramsberg script also checks that the ranking probabilities calculated from the same posterior draws by gemtc and netmeta agree to numerical tolerance.

The generated PDFs, figure dimension summary, and plotting session information are written under the specified output directory. The already committed figures are retained in [figures/](figures/).

All eight figures use a 9 × 6 inch PDF canvas (54 square inches). This ensures equal physical figure size, not necessarily identical internal plotting-panel areas.

| Visualization | Lu-Ades | Ramsberg |
| --- | --- | --- |
| Stacked bar chart | barvis | gemtc |
| Rankogram | barvis | netmeta |
| Bar-based ridgeline | barvis | barvis |
| Bar-based violin | barvis | barvis |

## Refitting the Ramsberg model (optional)

The [generate_Ramsberg2012_model_data.R](scripts/generate_Ramsberg2012_model_data.R) script downloads the source dataset, constructs the NMA model, fits it with JAGS, saves the posterior draws and treatment mapping, and calculates convergence diagnostics.

Before running this script, change its `project_dir` definition to a separate output directory, for example:

```r
project_dir <- file.path("reproduced", "ramsberg_model")
```

This avoids overwriting the saved results used for the paper. Run from the repository root:

```r
source("scripts/generate_Ramsberg2012_model_data.R")
```

The model settings are:

| Setting | Value |
| --- | --- |
| Model | Fixed-effect consistency model |
| Likelihood and link | Binomial, logit |
| MCMC chains | 4 |
| Adaptation iterations per chain | 5,000 |
| Additional burn-in iterations per chain | 0 |
| Sampling iterations per chain | 20,000 |
| Thinning interval | 4 |
| Retained draws per chain | 5,000 |
| Total retained posterior draws | 20,000 |
| R seed | 20260921 |
| JAGS chain seeds | 20260922–20260925 |

Study-specific baselines and basic treatment effects have normal priors centered at zero with a common prior standard deviation (approximately 19.3 in the saved model). The fitted model stores the actual JAGS code and the exact prior parameter values.

The script reports potential scale reduction factors (PSRFs) and effective sample sizes (ESS). The convergence diagnostics for the saved fit are available in [MCMC_diagnostics.csv](results/MCMC_diagnostics.csv).

To generate figures from a new fit, point `ramsberg_source` in the figure script to the new model directory. Refitting may produce different posterior draws across software versions or platforms even with fixed random seeds. Use the supplied RDS files to reproduce the ranking probabilities underlying the original figures.

## Authors

- Yutong Wu
- Audrey Béliveau
- Matthias Schonlau

University of Waterloo

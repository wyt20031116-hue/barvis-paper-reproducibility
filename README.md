# Reproducibility materials for barviz

This repository contains the R scripts, saved model results, and figures for the paper on bar-based visualizations of treatment ranking probabilities in network meta-analysis (NMA), by Yutong Wu, Audrey Béliveau, and Matthias Schonlau.

The paper compares bar-based ridgeline and violin plots with rankograms and stacked bar charts using two published NMA examples. The `barviz` R package is maintained separately at [wyt20031116-hue/barviz](https://github.com/wyt20031116-hue/barviz).

## Repository structure

```text
data/
  Ramsberg2012_TableS2.doc
  Ramsberg2012_TableS2.csv
  nmadb_Ramsberg2012_record.rds
  gemtc_arm_data.csv
  gemtc_model_result.rds
  gemtc_treatments.rds
scripts/
  verify_Ramsberg2012_data.R
  generate_Ramsberg2012_model_data.R
  Figure_Comparison.R
figures/
  LuAdes/
  Ramsberg/
results/
  Figure_Dimensions.csv
  MCMC_diagnostics.csv
  model_session_info.txt
  figure_session_info.txt
```

- [data/](data/) contains the published Ramsberg Table S2 (Word and CSV), the archived Ramsberg database record, the prepared arm-level CSV, the original fitted model (including its input network and posterior samples), and the treatment ID-to-name mapping used in the figures.
- [scripts/](scripts/) contains the data-verification, model-fitting, and figure-generation code.
- [figures/](figures/) contains the four PDF figures for each dataset.
- [results/](results/) records the MCMC diagnostics, model-fitting software versions, and figure dimensions.

## Software requirements

Install [R](https://www.r-project.org/) and [JAGS](https://mcmc-jags.sourceforge.io/) before installing the R packages below. The data-verification script only requires base R. JAGS is required for fitting the Bayesian NMA model with `gemtc`; it should also be available when installing/loading the packages used for figure reproduction.

```r
options(timeout = max(600, getOption("timeout")))
install.packages(c("gemtc", "netmeta", "ggplot2", "gridExtra", "coda", "remotes"))

# Additional packages for refitting the Ramsberg model from the source data:
install.packages("tidyverse")
```

Install the development version of `barviz` from its separate GitHub repository. The following command installs the fixed package snapshot for regenerating the revised figures. This snapshot uses `Rank` as the rank-axis title and increases the space above the violin plots to accommodate spacing annotations. The exact package snapshot used to generate the earlier figures was not recorded separately.

```r
remotes::install_github(
  "wyt20031116-hue/barviz",
  ref = "292fe9f121425a149e40858a768626cb99988840",
  upgrade = FALSE
)
```

Both repositories are public. The `nmadb` package and its online database are not required to reproduce either the figures or the Ramsberg model.

The original Ramsberg model-fitting session used R 4.6.0, gemtc 1.1-2, coda 0.19-4.1, nmadb 1.2.0, and rjags 4-17. The full session record is available in [model_session_info.txt](results/model_session_info.txt). This session also recorded netmeta 3.7-0 and ggplot2 4.0.3. The figure-generation session is recorded separately in [figure_session_info.txt](results/figure_session_info.txt). Matching software versions is recommended when refitting models or comparing output.

If CRAN downloads time out, try a working CRAN mirror and a longer timeout, then retry only the missing packages. In particular, `igraph` and `stringi` are transitive dependencies that may need to be installed successfully before figure generation or model refitting. On systems where binary packages are unavailable, source builds may require a compiler and system libraries. Verify that the required namespaces load before proceeding:

```r
required_packages <- c("gemtc", "netmeta", "ggplot2", "gridExtra", "coda", "barviz")
stopifnot(all(vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)))
stopifnot(packageVersion("ggplot2") >= "4.0.0")
# For optional model refitting:
# stopifnot(requireNamespace("tidyverse", quietly = TRUE))
```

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

The remission dataset from [Ramsberg et al. (2012)](https://doi.org/10.1371/journal.pone.0042003) contains 87 studies, 17 treatments, and 174 treatment arms. The original data were retrieved from the NMA database through `nmadb::readByID(501376)` and archived locally at the time of analysis.

The archived database record, [nmadb_Ramsberg2012_record.rds](data/nmadb_Ramsberg2012_record.rds), contains the original study-arm observations and embedded treatment-code mapping. The online database could not be accessed during a later reproducibility check. The model-fitting script therefore reads the archived record directly and performs the original data preparation and validation steps, without requiring a live database connection.

[gemtc_arm_data.csv](data/gemtc_arm_data.csv) contains the prepared arm-level observations (`study`, `treatment`, `responders`, and `sampleSize`). A copy of the original fitted model and the treatment mapping is also supplied in [data/](data/), so the figures can be generated without rerunning MCMC. The prepared CSV is provided for inspection; the model-fitting script starts from the original archived record rather than from the CSV.

The reconstructed arm-level data were verified against both the archived prepared data and the network input stored in the original fitted model. Both comparisons were exact.

The original published arm-level data are available in [Table S2](https://doi.org/10.1371/journal.pone.0042003.s002) of Ramsberg et al. (2012). A copy of the supplementary Word document ([Ramsberg2012_TableS2.doc](data/Ramsberg2012_TableS2.doc)) and its CSV transcription ([Ramsberg2012_TableS2.csv](data/Ramsberg2012_TableS2.csv)) are included in `data/`. We programmatically compared the published treatment identities, sample sizes, remission counts, and within-study treatment pairings with the data retrieved from `nmadb`. All 87 studies and 174 treatment arms matched exactly, after harmonizing treatment names and allowing for differences in study and arm order.

### Verify the published Ramsberg data (optional)

From the repository root, run:

```r
source("scripts/verify_Ramsberg2012_data.R")
```

The [verification script](scripts/verify_Ramsberg2012_data.R) uses only base R. It verifies the archived database observations and treatment mapping against the prepared input, then compares both arms of each study with the CSV transcription of Table S2. It checks treatment identities, sample sizes and remission counts jointly, allowing for differences in study order, arm order and documented treatment-name variants. A successful check confirms 87 uniquely matched studies, 174 treatment arms, 17 treatments, 19,878 patients evaluated and 8,370 patients achieving remission. A study-level crosswalk is written to `reproduced/data_verification/TableS2_study_matches.csv`. No original files are modified. The script verifies the CSV transcription rather than parsing the supplementary Word document directly.

## Reproducing the figures from the saved posterior samples

Clone or download this repository and open R in its root directory. This is the recommended route for reproducing the figures from the original posterior draws.

After installing the pinned package above, restart your R session and confirm that the installed GitHub commit matches the required snapshot. Run [Figure_Comparison.R](scripts/Figure_Comparison.R) from the repository root:

```r
library(barviz)

stopifnot(
  identical(
    unname(utils::packageDescription("barviz", fields = "RemoteSha")),
    "292fe9f121425a149e40858a768626cb99988840"
  )
)

# Confirm that package session metadata can be read.
sessionInfo()

source("scripts/Figure_Comparison.R")
```

If the commit does not match, reinstall the pinned package in a fresh R session (use `force = TRUE` in `remotes::install_github()` if necessary). The package version number alone does not distinguish development snapshots.

The script computes posterior ranking probabilities, orders the treatments by decreasing SUCRA (surface under the cumulative ranking curve), and generates four figures for each dataset. Rank 1 denotes the most favorable treatment rank. The Ramsberg script also checks that the ranking probabilities calculated from the same posterior draws by gemtc and netmeta agree to numerical tolerance.

The script reads the saved Ramsberg model and treatment mapping from `data/`. It writes the newly generated PDFs to `reproduced/figures/LuAdes/` and `reproduced/figures/Ramsberg/`, along with `Figure_Dimensions.csv` and `Session_Info.txt` in `reproduced/figures/`. The original figures in [figures/](figures/) are retained without modification.

The final command opens the output folder only on macOS; no change is needed on other operating systems.

All eight figures use a 9 × 6 inch PDF canvas (54 square inches). This ensures equal physical figure size, not necessarily identical internal plotting-panel areas.

| Visualization | Lu-Ades | Ramsberg |
| --- | --- | --- |
| Stacked bar chart | barviz | gemtc |
| Rankogram | barviz | netmeta |
| Bar-based ridgeline | barviz | barviz |
| Bar-based violin | barviz | barviz |

## Updating the paper figures after a package revision

For maintainers, first regenerate all eight PDFs using the saved posterior samples and the pinned `barviz` snapshot above. No MCMC refitting is required. Review the new PDFs for readable treatment labels, complete arrow annotations, and the expected axis titles before replacing the committed figures.

Six figures use `barviz`; the Ramsberg stacked bar chart and rankograms continue to use `gemtc` and `netmeta`, respectively. The script retains the original treatment ordering, spacing settings, and 9 × 6 inch PDF dimensions.

After a successful run and visual review, copy the eight updated PDFs to their existing locations:

```r
figure_names <- c(
  "01_Stacked_Bar.pdf",
  "02_Rankogram.pdf",
  "03_Ridgeline.pdf",
  "04_Violin.pdf"
)

figure_paths <- file.path(
  rep(c("LuAdes", "Ramsberg"), each = 4),
  rep(figure_names, times = 2)
)

new_files <- file.path("reproduced", "figures", figure_paths)
target_files <- file.path("figures", figure_paths)

stopifnot(all(file.exists(new_files)))
stopifnot(all(file.copy(new_files, target_files, overwrite = TRUE)))

# Keep the software record for figure generation separate from model fitting.
stopifnot(file.copy(
  "reproduced/figures/Session_Info.txt",
  "results/figure_session_info.txt",
  overwrite = TRUE
))
stopifnot(file.copy(
  "reproduced/figures/Figure_Dimensions.csv",
  "results/Figure_Dimensions.csv",
  overwrite = TRUE
))
```

Commit the updated PDFs, figure-generation software record, figure dimensions, and this README to the reproducibility repository. If the plotting script itself has changed, commit it as well. Do not replace the original fitted model, treatment mapping, or model-fitting software record solely because the plotting package has changed.

## Refitting the Ramsberg model (optional)

The [generate_Ramsberg2012_model_data.R](scripts/generate_Ramsberg2012_model_data.R) script reads the archived original database record from `data/nmadb_Ramsberg2012_record.rds`, reconstructs the arm-level data and treatment mapping, constructs the NMA model, fits it with JAGS, saves the posterior draws, and calculates convergence diagnostics. No connection to the online NMA database is needed.

Run from the repository root. The newly fitted model, treatment mapping, input data, convergence diagnostics, and session information are saved under `reproduced/ramsberg_model/`, leaving the original files in `data/` and `results/` unchanged:

```r
source("scripts/generate_Ramsberg2012_model_data.R")
```

We independently fit a Bayesian NMA model to the published arm-level data. The original paper describes the main model structure and the use of uninformative priors, but the exact prior parameters and MCMC settings were not identified in the available materials. This is a reproduction of our own analysis, not an attempt to reproduce the original WinBUGS posterior samples or cost-effectiveness analysis.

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

### Verification against our archived fitted model

After refitting the model, the posterior MCMC sample matrices and the ranking probability matrices can be compared with those from our archived fit (not posterior draws from Ramsberg et al. (2012)):

```r
result_original <- readRDS("data/gemtc_model_result.rds")

result_refitted <- readRDS(
  "reproduced/ramsberg_model/gemtc_model_result.rds"
)

# Compare the posterior MCMC sample matrices.
identical(
  as.matrix(result_original$samples),
  as.matrix(result_refitted$samples)
)

# Compare ranking probabilities using the same rank direction.
P_original <- as.matrix(gemtc::rank.probability(
  result_original,
  preferredDirection = 1
))

P_refitted <- as.matrix(gemtc::rank.probability(
  result_refitted,
  preferredDirection = 1
))

stopifnot(
  setequal(rownames(P_original), rownames(P_refitted)),
  identical(colnames(P_original), colnames(P_refitted))
)

P_refitted <- P_refitted[rownames(P_original), , drop = FALSE]

max(abs(P_original - P_refitted))
mean(abs(P_original - P_refitted))
```

In the authors' validation run, the posterior MCMC sample matrices were identical (`TRUE`), and all 289 posterior ranking probabilities agreed exactly. Both the maximum and mean absolute differences were zero. The refitted model had a maximum PSRF of approximately 1.00057 and a minimum effective sample size of approximately 7,363 across the 16 monitored treatment-effect parameters.

These results demonstrate exact reproduction in the tested software environment. Different R, gemtc, or JAGS versions and platforms may produce different posterior draws even with fixed random seeds. The original fitted model is retained as a reference rather than overwritten by the refitted model.

To generate figures from a new fit, set `ramsberg_source <- file.path("reproduced", "ramsberg_model")` in the figure script before running it again. To reproduce the original paper figures directly, use the supplied fitted model in `data/`.

## Authors

- Yutong Wu
- Audrey Béliveau
- Matthias Schonlau

University of Waterloo

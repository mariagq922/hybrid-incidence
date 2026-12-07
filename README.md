# Estimating incidence from hybrid surveillance studies

This repository contains the code for the manuscript "Comparing existing and novel methods for estimating etiology-specific diarrheal disease incidence in hybrid surveillance studies" by Garcia Quesada et al.

The manuscript compares existing and novel ways to adjust for healthcare seeking, and to estimate uncertainty, in hybrid surveillance studies. It has two parts:

1. **Simulation study.** We simulate hybrid surveillance data (facility-based case surveillance plus a population enumeration and healthcare utilization survey) under ten scenarios. For each scenario we compare (a) bias in estimated incidence across healthcare-seeking adjustment approaches and (b) coverage and width of confidence intervals from bootstrap (Wald and percentile), M-estimation, and Monte Carlo methods.
2. **Application to EFGH.** We apply the same methods to the Enterics for Global Health (EFGH) *Shigella* surveillance study, a recent seven-country hybrid surveillance study that generated incidence estimates of *Shigella* diarrhea among children aged 6–35 months in preparation for vaccine trials.

All incidence estimates are produced for two outcomes: all diarrhea and GEMS-defined moderate-to-severe diarrhea (MSD), labeled `gems_msd = 0` and `gems_msd = 1` in the outputs.

## Repository structure

```
hybrid-incidence/
├── data/                         Fitted models used as simulation inputs (see below)
├── simulation/
│   ├── 0-param-estim.R … 3a-clean-sims.R      Parameter estimation and data simulation
│   ├── 4a-propensity-model-selection/          Group-LASSO propensity model selection (HPC)
│   ├── 4b-conf-ints/                           Incidence and confidence intervals (HPC)
│   ├── 4c-…, 4d-…                              Cleaning results across scenarios
│   ├── 5-manuscript-figures.R                  Manuscript figures
│   ├── 6-supplementary-results.qmd / .pdf      Supplementary tables and figures
│   ├── clean data/                             Cleaned, combined results (inputs to figures)
│   ├── figures/manuscript/                     Manuscript figures (PNG and PDF)
│   └── output/                                 Per-scenario results and LASSO formulas
├── EFGH/                         Real-data application
└── hybrid-incidence.Rproj
```

Paths are resolved with `here::here()` from the project root, so open `hybrid-incidence.Rproj` (or run scripts from the repository root) before running anything.

## Healthcare-seeking adjustment approaches

Incidence is reported at several levels of the surveillance pyramid (`inc_type`): cases enrolled in the study, cases who sought care at study facilities, cases who sought care anywhere, and total ("overall") incidence. Total incidence requires adjusting for healthcare seeking, and the following approaches (`hc_adjustment`) are compared:

| Family | Approaches |
|---|---|
| Healthcare-seeking proportion | Overall (`hc_prop`); stratified by age (`hc_prop_age`); stratified by age and wealth (`hc_prop_age_wealth`) |
| Inverse propensity-score weighting, main-terms model | Untruncated (`ps_weight`); truncated at the 99th / 95th percentile (`ps_weight_trunc99`, `ps_weight_trunc95`); cross-validated truncation (`ps_weight_trunc_cv`) |
| Inverse propensity-score weighting, group-LASSO model | The same four variants with a `_lasso` suffix |

Cross-validated truncation follows Ju, Schwab & van der Laan (2019). The bootstrap produces every approach. M-estimation and Monte Carlo produce the four "core" approaches used for the uncertainty comparison: `ps_weight`, `ps_weight_trunc_cv`, `ps_weight_lasso`, and `ps_weight_trunc_cv_lasso`. For a given simulated dataset, all three methods use the same fixed cross-validated truncation cutoffs.

## Simulation study

### Scripts

| Script | Purpose |
|---|---|
| `0-param-estim.R` | Estimates simulation parameters from EFGH data (requires the EFGH data; not needed to rerun the simulation). |
| `1-sim-param.R` | Sets simulation parameters and loads the fitted models in `data/`. |
| `2-functions.R` | Functions that simulate clusters, households, children, healthcare seeking, *Shigella* infection, and MSD. |
| `3-simulation.R` | Simulates data for each scenario (1,000 simulated datasets per scenario by default) and calls `3a-clean-sims.R`. |
| `3a-clean-sims.R` | Computes true incidence and saves the analysis dataset (`true_inc.RDS`, `obs_df.RDS`) for a scenario. |
| `4a-propensity-model-selection/` | Selects interaction terms for the LASSO propensity-score model in each simulated dataset (cross-validated group LASSO with logistic loss). Has its own [README](simulation/4a-propensity-model-selection/README.md). |
| `4b-conf-ints/` | Estimates incidence and confidence intervals with bootstrap, M-estimation, and Monte Carlo, and summarizes the propensity scores. Has its own [README](simulation/4b-conf-ints/README.md). |
| `4c-clean_bootstrap_hc_adjust_results.R` | Joins bootstrap results to the truth across all scenarios and computes bias, coverage, and width by healthcare-seeking approach. Also combines the propensity-score summaries. |
| `4d-clean_uncertainty_results.R` | Computes per-simulation and summary coverage and width for all four CI methods (bootstrap percentile, bootstrap Wald, M-estimation, Monte Carlo) across scenarios. |
| `5-manuscript-figures.R` | Produces manuscript Figures 1–7 (simulation and EFGH) in `simulation/figures/manuscript/`. |
| `6-supplementary-results.qmd` | Renders the supplementary tables and figures (`6-supplementary-results.pdf`). |

### Scenarios

Each scenario varies the number of cases and/or the level of healthcare seeking at the surveillance site. Simulated data include the surveillance site (`country == 1`, where cases are drawn) and six additional denominator-only sites with different healthcare-seeking levels. The healthcare utilization survey data from all seven sites are used to fit the healthcare-seeking models, while the population denominator is restricted to the surveillance site.

| Scenario | Cases | Healthcare seeking |
|---|---|---|
| `average` | Average | Average |
| `low cases` / `high cases` | Low / high | Average |
| `low careseek` / `high careseek` | Average | Low / high |
| `low cases low careseek`, `low cases high careseek`, `high cases low careseek`, `high cases high careseek` | Low / high | Low / high |
| `high interaction` | Average | Model with tripled stools × wealth interactions, calibrated to the same marginal healthcare seeking |

### Model inputs in `data/`

These are coefficient-only `glm` objects (all patient data removed) used to simulate outcomes:

- `m_prop.Rds`, `m_prop_low.Rds`, `m_prop_high.Rds`, `m_prop_hi_int.Rds`: healthcare-seeking models for the average, low, high, and high-interaction scenarios
- `m_shig.Rds`: *Shigella* attribution model
- `m_msd.Rds`: moderate-to-severe diarrhea model

### How to run

1. **Simulate data.** Open `3-simulation.R` and run the setup code, which sources `1-sim-param.R` and `2-functions.R`. Then run the `run_scenario(...)` line for each scenario you want. Each call writes `obs_df.RDS`, `true_inc.RDS`, and `ultimate_true_inc.RDS` to `simulation/output/simulated datasets/<scenario>/`. This folder is git-ignored because of its size.
2. **Select the LASSO propensity models.** Run the array jobs in `simulation/4a-propensity-model-selection/` (one job per simulated dataset). This writes `simulation/output/model_formulas_by_sim/model_formulas_by_sim_<scenario>.rds`, which the CI step reads. The combined formulas for every scenario are included in the repository.
3. **Estimate incidence and confidence intervals.** Run the array jobs in `simulation/4b-conf-ints/` for bootstrap, M-estimation, Monte Carlo, and the propensity-score summary. Combined results are saved to `simulation/output/analysis results/<scenario>/` (`boot_ci_all.RDS`, `geex_ci.RDS`, `mc_norm_ci.RDS`, `ps_summary.RDS`). `test_local.R` runs one simulated dataset through all three CI methods locally, with fewer replicates, as a smoke test.
4. **Clean results.** Locally, run `4c-clean_bootstrap_hc_adjust_results.R` and `4d-clean_uncertainty_results.R`. These write the combined files in `simulation/clean data/`.
5. **Make figures and supplement.** Run `5-manuscript-figures.R`, then render `6-supplementary-results.qmd` with Quarto. Figures 5–7 also need the EFGH outputs described below.

Steps 2 and 3 were run on a SLURM cluster, with one job per simulated dataset and an automatically chained combine job. See the READMEs in those folders for cluster setup, resource requests, checkpointing, and how to submit all scenarios at once. The per-scenario results from these steps are included in the repository, so steps 4–5 can be rerun without the cluster.

## EFGH

The code for the real-data application is in the `EFGH` folder. Results are reported for each of the seven EFGH countries (Bangladesh, Kenya, Malawi, Mali, Pakistan, Peru, and The Gambia).

### Scripts

| Script | Purpose |
|---|---|
| `0a-cases-formatting.R` | Formats facility case data (enrollment, screening, anthropometry, wealth, TAC and culture results). |
| `0b-denominator-formatting.R` | Formats population enumeration and cluster area data. |
| `0c-HUS-formatting.R` | Formats healthcare utilization survey data. |
| `0d-subgroup-indicators.R` | Creates *Shigella* species/serotype and disease-severity indicators. |
| `1-data-cleaning-formatting.R` | Builds the stacked analysis dataset (`data/m-estim-data.Rds`) from the formatted data. |
| `2-propensity-model-selection.R` | Selects variables and interactions for the healthcare-seeking propensity-score model. |
| `3-m-estimation.R` | M-estimation (`geex`) incidence and confidence intervals, using the main-terms propensity-score model with cross-validated truncation. |
| `3-m-estimation-deli.R` | The same M-estimation solved with the `deli` package (R port of delicatessen). Prints a check against the `geex` results if those exist. |
| `4a-bootstrap.R` | Bootstrap incidence and confidence intervals for all healthcare-seeking approaches and both outcomes. |
| `4b-clean-bootstrap-hc-adjust-results.R` | Cleans the bootstrap results for plotting (`bootstrap_inc_clean.Rds`). |
| `5-mc-sims.R` | Monte Carlo incidence and simulation intervals, using the main-terms propensity-score model with cross-validated truncation. |

### How to run

The EFGH data are not included in this repository. They are available through Vivli: https://doi.org/10.25934/PR00011860. Set `data.path` at the top of each `0`-series script to the location of the EFGH data files.

1. Run `1-data-cleaning-formatting.R` to build the analysis dataset. Its `source()` calls to the `0`-series scripts are commented out, so run those first if the formatted inputs in `data/` need updating.
2. Optionally run `2-propensity-model-selection.R`. The selected model is written into the later scripts, so this step does not need to be rerun.
3. Run `3-m-estimation.R` (and optionally `3-m-estimation-deli.R`), `4a-bootstrap.R`, and `5-mc-sims.R`. Outputs are saved to `output/methods manuscript/`, and runtimes are appended to `runtimes.csv`.
4. Run `4b-clean-bootstrap-hc-adjust-results.R`.
5. Run `simulation/5-manuscript-figures.R` to make the EFGH figures (Figures 5–7) from these outputs.

## Software

Analyses were run in R. Main packages: `dplyr`, `tidyr`, `purrr`, `data.table`, `here`, `boot`, `geex`, `deli`, `gglasso`, `glmnet`, `future`, `future.apply`, `furrr`, `progressr`, `ggplot2`, and `patchwork`. Most scripts load packages with `pacman::p_load()`. The supplement is rendered with Quarto. Steps 4a and 4b were run with SLURM; their READMEs describe the cluster setup, including the personal R library they expect.

# Estimating incidence from hybrid surveillance studies
This repository contains code used in the manuscript "Comparing existing and novel methods for estimating etiology-specific diarrheal disease incidence in hybrid surveillance studies" by Garcia Quesada et al. The objective of the manuscript was to evaluate existing and novel approaches for healthcare seeking adjustment and uncertainty estimation in hybrid surveillance studies. The first analysis used a simulation to 1) compare bias between true and estimated incidence when adjusting for healthcare seeking using different methods, and 2) compare different uncertainty (e.g., confidence interval) estimation methods for their ability to capture the truth and their precision (i.e., width). The second analysis applied these methods to the Enterics for Global Health study (EFGH), a recent hybrid surveillance study that aimed to generate incidence estimates of *Shigella* diarrhea among children in preparation for vaccine trials.

## Simulation study
The code for the simulation study is in the `simulation` folder. The following R files are included:
- `0-param-estim`: Estimates relevant parameters from the EFGH data.
- `1-sim-param`: Loads the parameter values used to simulate data.
- `2-functions`: Functions to simulate data.
- `3-simulation`: Simulates data using parameters and functions from prior files.
- `3a-clean-sims`: Cleans and formats simulated data for analysis.
- `4-conf-ints`: Master code file to generate confidence/simulation intervals in simulated data with all methods.
- `4a-sim-boot-all`: Estimates bootstrap confidence intervals.
- `4b-sim-m-estim-trimhc-95`: Estimates M-estimation confidence intervals.
- `4c-sim-mc-trimhc-95`: Estimates Monte Carlo simulation intervals.
- `4d-clean-join-results`: Cleans and formats simulated data with confidence intervals for analysis.
- `5-viz-results`: Analyzes simulated data and outputs relevant tables and figures.

### How to run code
To run the simulation code and replicate our analyses, start with `3-simulation`. This file will first call `1-sim-param` and `2-functions` to load the relevant parameters and functions. Then, select which of the five scenarios to simulate (i.e., average, low cases, high cases, low healthcare seeking, high healthcare seeking). Depending on the scenario, the appropriate file path will be set, along with the number of cases and healthcare seeking level. Then, run the rest of the code to simulate the data. At the end of the script, it will call `3a-clean-sims` to clean, format, and save the simulated data.

Once the data has been simulated, open `4-conf-ints` to estimate confidence/simulation intervals. Again, select a scenario (that has already been simulated with `3-simulation`). Then, run the rest of the code, which will call each of the relevant files to estimate confidence/simulation intervals and then clean/format the data for analysis.

Lastly, once all scenarios have been simulated, run `5-viz-results` to analyze the data and output results.

## EFGH
The code for estimating incidence and uncertainty in the EFGH study is in the `EFGH` folder. The following R files are included:
- `0a-cases-formatting`: Formats facility case data.
- `0b-denominator-formatting`: Formats population enumeration data.
- `0c-HUS-formatting`: Formats healthcare utilization survey data.
- `0d-subgroup-indicators`: Formats data to subset facility case data based on *Shigella* species/serotype or disease severity.
- `1-data-cleaning-formatting`: Cleans and formats "stacked" dataset with all relevant data for analysis.
- `2-propensity-model-selection`: Selects variables and interactions to include in the propensity for healthcare seeking model.
- `3-m-estimation`: Estimates M-estimation confidence intervals.
- `4-bootstrap`: Estimates bootstrap confidence intervals.
- `5-mc-sims`: Estimates Monte Carlo simulation intervals.
- `6-combine-results`: Combines all confidence intervals estimated across methods for analysis.
- `6b-compare-all-to-sev`: Compares impact of healthcare seeking adjustment when using all diarrhea vs moderate-to-severe diarrhea as an outcome.

### How to run code
EFGH data to run this code is not included in this repository, but will be made publicly available in 2026.

To generate and save the analytic dataset, run `1-data-cleaning-formatting`. This file will call all the `0-` scripts to format each individual dataset, or these may be run individually.

To select variables and interaction terms to include in the propensity for healthcare seeking model, run `2-propensity-model-selection`. This model is then manually specified in the subsequent scripts and does not need to be run every time. 

To estimate incidence and confidence intervals, run each of `3-m-estimation`, `4-bootstrap`, and `5-mc-sims`. 

To analyze the data and output results, run `6-combine-results` and `6b-compare-all-to-sev`. 

# ==============================================================================
# get_n_sims.R
#
# Prints (to stdout only) the number of simulations available for a given
# scenario, so submit_model_selection_jobs.sh / submit_all_scenarios.sh can
# auto-size the SLURM array (--array=1-N) instead of you hardcoding N by
# hand. Not usually run directly -- called from the submit_*.sh scripts via
# command substitution.
#
# Usage:
#   Rscript get_n_sims.R <scenario>
# ==============================================================================

options(here.quiet = TRUE)  # suppress here's "here() starts at ..." message,
                             # which would otherwise pollute stdout and break
                             # the bash `$(...)` capture of the count below

.libPaths(c("~/Rlibs", .libPaths()))  # see README -- personal library for dplyr/here etc.

suppressMessages(suppressPackageStartupMessages({
  library(dplyr)
  library(here)
}))

here::i_am("simulation/4a-propensity-model-selection/get_n_sims.R")
source(here::here("simulation/scenario_config.R"))

cargs <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript get_n_sims.R <scenario>" = length(cargs) >= 1)

scenario <- cargs[[1]]
this_scenario <- get_scenario(scenario, scenario_lookup)

obs_df <- readRDS(file.path(get_project_sim_path(this_scenario), "obs_df.RDS"))

n_sims <- obs_df %>%
  filter(hus == 1) %>%
  pull(sim) %>%
  unique() %>%
  length()

# The ONLY thing this script prints to stdout -- everything else above is
# messages/warnings, which go to stderr and won't interfere with bash
# capturing this value via $(...).
cat(n_sims, "\n")

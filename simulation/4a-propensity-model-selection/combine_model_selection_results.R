# ==============================================================================
# combine_model_selection_results.R
#
# Step 5 of the HPC workflow ("collect & recompile output"): run this ONCE,
# after all `run_model_selection.R` array tasks for a scenario have finished,
# to stitch the per-sim checkpoint files back into a single named list --
# the same `model_formulas_by_sim.rds` structure the original local script
# produced.
#
# On the cluster, submit_model_selection_jobs.sh already chains this
# automatically after the array job completes (via `sbatch --dependency`),
# so you normally won't need to run this by hand. It's here for re-running
# the combine step manually, or if you're not using submit_model_selection_jobs.sh.
#
# Usage:
#   Rscript combine_model_selection_results.R <scenario>
# ==============================================================================

.libPaths(c("~/Rlibs", .libPaths()))  # see README -- personal library for gglasso/here etc.

library(here)

here::i_am("simulation/4a-propensity-model-selection/combine_model_selection_results.R")
source(here::here("simulation/scenario_config.R"))
source(here::here("simulation/4a-propensity-model-selection/combine_functions.R"))

cargs <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript combine_model_selection_results.R <scenario>" = length(cargs) >= 1)

combine_scenario_results(cargs[[1]], scenario_lookup)

# Example of how to use the combined output in a different script:
#
#   model_formulas <- readRDS("simulation/model_formulas_by_sim/model_formulas_by_sim_average.rds")
#
#   fits <- lapply(model_formulas, function(m) {
#     if (!is.null(m$error)) return(NULL)  # skip failed sims
#     df_hus_s <- obs_df |> filter(hus == 1, sim == m$sim)
#     glm(m$formula, data = df_hus_s, family = binomial())
#   })

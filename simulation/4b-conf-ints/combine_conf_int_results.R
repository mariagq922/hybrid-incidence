# ==============================================================================
# combine_conf_int_results.R
#
# Run this ONCE, after all run_bootstrap.R / run_mestimation.R /
# run_montecarlo.R / run_ps_summary.R array tasks for a scenario+method have
# finished, to stitch the per-sim checkpoint files back into the final
# combined file(s) the original scripts produced (or, for ps-summary, the
# new combined summary file).
#
# On the cluster, submit_conf_int_jobs.sh already chains this automatically
# after each array job completes (via `sbatch --dependency`), so you
# normally won't need to run this by hand.
#
# Usage:
#   Rscript combine_conf_int_results.R <scenario> <method>
#
#   <method>  one of: bootstrap, m-estimation, monte-carlo, ps-summary
# ==============================================================================

.libPaths(c("~/Rlibs", .libPaths()))

library(dplyr)
library(stringr)
library(here)

here::i_am("simulation/4b-conf-ints/combine_conf_int_results.R")
source(here::here("simulation/scenario_config.R"))
source(here::here("simulation/4b-conf-ints/combine_conf_int_functions.R"))

cargs <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript combine_conf_int_results.R <scenario> <method>" = length(cargs) >= 2)

scenario <- cargs[[1]]
method <- cargs[[2]]

combine_fn <- switch(method,
  "bootstrap"     = combine_bootstrap_results,
  "m-estimation"  = combine_mestimation_results,
  "monte-carlo"   = combine_montecarlo_results,
  "ps-summary"    = combine_ps_summary_results,
  stop("Unrecognized method '", method, "'. Must be one of: bootstrap, m-estimation, monte-carlo, ps-summary")
)

combine_fn(scenario, scenario_lookup)

# ==============================================================================
# scenario_config.R
#
# Single source of truth mapping each simulation scenario -> its data path
# and file-name prefix. Replaces the block of nine copy/pasted
# `my.path <- ...; my.name <- ...` chunks that used to be hand-selected by
# commenting/uncommenting before running the script locally.
#
# Sourced by both run_model_selection.R (the per-job worker) and
# combine_model_selection_results.R (the post-hoc combiner), so the scenario
# -> path/name mapping only has to be edited in one place.
# ==============================================================================

scenario_lookup <- list(
  average = list(
    sim.path = "simulation/output/simulated datasets/average",
    analysis.path = "simulation/output/analysis results/average",
    name = "avg_"
  ),
  low_cases = list(
    sim.path = "simulation/output/simulated datasets/low cases",
    analysis.path = "simulation/output/analysis results/low cases",
    name = "lo_case_"
  ),
  high_cases = list(
    sim.path = "simulation/output/simulated datasets/high cases",
    analysis.path = "simulation/output/analysis results/high cases",
    name = "hi_case_"
  ),
  low_careseek = list(
    sim.path = "simulation/output/simulated datasets/low careseek",
    analysis.path = "simulation/output/analysis results/low careseek",
    name = "lo_care_"
  ),
  high_careseek = list(
    sim.path = "simulation/output/simulated datasets/high careseek",
    analysis.path = "simulation/output/analysis results/high careseek",
    name = "hi_care_"
  ),
  low_cases_low_careseek = list(
    sim.path = "simulation/output/simulated datasets/low cases low careseek",
    analysis.path = "simulation/output/analysis results/low cases low careseek",
    name = "lo_case_lo_careseek_"
  ),
  low_cases_high_careseek = list(
    sim.path = "simulation/output/simulated datasets/low cases high careseek",
    analysis.path = "simulation/output/analysis results/low cases high careseek",
    name = "lo_case_hi_careseek_"
  ),
  high_cases_low_careseek = list(
    sim.path = "simulation/output/simulated datasets/high cases low careseek",
    analysis.path = "simulation/output/analysis results/high cases low careseek",
    name = "hi_case_lo_careseek_"
  ),
  high_cases_high_careseek = list(
    sim.path = "simulation/output/simulated datasets/high cases high careseek",
    analysis.path = "simulation/output/analysis results/high cases high careseek",
    name = "hi_case_hi_careseek_"
  ),
  high_interaction = list(
    sim.path = "simulation/output/simulated datasets/high interaction",
    analysis.path = "simulation/output/analysis results/high interaction",
    name = "hi_interact_"
  )
)

get_scenario <- function(scenario, scenario_lookup) {
  if (!scenario %in% names(scenario_lookup)) {
    stop(
      "Unrecognized scenario '", scenario, "'. Must be one of: ",
      paste(names(scenario_lookup), collapse = ", ")
    )
  }
  scenario_lookup[[scenario]]
}

# ==============================================================================
# Project-directory paths (ADDED -- everything above this point is untouched)
#
# obs_df.RDS simulated datasets are too large to live in the git repo, so on
# the cluster they're moved by hand to project storage instead of the
# home-directory repo that `here::here()` resolves to. Per-sim checkpoint
# files and SLURM scratch/ logs are also large/regenerable, so they live on
# project storage too. Only the final COMBINED `.rds` per scenario (written
# by combine_functions.R) stays under the home-directory repo -- that's the
# small, trackable deliverable meant to be pushed to GitHub.
#
# Moved from /projects/entericsepi to /projects/dbenkes on 2026-10-01 because
# the entericsepi group quota was full ("Disk quota exceeded"), which made
# every job fail at launch.
# ==============================================================================

PROJECT_ROOT <- "/projects/dbenkes/maria/M-estim-incidence"

# Simulated-dataset directory for a scenario, on project storage. Mirrors
# the same per-scenario subfolder name used in `sim.path` above (e.g.
# "average", "low cases") but rooted at PROJECT_ROOT/"simulated datasets"
# instead of the repo's "simulation/output/simulated datasets".
get_project_sim_path <- function(this_scenario) {
  file.path(PROJECT_ROOT, "simulated datasets", basename(this_scenario$sim.path))
}

# Per-sim checkpoint output directory for a scenario, on project storage
# (PROJECT_ROOT/model_formulas_by_sim/<scenario>).
get_project_checkpoint_dir <- function(scenario) {
  file.path(PROJECT_ROOT, "model_formulas_by_sim", scenario)
}

# Shared SLURM scratch/ log directory, on project storage
# (PROJECT_ROOT/model_formulas_by_sim/scratch).
PROJECT_SCRATCH_DIR <- file.path(PROJECT_ROOT, "model_formulas_by_sim", "scratch")

# Per-sim checkpoint directory for a confidence-interval method + scenario,
# on project storage (PROJECT_ROOT/conf_ints_by_sim/<method>/<scenario>).
# method is one of "bootstrap", "mestimation", "montecarlo", "ps_summary".
get_project_conf_int_dir <- function(method, scenario) {
  file.path(PROJECT_ROOT, "conf_ints_by_sim", method, scenario)
}

# Shared SLURM scratch/ log directory for the conf-int pipeline, on project
# storage (PROJECT_ROOT/conf_ints_by_sim/scratch).
PROJECT_CONF_INT_SCRATCH_DIR <- file.path(PROJECT_ROOT, "conf_ints_by_sim", "scratch")

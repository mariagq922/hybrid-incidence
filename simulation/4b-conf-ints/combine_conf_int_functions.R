# ==============================================================================
# combine_conf_int_functions.R
#
# Defines combine_bootstrap_results(), combine_mestimation_results(),
# combine_montecarlo_results(), and combine_ps_summary_results() -- the
# "collect & recompile output" logic for each confidence-interval method
# (plus the standalone PS-summary step). Shared by combine_conf_int_results.R
# (run standalone once an array job finishes) and each run_*.R script's
# local "run all sims" mode.
#
# Each function assembles per-sim checkpoints into exactly the final file(s)
# the original scripts (4a-sim-boot-all.R, 4b1-sim-m-estim-trimhc-95.R,
# 4c1-sim-mc-trimhc-95.R) would have produced, saved to `my.path` under the
# same filenames -- so anything downstream (e.g. 4d-clean-join-results.R)
# that expects to find them there still works unchanged. `ps_summary.RDS`
# has no original-script equivalent -- it's new.
# ==============================================================================

read_checkpoints <- function(scenario, method, my.name) {
  dir <- get_project_conf_int_dir(method, scenario)
  files <- list.files(dir, pattern = paste0("^", my.name, "sim_.*\\.rds$"), full.names = TRUE)
  if (length(files) == 0) {
    stop("No result files found in ", dir, " -- has the array job run/finished?")
  }
  results <- lapply(files, readRDS)
  sim_ids <- sapply(results, function(r) r$sim)
  results <- results[order(sim_ids)]

  failed <- sapply(results, function(r) !is.null(r$error))
  if (any(failed)) {
    failed_sims <- sapply(results[failed], function(r) r$sim)
    warning(sum(failed), " sim(s) failed for ", method, "/", scenario, ": ",
            paste(failed_sims, collapse = ", "))
  }

  list(all = results, ok = results[!failed])
}

# ------------------------------------------------------------------------- #
# bootstrap
# ------------------------------------------------------------------------- #
combine_bootstrap_results <- function(scenario, scenario_lookup) {
  this_scenario <- get_scenario(scenario, scenario_lookup)
  analysis.path <- this_scenario$analysis.path
  my.name <- this_scenario$name

  ck <- read_checkpoints(scenario, "bootstrap", my.name)

  # analysis.path (the home-repo scenario folder) may not exist yet --
  # saveRDS() creates the file but never the parent directory, so without
  # this the combine step fails at the last line with a
  # "cannot open the connection" / "No such file or directory" error even
  # after a fully successful array run.
  dir.create(here::here(analysis.path), recursive = TRUE, showWarnings = FALSE)

  cis_result_all <- bind_rows(lapply(ck$ok, function(r) r$cis_result_all))

  saveRDS(cis_result_all, here::here(analysis.path, paste0("boot_ci_all_", Sys.Date(), ".RDS")))
  saveRDS(cis_result_all, here::here(analysis.path, "boot_ci_all.RDS"))

  message("Combined bootstrap results for ", length(ck$ok), "/", length(ck$all),
          " sim(s) in scenario '", scenario, "' -> ", here::here(analysis.path, "boot_ci_all.RDS"))
  invisible(cis_result_all)
}

# ------------------------------------------------------------------------- #
# propensity-score summary (standalone -- NOT part of the bootstrap
# resampling workflow; run_ps_summary.R computes this once per sim on the
# whole, unresampled sim data, the same way the "observed" point estimate is
# computed, so it can run/be resubmitted independently of the much slower
# R=1000-replicate bootstrap array)
# ------------------------------------------------------------------------- #
combine_ps_summary_results <- function(scenario, scenario_lookup) {
  this_scenario <- get_scenario(scenario, scenario_lookup)
  analysis.path <- this_scenario$analysis.path
  my.name <- this_scenario$name

  ck <- read_checkpoints(scenario, "ps_summary", my.name)

  dir.create(here::here(analysis.path), recursive = TRUE, showWarnings = FALSE)

  ps_summary_all <- bind_rows(lapply(ck$ok, function(r) r$ps_summary))

  saveRDS(ps_summary_all, here::here(analysis.path, paste0("ps_summary_", Sys.Date(), ".RDS")))
  saveRDS(ps_summary_all, here::here(analysis.path, "ps_summary.RDS"))

  message("Combined PS summary results for ", length(ck$ok), "/", length(ck$all),
          " sim(s) in scenario '", scenario, "' -> ", here::here(analysis.path, "ps_summary.RDS"))
  invisible(ps_summary_all)
}

# ------------------------------------------------------------------------- #
# m-estimation
# ------------------------------------------------------------------------- #
combine_mestimation_results <- function(scenario, scenario_lookup) {
  this_scenario <- get_scenario(scenario, scenario_lookup)
  analysis.path <- this_scenario$analysis.path
  my.name <- this_scenario$name

  ck <- read_checkpoints(scenario, "mestimation", my.name)

  dir.create(here::here(analysis.path), recursive = TRUE, showWarnings = FALSE)

  df_results <- bind_rows(lapply(ck$ok, function(r) r$df_results))

  saveRDS(df_results, here::here(analysis.path, paste0("geex_ci_", Sys.Date(), ".RDS")))
  saveRDS(df_results, here::here(analysis.path, "geex_ci.RDS"))

  message("Combined m-estimation results for ", length(ck$ok), "/", length(ck$all),
          " sim(s) in scenario '", scenario, "' -> ", here::here(analysis.path, "geex_ci.RDS"))
  invisible(df_results)
}

# ------------------------------------------------------------------------- #
# monte carlo
# ------------------------------------------------------------------------- #
combine_montecarlo_results <- function(scenario, scenario_lookup) {
  this_scenario <- get_scenario(scenario, scenario_lookup)
  analysis.path <- this_scenario$analysis.path
  my.name <- this_scenario$name

  ck <- read_checkpoints(scenario, "montecarlo", my.name)

  dir.create(here::here(analysis.path), recursive = TRUE, showWarnings = FALSE)

  mc_norm_cis <- bind_rows(lapply(ck$ok, function(r) r$mc_norm_cis))

  saveRDS(mc_norm_cis, here::here(analysis.path, paste0("mc_norm_ci_", Sys.Date(), ".RDS")))
  saveRDS(mc_norm_cis, here::here(analysis.path, "mc_norm_ci.RDS"))

  message("Combined Monte Carlo results for ", length(ck$ok), "/", length(ck$all),
          " sim(s) in scenario '", scenario, "' -> ", here::here(analysis.path, "mc_norm_ci.RDS"))
  invisible(mc_norm_cis)
}

# ==============================================================================
# combine_functions.R
#
# Defines combine_scenario_results(), the "collect & recompile output" logic
# shared by:
#   - combine_model_selection_results.R, run standalone once an array job
#     has finished on the cluster
#   - run_model_selection.R's local "run all sims" mode, which calls this
#     directly after finishing the last sim
# ==============================================================================

combine_scenario_results <- function(scenario, scenario_lookup) {

  this_scenario <- get_scenario(scenario, scenario_lookup)
  my.name <- this_scenario$name

  out_dir <- get_project_checkpoint_dir(scenario)
  result_files <- list.files(
    out_dir,
    pattern = paste0("^", my.name, "sim_.*\\.rds$"),
    full.names = TRUE
  )

  if (length(result_files) == 0) {
    stop("No result files found in ", out_dir, " -- has the array job run/finished?")
  }

  model_formulas <- lapply(result_files, readRDS)
  sim_ids <- sapply(model_formulas, function(m) m$sim)
  model_formulas <- model_formulas[order(sim_ids)]
  names(model_formulas) <- as.character(sort(sim_ids))

  failed <- names(model_formulas)[sapply(model_formulas, function(m) !is.null(m$error))]
  if (length(failed) > 0) {
    warning(length(failed), " sim(s) failed and have no formula: ",
            paste(failed, collapse = ", "))
  }

  save_path <- here::here("simulation/output/model_formulas_by_sim",
                           paste0("model_formulas_by_sim_", scenario, ".rds"))
  dir.create(dirname(save_path), showWarnings = FALSE, recursive = TRUE)
  saveRDS(model_formulas, file = save_path)

  message("Combined ", length(model_formulas), " sim(s) for scenario '", scenario,
          "' -> ", save_path)
  if (length(failed) > 0) {
    message(length(failed), " failed sim(s): ", paste(failed, collapse = ", "))
  }

  invisible(model_formulas)
}

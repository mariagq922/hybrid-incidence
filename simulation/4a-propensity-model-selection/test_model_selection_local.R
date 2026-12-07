# ==============================================================================
# test_model_selection_local.R
#
# Quick smoke test of run_model_selection.R's group-lasso step on a few
# sims, BEFORE submitting the array on the HPC -- locally or as a single
# cluster job. Run it interactively (e.g. in RStudio with the
# M-estim-incidence project open) or with:
#   Rscript simulation/4a-propensity-model-selection/test_model_selection_local.R [scenario] [sim_idx ...]
# On the HPC, submit it as one job (see README, "Timing a sim on the HPC").
#
# What it does differently from the real script, on purpose:
#   - Uses the exact run_one_sim() from run_model_selection.R (pulled out of
#     that file, so there's no copy to drift out of sync), but does NOT run
#     the rest of that script.
#   - Writes NO checkpoint files, so a test run can never cause the real
#     array to skip a sim.
#   - Times each sim and collects any warnings (e.g. gglasso convergence),
#     so you can size --time / --mem-per-cpu for the array.
# ==============================================================================

.libPaths(c("~/Rlibs", .libPaths()))

library(gglasso)
library(dplyr)
library(here)

here::i_am("simulation/4a-propensity-model-selection/test_model_selection_local.R")
source(here::here("simulation/scenario_config.R"))

# ---- Settings ----------------------------------------------------------------
# Edit these for interactive use, or override from the command line:
#   Rscript test_model_selection_local.R <scenario> [sim_idx ...]
#   e.g. Rscript test_model_selection_local.R average 1 2
scenario  <- "average"
sim_idx   <- 1:2   # 1-based positions in the sorted sim ids, same as sim_index

cargs <- commandArgs(trailingOnly = TRUE)
if (length(cargs) >= 1) scenario <- cargs[[1]]
if (length(cargs) >= 2) sim_idx <- as.integer(cargs[-1])

# obs_df.RDS: use the repo's copy at the scenario's `sim.path` from
# scenario_config.R (e.g. simulation/output/simulated datasets/average/) when
# it exists -- i.e. locally. On the cluster the repo has no data, so fall back
# to the project-storage copy (PROJECT_ROOT/simulated datasets/...).
this_scenario <- get_scenario(scenario, scenario_lookup)
obs_df_path <- here::here(this_scenario$sim.path, "obs_df.RDS")
if (!file.exists(obs_df_path)) {
  obs_df_path <- file.path(get_project_sim_path(this_scenario), "obs_df.RDS")
}
# ------------------------------------------------------------------------------

# Load ONLY the run_one_sim() definition from run_model_selection.R (the rest
# of that file reads command-line args and writes checkpoints).
script_exprs <- parse(here::here("simulation/4a-propensity-model-selection/run_model_selection.R"))
is_run_one_sim_def <- vapply(script_exprs, function(e) {
  is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("run_one_sim"))
}, logical(1))
stopifnot("couldn't find run_one_sim() in run_model_selection.R" = sum(is_run_one_sim_def) == 1)
eval(script_exprs[[which(is_run_one_sim_def)]])

# Same data prep as run_model_selection.R
message("Loading ", obs_df_path, " ...")
t_load <- Sys.time()
obs_df <- readRDS(obs_df_path)
message("Loaded in ", round(as.numeric(difftime(Sys.time(), t_load, units = "secs")), 1),
        " seconds")

df_hus_all <- obs_df %>%
  filter(hus == 1) %>%
  select(sim, age, hus_careseek_mad, wealth_quintile, blood, stools, vomit_days, fever_days, country) %>%
  mutate(country = factor(country))

sims <- sort(unique(df_hus_all$sim))
stopifnot("sim_idx out of range" = all(sim_idx >= 1 & sim_idx <= length(sims)))

# Run each sim, capturing the result, any warnings, and the time it took
results <- lapply(sim_idx, function(idx) {
  s <- sims[idx]
  message("\n=== sim ", s, " (index ", idx, ") ===")
  warns <- character(0)
  t0 <- Sys.time()
  res <- withCallingHandlers(
    tryCatch(run_one_sim(s, df_hus_all %>% filter(sim == s)),
             error = function(e) list(sim = s, error = conditionMessage(e))),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  res$seconds  <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  res$warnings <- unique(warns)
  res
})
names(results) <- as.character(sims[sim_idx])

# Summary
for (r in results) {
  cat("\n--------------------------------------------------\n")
  cat("sim", r$sim, "--", r$seconds, "seconds\n")
  if (!is.null(r$error)) {
    cat("ERROR:", r$error, "\n")
  } else {
    terms_used <- attr(terms(r$formula), "term.labels")
    cat("interactions selected:", sum(grepl(":", terms_used)), "\n")
    cat("formula:\n"); print(r$formula)
  }
  if (length(r$warnings) > 0) {
    cat("warnings:\n"); cat(paste0("  - ", r$warnings, "\n"), sep = "")
  }
}

# `results` stays in your session for a closer look, e.g.
#   results[[1]]$coefs
#   glm(results[[1]]$formula, data = df_hus_all %>% filter(sim == results[[1]]$sim),
#       family = binomial())

# ==============================================================================
# run_ps_summary.R
#
# HPC job script for propensity-score (PS) summary statistics -- main-terms
# model, LASSO model, AND the "true" generating-model formula
# (true_ps_formula from conf_int_shared.R) -- computed ONCE per sim on the whole, unresampled
# sim data. This is NOT part of the bootstrap resampling workflow
# (run_bootstrap.R): it's the same idea as how the "observed" point estimate
# is computed once before bootstrapping, but pulled out into its own
# standalone step so it can run (and be resubmitted) independently of the
# much slower R=1000-replicate bootstrap array.
#
# For each sim, fits the main-terms and LASSO healthcare-seeking propensity
# models (same formulas run_bootstrap.R uses, including country) on hus == 1
# data from ALL sites, predicts propensity scores for case == 1 rows
# (always country == 1), converts them to IPW weights (w = 1/ps), and
# summarizes those weights: mean, median, min, max, IQR, 95th percentile,
# 99th percentile, and the weight value at the CV-selected gamma_cv quantile
# (quantile(w, gamma_cv)) -- the same case == 1 subset and CV-cutoff-selection
# logic run_bootstrap.R's compute_fixed_cutoffs() uses (gamma_cv itself is
# still selected on the propensity scores). Also saves the marginal %
# care-seeking for country == 1 (mean hus_careseek_mad among
# hus == 1 & country == 1 rows), which equals what run_bootstrap.R's
# inc_fun() "APPROACH 1" (glm ~ factor(country)) predicts for country 1.
#
# Multi-site note: HUS (hus == 1) data now span 7 sites, so the PS models are
# fit on all sites for precision, but all reported summaries are restricted
# to country == 1 (the only site cases come from).
#
# Two modes, same as the other run_*.R scripts:
#   1. SINGLE-SIM MODE (cluster): sim comes from an explicit sim_index arg,
#      or from SLURM_ARRAY_TASK_ID under `sbatch --array=1-N`.
#   2. RUN-ALL MODE (local/sequential): omit sim_index and it runs every sim
#      for the scenario one after another, then auto-combines.
#
# Usage:
#   Rscript run_ps_summary.R <scenario> [sim_index]
# ==============================================================================

.libPaths(c("~/Rlibs", .libPaths()))

library(dplyr)
library(tibble)
library(here)

here::i_am("simulation/4b-conf-ints/run_ps_summary.R")
source(here::here("simulation/scenario_config.R"))
# for true_ps_formula (single source of truth shared with run_bootstrap.R).
# This also defines a select_gamma_cv(), but this script's own identical copy
# below is defined after this line and takes precedence.
source(here::here("simulation/4b-conf-ints/conf_int_shared.R"))

# ---------------------------------------------------------------------------
# 1. Command args: which scenario, which sim (if any)
# ---------------------------------------------------------------------------
cargs <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript run_ps_summary.R <scenario> [sim_index]" = length(cargs) >= 1)

scenario <- cargs[[1]]
this_scenario <- get_scenario(scenario, scenario_lookup)
my.path <- get_project_sim_path(this_scenario)  # simulated datasets live on project storage, not the home repo
my.name <- this_scenario$name

explicit_idx <- if (length(cargs) >= 2) suppressWarnings(as.integer(cargs[[2]])) else NA
slurm_idx <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA)))
array_idx <- if (!is.na(explicit_idx)) explicit_idx else slurm_idx
run_all <- is.na(array_idx)

# ---------------------------------------------------------------------------
# 2. Load this scenario's data and its per-sim LASSO formulas (same source
# run_bootstrap.R reads)
# ---------------------------------------------------------------------------
message("Loading ", file.path(my.path, "obs_df.RDS"), " ...")
obs_df_full <- readRDS(file.path(my.path, "obs_df.RDS"))
message("Loaded obs_df: ", nrow(obs_df_full), " rows")

sims <- sort(unique(obs_df_full$sim))

model_formulas <- readRDS(
  here::here("simulation/output/model_formulas_by_sim", paste0("model_formulas_by_sim_", scenario, ".rds"))
)
failed_lasso_sims <- names(model_formulas)[sapply(model_formulas, function(m) !is.null(m$error))]
if (length(failed_lasso_sims) > 0) {
  warning(length(failed_lasso_sims), " sim(s) have no LASSO formula (model selection failed): ",
          paste(failed_lasso_sims, collapse = ", "))
}
lasso_formulas_by_sim <- lapply(
  model_formulas[setdiff(names(model_formulas), failed_lasso_sims)],
  function(m) m$formula
)

out_dir <- get_project_conf_int_dir("ps_summary", scenario)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

################################################################################
####### FUNCTIONS ##############################################################
################################################################################

# CV-based adaptive PS truncation quantile selection (Ju, Schwab & van der
# Laan 2019, sec 3.1) -- kept identical to run_bootstrap.R's own
# select_gamma_cv() so the CV-selected percentile used here matches what the
# bootstrap pipeline would select, even though the two scripts don't share
# code (by design, so ps-summary can run independently of run_bootstrap.R).
select_gamma_cv <- function(ps_formula, data, gammas = seq(0.90, 0.99, by = 0.01),
                            V = 5, direction = c("lower", "upper")) {

  direction <- match.arg(direction)
  outcome_var <- all.vars(ps_formula)[1]
  n <- nrow(data)

  if (n < V * 10) return(max(gammas))

  fold_id <- sample(rep(1:V, length.out = n))

  cv_loss <- sapply(gammas, function(g) {

    fold_losses <- sapply(1:V, function(v) {
      train <- data[fold_id != v, ]
      valid <- data[fold_id == v, ]

      if (length(unique(train[[outcome_var]])) < 2) return(NA_real_)

      fit <- tryCatch(
        glm(ps_formula, data = train, family = binomial),
        error = function(e) NULL
      )
      if (is.null(fit)) return(NA_real_)

      p_train <- predict(fit, newdata = train, type = "response")
      p_valid <- predict(fit, newdata = valid, type = "response")

      if (direction == "upper") {
        cutoff <- quantile(p_train, g, na.rm = TRUE)
        p_valid_trunc <- pmin(p_valid, cutoff)
      } else {
        cutoff <- quantile(p_train, 1 - g, na.rm = TRUE)
        p_valid_trunc <- pmax(p_valid, cutoff)
      }
      p_valid_trunc <- pmin(pmax(p_valid_trunc, 1e-6), 1 - 1e-6)

      y_valid <- valid[[outcome_var]]
      -mean(y_valid * log(p_valid_trunc) + (1 - y_valid) * log(1 - p_valid_trunc), na.rm = TRUE)
    })

    mean(fold_losses, na.rm = TRUE)
  })

  if (all(is.na(cv_loss))) return(max(gammas))

  gammas[which.min(cv_loss)]
}

# Fits ONE PS model (main-terms or LASSO, depending on ps_formula) on this
# sim's hus == 1 data (all 7 sites), converts the resulting propensity scores
# among case == 1 & country == 1 rows to IPW weights (w = 1/ps), and
# summarizes those weights -- the same subset run_bootstrap.R's
# compute_fixed_cutoffs() uses for its weight-truncation cutoff.
summarize_ps_for_model <- function(sim_data, ps_formula,
                                   gammas_cv = seq(0.90, 0.99, by = 0.01), V = 5) {

  # PS model is fit on ALL sites' HUS data (more precision)
  hus_data <- sim_data |> filter(hus == 1)

  gamma_cv <- select_gamma_cv(
    ps_formula = ps_formula,
    data       = hus_data,
    gammas     = gammas_cv,
    V          = V,
    direction  = "lower"
  )

  m.hus <- glm(ps_formula, data = hus_data, family = binomial)

  # ...but the summary is restricted to country == 1 case rows
  case_data <- sim_data |> filter(case == 1, country == 1)
  case_data$ps <- predict(m.hus, newdata = case_data, type = "response")
  case_data$w  <- 1 / case_data$ps

  tibble(
    gamma_cv  = gamma_cv,
    w_mean    = mean(case_data$w, na.rm = TRUE),
    w_median  = median(case_data$w, na.rm = TRUE),
    w_min     = min(case_data$w, na.rm = TRUE),
    w_max     = max(case_data$w, na.rm = TRUE),
    w_q1      = unname(quantile(case_data$w, 0.25, na.rm = TRUE)),
    w_q3      = unname(quantile(case_data$w, 0.75, na.rm = TRUE)),
    w_p95     = unname(quantile(case_data$w, 0.95, na.rm = TRUE)),
    w_p99     = unname(quantile(case_data$w, 0.99, na.rm = TRUE)),
    w_p_cv    = unname(quantile(case_data$w, gamma_cv, na.rm = TRUE))
  )
}

# Main-terms formula -- matches run_bootstrap.R's Approach 3 (m.hus), which
# now includes country so the PS reflects country 1's care-seeking rather
# than a rate pooled across all 7 sites.
main_terms_formula <- hus_careseek_mad ~ age + fever_days + vomit_days +
  stools + blood + wealth_quintile + factor(country)

# Runs the PS-summary pipeline for ONE sim (sim_data already filtered to a
# single sim): both models' summary stats, plus the marginal %
# care-seeking, all computed once on the whole (unresampled) sim data.
run_ps_summary_for_sim <- function(sim_data, s) {

  # Same data prep as run_bootstrap_for_sim():
  #  - country is numeric in obs_df, but the LASSO formulas reference bare
  #    `country` (selected as dummies), so it must be a factor (levels 1:7)
  #    or glm() would fit a linear slope over site IDs.
  #  - agegroup is derived here, as in run_bootstrap.R, in case a LASSO
  #    formula references it.
  sim_data <- sim_data |>
    mutate(country = factor(country, levels = 1:7),
           agegroup = case_when(age < 12 ~ 1,
                                age < 18 ~ 2,
                                age < 24 ~ 3,
                                age < 30 ~ 4,
                                age < 36 ~ 5))

  lasso_formula <- lasso_formulas_by_sim[[as.character(s)]]
  if (is.null(lasso_formula)) {
    stop("No LASSO-selected formula found for sim ", s,
         " -- check model_formulas_by_sim_", scenario, ".rds")
  }

  # Marginal % care-seeking for country 1: mean hus_careseek_mad among
  # hus == 1 & country == 1 rows. This is what run_bootstrap.R's inc_fun()
  # "APPROACH 1" (glm ~ factor(country)) predicts for country 1 (saturated
  # in country, so fitted value = that country's raw mean).
  hc_prop_value <- sim_data |>
    filter(hus == 1, country == 1) |>
    summarise(hc.prop = mean(hus_careseek_mad)) |>
    pull(hc.prop)

  bind_rows(
    summarize_ps_for_model(sim_data, main_terms_formula) %>% mutate(model = "main_terms", .before = 1),
    summarize_ps_for_model(sim_data, lasso_formula) %>% mutate(model = "lasso", .before = 1),
    summarize_ps_for_model(sim_data, true_ps_formula) %>% mutate(model = "true", .before = 1)
  ) %>%
    mutate(sim = s, hc_prop = hc_prop_value, .before = 1)
}

################################################################################
####### CHECKPOINT + DISPATCH ##################################################
################################################################################

run_and_checkpoint_one <- function(idx) {
  stopifnot(
    "sim_index is out of range for this scenario's sims" =
      idx >= 1 && idx <= length(sims)
  )
  s <- sims[idx]
  result_path <- file.path(out_dir, paste0(my.name, "sim_", s, ".rds"))

  if (file.exists(result_path)) {
    message("[", scenario, "] ps-summary sim ", s, " already done -- skipping.")
    return(invisible(NULL))
  }

  sim_data <- obs_df_full %>% filter(sim == s)

  t0 <- Sys.time()
  res <- tryCatch(
    {
      ps_summary <- run_ps_summary_for_sim(sim_data, s)
      list(sim = s, ps_summary = ps_summary)
    },
    error = function(e) list(sim = s, error = conditionMessage(e))
  )
  saveRDS(res, result_path)

  status <- if (is.null(res$error)) "ok" else paste("ERROR:", res$error)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  message(sprintf("[%s] scenario=%s sim=%s finished in %ss -- %s",
                   format(Sys.time(), "%H:%M:%S"), scenario, s, elapsed, status))
  invisible(NULL)
}

if (run_all) {
  message("No sim_index given and SLURM_ARRAY_TASK_ID not set -- running all ",
          length(sims), " sim(s) for scenario '", scenario, "' sequentially.")
  for (idx in seq_along(sims)) run_and_checkpoint_one(idx)

  message("All sims finished for scenario '", scenario, "' -- combining results...")
  source(here::here("simulation/4b-conf-ints/combine_conf_int_functions.R"))
  combine_ps_summary_results(scenario, scenario_lookup)

} else {
  run_and_checkpoint_one(array_idx)
}

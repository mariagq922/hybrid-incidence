# ==============================================================================
# run_montecarlo.R
#
# HPC job script for Monte Carlo confidence intervals (adapted from
# 4c1-sim-mc-trimhc-95.R). One call = ONE simulation from ONE scenario --
# its 10,000 Monte Carlo draws run in PARALLEL across the CPUs allocated to
# THIS job (via future::plan(multisession)); separate sims run as separate
# SLURM array tasks, submitted via submit_conf_int_jobs.sh. Same
# parallelization shape as run_bootstrap.R.
#
# Output uses 4 healthcare-seeking approaches (main-terms PS, main-terms PS +
# CV truncation, LASSO PS, LASSO PS + CV truncation; see
# make_approach_specs_core() in conf_int_shared.R) x gems_msd (0 = all
# diarrhea, 1 = MSD), with hc_adjustment, gems_msd, gamma_cv and cutoff_cv
# columns, matching the same approaches in run_bootstrap.R.
# (CIs are ci_lower / ci_upper -- the Monte Carlo 2.5% / 97.5% quantiles.)
#
# NOTE: 4c1 defined f.sim.mc.normal() TWICE (lines 107-175 and 177-276 in
# the original) -- in R, sourcing a script with a duplicate function name
# just silently keeps the LAST definition, so the first one was dead code
# and is dropped here.
#
# Two modes, same as run_model_selection.R:
#   1. SINGLE-SIM MODE (cluster): sim comes from an explicit sim_index arg,
#      or from SLURM_ARRAY_TASK_ID under `sbatch --array=1-N`.
#   2. RUN-ALL MODE (local/sequential): omit sim_index and it runs every sim
#      for the scenario one after another, then auto-combines.
#
# Usage:
#   Rscript run_montecarlo.R <scenario> [sim_index]
# ==============================================================================

.libPaths(c("~/Rlibs", .libPaths()))

library(dplyr)
library(tidyr)
library(purrr)
library(future.apply)
library(data.table)
library(stringr)
library(tibble)
library(here)

here::i_am("simulation/4b-conf-ints/run_montecarlo.R")
source(here::here("simulation/scenario_config.R"))
source(here::here("simulation/4b-conf-ints/conf_int_shared.R"))

# increase available storage for futures
options(future.globals.maxSize = 8 * 1024^3)  # 8 GiB

# number of monte carlo simulations (per sim)
my_mc_sims <- 10000

# ---------------------------------------------------------------------------
# 1. Command args: which scenario, which sim (if any)
# ---------------------------------------------------------------------------
cargs <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript run_montecarlo.R <scenario> [sim_index]" = length(cargs) >= 1)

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

# ---------------------------------------------------------------------------
# 3. Parallel plan sized to THIS job's allocated CPUs (MC draws parallelize
# within one sim's job; separate sims parallelize via separate SLURM array
# tasks, not via more future workers here)
# ---------------------------------------------------------------------------
n_workers <- future::availableCores()
plan(multisession, workers = n_workers)
message("Using ", n_workers, " parallel worker(s) for Monte Carlo draws")

out_dir <- get_project_conf_int_dir("montecarlo", scenario)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

################################################################################
####### FUNCTIONS (from 4c1-sim-mc-trimhc-95.R, extended) ######################
################################################################################

# Estimate means and sd for adjustment parameters ----
# lasso_formula: this sim's LASSO-selected careseeking formula.
# The main-terms PS and EFGH models include factor(country), as in
# run_bootstrap.R (Approach 3 / numerator weight).
f.param <- function(d, lasso_formula) {
  # Group by `sim` and process separately
  d2 <- d |>
    group_by(sim) |>
    group_modify(~ {
      sim.df <- .x  # Data for the current simulation group

      ### Propensity score for healthcare seeking weights
      # hus == 1 rows span all 7 sites (country == 1 plus the 6
      # denominator-only sites) -- this model (and m.efgh1/m.efgh2 below) is
      # intentionally fit on ALL sites' HUS data for more precision. Its
      # predictions are used everywhere in sim.df, but only case rows (all
      # of which are country == 1) ever feed into the final incidence calc.
      m.hus <- glm(hus_careseek_mad ~ age +
                     fever_days +
                     vomit_days +
                     stools +
                     blood +
                     wealth_quintile +
                     factor(country),
                   data = sim.df |> filter(hus == 1), family = binomial)

      sim.df$p.ps <- predict(m.hus, newdata = sim.df, type = "response")
      sim.df$v.ps <- sim.df$p.ps*(1-sim.df$p.ps)
      sim.df$sd.ps <- sqrt(sim.df$v.ps)

      # Calculate prediction standard errors
      pred <- predict(m.hus, newdata = sim.df, type = "link", se.fit = TRUE)
      sim.df$se.ps <- pred$se.fit   # Standard errors of predicted values on the logit scale
      # propagate SEs to the probability scale using the delta method
      sim.df$var.ps <- pred$se.fit^2 * (sim.df$p.ps * (1 - sim.df$p.ps))^2
      sim.df$sd.ps <- sqrt(sim.df$var.ps)  # Standard deviation of the predicted probabilities

      ### Propensity scores from the LASSO careseeking model -- same
      ### delta-method sd as the main-terms PS above. Formula matches
      ### run_bootstrap.R (Approach 4).
      add_ps_model <- function(df, formula, nm) {
        m <- glm(formula, data = df |> filter(hus == 1), family = binomial)
        pr <- suppressWarnings(predict(m, newdata = df, type = "link", se.fit = TRUE))
        p <- plogis(pr$fit)
        df[[paste0("p.", nm)]] <- p
        df[[paste0("sd.", nm)]] <- pr$se.fit * p * (1 - p)
        df
      }
      sim.df <- add_ps_model(sim.df, lasso_formula, "lasso")

      ### Weight for % seeking care at EFGH
      m.efgh2 <- glm(hus_careseek_mad ~ factor(country),
                     data = sim.df |> filter(hus == 1), family = binomial)
      m.efgh1 <- glm(hus_careseek_efgh ~ factor(country),
                     data = sim.df |> filter(hus == 1), family = binomial)

      pred.efgh1 <- predict(m.efgh1, newdata = sim.df, type = "response", se.fit = TRUE)
      pred.efgh2 <- predict(m.efgh2, newdata = sim.df, type = "response", se.fit = TRUE)

      sim.df$w.efgh1 <- pred.efgh1$fit
      sim.df$w.efgh2 <- pred.efgh2$fit

      # Variance of predictions
      sim.df$var.efgh1 <- pred.efgh1$se.fit^2
      sim.df$var.efgh2 <- pred.efgh2$se.fit^2

      sim.df$p.efgh <- sim.df$w.efgh1 / sim.df$w.efgh2

      # Delta method for variance
      sim.df$var.efgh <- (sim.df$var.efgh1 / sim.df$w.efgh2^2) +
        ((sim.df$w.efgh1^2 * sim.df$var.efgh2) / sim.df$w.efgh2^4)

      # Standard deviation
      sim.df$sd.efgh <- sqrt(sim.df$var.efgh)

      ### Denominator weight for % area enumerated
      # pop == 1 rows now span all 7 sites (country == 1 matches cases; the
      # other 6 are denominator-only sites added purely to give the
      # careseeking models above more HUS data). The denominator itself
      # must stay restricted to country == 1's population -- pooling all 7
      # sites' population counts here would silently deflate the incidence
      # estimate. (The careseeking models above -- m.hus, m.efgh1, m.efgh2
      # -- are intentionally left fit on ALL sites' hus == 1 data.)
      m.area <- glm(cluster_complete ~ 1,
                    data = sim.df |> filter(pop == 1, country == 1), family = binomial)

      # Predict probabilities with standard errors
      pred.area <- predict(m.area, newdata = sim.df, type = "response", se.fit = TRUE)

      # Save predicted probabilities
      sim.df$p.area <- pred.area$fit

      # Variance of the linear predictor (logit scale)
      sim.df$var.eta <- pred.area$se.fit^2

      # Variance on the probability scale using the delta method
      sim.df$var.area <- (sim.df$p.area * (1 - sim.df$p.area))^2 * sim.df$var.eta

      # Standard deviation of the probability
      sim.df$sd.area <- sqrt(sim.df$var.area)

      # Return the modified data frame
      return(sim.df)
    })

  return(d2)
}

# logistic transformation for normal distribution ----
logistic_sample <- function(mean, sd, n) {
  # Transform mean and sd into the normal distribution scale
  norm_mean <- log(mean / (1 - mean))  # Logistic scale mean
  norm_sd <- sd / (mean * (1 - mean))  # Adjusted scale SD

  # Sample from normal and apply logistic transformation
  samples <- rnorm(n, mean = norm_mean, sd = norm_sd)
  transformed <- 1 / (1 + exp(-samples))  # Logistic transformation
  return(transformed)
}

# One set of incidence estimates: draw = TRUE gives one Monte Carlo draw
# (probabilities drawn with logistic_sample(), Poisson numerators);
# draw = FALSE gives the point estimate (fitted probabilities, expected
# numerators). Used for both so the point estimates and the draws are
# guaranteed to be computed the same way.
#
# Only case == 1 rows (numerators) and pop == 1 & country == 1 rows
# (denominator) feed the incidence, so those are all that's passed in.
# Probabilities that are one parameter for all case rows (area, efgh --
# case rows are all country 1) are drawn once, as in the original; the
# row-level propensity scores are drawn per row, as in the original.
# Weights are truncated at the fixed CV cutoff -- same as run_bootstrap.R.
calc_inc <- function(case_d, pop_d, specs, cuts, years, draw = FALSE) {

  draw_p <- function(p, sd, n) {
    if (draw) logistic_sample(mean = p, sd = sd, n = n) else rep_len(p, n)
  }
  n_case <- nrow(case_d)

  p.area <- draw_p(pop_d$p.area[1], pop_d$sd.area[1], 1)
  p.efgh <- draw_p(case_d$p.efgh[1], case_d$sd.efgh[1], 1)
  p_model <- list(
    ps    = draw_p(case_d$p.ps,    case_d$sd.ps,    n_case),
    lasso = draw_p(case_d$p.lasso, case_d$sd.lasso, n_case)
  )

  # Error check for invalid `sim.p` values
  if (any(unlist(c(list(p.area, p.efgh), p_model)) < 0 |
          unlist(c(list(p.area, p.efgh), p_model)) > 1, na.rm = TRUE)) {
    stop("Invalid values detected in simulated probabilities: outside [0, 1].")
  }

  w.efgh <- 1 / p.efgh

  # weights for every approach
  wts <- lapply(specs, function(sp) {
    w <- 1 / p_model[[sp$model]]
    switch(sp$trunc,
           none = w,
           cv  = pmin(w, cuts[[sp$model]]))
  })
  names(wts) <- vapply(specs, spec_kind, character(1))

  # numerators
  tac_pos <- case_d$tac_pos
  w_enroll <- case_d$w_enroll
  base <- c(list(crude = tac_pos,
                 enroll = w_enroll * tac_pos,
                 efgh = w_enroll * w.efgh * tac_pos),
            lapply(wts, function(w) w_enroll * w.efgh * w * tac_pos))

  # denominator
  denom <- sum(pop_d$raw_denom * (1 / p.area) * pop_d$enum_weight)
  if (denom == 0) {
    message("Warning: Denominator is zero.")
    denom <- 1e-6  # Prevent division by zero
  }

  out <- list(denom = denom)
  for (k in names(base)) {
    for (msd in 0:1) {
      b <- if (msd == 1) base[[k]] * case_d$gems_msd else base[[k]]
      lambda <- sum(b, na.rm = TRUE)
      # Ensure lambda values are valid before Poisson sampling
      num <- if (draw) rpois(1, lambda = max(lambda, 1e-6)) else lambda
      out[[ci_name(k, msd, "num")]] <- num
      out[[ci_name(k, msd, "inc")]] <- 100 * num * (1 / years) / denom
    }
  }
  data.frame(out, check.names = FALSE)
}

# Monte Carlo simulation drawing from normal distributions ----
f.sim.mc.normal <- function(case_d, pop_d, specs, cuts, years, mc_sim = 1000) {

  # Run simulations in parallel
  mc_results <- future_lapply(1:mc_sim, function(i) {
    tryCatch({
      calc_inc(case_d, pop_d, specs, cuts, years, draw = TRUE)
    }, error = function(e) {
      message("Error in iteration ", i, ": ", e$message)
      return(NULL)  # Skip failed iterations
    })
  }, future.seed = TRUE)  # Ensure reproducibility across workers

  # Remove NULL results (failed iterations)
  mc_results <- mc_results[!sapply(mc_results, is.null)]

  # Combine results into a single data frame
  bind_rows(mc_results, .id = "mc_sim")
}

################################################################################
####### PER-SIM MONTE CARLO PIPELINE ###########################################
################################################################################

run_montecarlo_for_sim <- function(obs_df, s) {

  # prep data ---- (same as run_bootstrap.R)
  # country is numeric in obs_df, but the LASSO formulas reference bare
  # `country`; make it a factor so it isn't fit as a linear slope over site IDs.
  obs_df <- as.data.frame(obs_df) %>%
    mutate(country = factor(country, levels = 1:7))

  lasso_formula <- lasso_formulas_by_sim[[as.character(s)]]
  if (is.null(lasso_formula)) {
    stop("No LASSO-selected formula found for sim ", s,
         " -- check model_formulas_by_sim_", scenario, ".rds")
  }

  # fixed (once-per-sim, whole-data) CV-selected truncation cutoffs ----
  # Same seed, data and call order as run_bootstrap.R, so gamma_cv / cutoff_cv
  # match the bootstrap's exactly. Seed is then reset to this method's own
  # stream, since select_gamma_cv()'s fold sampling consumes RNG draws.
  set.seed(2024 + s)
  fixed_cutoffs_df <- compute_fixed_cutoffs(obs_df)
  lasso_fixed_cutoffs_df <- compute_fixed_cutoffs(obs_df, ps_formula = lasso_formulas_by_sim)
  set.seed(2025 + s)

  cuts <- list(ps = fixed_cutoffs_df$cutoff_cv,
               lasso = lasso_fixed_cutoffs_df$cutoff_cv)
  specs <- make_approach_specs_core(fixed_cutoffs_df, lasso_fixed_cutoffs_df)

  # Add mean and sd for each parameter ----
  obs_df2 <- f.param(obs_df, lasso_formula) %>%
    ungroup() %>%
    select(p.area, sd.area,
           p.efgh, sd.efgh,
           p.ps, sd.ps,
           p.lasso, sd.lasso,
           sim, pop, raw_denom, enum_weight, case, years,
           tac_pos, w_enroll, gems_msd, country)

  case_d <- as.data.frame(obs_df2[obs_df2$case == 1, ])
  pop_d <- as.data.frame(obs_df2[obs_df2$pop == 1 & obs_df2$country == 1, ])

  # Ensure `years` is valid
  years <- unique(na.omit(case_d$years))
  if (length(years) != 1) {
    message("Warning: Multiple or missing values for 'years' found.")
    years <- mean(years, na.rm = TRUE)
  }

  # point estimates for this sim ----
  long_fmt <- function(x) {
    x %>%
      mutate(sim = s) %>%
      pivot_longer(cols = c(denom, starts_with("inc."), ends_with(".num")),
                   names_to = "inc_type", values_to = "est")
  }
  point_ests <- calc_inc(case_d, pop_d, specs, cuts, years, draw = FALSE) %>%
    long_fmt()

  # Run Monte Carlo simulation drawing from normal distribution -----
  mc_normal <- f.sim.mc.normal(case_d, pop_d, specs, cuts, years, mc_sim = my_mc_sims)

  norm_cis <- mc_normal %>%
    long_fmt() %>%
    group_by(sim, inc_type) %>%
    summarise(ci_lower = quantile(est, probs = 0.025),
              ci_upper = quantile(est, probs = 0.975),
              .groups = "drop")

  # join with point estimates ----
  mc_full <- point_ests %>%
    left_join(norm_cis, by = c("sim", "inc_type"))

  # label each healthcare-seeking approach (all-diarrhea and MSD), same as
  # run_bootstrap.R
  bind_rows(
    lapply(specs, function(spec) {
      bind_rows(
        build_cis_result(spec, full = mc_full, msd = 0),
        build_cis_result(spec, full = mc_full, msd = 1)
      )
    })
  )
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

  # Skip only if this sim already has a SUCCESSFUL result in the current
  # 4-approach format (see is_core_format()); older-format / failed / unreadable
  # checkpoints are rerun.
  if (file.exists(result_path)) {
    prev <- tryCatch(readRDS(result_path), error = function(e) NULL)
    if (!is.null(prev) && is.null(prev$error) && is_core_format(prev$mc_norm_cis)) {
      message("[", scenario, "] monte carlo sim ", s, " already done -- skipping.")
      return(invisible(NULL))
    }
    message("[", scenario, "] monte carlo sim ", s,
            " has a failed, unreadable or old-format checkpoint -- rerunning.")
  }

  obs_df_s <- obs_df_full %>% filter(sim == s)

  # seeded per-sim (2025 + s) rather than reusing one global seed for every
  # sim -- the original script ran all sims together under one seed in one
  # process; splitting into per-sim jobs means each sim now needs its own
  # decorrelated random stream for its Monte Carlo draws.
  set.seed(2025 + s)

  t0 <- Sys.time()
  res <- tryCatch(
    {
      mc_norm_cis <- run_montecarlo_for_sim(obs_df_s, s)
      list(sim = s, mc_norm_cis = mc_norm_cis)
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
  combine_montecarlo_results(scenario, scenario_lookup)

} else {
  run_and_checkpoint_one(array_idx)
}

plan(sequential)

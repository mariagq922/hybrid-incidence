# ==============================================================================
# run_bootstrap.R
#
# HPC job script for bootstrap confidence intervals (adapted from
# 4a-sim-boot-all.R). One call = ONE simulation from ONE scenario -- its
# R=1000 bootstrap replicates run in PARALLEL across the CPUs allocated to
# THIS job (via future::plan(multisession)); separate sims run as separate
# SLURM array tasks, submitted via submit_conf_int_jobs.sh.
#
# Two modes, same as run_model_selection.R:
#   1. SINGLE-SIM MODE (cluster): sim comes from an explicit sim_index arg,
#      or from SLURM_ARRAY_TASK_ID under `sbatch --array=1-N`.
#   2. RUN-ALL MODE (local/sequential): omit sim_index and it runs every sim
#      for the scenario one after another, then auto-combines.
#
# Usage:
#   Rscript run_bootstrap.R <scenario> [sim_index]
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

here::i_am("simulation/4b-conf-ints/run_bootstrap.R")
source(here::here("simulation/scenario_config.R"))
source(here::here("simulation/4b-conf-ints/conf_int_shared.R"))

# increase available storage for futures (large per-worker objects)
options(future.globals.maxSize = 4 * 1024 * 1024 * 1024)  # 4 GB

# number of bootstrap replicates
R <- 1000

# ---------------------------------------------------------------------------
# 1. Command args: which scenario, which sim (if any) -- same pattern as
# run_model_selection.R
# ---------------------------------------------------------------------------
cargs <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript run_bootstrap.R <scenario> [sim_index]" = length(cargs) >= 1)

scenario <- cargs[[1]]
this_scenario <- get_scenario(scenario, scenario_lookup)
my.path <- get_project_sim_path(this_scenario)  # simulated datasets live on project storage, not the home repo
my.name <- this_scenario$name

explicit_idx <- if (length(cargs) >= 2) suppressWarnings(as.integer(cargs[[2]])) else NA
slurm_idx <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA)))
array_idx <- if (!is.na(explicit_idx)) explicit_idx else slurm_idx
run_all <- is.na(array_idx)

# ---------------------------------------------------------------------------
# 2. Load this scenario's data (all sims -- filtered down to one sim per
# call inside run_and_checkpoint_one() below) and its per-sim LASSO formulas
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
# 3. Parallel plan sized to THIS job's allocated CPUs (bootstrap replicates
# parallelize within one sim's job; separate sims parallelize via separate
# SLURM array tasks, not via more future workers here)
# ---------------------------------------------------------------------------
n_workers <- future::availableCores()
plan(multisession, workers = n_workers)
message("Using ", n_workers, " parallel worker(s) for bootstrap replicates")

out_dir <- get_project_conf_int_dir("bootstrap", scenario)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

################################################################################
####### FUNCTIONS (verbatim from 4a-sim-boot-all.R) ###########################
################################################################################


# function for incidence ----
inc_fun <- function(d, i) {
  # Group by `sim` and process separately
  tac_inc <- d |> 
    group_by(sim) |> 
    group_modify(function(.x, .y) {
      boot_sample <- .x  # Data for the current simulation group
      sim_id <- .y$sim   # current sim, used to look up fixed cutoffs
      
      # Check if all rows with case == 1 have hus_careseek_mad == 0
      if (all(boot_sample$hus_careseek_mad[boot_sample$hus == 1] == 0) |
          all(boot_sample$hus_careseek_efgh[boot_sample$hus == 1] == 0)) {
        return(data.frame())  # Skip this bootstrap replicate
      }
      
      #### ADJUST FOR HEALTHCARE SEEKING

      ### APPROACH 1: marginal % -- now via a logistic model instead of a
      # plain mean. Since hus == 1 spans all 7 sites but the resulting
      # hc.prop is only ever applied to country == 1 case rows (via tac_pos
      # below), country is included as a term so the country-1-specific
      # marginal rate is what gets predicted, rather than a rate pooled
      # across all 7 sites' country compositions. (With country included,
      # this is no longer literally "intercept-only" -- it's the smallest
      # model that still accounts for the site mismatch; see note on
      # Approach 3 below, which has the same mismatch but is left as-is.)
      m.hc.prop <- glm(hus_careseek_mad ~ factor(country),
                        data = boot_sample |> filter(hus == 1), family = binomial)

      boot_sample$hc.prop <- predict(m.hc.prop, newdata = boot_sample, type = "response")

      ### APPROACH 2: logistic model with age group, or age group x wealth,
      # as predictors -- replaces the exact stratified proportions (group_by +
      # mean) with fitted probabilities from a glm(). agegroup and
      # wealth_quintile are wrapped in factor() so each is treated as
      # categorical (matching the original stratification) rather than
      # numeric/continuous. country is fully interacted (not just added as a
      # main effect) so each model yields country-specific age (or
      # age x wealth) strata, rather than a single age/age-wealth pattern
      # shared across all 7 sites and merely shifted by country. hc.prop.age/
      # hc.prop.age.wealth only ever get applied to country == 1 case rows.
      # These no longer require every predictor combination to have at least
      # one hus == 1 row (a strength when cells get sparse in bootstrap
      # resamples), though a *factor level* entirely absent from the
      # hus == 1 training data would still error out at predict() -- same
      # failure mode as Approach 3's PS model below.

      # age group x country
      m.hc.prop.age <- glm(hus_careseek_mad ~ factor(agegroup) * factor(country),
                            data = boot_sample |> filter(hus == 1), family = binomial)

      boot_sample$hc.prop.age <- predict(m.hc.prop.age, newdata = boot_sample, type = "response")

      # age group x wealth x country (three-way interaction -- this is what
      # makes each country's age x wealth strata independent of the others,
      # while still borrowing strength/smoothing relative to the exact
      # stratified means within each country)
      m.hc.prop.age.wealth <- glm(hus_careseek_mad ~ factor(agegroup) * factor(wealth_quintile) * factor(country),
                                   data = boot_sample |> filter(hus == 1), family = binomial)

      boot_sample$hc.prop.age.wealth <- predict(m.hc.prop.age.wealth, newdata = boot_sample, type = "response")

      ### APPROACH 3: propensity scores from main terms only model
      # hus == 1 rows span all 7 sites (country == 1 plus the 6
      # denominator-only sites), so this model -- and every other
      # careseeking model in this function (hc.prop*, m.hus.lasso, m.efgh1,
      # m.efgh2) -- is fit on ALL sites' HUS data by design, for more
      # precision. Its resulting propensity scores are then only ever
      # *used* for case == 1 rows (via the tac_pos multiplier below, which
      # is 0 for non-case rows) -- and case rows are always country == 1,
      # since cases are only ever simulated at that site. factor(country) is
      # included below for the same reason it was added to Approaches 1/2 --
      # so the propensity score reflects country == 1's careseeking behavior
      # rather than a rate pooled across all 7 sites' compositions. LASSO's
      # per-sim formula (m.hus.lasso below) already includes country where
      # selected, so it's left as-is; m.efgh1/m.efgh2 get the same fix just
      # below.
      m.hus <- glm(hus_careseek_mad ~ age +
                     fever_days +
                     vomit_days +
                     stools +
                     blood +
                     wealth_quintile +
                     factor(country),
                   data = boot_sample |> filter(hus == 1), family = binomial)
      
      boot_sample$ps <- predict(m.hus, newdata = boot_sample, type = "response")
      
      # ps weights
      boot_sample$wt <- 1/boot_sample$ps
      
      ### APPROACH 3A: truncate weights from main terms model propensity scores

      # truncate weights at 99% and 95%
      boot_sample <- boot_sample |>
        group_by(case) |>
        mutate(wt99 = if_else(wt > quantile(wt, .99),
                            quantile(wt, .99), wt),
               wt95 = if_else(wt > quantile(wt, .95),
                              quantile(wt, .95), wt)) |>
        ungroup()

      # apply the fixed (once-per-sim, whole-data) CV cutoff. 
      cutoffs_row <- fixed_cutoffs_df |> filter(sim == sim_id)
      cutoff_cv_val <- cutoffs_row$cutoff_cv
      
      boot_sample <- boot_sample |>
        mutate(
          wtcv = if_else(case == 1 & wt > cutoff_cv_val, cutoff_cv_val, wt)
        )

      ### APPROACH 4: propensity scores from LASSO model (sim-specific
      ### formula, selected per sim by the HPC group-lasso pipeline)
      lasso_model_sim <- lasso_formulas_by_sim[[as.character(sim_id)]]
      if (is.null(lasso_model_sim)) {
        stop("No LASSO-selected formula found for sim ", sim_id,
             " -- check model_formulas_by_sim_", scenario, ".rds")
      }
      m.hus.lasso <- glm(lasso_model_sim,
                   data = boot_sample |> filter(hus == 1), family = binomial)
      
      boot_sample$ps.lasso <- predict(m.hus.lasso, newdata = boot_sample, type = "response")
      
      # ps weights
      boot_sample$wt.lasso <- 1/boot_sample$ps.lasso

      ### APPROACH 4A: truncate weights from LASSO model propensity scores
      
      # truncate weights at 99% and 95%
      boot_sample <- boot_sample |>
        group_by(case) |>
        mutate(wt99.lasso = if_else(wt.lasso > quantile(wt.lasso, .99),
                            quantile(wt.lasso, .99), wt.lasso),
               wt95.lasso = if_else(wt.lasso > quantile(wt.lasso, .95),
                              quantile(wt.lasso, .95), wt.lasso)) |>
        ungroup()
      
      # apply the fixed (once-per-sim, whole-data) CV cutoff. 
      lasso_cutoffs_row <- lasso_fixed_cutoffs_df |> filter(sim == sim_id)
      lasso_cutoff_cv_val <- lasso_cutoffs_row$cutoff_cv
      
      boot_sample <- boot_sample |>
        mutate(
          wtcv.lasso = if_else(case == 1 & wt.lasso > lasso_cutoff_cv_val, lasso_cutoff_cv_val, wt.lasso)
        )

      ### APPROACH 5: propensity scores from the "true" healthcare-seeking
      ### model -- the generating model's terms (model.mad) + country main
      ### effect (see true_ps_formula at the top). Coefficients are still
      ### estimated from this replicate's hus == 1 rows (all 7 sites), like
      ### the other approaches; only the model's form is taken as known.
      ### country is a factor here (converted in run_bootstrap_for_sim), so
      ### case rows (all country == 1) get country 1's intercept.
      m.hus.true <- glm(true_ps_formula,
                        data = boot_sample |> filter(hus == 1), family = binomial)

      boot_sample$ps.true <- predict(m.hus.true, newdata = boot_sample, type = "response")

      # ps weights
      boot_sample$wt.true <- 1/boot_sample$ps.true

      ### APPROACH 5A: truncate weights from the "true" model propensity scores

      # truncate weights at 99% and 95%
      boot_sample <- boot_sample |>
        group_by(case) |>
        mutate(wt99.true = if_else(wt.true > quantile(wt.true, .99),
                                   quantile(wt.true, .99), wt.true),
               wt95.true = if_else(wt.true > quantile(wt.true, .95),
                                   quantile(wt.true, .95), wt.true)) |>
        ungroup()

      # apply the fixed (once-per-sim, whole-data) CV cutoff.
      true_cutoffs_row <- true_fixed_cutoffs_df |> filter(sim == sim_id)
      true_cutoff_cv_val <- true_cutoffs_row$cutoff_cv

      boot_sample <- boot_sample |>
        mutate(
          wtcv.true = if_else(case == 1 & wt.true > true_cutoff_cv_val, true_cutoff_cv_val, wt.true)
        )
      
      #### NUMERATOR WEIGHT
      # Same 7-sites-fit / country-1-applied mismatch as Approaches 1-3
      # above -- w_efgh is only ever multiplied into rows via tac_pos, which
      # is 0 for non-case rows, and case rows are always country == 1.
      m.efgh2 <- glm(hus_careseek_mad ~ factor(country), 
                     data = boot_sample |> filter(hus == 1), family = binomial)
      m.efgh1 <- glm(hus_careseek_efgh ~ factor(country), 
                     data = boot_sample |> filter(hus == 1), family = binomial)
      
      boot_sample$w.efgh2 <- predict(m.efgh2, newdata = boot_sample, type = "response")
      boot_sample$w.efgh1 <- predict(m.efgh1, newdata = boot_sample, type = "response")
      
      boot_sample$w_efgh <- 1/(boot_sample$w.efgh1 / boot_sample$w.efgh2)
      
      boot_sample <- boot_sample |> 
        mutate(w.n.tac.hc.prop = w_enroll * w_efgh * (1/hc.prop) * (1/years) * tac_pos,
               w.n.tac.hc.prop.age = w_enroll * w_efgh * (1/hc.prop.age) * (1/years) * tac_pos,
               w.n.tac.hc.prop.age.wealth = w_enroll * w_efgh * (1/hc.prop.age.wealth) * (1/years) * tac_pos,
               w.n.tac.wt = w_enroll * w_efgh * wt * (1/years) * tac_pos,
               w.n.tac.wt99 = w_enroll * w_efgh * wt99 * (1/years) * tac_pos,
               w.n.tac.wt95 = w_enroll * w_efgh * wt95 * (1/years) * tac_pos,
               w.n.tac.wtcv = w_enroll * w_efgh * wtcv * (1/years) * tac_pos,
               w.n.tac.wt.lasso = w_enroll * w_efgh * wt.lasso * (1/years) * tac_pos,
               w.n.tac.wt99.lasso = w_enroll * w_efgh * wt99.lasso * (1/years) * tac_pos,
               w.n.tac.wt95.lasso = w_enroll * w_efgh * wt95.lasso * (1/years) * tac_pos,
               w.n.tac.wtcv.lasso = w_enroll * w_efgh * wtcv.lasso * (1/years) * tac_pos,
               w.n.tac.wt.true = w_enroll * w_efgh * wt.true * (1/years) * tac_pos,
               w.n.tac.wt99.true = w_enroll * w_efgh * wt99.true * (1/years) * tac_pos,
               w.n.tac.wt95.true = w_enroll * w_efgh * wt95.true * (1/years) * tac_pos,
               w.n.tac.wtcv.true = w_enroll * w_efgh * wtcv.true * (1/years) * tac_pos)
      
      #### DENOMINATOR WEIGHT
      # pop == 1 rows now span all 7 sites (country == 1 matches cases;
      # countries 2:N are denominator-only sites added purely to give the
      # careseeking models above more HUS data). The denominator itself must
      # stay restricted to country == 1's population, since that's the only
      # site cases were ever drawn from -- pooling all 7 sites' population
      # counts here would silently deflate every incidence estimate.
      m.area <- glm(cluster_complete ~ 1, 
                    data = boot_sample |> filter(pop == 1, country == 1))
      
      boot_sample$p.area <- predict(m.area, newdata = boot_sample, type = "response")
      boot_sample$w.area <- 1 / boot_sample$p.area
      boot_sample$p.hh.enum <- 1/boot_sample$enum_weight
      
      boot_sample$wt.d <- ifelse(boot_sample$pop == 1 & boot_sample$country == 1,
                                 boot_sample$raw_denom * boot_sample$w.area * boot_sample$enum_weight,
                                 0)
      
      years <- unique(boot_sample$years[boot_sample$case == 1])
      ### Incidence
      boot_sample |> 
        summarise(
          mean_p_area = mean(p.area[pop == 1 & country == 1], na.rm = TRUE),
          mean_inv_enum_weight = mean(p.hh.enum[pop == 1 & country == 1 & cluster_complete == 1], na.rm = TRUE),
          mean_raw_denom = mean(raw_denom[pop == 1 & country == 1 & cluster_complete == 1], na.rm = TRUE),
          denom_cluster = sum((raw_denom * w.area)[country == 1]),
          denom = sum(wt.d),
          tac.crude.num = sum(tac_pos),
          tac.enroll.num = sum(w_enroll * tac_pos),
          tac.efgh.num = sum(w_enroll * w_efgh * tac_pos),
          tac.hcprop.num = sum(w_enroll * w_efgh * (1/hc.prop) * tac_pos),
          tac.hcprop.age.num = sum(w_enroll * w_efgh * (1/hc.prop.age) * tac_pos),
          tac.hcprop.age.wealth.num = sum(w_enroll * w_efgh * (1/hc.prop.age.wealth) * tac_pos),
          tac.wt.num = sum(w_enroll * w_efgh * wt * tac_pos),
          tac.wt99.num = sum(w_enroll * w_efgh * wt99 * tac_pos),
          tac.wt95.num = sum(w_enroll * w_efgh * wt95 * tac_pos),
          tac.wtcv.num = sum(w_enroll * w_efgh * wtcv * tac_pos),
          tac.wt.lasso.num = sum(w_enroll * w_efgh * wt.lasso * tac_pos),
          tac.wt99.lasso.num = sum(w_enroll * w_efgh * wt99.lasso * tac_pos),
          tac.wt95.lasso.num = sum(w_enroll * w_efgh * wt95.lasso * tac_pos),
          tac.wtcv.lasso.num = sum(w_enroll * w_efgh * wtcv.lasso * tac_pos),
          tac.wt.true.num = sum(w_enroll * w_efgh * wt.true * tac_pos),
          tac.wt99.true.num = sum(w_enroll * w_efgh * wt99.true * tac_pos),
          tac.wt95.true.num = sum(w_enroll * w_efgh * wt95.true * tac_pos),
          tac.wtcv.true.num = sum(w_enroll * w_efgh * wtcv.true * tac_pos),
          tac.msd.crude.num = sum(tac_pos * gems_msd),
          tac.msd.enroll.num = sum(w_enroll * tac_pos * gems_msd),
          tac.msd.efgh.num = sum(w_enroll * w_efgh * tac_pos * gems_msd),
          tac.msd.hcprop.num = sum(w_enroll * w_efgh * (1/hc.prop) * tac_pos * gems_msd),
          tac.msd.hcprop.age.num = sum(w_enroll * w_efgh * (1/hc.prop.age) * tac_pos * gems_msd),
          tac.msd.hcprop.age.wealth.num = sum(w_enroll * w_efgh * (1/hc.prop.age.wealth) * tac_pos * gems_msd),
          tac.msd.wt.num = sum(w_enroll * w_efgh * wt * tac_pos * gems_msd),
          tac.msd.wt99.num = sum(w_enroll * w_efgh * wt99 * tac_pos * gems_msd),
          tac.msd.wt95.num = sum(w_enroll * w_efgh * wt95 * tac_pos * gems_msd),
          tac.msd.wtcv.num = sum(w_enroll * w_efgh * wtcv * tac_pos * gems_msd),
          tac.msd.wt.lasso.num = sum(w_enroll * w_efgh * wt.lasso * tac_pos * gems_msd),
          tac.msd.wt99.lasso.num = sum(w_enroll * w_efgh * wt99.lasso * tac_pos * gems_msd),
          tac.msd.wt95.lasso.num = sum(w_enroll * w_efgh * wt95.lasso * tac_pos * gems_msd),
          tac.msd.wtcv.lasso.num = sum(w_enroll * w_efgh * wtcv.lasso * tac_pos * gems_msd),
          tac.msd.wt.true.num = sum(w_enroll * w_efgh * wt.true * tac_pos * gems_msd),
          tac.msd.wt99.true.num = sum(w_enroll * w_efgh * wt99.true * tac_pos * gems_msd),
          tac.msd.wt95.true.num = sum(w_enroll * w_efgh * wt95.true * tac_pos * gems_msd),
          tac.msd.wtcv.true.num = sum(w_enroll * w_efgh * wtcv.true * tac_pos * gems_msd)
        ) |>
        mutate(
          inc.tac.crude = 100 * tac.crude.num * (1 / years) / denom,
          inc.tac.enroll = 100 * tac.enroll.num * (1 / years) / denom,
          inc.tac.efgh = 100 * tac.efgh.num * (1 / years) / denom,
          inc.tac.hcprop = 100 * tac.hcprop.num * (1 / years) / denom,
          inc.tac.hcprop.age = 100 * tac.hcprop.age.num * (1 / years) / denom,
          inc.tac.hcprop.age.wealth = 100 * tac.hcprop.age.wealth.num * (1 / years) / denom,
          inc.tac.wt = 100 * tac.wt.num * (1 / years) / denom,
          inc.tac.wt99 = 100 * tac.wt99.num * (1 / years) / denom,
          inc.tac.wt95 = 100 * tac.wt95.num * (1 / years) / denom,
          inc.tac.wtcv = 100 * tac.wtcv.num * (1 / years) / denom,
          inc.tac.wt.lasso = 100 * tac.wt.lasso.num * (1 / years) / denom,
          inc.tac.wt99.lasso = 100 * tac.wt99.lasso.num * (1 / years) / denom,
          inc.tac.wt95.lasso = 100 * tac.wt95.lasso.num * (1 / years) / denom,
          inc.tac.wtcv.lasso = 100 * tac.wtcv.lasso.num * (1 / years) / denom,
          inc.tac.wt.true = 100 * tac.wt.true.num * (1 / years) / denom,
          inc.tac.wt99.true = 100 * tac.wt99.true.num * (1 / years) / denom,
          inc.tac.wt95.true = 100 * tac.wt95.true.num * (1 / years) / denom,
          inc.tac.wtcv.true = 100 * tac.wtcv.true.num * (1 / years) / denom,
          inc.tac.msd.crude = 100 * tac.msd.crude.num * (1 / years) / denom,
          inc.tac.msd.enroll = 100 * tac.msd.enroll.num * (1 / years) / denom,
          inc.tac.msd.efgh = 100 * tac.msd.efgh.num * (1 / years) / denom,
          inc.tac.msd.hcprop = 100 * tac.msd.hcprop.num * (1 / years) / denom,
          inc.tac.msd.hcprop.age = 100 * tac.msd.hcprop.age.num * (1 / years) / denom,
          inc.tac.msd.hcprop.age.wealth = 100 * tac.msd.hcprop.age.wealth.num * (1 / years) / denom,
          inc.tac.msd.wt = 100 * tac.msd.wt.num * (1 / years) / denom,
          inc.tac.msd.wt99 = 100 * tac.msd.wt99.num * (1 / years) / denom,
          inc.tac.msd.wt95 = 100 * tac.msd.wt95.num * (1 / years) / denom,
          inc.tac.msd.wtcv = 100 * tac.msd.wtcv.num * (1 / years) / denom,
          inc.tac.msd.wt.lasso = 100 * tac.msd.wt.lasso.num * (1 / years) / denom,
          inc.tac.msd.wt99.lasso = 100 * tac.msd.wt99.lasso.num * (1 / years) / denom,
          inc.tac.msd.wt95.lasso = 100 * tac.msd.wt95.lasso.num * (1 / years) / denom,
          inc.tac.msd.wtcv.lasso = 100 * tac.msd.wtcv.lasso.num * (1 / years) / denom,
          inc.tac.msd.wt.true = 100 * tac.msd.wt.true.num * (1 / years) / denom,
          inc.tac.msd.wt99.true = 100 * tac.msd.wt99.true.num * (1 / years) / denom,
          inc.tac.msd.wt95.true = 100 * tac.msd.wt95.true.num * (1 / years) / denom,
          inc.tac.msd.wtcv.true = 100 * tac.msd.wtcv.true.num * (1 / years) / denom
        )
      
    })
  
  return(tac_inc)
}

# function to bootstrap (by child/cluster) ----

boot_fun <- function(d) {
  
  # Convert the data frame to a data.table
  d <- as.data.table(d)
  
  repeat {

    # make shell list for sampled IDs in each resample
    # stratified by simulation, case vs population data, AND country (see
    # strat's construction in run_bootstrap_for_sim() for why) -- this loop
    # itself is unchanged, it just now sees more (finer) strata
    sampled_ids <- vector("list", length(unique(d$strat)))
    
    for (j in unique(d$strat)) {
      # pull unique child and population cluster IDs
      ids <- unique(d$id2[d$strat == j])
      
      # Sample with replacement, respecting the original frequency of each ID
      sampled_ids[[j]] <- sample(ids, length(ids), replace = TRUE)
    }
    
    # Flatten the list into a single vector
    sampled_ids <- unlist(sampled_ids)
    
    # Create a frequency table for sampled IDs
    id_freq <- table(sampled_ids)
    
    # Filter boot_sample based on sampled_ids and their frequencies
    boot_sample <- d[id2 %in% names(id_freq)]
    boot_sample <- boot_sample[rep(seq_len(.N), id_freq[boot_sample$id2]), ]
    
    # Call the incidence function
    result <- inc_fun(boot_sample, sampled_ids)
    
    # Break the loop if a valid result is produced
    if (!is.null(result)) {
      return(result)
    }
    # Otherwise, repeat until a valid result is generated
  }
}


# functions for confidence intervals ----

# functions for confidence intervals ----

# Function to calculate Wald-style confidence intervals with log conversion
wald_log_ci <- function(boot_matrix, est, level = 0.95) {
  
  # Apply log transformation across all columns (bootstrap replicates per column)
  log_boot <- apply(boot_matrix, 2, log)
  
  # Apply log transformation to the observed estimates
  log_obs <- log(est)
  
  # Compute the standard error (SD of log-transformed bootstrap samples)
  se_log <- apply(log_boot, 2, sd, na.rm = TRUE)
  
  # Compute z-score for the given confidence level
  z_score <- qnorm((1 + level) / 2)
  
  # Calculate the lower and upper CIs in log space
  lower_log <- log_obs - z_score * se_log
  upper_log <- log_obs + z_score * se_log
  
  # Backtransform CIs to original scale (exp function)
  lower <- exp(lower_log)
  upper <- exp(upper_log)
  
  # Return confidence intervals as dataframe
  return(data.frame(lower = lower, upper = upper))
}

# Function to calculate percentile confidence intervals
percentile_ci <- function(boot_matrix, level = 0.95) {
  # Compute percentiles for each column
  lower <- apply(boot_matrix, 2, function(x) quantile(x, probs = (1 - level) / 2, na.rm = TRUE))
  upper <- apply(boot_matrix, 2, function(x) quantile(x, probs = 1 - (1 - level) / 2, na.rm = TRUE))
  
  return(data.frame(lower = lower, upper = upper))
}

# Main function to estimate CIs across simulations 
estimate_cis <- function(df, grp_var, level = 0.95) {
  
  df %>%
    pivot_longer(
      cols = c(denom, starts_with("inc."), ends_with(".num")),
      names_to = "inc_type",
      values_to = "value"
    ) %>%
    group_by({{ grp_var }}, inc_type) %>%
    summarize(
      # Create bootstrap matrix by simulation number
      boot_matrix = list(matrix(value[boot != 0], ncol = 1)),
      est = list(matrix(value[boot == 0], ncol = 1)),
      .groups = "drop"
    ) %>%
    mutate(
      est = unlist(est),
      # Calculate Wald and Percentile CIs for each result type
      wald_cis = map2(boot_matrix, est, ~ wald_log_ci(.x, .y, level)),
      perc_cis = map(boot_matrix, ~ percentile_ci(.x, level))
    ) %>%
    # Unnest results with `names_sep` to avoid name collisions
    unnest(c(wald_cis, perc_cis), names_sep = "_")
  
}

################################################################################
####### PER-SIM BOOTSTRAP PIPELINE #############################################
################################################################################

# Runs the full bootstrap CI pipeline for ONE sim's data (obs_df already
# filtered to a single sim). Mirrors 4a-sim-boot-all.R's body exactly --
# group_by(sim) calls throughout become trivial single-group operations
# since there's only one sim's worth of rows here.
run_bootstrap_for_sim <- function(obs_df, s) {

# prep data ----
obs_df2 <- as.data.table(obs_df)
obs_df2 <- obs_df2 %>% 
  mutate(data = case_when(hus == 1 ~ "Pop",
                          case == 1 ~ "Cases",
                          pop == 1 ~ "Pop"),
         # Stratified by data type (Pop vs Cases), sim, AND country. Pop
         # rows now span all 7 sites (country == 1 plus the 6
         # denominator-only sites); without the country term here, a single
         # "Pop" stratum would pool all 7 sites' clusters into one
         # resampling pool, so a bootstrap replicate could by chance draw
         # disproportionately from one site over another instead of
         # preserving each site's own cluster count. Adding country splits
         # "Pop" into 7 sub-strata (one per site) that are each resampled
         # independently at their own size. Cases are always country == 1,
         # so this is a no-op for the "Cases" stratum -- it stays a single
         # sub-stratum, same as before.
         strat = paste0(data," - ",sim,"-",country)) %>% 
  mutate(strat = factor(strat)) %>% 
  # country is numeric in obs_df, but the LASSO formulas reference bare
  # `country` (selected as dummies in run_model_selection.R). Without this,
  # glm() would fit country -- and every country interaction -- as a linear
  # slope over site IDs 1:7, misestimating country 1's propensity scores.
  mutate(country = factor(country, levels = 1:7)) %>% 
  mutate(id2 = ifelse(case == 1,
                      paste0(sim,"-case-",id),
                      paste0(sim,"-cluster-",id))) |> 
  mutate(agegroup = case_when(age < 12 ~ 1,
                                    age < 18 ~ 2,
                                    age < 24 ~ 3,
                                    age < 30 ~ 4,
                                    age < 36 ~ 5))

# refresh dataset ----
df.m.boot <- obs_df2

  # estimate the fixed CV-selected cutoff once, using the whole (unresampled)
  # data for this sim. Seeded per-sim (2024 + s) rather than reusing a single
  # global seed for every sim -- the original script bootstrapped all sims
  # together under one seed in one run; splitting into per-sim jobs means
  # each sim now needs its own decorrelated random stream to avoid every
  # sim's bootstrap resampling pattern being identical.
  set.seed(2024 + s)
  # NOTE: <<- (not <-) is required here. inc_fun() is defined once at the
  # top level (so its ~200-line body isn't redefined on every sim) and
  # references fixed_cutoffs_df/lasso_fixed_cutoffs_df/true_fixed_cutoffs_df
  # by lexical scoping --
  # R resolves those free variables based on where inc_fun was DEFINED
  # (globally), not where it's CALLED FROM. A plain `<-` here would make
  # them local to run_bootstrap_for_sim() and invisible to inc_fun(),
  # causing "object 'fixed_cutoffs_df' not found". <<- places them in the
  # global environment instead, matching the shared-environment design the
  # original (unsplit) script relied on.
  fixed_cutoffs_df <<- compute_fixed_cutoffs(df.m.boot)
  lasso_fixed_cutoffs_df <<- compute_fixed_cutoffs(df.m.boot, ps_formula = lasso_formulas_by_sim)
  true_fixed_cutoffs_df <<- compute_fixed_cutoffs(df.m.boot, ps_formula = true_ps_formula)

# 'observed' point estimates using complete data ----
obs_est <- inc_fun(df.m.boot,unique(df.m.boot$id2))

obs_est_df <- as.data.frame(obs_est) %>% 
  mutate(boot = 0) 

  # bootstrap replicates, parallelized across this job's workers ----
  # Reset the seed again here (matching the original script's own double
  # set.seed(2024) -- once before compute_fixed_cutoffs, again immediately
  # before the bootstrap loop). compute_fixed_cutoffs()'s internal CV-fold
  # sampling (in select_gamma_cv) consumes RNG draws; without resetting
  # again here, the bootstrap loop's starting RNG state would depend on how
  # many draws that consumed, making it diverge from the original even with
  # the same seed value.
  set.seed(2024 + s)
  boot_results <- future_lapply(1:R, future.seed = TRUE, function(i) {
    boot_fun(df.m.boot)
  })

  boot_results_df <- bind_rows(boot_results, .id = "boot")

  # results with CIs ----
# add 'observed' point estimates (boot = 0)
results_df <- boot_results_df %>% 
  ungroup() %>% 
  mutate(boot = as.numeric(boot)) %>% 
  add_row(obs_est_df)

cis_result_full <- estimate_cis(results_df, sim) %>% 
  select(-boot_matrix)

# each healthcare-seeking approach's "overall" row comes from a specific
# pair of inc_type values in results_df (its numerator and its incidence
# column); cutoffs_df is only needed for the two CV-truncation approaches,
# which each get their own gamma_cv/cutoff_cv joined in from their
# respective per-sim fixed cutoffs
approach_specs <- make_approach_specs(fixed_cutoffs_df, lasso_fixed_cutoffs_df, true_fixed_cutoffs_df)

  # gems_msd distinguishes the outcome: 0 = all diarrhea (original
  # estimates), 1 = MSD (moderate-to-severe diarrhea, cases with
  # gems_msd == 1). Each approach contributes both subsets, bound together.
  cis_result_all <- bind_rows(
    lapply(approach_specs, function(spec) {
      bind_rows(
        build_cis_result(spec, full = cis_result_full, msd = 0),
        build_cis_result(spec, full = cis_result_full, msd = 1)
      )
    })
  )

  cis_result_all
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

  # Skip only if this sim already has a SUCCESSFUL result; rerun it if the
  # checkpoint recorded an error or can't be read (e.g. a job killed
  # mid-write), so resubmitting retries failures without redoing finished sims.
  if (file.exists(result_path)) {
    prev <- tryCatch(readRDS(result_path), error = function(e) NULL)
    if (!is.null(prev) && is.null(prev$error)) {
      message("[", scenario, "] bootstrap sim ", s, " already done -- skipping.")
      return(invisible(NULL))
    }
    message("[", scenario, "] bootstrap sim ", s, " has a failed or unreadable checkpoint (",
            if (is.null(prev)) "unreadable file" else prev$error, ") -- rerunning.")
  }

  obs_df_s <- obs_df_full %>% filter(sim == s)

  t0 <- Sys.time()
  res <- tryCatch(
    {
      cis_result_all <- run_bootstrap_for_sim(obs_df_s, s)
      list(sim = s, cis_result_all = cis_result_all)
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
  combine_bootstrap_results(scenario, scenario_lookup)

} else {
  run_and_checkpoint_one(array_idx)
}

plan(sequential)

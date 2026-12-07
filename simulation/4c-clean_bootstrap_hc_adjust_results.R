# ==============================================================================
# clean-bootstrap-results-all-scenarios.R
#
# Cleans/formats bootstrap confidence-interval results across ALL scenarios,
# merging with the true incidence values to compute:
#   - bias:      (est - true_est) / true_est
#   - coverage:  1 if the CI straddles true_est, else 0
#   - width:     ci_upper - ci_lower
#
# Adapted from 4d-clean-join-results.R's "merge incidence confidence
# interval data" section, generalized in three ways:
#
#   1. Loops over every scenario (via scenario_config.R) instead of running
#      once per scenario with my.path/my.name set by hand beforehand, and
#      combines everything into one output with a `scenario` column.
#
#   2. Reads the single combined boot_ci_all.RDS produced by the current
#      HPC bootstrap pipeline, instead of four separate files
#      (boot_ci.RDS + sens_hc_prop_boot_ci.RDS + sens_hc_trim99_boot_ci.RDS +
#      sens_hc_trim95_boot_ci.RDS). Those separate sensitivity-analysis
#      files no longer exist -- boot_ci_all.RDS now covers all 15
#      sensitivity approaches (not just 3) via an `hc_adjustment` column,
#      following the earlier refactor of the bootstrap script.
#
#   3. Handles the MSD (moderate-to-severe diarrhea) dimension properly:
#      true_inc.RDS has parallel "msd_"-prefixed columns (msd_enroll_num,
#      msd_all_inc, etc.) giving genuine MSD-specific truth at every outcome
#      level (crude/enroll/efgh/overall, not just overall), matching how
#      boot_ci_all.RDS tags every row -- not just "overall" rows -- with
#      gems_msd (0 = all-diarrhea, 1 = MSD). gems_msd is included as a join
#      key so each row matches its correct corresponding truth.
#
# NOT included: 4d's "observed vs true case counts" section (the
# counts.Rds output) -- this script only covers the CI-level bias/
# coverage/width analysis, since that's what was asked for.
#
# Also cleans/combines ps_summary.RDS across all scenarios (same
# per-scenario subfolders as boot_ci_all.RDS). That step is just a
# read + row-bind + `scenario` tag -- no bias/coverage/width or other
# computation, since ps_summary.RDS isn't CI data to merge against truth.
#
# Run this LOCALLY (not on the HPC), after pulling every scenario's
# boot_ci_all.RDS, true_inc.RDS, and ps_summary.RDS via git.
# ==============================================================================

library(dplyr)
library(tidyr)
library(here)

source(here::here("simulation/scenario_config.R"))

# ---------------------------------------------------------------------------
# Scenario factor levels/labels (defined once, used for both the bootstrap
# results and the PS summary results). To add a new scenario, add it here
# (keys must match names(scenario_lookup) in scenario_config.R) and there.
# ---------------------------------------------------------------------------
scenario_levels <- c("average",
                     "high_careseek",
                     "low_careseek",
                     "high_cases",
                     "low_cases",
                     "high_cases_high_careseek",
                     "low_cases_high_careseek",
                     "high_cases_low_careseek",
                     "low_cases_low_careseek",
                     "high_interaction")

scenario_labels <- c("Average cases, average care seeking",
                     "Average cases, high care seeking",
                     "Average cases, low care seeking",
                     "High cases, average care seeking",
                     "Low cases, average care seeking",
                     "High cases, high care seeking",
                     "Low cases, high care seeking",
                     "High cases, low care seeking",
                     "Low cases, low care seeking",
                     "Average cases, high-interaction care seeking")

# ---------------------------------------------------------------------------
# Clean one scenario's bootstrap results
# ---------------------------------------------------------------------------
clean_one_scenario <- function(scenario) {
  this_scenario <- get_scenario(scenario, scenario_lookup)
  sim.path <- this_scenario$sim.path
  analysis.path <- this_scenario$analysis.path

  boot_path <- here::here(analysis.path, "boot_ci_all.RDS")
  true_path <- here::here(sim.path, "true_inc.RDS")

  if (!file.exists(boot_path) || !file.exists(true_path)) {
    missing <- c(
      if (!file.exists(boot_path)) "boot_ci_all.RDS",
      if (!file.exists(true_path)) "true_inc.RDS"
    )
    warning("Skipping '", scenario, "': missing ", paste(missing, collapse = ", "),
            call. = FALSE)
    return(NULL)
  }

  boot_ci_df <- readRDS(boot_path)
  true_df <- readRDS(true_path)

  # ---- split into Wald vs percentile CIs, one row per CI type ----
  # (mirrors 4d's boot.wald/boot.perc pattern, but keeps hc_adjustment as
  # its own column rather than folding everything into one "type" label
  # string -- there are now 15 sensitivity approaches, not 3, so a single
  # combined label would be unwieldy to filter/group by downstream)
  boot_wald <- boot_ci_df %>%
    select(sim, result_type, inc_type, hc_adjustment, gems_msd, est,
           wald_cis_lower, wald_cis_upper) %>%
    rename(ci_lower = wald_cis_lower, ci_upper = wald_cis_upper) %>%
    mutate(est = unlist(est), ci_kind = "Wald")

  boot_perc <- boot_ci_df %>%
    select(sim, result_type, inc_type, hc_adjustment, gems_msd, est,
           perc_cis_lower, perc_cis_upper) %>%
    rename(ci_lower = perc_cis_lower, ci_upper = perc_cis_upper) %>%
    mutate(est = unlist(est), ci_kind = "Percentile")

  ci_df <- bind_rows(boot_wald, boot_perc)

  # inc_type != "overall" rows (denominator/crude/enroll/efgh) don't vary by
  # hc_adjustment -- every one of the 15 sensitivity approaches computes the
  # identical value for them, so hc_adjustment is NA there and each row is
  # duplicated 15x in boot_ci_df. They DO vary by gems_msd though (crude/
  # enroll/efgh pull genuinely different source columns for MSD vs
  # all-diarrhea -- only hc_adjustment is msd-invariant). Dedupe on
  # hc_adjustment only: one row per (sim, inc_type, result_type, ci_kind,
  # gems_msd); keep every row where inc_type == "overall", where
  # hc_adjustment is a real, meaningful distinguishing factor.
  ci_df <- bind_rows(
    ci_df %>% filter(inc_type == "overall"),
    ci_df %>% filter(inc_type != "overall") %>%
      distinct(sim, inc_type, result_type, ci_kind, gems_msd, .keep_all = TRUE)
  )

  # ---- format true incidence data ----
  # true_inc.RDS has two parallel sets of columns: the original all-diarrhea
  # ones (enroll_num, efgh_num, care_num, all_num, enroll_inc, efgh_inc,
  # care_inc, all_inc) and their MSD-specific counterparts, prefixed
  # "msd_" (msd_enroll_num, msd_enroll_inc, etc.) -- pivot each set
  # separately, tag with gems_msd (0/1), then combine. true_denom has no
  # MSD-specific version (same study population regardless of case
  # definition), so it's duplicated for both gems_msd values so it still
  # joins correctly against boot rows tagged either way.
  true_std <- true_df %>%
    select(sim, enroll_num, efgh_num, care_num, all_num,
           enroll_inc, efgh_inc, care_inc, all_inc) %>%
    pivot_longer(!sim, names_to = "inc_type", values_to = "true_est") %>%
    mutate(gems_msd = 0)

  true_msd <- true_df %>%
    select(sim, msd_enroll_num, msd_efgh_num, msd_care_num, msd_all_num,
           msd_enroll_inc, msd_efgh_inc, msd_care_inc, msd_all_inc) %>%
    pivot_longer(!sim, names_to = "inc_type", values_to = "true_est") %>%
    mutate(inc_type = sub("^msd_", "", inc_type),  # strip prefix so labels match true_std's
           gems_msd = 1)

  true_denom <- true_df %>%
    select(sim, true_denom) %>%
    rename(true_est = true_denom) %>%
    mutate(inc_type = "true_denom")
  true_denom <- bind_rows(
    true_denom %>% mutate(gems_msd = 0),
    true_denom %>% mutate(gems_msd = 1)
  )

  true_df2 <- bind_rows(true_std, true_msd, true_denom) %>%
    mutate(result_type = case_when(grepl("inc",inc_type) ~ "incidence",
                                   grepl("num",inc_type) ~ "numerator",
                                   inc_type == "true_denom" ~ "denominator"),
           inc_type = case_when(inc_type == "enroll_inc" ~ "crude",
                                inc_type == "efgh_inc" ~ "enroll",
                                inc_type == "care_inc" ~ "efgh",
                                inc_type == "all_inc" ~ "overall",
                                inc_type == "enroll_num" ~ "crude",
                                inc_type == "efgh_num" ~ "enroll",
                                inc_type == "care_num" ~ "efgh",
                                inc_type == "all_num" ~ "overall",
                                inc_type == "true_denom" ~ "denominator"))

  # ---- merge, compute bias / coverage / width ----
  ci_df %>%
    left_join(true_df2, by = c("sim","result_type","inc_type","gems_msd")) %>%
    mutate(
      scenario = scenario,
      bias = (est - true_est) / true_est,
      est_diff = est - true_est,
      ci_lower_diff = ci_lower - true_est,
      ci_upper_diff = ci_upper - true_est,
      coverage = ifelse(ci_lower_diff < 0 & ci_upper_diff > 0, 1, 0),
      width = ci_upper - ci_lower
    ) %>%
    mutate(inc_type = factor(inc_type,
                             levels = c("denominator","crude","enroll","efgh","overall"),
                             labels = c("Denominator","Enrolled",
                                        "Sought care at\nstudy facilities",
                                        "Sought care","Total")),
          hc_adjustment_cat = case_when(hc_adjustment %in% c("hc_prop",
                                                              "hc_prop_age",
                                                              "hc_prop_age_wealth") ~ 1,
                                        hc_adjustment %in% c("ps_weight",
                                                              "ps_weight_trunc99",
                                                              "ps_weight_trunc95",
                                                              "ps_weight_trunc_cv") ~ 2,
                                        hc_adjustment %in% c("ps_weight_lasso",
                                                              "ps_weight_trunc99_lasso",
                                                              "ps_weight_trunc95_lasso",
                                                              "ps_weight_trunc_cv_lasso") ~ 3,
                                        hc_adjustment %in% c("ps_weight_true",
                                                              "ps_weight_trunc99_true",
                                                              "ps_weight_trunc95_true",
                                                              "ps_weight_trunc_cv_true") ~ 4),
          hc_adjustment = factor(hc_adjustment,
                                  levels = c("hc_prop",
                                             "hc_prop_age",
                                             "hc_prop_age_wealth",
                                             "ps_weight",
                                             "ps_weight_trunc99",
                                             "ps_weight_trunc95",
                                             "ps_weight_trunc_cv",
                                             "ps_weight_lasso",
                                             "ps_weight_trunc99_lasso",
                                             "ps_weight_trunc95_lasso",
                                             "ps_weight_trunc_cv_lasso",
                                             "ps_weight_true",
                                             "ps_weight_trunc99_true",
                                             "ps_weight_trunc95_true",
                                             "ps_weight_trunc_cv_true"),
                                  labels = c("Marginal care seeking %",
                                             "Care seeking % by age group",
                                             "Care seeking % by age group and wealth",
                                             "PS weights",
                                             "PS weights (trunc. 99%)",
                                             "PS weights (trunc. 95%)",
                                             "PS weights (trunc. CV)",
                                             "PS weights",
                                             "PS weights (trunc. 99%)",
                                             "PS weights (trunc. 95%)",
                                             "PS weights (trunc. CV)",
                                             "PS weights",
                                             "PS weights (trunc. 99%)",
                                             "PS weights (trunc. 95%)",
                                             "PS weights (trunc. CV)")),
          hc_adjustment_cat = factor(hc_adjustment_cat, levels = c(1,2,3,4),
                                        labels = c("Marginal or stratified %",
                                                   "Main terms PS model",
                                                   "Interaction PS model",
                                                   "True PS model")),
          gems_msd = factor(gems_msd, levels = c(0,1),
                                labels = c("All diarrhea", "MSD")),
          scenario = factor(scenario, levels = scenario_levels,
                                      labels = scenario_labels)
    )
}

# ---------------------------------------------------------------------------
# Run across every scenario, combine, save
# ---------------------------------------------------------------------------
all_scenarios <- names(scenario_lookup)

all_results <- bind_rows(lapply(all_scenarios, clean_one_scenario))

if (nrow(all_results) == 0) {
  stop("No scenarios produced results -- check that boot_ci_all.RDS/true_inc.RDS ",
       "have been pulled locally for at least one scenario.")
}

# guard against a scenario key missing from scenario_levels (would silently
# become NA in the factor)
if (any(is.na(all_results$scenario))) {
  stop("Some rows have an NA scenario label -- every key in scenario_lookup ",
       "must also appear in scenario_levels.")
}

dir.create(here::here("simulation","clean data"), showWarnings = FALSE, recursive = TRUE)
save_path <- here::here("simulation","clean data","bootstrap_inc_all_scenarios.Rds")
saveRDS(all_results, save_path)

message("Cleaned bootstrap results for ", length(unique(all_results$scenario)),
        "/", length(all_scenarios), " scenario(s), ", nrow(all_results),
        " total rows -> ", save_path)

# ---------------------------------------------------------------------------
# Clean one scenario's PS summary results
# ---------------------------------------------------------------------------
# ps_summary.RDS lives alongside boot_ci_all.RDS in each scenario's
# analysis.path. No bias/coverage/width computation is needed here (that
# requires the CI/true-incidence merge above) -- this just reads each
# scenario's file and tags it with the same `scenario` column (with the
# same levels/labels) used for the bootstrap results above, then combines.
clean_one_scenario_ps <- function(scenario) {
  this_scenario <- get_scenario(scenario, scenario_lookup)
  analysis.path <- this_scenario$analysis.path

  ps_path <- here::here(analysis.path, "ps_summary.RDS")

  if (!file.exists(ps_path)) {
    warning("Skipping '", scenario, "': missing ps_summary.RDS", call. = FALSE)
    return(NULL)
  }

  ps_df <- readRDS(ps_path)

  ps_df %>%
    mutate(
      scenario = scenario,
      scenario = factor(scenario, levels = scenario_levels,
                                  labels = scenario_labels)
    )
}

# ---------------------------------------------------------------------------
# Run across every scenario, combine, save
# ---------------------------------------------------------------------------
all_results_ps <- bind_rows(lapply(all_scenarios, clean_one_scenario_ps))

if (nrow(all_results_ps) == 0) {
  stop("No scenarios produced PS summary results -- check that ps_summary.RDS ",
       "has been pulled locally for at least one scenario.")
}

save_path_ps <- here::here("simulation","clean data","ps_summary_all_scenarios.Rds")
saveRDS(all_results_ps, save_path_ps)

message("Cleaned PS summary results for ", length(unique(all_results_ps$scenario)),
        "/", length(all_scenarios), " scenario(s), ", nrow(all_results_ps),
        " total rows -> ", save_path_ps)

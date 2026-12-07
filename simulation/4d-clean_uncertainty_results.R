# ==============================================================================
# 4d-clean_uncertainty_results.R
#
# Cleans/formats confidence-interval results from ALL four CI methods across
# ALL scenarios and computes, for every simulation:
#   - coverage:  1 if the CI straddles the true incidence, else 0
#   - width:     ci_upper - ci_lower
#
# Methods (one `method` label each):
#   - "Bootstrap percentile"  boot_ci_all.RDS  (perc_cis_lower / perc_cis_upper)
#   - "Bootstrap Wald"        boot_ci_all.RDS  (wald_cis_lower / wald_cis_upper)
#   - "M-estimation"          geex_ci.RDS      (ci_lower / ci_upper)
#   - "Monte Carlo"           mc_norm_ci.RDS   (ci_lower / ci_upper)
#
# Level of the output: one row per
#   scenario x sim x method x inc_type x gems_msd
# and, for inc_type == "overall" only, additionally x hc_adjustment.
# Only result_type == "incidence" rows are kept (no numerators/denominators).
#
# Note: only the 4 "core" hc_adjustment approaches (ps_weight,
# ps_weight_trunc_cv, ps_weight_lasso, ps_weight_trunc_cv_lasso) are kept for
# every method; the other 11 approaches in the bootstrap output are dropped.
#
# Outputs (simulation/clean data/):
#   - uncertainty_by_sim_all_scenarios.Rds   per-sim coverage + width (above)
#   - uncertainty_summary_all_scenarios.Rds  the same averaged over sims
#
# Run this LOCALLY (not on the HPC), after pulling every scenario's
# boot_ci_all.RDS, geex_ci.RDS, mc_norm_ci.RDS and true_inc.RDS via git.
# ==============================================================================

library(dplyr)
library(tidyr)
library(here)

source(here::here("simulation/scenario_config.R"))

# ---------------------------------------------------------------------------
# Scenario factor levels/labels (same as 4c-clean_bootstrap_hc_adjust_results.R;
# keys must match names(scenario_lookup) in scenario_config.R)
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

method_levels <- c("Bootstrap percentile", "Bootstrap Wald",
                   "M-estimation", "Monte Carlo")

# the 4 approaches common to all methods (same as core_hc_labels in
# conf_int_shared.R); bootstrap's other 11 are dropped
core_hc_labels <- c("ps_weight", "ps_weight_trunc_cv",
                    "ps_weight_lasso", "ps_weight_trunc_cv_lasso")

hc_levels <- c("hc_prop", "hc_prop_age", "hc_prop_age_wealth",
               "ps_weight", "ps_weight_trunc99", "ps_weight_trunc95", "ps_weight_trunc_cv",
               "ps_weight_lasso", "ps_weight_trunc99_lasso", "ps_weight_trunc95_lasso",
               "ps_weight_trunc_cv_lasso",
               "ps_weight_true", "ps_weight_trunc99_true", "ps_weight_trunc95_true",
               "ps_weight_trunc_cv_true")

hc_labels <- c("Marginal care seeking %",
               "Care seeking % by age",
               "Care seeking % by age and wealth",
               rep(c("PS weights", "PS weights (trunc. 99%)",
                     "PS weights (trunc. 95%)", "PS weights (trunc. CV)"), 3))

hc_cat_labels <- c("Marginal or stratified %", "Main terms PS model",
                   "Interaction PS model", "True PS model")

# ---------------------------------------------------------------------------
# Read one method's file for one scenario, in a common long format:
#   sim, result_type, inc_type, hc_adjustment, gems_msd, est, ci_lower,
#   ci_upper, method
# ---------------------------------------------------------------------------
common_cols <- c("sim", "result_type", "inc_type", "hc_adjustment", "gems_msd",
                 "est", "ci_lower", "ci_upper", "method")

read_bootstrap <- function(path) {
  # bootstrap carries all 15 approaches; keep only the 4 core ones (rows with
  # NA hc_adjustment are the crude/enroll/efgh/denominator rows)
  b <- readRDS(path) %>%
    filter(is.na(hc_adjustment) | hc_adjustment %in% core_hc_labels) %>%
    mutate(est = unlist(est))
  bind_rows(
    b %>% transmute(sim, result_type, inc_type, hc_adjustment, gems_msd, est,
                    ci_lower = wald_cis_lower, ci_upper = wald_cis_upper,
                    method = "Bootstrap Wald"),
    b %>% transmute(sim, result_type, inc_type, hc_adjustment, gems_msd, est,
                    ci_lower = perc_cis_lower, ci_upper = perc_cis_upper,
                    method = "Bootstrap percentile")
  )
}

read_simple <- function(path, method) {
  readRDS(path) %>%
    mutate(est = unlist(est), method = method) %>%
    select(all_of(common_cols))
}

# ---------------------------------------------------------------------------
# Clean one scenario
# ---------------------------------------------------------------------------
clean_one_scenario <- function(scenario) {
  this_scenario <- get_scenario(scenario, scenario_lookup)
  sim.path <- this_scenario$sim.path
  analysis.path <- this_scenario$analysis.path

  files <- c(boot = here::here(analysis.path, "boot_ci_all.RDS"),
             mest = here::here(analysis.path, "geex_ci.RDS"),
             mc   = here::here(analysis.path, "mc_norm_ci.RDS"))
  true_path <- here::here(sim.path, "true_inc.RDS")

  if (!file.exists(true_path)) {
    warning("Skipping '", scenario, "': missing true_inc.RDS", call. = FALSE)
    return(NULL)
  }
  absent <- names(files)[!file.exists(files)]
  if (length(absent) > 0) {
    warning("'", scenario, "': missing ", paste(basename(files[absent]), collapse = ", "),
            " -- those methods are skipped for this scenario", call. = FALSE)
  }
  if (length(absent) == length(files)) return(NULL)

  ci_df <- bind_rows(
    if (file.exists(files[["boot"]])) read_bootstrap(files[["boot"]]),
    if (file.exists(files[["mest"]])) read_simple(files[["mest"]], "M-estimation"),
    if (file.exists(files[["mc"]]))   read_simple(files[["mc"]], "Monte Carlo")
  ) %>%
    filter(result_type == "incidence")

  # crude/enroll/efgh rows don't depend on hc_adjustment (it's NA there) but are
  # repeated once per approach -- keep one copy per sim x method x inc_type x
  # gems_msd. "overall" rows keep every hc_adjustment.
  ci_df <- bind_rows(
    ci_df %>% filter(inc_type == "overall"),
    ci_df %>% filter(inc_type != "overall") %>%
      distinct(sim, method, inc_type, gems_msd, .keep_all = TRUE)
  )

  # ---- true incidence, MSD and all-diarrhea (same mapping as 4c) ----
  true_df <- readRDS(true_path)

  true_std <- true_df %>%
    select(sim, enroll_inc, efgh_inc, care_inc, all_inc) %>%
    pivot_longer(!sim, names_to = "inc_type", values_to = "true_est") %>%
    mutate(gems_msd = 0)

  true_msd <- true_df %>%
    select(sim, msd_enroll_inc, msd_efgh_inc, msd_care_inc, msd_all_inc) %>%
    pivot_longer(!sim, names_to = "inc_type", values_to = "true_est") %>%
    mutate(inc_type = sub("^msd_", "", inc_type),
           gems_msd = 1)

  true_df2 <- bind_rows(true_std, true_msd) %>%
    mutate(inc_type = case_when(inc_type == "enroll_inc" ~ "crude",
                                inc_type == "efgh_inc" ~ "enroll",
                                inc_type == "care_inc" ~ "efgh",
                                inc_type == "all_inc" ~ "overall"))

  # ---- merge, compute coverage / width ----
  ci_df %>%
    left_join(true_df2, by = c("sim", "inc_type", "gems_msd")) %>%
    mutate(
      scenario = scenario,
      coverage = ifelse(is.na(ci_lower) | is.na(ci_upper) | is.na(true_est), NA_real_,
                        as.numeric(ci_lower < true_est & ci_upper > true_est)),
      width = ci_upper - ci_lower
    ) %>%
    mutate(
      method = factor(method, levels = method_levels),
      inc_type = factor(inc_type,
                        levels = c("crude", "enroll", "efgh", "overall"),
                        labels = c("Enrolled",
                                   "Sought care at\nstudy facilities",
                                   "Sought care", "Total")),
      hc_adjustment_cat = case_when(
        hc_adjustment %in% hc_levels[1:3]   ~ 1,
        hc_adjustment %in% hc_levels[4:7]   ~ 2,
        hc_adjustment %in% hc_levels[8:11]  ~ 3,
        hc_adjustment %in% hc_levels[12:15] ~ 4),
      hc_adjustment = factor(hc_adjustment, levels = hc_levels, labels = hc_labels),
      hc_adjustment_cat = factor(hc_adjustment_cat, levels = 1:4, labels = hc_cat_labels),
      gems_msd = factor(gems_msd, levels = c(0, 1), labels = c("All diarrhea", "MSD")),
      scenario = factor(scenario, levels = scenario_levels, labels = scenario_labels)
    ) %>%
    select(scenario, sim, method, inc_type, gems_msd, hc_adjustment, hc_adjustment_cat,
           est, true_est, ci_lower, ci_upper, coverage, width)
}

# ---------------------------------------------------------------------------
# Run across every scenario, combine, save
# ---------------------------------------------------------------------------
# (high_pop_clusters is in scenario_lookup but not in scenario_levels, so it is
# skipped here -- add it to scenario_levels/labels above to include it.)
all_scenarios <- intersect(scenario_levels, names(scenario_lookup))

all_results <- bind_rows(lapply(all_scenarios, clean_one_scenario))

if (nrow(all_results) == 0) {
  stop("No scenarios produced results -- check that the CI files and true_inc.RDS ",
       "have been pulled locally for at least one scenario.")
}

dir.create(here::here("simulation", "clean data"), showWarnings = FALSE, recursive = TRUE)

save_path <- here::here("simulation", "clean data", "uncertainty_by_sim_all_scenarios.Rds")
saveRDS(all_results, save_path)

message("Cleaned uncertainty results for ", length(unique(all_results$scenario)),
        "/", length(all_scenarios), " scenario(s), ", nrow(all_results),
        " total rows -> ", save_path)

# ---------------------------------------------------------------------------
# Summary across sims (mean coverage = empirical coverage probability)
# ---------------------------------------------------------------------------
summary_results <- all_results %>%
  group_by(scenario, method, inc_type, gems_msd, hc_adjustment, hc_adjustment_cat) %>%
  summarise(n_sims = n_distinct(sim[!is.na(coverage)]),
            coverage = mean(coverage, na.rm = TRUE),
            mean_width = mean(width, na.rm = TRUE),
            median_width = median(width, na.rm = TRUE),
            q25_width = unname(quantile(width, 0.25, na.rm = TRUE)),
            q75_width = unname(quantile(width, 0.75, na.rm = TRUE)),
            .groups = "drop")

save_path_summary <- here::here("simulation", "clean data", "uncertainty_summary_all_scenarios.Rds")
saveRDS(summary_results, save_path_summary)

message("Summary (", nrow(summary_results), " rows) -> ", save_path_summary)

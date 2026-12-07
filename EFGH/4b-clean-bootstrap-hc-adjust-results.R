# ==============================================================================
# 4b-clean-bootstrap-hc-adjust-results.R
#
# Cleans/formats bootstrap confidence-interval results from the real-data
# application (4a-bootstrap-ps-wt-sens.R's boot_all_results.RDS).
#
# ==============================================================================

library(dplyr)
library(tidyr)
library(here)

# ---------------------------------------------------------------------------
# Read this dataset's bootstrap results
# ---------------------------------------------------------------------------
boot_path <- here::here("output", "methods manuscript", "boot_all_results.RDS")

if (!file.exists(boot_path)) {
  stop("Missing ", boot_path, " -- run 4a-bootstrap-ps-wt-sens.R first.")
}

boot_ci_df <- readRDS(boot_path)

# ---- split into Wald vs percentile CIs, one row per CI type ----
# (mirrors the simulation script's boot.wald/boot.perc pattern, grouped by
# `country` rather than `sim`)
boot_wald <- boot_ci_df %>%
  select(country, result_type, inc_type, hc_adjustment, gems_msd, est,
         wald_cis_lower, wald_cis_upper) %>%
  rename(ci_lower = wald_cis_lower, ci_upper = wald_cis_upper) %>%
  mutate(est = unlist(est), ci_kind = "Wald")

boot_perc <- boot_ci_df %>%
  select(country, result_type, inc_type, hc_adjustment, gems_msd, est,
         perc_cis_lower, perc_cis_upper) %>%
  rename(ci_lower = perc_cis_lower, ci_upper = perc_cis_upper) %>%
  mutate(est = unlist(est), ci_kind = "Percentile")

ci_df <- bind_rows(boot_wald, boot_perc)

# inc_type != "overall" rows (denominator/crude/enroll/efgh) don't vary by
# hc_adjustment -- every one of the 11 sensitivity approaches computes the
# identical value for them, so hc_adjustment is NA there and each row is
# duplicated 11x in boot_ci_df. They DO vary by gems_msd though (crude/
# enroll/efgh pull genuinely different source columns for MSD vs
# all-diarrhea -- only hc_adjustment is msd-invariant). Dedupe on
# hc_adjustment only: one row per (country, inc_type, result_type, ci_kind,
# gems_msd); keep every row where inc_type == "overall", where
# hc_adjustment is a real, meaningful distinguishing factor.
ci_df <- bind_rows(
  ci_df %>% filter(inc_type == "overall"),
  ci_df %>% filter(inc_type != "overall") %>%
    distinct(country, inc_type, result_type, ci_kind, gems_msd, .keep_all = TRUE)
)

# ---- format factor labels ----
all_results <- ci_df %>%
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
                                                            "ps_weight_trunc_cv_lasso") ~ 3),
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
                                           "ps_weight_trunc_cv_lasso"),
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
                                           "PS weights (trunc. CV)")),
        hc_adjustment_cat = factor(hc_adjustment_cat, levels = c(1,2,3),
                                      labels = c("Marginal or stratified %",
                                                 "Main terms PS model",
                                                 "Interaction PS model")),
        gems_msd = factor(gems_msd, levels = c(0,1),
                              labels = c("All diarrhea", "MSD"))
  )

# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------
dir.create(here::here("output", "methods manuscript", "clean data"),
           showWarnings = FALSE, recursive = TRUE)
save_path <- here::here("output", "methods manuscript", "clean data",
                        "bootstrap_inc_clean.Rds")
saveRDS(all_results, save_path)

message("Cleaned bootstrap results for ", length(unique(all_results$country)),
        " countr(y/ies), ", nrow(all_results), " total rows -> ", save_path)

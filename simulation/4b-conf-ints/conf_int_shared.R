# ==============================================================================
# conf_int_shared.R
#
# Pieces shared by run_bootstrap.R, run_mestimation.R and run_montecarlo.R so
# all three methods use the same healthcare-seeking approaches, the same fixed
# truncation cutoffs, and produce the same labeled output.
#
#   - true_ps_formula, select_gamma_cv(), compute_fixed_cutoffs(),
#     build_cis_result(): moved here VERBATIM from run_bootstrap.R
#   - make_approach_specs(): the 15 approaches (was inline in
#     run_bootstrap.R; each spec now also carries `model` and `trunc`, which the
#     m-estimation / Monte Carlo scripts use to know how to build the weight)
#   - make_approach_specs_core(): the 4-approach subset (main-terms PS and
#     LASSO PS, each untruncated and CV-truncated) used by run_mestimation.R and
#     run_montecarlo.R; run_bootstrap.R still uses all 15
#   - spec_kind(), ci_name(): naming helpers (bootstrap's column naming)
#
# run_ps_summary.R still keeps its own copy of select_gamma_cv() by design (so
# it can run independently).
# ==============================================================================

library(dplyr)
library(tibble)

# "True" healthcare-seeking model (Approach 5 in inc_fun) ----
# Same terms as model.mad in simulation/1-sim-param.R, which generated
# hus_careseek_mad, plus a country main effect. Every site was simulated with
# model.mad's coefficients and only a site-specific intercept (country 1 via
# m_prop / m_prop_low / m_prop_high, countries 2-7 via m_prop2 with a random
# intercept), so on the logit scale the sites differ by an intercept shift
# alone: country enters as a main effect, with no country interactions.
# Keep this in sync with model.mad if that model changes.
true_ps_formula <- hus_careseek_mad ~ age +
  fever_days +
  vomit_days +
  stools +
  blood +
  wealth_quintile +
  age * fever_days +
  age * vomit_days +
  age * stools +
  age * wealth_quintile +
  fever_days * vomit_days +
  fever_days * stools +
  fever_days * blood +
  fever_days * wealth_quintile +
  stools * blood +
  stools * wealth_quintile +
  country

# function for CV-based adaptive PS truncation (Ju, Schwab & van der Laan 2019, sec 3.1, DOI: 10.1177/0962280218774817) ----
# Selects the truncation quantile gamma that minimizes the V-fold
# cross-validated negative log-likelihood of the PS model (m.hus, fit on
# hus == 1 data, since that's the only data with the observed outcome
# hus_careseek_mad needed to evaluate the loss).
#
# direction = "lower" floors SMALL ps values at the (1 - gamma) quantile,
# matching the fact that your weights are 1/ps and extreme weights come
# from small ps values.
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


# function to compute the fixed, once-per-simulation CV-selected truncation cutoff ----
# The CV-selected cutoff (Ju, Schwab & van der Laan 2019, sec 3.1) is computed
# ONCE per sim, using the whole (unresampled) data, and then reused as a fixed
# number across all bootstrap replicates for that sim.
#
# The cutoff is on the WEIGHT scale (i.e. the value at which wt = 1/ps gets
# capped for case == 1 rows), and is estimated/applied using only case == 1
# data for the application step -- hus and pop rows are irrelevant to these
# weights. (CV fold-splitting/validation for selecting gamma still uses
# hus == 1 data, since that's the only place the outcome hus_careseek_mad is
# observed.)
compute_fixed_cutoffs <- function(df,
                                  ps_formula = hus_careseek_mad ~ age + fever_days +
                                    vomit_days + stools + blood + wealth_quintile +
                                    factor(country),
                                  gammas_cv = seq(0.90, 0.99, by = 0.01),
                                  V = 5) {

  # ps_formula can be a single formula (used for every sim -- the original
  # behavior) OR a named list of formulas keyed by sim id as a character
  # string (e.g. lasso_formulas_by_sim), for a per-sim formula.
  resolve_formula <- function(sim_id) {
    if (inherits(ps_formula, "formula")) return(ps_formula)
    f <- ps_formula[[as.character(sim_id)]]
    if (is.null(f)) stop("No formula found for sim ", sim_id, " in ps_formula list")
    f
  }

  df |>
    as.data.frame() |>
    group_by(sim) |>
    group_modify(function(.x, .y) {

      sim_data <- .x
      hus_data <- sim_data |> filter(hus == 1)  # all 7 sites -- see note in inc_fun()
      this_formula <- resolve_formula(.y$sim)

      # --- CV-selected truncation quantile (sec 3.1) ---
      gamma_cv <- select_gamma_cv(
        ps_formula = this_formula,
        data       = hus_data,
        gammas     = gammas_cv,
        V          = V,
        direction  = "lower"
      )

      # fit the PS model on the whole (unresampled) hus == 1 data for this sim
      m.hus.fixed <- glm(this_formula, data = hus_data, family = binomial)

      case_data <- sim_data |> filter(case == 1)
      case_data$ps <- predict(m.hus.fixed, newdata = case_data, type = "response")
      case_data$wt <- 1 / case_data$ps

      cutoff_cv <- unname(quantile(case_data$wt, gamma_cv, na.rm = TRUE))

      tibble(
        gamma_cv  = gamma_cv,
        cutoff_cv = cutoff_cv
      )
    }) |>
    ungroup()
}


# the 15 healthcare-seeking approaches ----
# each healthcare-seeking approach's "overall" row comes from a specific
# pair of inc_type values in the results (its numerator and its incidence
# column); cutoffs_df is only needed for the CV-truncation approaches, which
# each get their own gamma_cv/cutoff_cv joined in from their respective
# per-sim fixed cutoffs.
#
# `model` / `trunc` are used only by run_mestimation.R and run_montecarlo.R
# (which build the weights directly rather than from bootstrap resamples):
#   model: hcprop / hcage / hcagewealth / ps / lasso / true
#   trunc: none / q99 / q95 / cv
make_approach_specs <- function(fixed_cutoffs_df, lasso_fixed_cutoffs_df, true_fixed_cutoffs_df) {
  list(
    list(label = "hc_prop",                  num_type = "tac.hcprop.num",             inc_type_val = "inc.tac.hcprop",
         model = "hcprop", trunc = "none"),
    list(label = "hc_prop_age",              num_type = "tac.hcprop.age.num",         inc_type_val = "inc.tac.hcprop.age",
         model = "hcage", trunc = "none"),
    list(label = "hc_prop_age_wealth",       num_type = "tac.hcprop.age.wealth.num",  inc_type_val = "inc.tac.hcprop.age.wealth",
         model = "hcagewealth", trunc = "none"),
    list(label = "ps_weight",                num_type = "tac.wt.num",                 inc_type_val = "inc.tac.wt",
         model = "ps", trunc = "none"),
    list(label = "ps_weight_trunc99",        num_type = "tac.wt99.num",               inc_type_val = "inc.tac.wt99",
         model = "ps", trunc = "q99"),
    list(label = "ps_weight_trunc95",        num_type = "tac.wt95.num",               inc_type_val = "inc.tac.wt95",
         model = "ps", trunc = "q95"),
    list(label = "ps_weight_trunc_cv",       num_type = "tac.wtcv.num",               inc_type_val = "inc.tac.wtcv",
         model = "ps", trunc = "cv", cutoffs_df = fixed_cutoffs_df),
    list(label = "ps_weight_lasso",          num_type = "tac.wt.lasso.num",           inc_type_val = "inc.tac.wt.lasso",
         model = "lasso", trunc = "none"),
    list(label = "ps_weight_trunc99_lasso",  num_type = "tac.wt99.lasso.num",         inc_type_val = "inc.tac.wt99.lasso",
         model = "lasso", trunc = "q99"),
    list(label = "ps_weight_trunc95_lasso",  num_type = "tac.wt95.lasso.num",         inc_type_val = "inc.tac.wt95.lasso",
         model = "lasso", trunc = "q95"),
    list(label = "ps_weight_trunc_cv_lasso", num_type = "tac.wtcv.lasso.num",         inc_type_val = "inc.tac.wtcv.lasso",
         model = "lasso", trunc = "cv", cutoffs_df = lasso_fixed_cutoffs_df),
    list(label = "ps_weight_true",           num_type = "tac.wt.true.num",            inc_type_val = "inc.tac.wt.true",
         model = "true", trunc = "none"),
    list(label = "ps_weight_trunc99_true",   num_type = "tac.wt99.true.num",          inc_type_val = "inc.tac.wt99.true",
         model = "true", trunc = "q99"),
    list(label = "ps_weight_trunc95_true",   num_type = "tac.wt95.true.num",          inc_type_val = "inc.tac.wt95.true",
         model = "true", trunc = "q95"),
    list(label = "ps_weight_trunc_cv_true",  num_type = "tac.wtcv.true.num",          inc_type_val = "inc.tac.wtcv.true",
         model = "true", trunc = "cv", cutoffs_df = true_fixed_cutoffs_df)
  )
}

# the four healthcare-seeking approaches used by run_mestimation.R and
# run_montecarlo.R (bootstrap still uses all 15 via make_approach_specs()) ----
core_hc_labels <- c("ps_weight", "ps_weight_trunc_cv",
                    "ps_weight_lasso", "ps_weight_trunc_cv_lasso")

make_approach_specs_core <- function(fixed_cutoffs_df, lasso_fixed_cutoffs_df) {
  Filter(function(sp) sp$label %in% core_hc_labels,
         make_approach_specs(fixed_cutoffs_df, lasso_fixed_cutoffs_df, NULL))
}

# TRUE if a checkpoint's result table is in the current 4-approach format;
# older 15-approach checkpoints contain extra labels, so they get rerun
is_core_format <- function(df) {
  !is.null(df) && "hc_adjustment" %in% names(df) &&
    all(na.omit(unique(df$hc_adjustment)) %in% core_hc_labels)
}

# naming helpers (bootstrap's column naming) ----
# spec_kind(): "tac.wt99.lasso.num" -> "wt99.lasso"
spec_kind <- function(spec) sub("^tac\\.(.*)\\.num$", "\\1", spec$num_type)

# ci_name(): ("wt99.lasso", msd = 1, "num") -> "tac.msd.wt99.lasso.num"
#            ("wt99.lasso", msd = 0, "inc") -> "inc.tac.wt99.lasso"
# (vectorized over kind / msd)
ci_name <- function(kind, msd, type = c("num", "inc")) {
  type <- match.arg(type)
  msd_part <- ifelse(msd == 1, "msd.", "")
  if (type == "num") paste0("tac.", msd_part, kind, ".num") else paste0("inc.tac.", msd_part, kind)
}

# builds one approach's labeled subset from the single shared cis_result_full
# (rather than recomputing estimate_cis() -- an expensive full pivot +
# bootstrap CI calculation across every inc_type -- once per approach)
#
# msd = 0 pulls the all-diarrhea columns (tac.*.num / inc.tac.*, the original
# behavior); msd = 1 pulls their MSD counterparts, which follow the same
# naming convention with "msd." inserted after "tac." (e.g. tac.crude.num ->
# tac.msd.crude.num, inc.tac.crude -> inc.tac.msd.crude). The resulting rows
# are tagged with a gems_msd flag (1 = MSD, 0 = all diarrhea) so both sets
# can be distinguished after being bound together. Note "denom" is the same
# population denominator for both -- it isn't MSD-specific -- but it's
# included in both subsets so each is self-contained.
build_cis_result <- function(spec, full, msd = 0) {

  num_type     <- if (msd == 1) sub("^tac\\.", "tac.msd.", spec$num_type) else spec$num_type
  inc_type_val <- if (msd == 1) sub("^inc\\.tac\\.", "inc.tac.msd.", spec$inc_type_val) else spec$inc_type_val

  crude_num  <- if (msd == 1) "tac.msd.crude.num"  else "tac.crude.num"
  enroll_num <- if (msd == 1) "tac.msd.enroll.num" else "tac.enroll.num"
  efgh_num   <- if (msd == 1) "tac.msd.efgh.num"   else "tac.efgh.num"
  crude_inc  <- if (msd == 1) "inc.tac.msd.crude"  else "inc.tac.crude"
  enroll_inc <- if (msd == 1) "inc.tac.msd.enroll" else "inc.tac.enroll"
  efgh_inc   <- if (msd == 1) "inc.tac.msd.efgh"   else "inc.tac.efgh"

  out <- full %>%
    filter(inc_type %in% c("denom",
                           crude_num, enroll_num, efgh_num, num_type,
                           crude_inc, enroll_inc, efgh_inc, inc_type_val)) %>%
    mutate(result_type = case_when(grepl("inc.",inc_type) ~ "incidence",
                                   grepl(".num",inc_type) ~ "numerator",
                                   inc_type == "denom" ~ "denominator"),
           inc_type = case_when(inc_type == "denom" ~ "denominator",
                                inc_type == crude_num ~ "crude",
                                inc_type == enroll_num ~ "enroll",
                                inc_type == efgh_num ~ "efgh",
                                inc_type == num_type ~ "overall",
                                inc_type == crude_inc ~ "crude",
                                inc_type == enroll_inc ~ "enroll",
                                inc_type == efgh_inc ~ "efgh",
                                inc_type == inc_type_val ~ "overall"))

  if (!is.null(spec$cutoffs_df)) {
    out <- out %>% left_join(spec$cutoffs_df %>% select(sim, gamma_cv, cutoff_cv), by = "sim")
  }

  out %>% mutate(hc_adjustment = if_else(inc_type == "overall", spec$label, NA_character_),
                 gems_msd = msd)
}

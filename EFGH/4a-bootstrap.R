# load data and packages ----
pacman::p_load(dplyr,
               tidyr,
               purrr,
               ggplot2,
               boot,
               future.apply,
               data.table)
df.m <- readRDS(here::here("data","m-estim-data.Rds"))

# prep data ----
df.m2 <- df.m %>% 
  filter(hus == 1 |
           (case == 1 & (age >= 6 & age < 36)) |
           (pop == 1 & agegroup == "6-35 months")) %>% 
  mutate(data = case_when(hus == 1 ~ "Pop",
                          case == 1 ~ "Cases",
                          pop == 1 ~ "Pop"),
         strat = paste0(data," - ",country)) %>% 
  mutate(strat = factor(strat)) %>% 
  mutate(id2 = ifelse(case == 1,
                      paste0("case-",id),
                      paste0(country,"-",cluster_id)))  |> 
  mutate(age_strat = case_when(age < 12 ~ 1,
                                age < 18 ~ 2,
                                age < 24 ~ 3,
                                age < 30 ~ 4,
                                age < 36 ~ 5))

# refresh dataset ----
df.m.boot <- df.m2

# propensity score formulas ----
ps_formula_main <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia +
                 age +
                 sex +
                 fever_days +
                 vomit_days +
                 vomit_times +
                 stools +
                 blood +
                 wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5 

ps_formula_lasso <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia +
                 age +
                 sex +
                 fever_days +
                 vomit_days +
                 vomit_times +
                 stools +
                 blood +
                 wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5 +
                 (countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia)*age +
                 (countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia)*fever_days +
                 (countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia)*vomit_days +
                 (countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia)*vomit_times +
                 (countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia)*stools +
                 age*sex +
                 age*fever_days +
                 age*vomit_days +
                 age*vomit_times +
                 age*stools +
                 age*(wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5) +
                 fever_days*vomit_days +
                 fever_days*vomit_times +
                 fever_days*stools +
                 fever_days*blood +
                 fever_days*(wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5) +
                 vomit_days*vomit_times +
                 vomit_times*blood +
                 stools*blood +
                 stools*(wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5)

# function for CV-based adaptive PS truncation ----
# repeats > 1 runs V-fold CV `repeats` times with independent random fold
# splits and averages the loss surface across them before picking argmin,
# instead of relying on a single split. With a high-dimensional formula
# (e.g. ps_formula_lasso's many interaction terms) relative to the hus == 1
# sample, a single split's loss-vs-gamma curve can be noisy enough that
# which gamma minimizes it flips from run to run even when neighboring
# gammas perform almost identically -- that's noise in the CV estimate, not
# a real difference in truncation performance, and averaging over more
# splits smooths it out. This only runs twice per script (once per
# formula), not once per bootstrap replicate, so the extra cost is cheap.
select_gamma_cv <- function(ps_formula, data, gammas = seq(0.90, 1, by = 0.01),
                            V = 5, repeats = 10, direction = c("lower", "upper")) {

  direction <- match.arg(direction)
  outcome_var <- all.vars(ps_formula)[1]
  n <- nrow(data)

  if (n < V * 10) return(max(gammas))

  cv_loss_reps <- replicate(repeats, {

    fold_id <- sample(rep(1:V, length.out = n))

    sapply(gammas, function(g) {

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
  })

  # cv_loss_reps is gammas x repeats; average across repeats (columns)
  cv_loss <- rowMeans(cv_loss_reps, na.rm = TRUE)

  if (all(is.na(cv_loss))) return(max(gammas))

  gammas[which.min(cv_loss)]
}

# function to compute the CV-selected truncation cutoff, country-specific
# VALUES from a single pooled model ----
# Fits the hus model ONCE on the whole (pooled, multi-country) data, using
# the full ps_formula_main / ps_formula_lasso (country enters as a
# covariate) -- consistent with how m.hus / m.hus.lasso are fit everywhere
# else in this script, i.e. country as covariate rather than a fully
# separate per-country model. gamma_cv (the truncation QUANTILE LEVEL) is
# likewise selected once via 5-fold CV on the pooled hus == 1 data -- more
# stable than splitting into 6 much smaller per-country CV problems.
#
# What IS country-specific is the resulting cutoff_cv VALUE: once gamma_cv
# is chosen and the pooled model fit, each country's own case-level weight
# distribution can still differ a lot in scale/shape, so the actual weight
# threshold at which truncation kicks in is computed separately per country
# -- that country's own gamma_cv-th quantile of its case weights (predicted
# from the one shared, pooled model).
compute_fixed_cutoffs <- function(df,
                                  ps_formula,
                                  gammas_cv = seq(0.90, 0.99, by = 0.01),
                                  V = 5,
                                  repeats = 50) {

  hus_data <- df |> filter(hus == 1)

  # --- CV-selected truncation quantile (sec 3.1), pooled across countries ---
  gamma_cv <- select_gamma_cv(
        ps_formula = ps_formula,
        data       = hus_data,
        gammas     = gammas_cv,
        V          = V,
        repeats    = repeats,
        direction  = "lower"
      )

  # fit the PS model ONCE on the whole (unresampled, pooled) hus == 1 data
  m.hus.fixed <- glm(ps_formula, data = hus_data, family = binomial)

  case_data <- df |> filter(case == 1)
  case_data$ps <- predict(m.hus.fixed, newdata = case_data, type = "response")
  case_data$wt <- 1 / case_data$ps

  # same gamma_cv level for every country, but each country's own quantile
  # of its case weights (from the shared pooled model) -- so the cutoff
  # VALUE still varies by country even though the quantile LEVEL doesn't
  case_data |>
    group_by(country) |>
    summarise(
      gamma_cv  = gamma_cv,
      cutoff_cv = unname(quantile(wt, gamma_cv, na.rm = TRUE)),
      .groups = "drop"
    )
}

# estimate CV cutoffs, one row per country (shared gamma_cv, per-country
# cutoff_cv value) ----
# Seeded so gamma_cv selection (which draws repeated random CV fold splits
# inside select_gamma_cv) is exactly reproducible across reruns, not just
# stabilized in expectation by the repeated-CV averaging above.
set.seed(2024)
fixed_cutoffs_df <- compute_fixed_cutoffs(df.m.boot, ps_formula = ps_formula_main)
lasso_fixed_cutoffs_df <- compute_fixed_cutoffs(df.m.boot, ps_formula = ps_formula_lasso)

# function for incidence (UPDATE PS MODEL IF NEEDED) ----
# ps_formula_main / ps_formula_lasso are NOT parameters -- they're picked up
# by lexical scoping from the objects of the same name defined earlier in
# this script. (They used to be default args of the form
# `ps_formula_main = ps_formula_main`, but a default expression referencing
# its own parameter name is evaluated inside the function's own frame, so it
# resolves to itself rather than the global object -- that's what produced
# "promise already under evaluation: recursive default argument reference".)
inc_fun <- function(d, i) {
  # boot_sample <- d[d$id2 %in% i,]
  boot_sample <- d

  #### ADJUST FOR HEALTHCARE SEEKING

  ### APPROACH 1: marginal %
  hc.prop <- boot_sample |> 
    filter(hus == 1) |>
    group_by(country) |> 
    summarise(hc.prop = mean(hus_careseek_mad))

  boot_sample <- boot_sample |> 
    left_join(hc.prop, by = "country")

  ### APPROACH 2: stratified % by age or by age and wealth
  hc.prop.strat.age <- boot_sample |> 
    filter(hus == 1) |> 
    group_by(country, age_strat) |> 
    summarise(hc.prop.age = mean(hus_careseek_mad), .groups = "drop")

  boot_sample <- boot_sample |> 
    left_join(hc.prop.strat.age, by = c("country","age_strat"))

  boot_sample <- boot_sample |> 
    mutate(hc.prop.age = if_else(is.na(hc.prop.age) | hc.prop.age == 0, hc.prop, hc.prop.age))

  if (any(is.na(boot_sample$hc.prop.age))) {
    missing_agestrats <- boot_sample |> 
      filter(is.na(hc.prop.age)) |> 
      distinct(age_strat) |> 
      pull(age_strat)
    stop("Empty stratum: no hus == 1 rows for age_strat(s): ",
        paste(missing_agestrats, collapse = ", "))
  }

  hc.prop.strat.age.wealth <- boot_sample |> 
    filter(hus == 1) |> 
    group_by(country, age_strat, wealth_quintile) |> 
    summarise(hc.prop.age.wealth = mean(hus_careseek_mad), .groups = "drop")

  boot_sample <- boot_sample |> 
    left_join(hc.prop.strat.age.wealth, by = c("country", "age_strat", "wealth_quintile"))

  boot_sample <- boot_sample |> 
    mutate(hc.prop.age.wealth = if_else(is.na(hc.prop.age.wealth) | hc.prop.age.wealth == 0, hc.prop.age, hc.prop.age.wealth))
  
  ### APPROACH 3: propensity scores from main terms only model
  m.hus <- glm(ps_formula_main,
               data = boot_sample |> filter(boot_sample$hus==1), family = binomial)
  
  boot_sample$ps <- predict(m.hus, 
                            newdata = boot_sample, 
                            type = "response")
  
  # ps weights
  boot_sample$wt <- 1/boot_sample$ps
  
  ### APPROACH 3A: truncate weights from main terms model propensity scores

  # truncate weights at 99% and 95%
  boot_sample <- boot_sample |>
    group_by(case, country) |>
    mutate(wt99 = if_else(wt > quantile(wt, .99),
                        quantile(wt, .99), wt),
            wt95 = if_else(wt > quantile(wt, .95),
                          quantile(wt, .95), wt)) |>
    ungroup()

  # apply the country-specific fixed (once-per-country, whole-data) CV
  # cutoff -- join each row's own country's cutoff_cv rather than a single
  # pooled value.
  boot_sample <- boot_sample |>
    left_join(fixed_cutoffs_df |> select(country, cutoff_cv_main = cutoff_cv), by = "country") |>
    mutate(
      wtcv = if_else(case == 1 & wt > cutoff_cv_main, cutoff_cv_main, wt)
    ) |>
    select(-cutoff_cv_main)
  
  ### APPROACH 4: propensity scores from LASSO model 
  m.hus.lasso <- glm(ps_formula_lasso,
                data = boot_sample |> filter(hus == 1), family = binomial)
  
  boot_sample$ps.lasso <- predict(m.hus.lasso, newdata = boot_sample, type = "response")
  
  # ps weights
  boot_sample$wt.lasso <- 1/boot_sample$ps.lasso

  ### APPROACH 4A: truncate weights from LASSO model propensity scores
  
  # truncate weights at 99% and 95%
  boot_sample <- boot_sample |>
    group_by(country, case) |>
    mutate(wt99.lasso = if_else(wt.lasso > quantile(wt.lasso, .99),
                        quantile(wt.lasso, .99), wt.lasso),
            wt95.lasso = if_else(wt.lasso > quantile(wt.lasso, .95),
                          quantile(wt.lasso, .95), wt.lasso)) |>
    ungroup()
  
  # apply the country-specific fixed (once-per-country, whole-data) CV
  # cutoff -- join each row's own country's cutoff_cv rather than a single
  # pooled value.
  boot_sample <- boot_sample |>
    left_join(lasso_fixed_cutoffs_df |> select(country, cutoff_cv_lasso = cutoff_cv), by = "country") |>
    mutate(
      wtcv.lasso = if_else(case == 1 & wt.lasso > cutoff_cv_lasso, cutoff_cv_lasso, wt.lasso)
    ) |>
    select(-cutoff_cv_lasso)
  
  #### NUMERATOR WEIGHT
  # estimate weight for % seeking care at EFGH facility
  m.efgh2 <- glm(hus_careseek_mad ~ countryKenya + countryMalawi + countryMali +
                   countryPakistan + countryPeru  + countryTheGambia, 
                 data = boot_sample |> filter(boot_sample$hus==1), family = binomial)
  m.efgh1 <- glm(hus_careseek_efgh ~ countryKenya + countryMalawi + countryMali +
                   countryPakistan + countryPeru  + countryTheGambia, 
                 data = boot_sample |> filter(boot_sample$hus==1), family = binomial)
  
  boot_sample$w.efgh2 <- predict(m.efgh2, newdata = boot_sample, type = "response")
  boot_sample$w.efgh1 <- predict(m.efgh1, newdata = boot_sample, type = "response")
  
  boot_sample$w_efgh <- 1/(boot_sample$w.efgh1/boot_sample$w.efgh2)
  
  ### denominator weight
  # weight for % area enumerated
  m.area <- glm(cluster_complete ~ countryKenya + countryMalawi + countryMali +
                  countryPakistan + countryPeru  + countryTheGambia, 
                data = boot_sample |> filter(pop == 1), 
                weights = area)
  
  boot_sample$p.area <- predict(m.area, 
                                newdata = boot_sample, 
                                type = "response")
  
  boot_sample$w.area <- 1/(boot_sample$p.area)

  # overall denominator weight
  boot_sample$wt.d <- ifelse(boot_sample$pop == 1,
                             boot_sample$raw_denom * boot_sample$w.area * boot_sample$enum_weight,
                             0)
  
  # Overall TAC
  tac.inc <- boot_sample |> 
    group_by(country) |> 
    summarise(
      denom = sum(wt.d),
      tac.crude.num = sum((1/p.tac) * (1/years) * tac_pos),
      tac.enroll.num = sum((1/p.tac) * (1/years) * w_enroll * tac_pos),
      tac.efgh.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * tac_pos),
      tac.hcprop.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * (1/hc.prop) * tac_pos),
      tac.hcprop.age.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * (1/hc.prop.age) * tac_pos),
      tac.hcprop.age.wealth.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * (1/hc.prop.age.wealth) * tac_pos),
      tac.wt.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt * tac_pos),
      tac.wt99.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt99 * tac_pos),
      tac.wt95.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt95 * tac_pos),
      tac.wtcv.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wtcv * tac_pos),
      tac.wt.lasso.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt.lasso * tac_pos),
      tac.wt99.lasso.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt99.lasso * tac_pos),
      tac.wt95.lasso.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt95.lasso * tac_pos),
      tac.wtcv.lasso.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wtcv.lasso * tac_pos),
      tac.msd.crude.num = sum((1/p.tac) * (1/years) * tac_pos * gems_msd),
      tac.msd.enroll.num = sum((1/p.tac) * (1/years) * w_enroll * tac_pos * gems_msd),
      tac.msd.efgh.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * tac_pos * gems_msd),
      tac.msd.hcprop.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * (1/hc.prop) * tac_pos * gems_msd),
      tac.msd.hcprop.age.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * (1/hc.prop.age) * tac_pos * gems_msd),
      tac.msd.hcprop.age.wealth.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * (1/hc.prop.age.wealth) * tac_pos * gems_msd),
      tac.msd.wt.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt * tac_pos * gems_msd),
      tac.msd.wt99.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt99 * tac_pos * gems_msd),
      tac.msd.wt95.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt95 * tac_pos * gems_msd),
      tac.msd.wtcv.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wtcv * tac_pos * gems_msd),
      tac.msd.wt.lasso.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt.lasso * tac_pos * gems_msd),
      tac.msd.wt99.lasso.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt99.lasso * tac_pos * gems_msd),
      tac.msd.wt95.lasso.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wt95.lasso * tac_pos * gems_msd),
      tac.msd.wtcv.lasso.num = sum((1/p.tac) * (1/years) * w_enroll * w_efgh * wtcv.lasso * tac_pos * gems_msd)
    ) |> 
    mutate(
      inc.tac.crude = 100 * tac.crude.num / denom,
      inc.tac.enroll = 100 * tac.enroll.num / denom,
      inc.tac.efgh = 100 * tac.efgh.num / denom,
      inc.tac.hcprop = 100 * tac.hcprop.num / denom,
      inc.tac.hcprop.age = 100 * tac.hcprop.age.num / denom,
      inc.tac.hcprop.age.wealth = 100 * tac.hcprop.age.wealth.num / denom,
      inc.tac.wt = 100 * tac.wt.num / denom,
      inc.tac.wt99 = 100 * tac.wt99.num / denom,
      inc.tac.wt95 = 100 * tac.wt95.num / denom,
      inc.tac.wtcv = 100 * tac.wtcv.num / denom,
      inc.tac.wt.lasso = 100 * tac.wt.lasso.num / denom,
      inc.tac.wt99.lasso = 100 * tac.wt99.lasso.num / denom,
      inc.tac.wt95.lasso = 100 * tac.wt95.lasso.num / denom,
      inc.tac.wtcv.lasso = 100 * tac.wtcv.lasso.num / denom,
      inc.tac.msd.crude = 100 * tac.msd.crude.num / denom,
      inc.tac.msd.enroll = 100 * tac.msd.enroll.num / denom,
      inc.tac.msd.efgh = 100 * tac.msd.efgh.num / denom,
      inc.tac.msd.hcprop = 100 * tac.msd.hcprop.num / denom,
      inc.tac.msd.hcprop.age = 100 * tac.msd.hcprop.age.num / denom,
      inc.tac.msd.hcprop.age.wealth = 100 * tac.msd.hcprop.age.wealth.num / denom,
      inc.tac.msd.wt = 100 * tac.msd.wt.num / denom,
      inc.tac.msd.wt99 = 100 * tac.msd.wt99.num / denom,
      inc.tac.msd.wt95 = 100 * tac.msd.wt95.num / denom,
      inc.tac.msd.wtcv = 100 * tac.msd.wtcv.num / denom,
      inc.tac.msd.wt.lasso = 100 * tac.msd.wt.lasso.num / denom,
      inc.tac.msd.wt99.lasso = 100 * tac.msd.wt99.lasso.num / denom,
      inc.tac.msd.wt95.lasso = 100 * tac.msd.wt95.lasso.num / denom,
      inc.tac.msd.wtcv.lasso = 100 * tac.msd.wtcv.lasso.num / denom
    )  
  
  return(tac.inc)
}

# function to bootstrap (by child/cluster) ----
boot_fun <- function(d) {
  
  # Convert the data frame to a data.table
  d <- as.data.table(d)
  
  # Stratified resampling at the child/cluster level
  sampled_ids <- vector("list", length(unique(d$strat)))
  
  for (j in unique(d$strat)) {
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
  inc_fun(boot_sample, sampled_ids)
}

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

# Main function to estimate CIs across simulations for each country
estimate_cis <- function(df, level = 0.95) {
  
  df %>%
    pivot_longer(
      cols = c(denom, starts_with("inc."), ends_with(".num")),
      names_to = "inc_type", values_to = "value"
    ) %>%
    group_by(country, inc_type) %>%
    summarize(
      # Create bootstrap matrix by simulation number
      boot_matrix = list(matrix(value[sim != 0], ncol = 1)),
      est = list(matrix(value[sim == 0], ncol = 1)),
      .groups = "drop"
    ) %>%
    mutate(
      # Calculate Wald and Percentile CIs for each result type
      wald_cis = map2(boot_matrix, est, ~ wald_log_ci(.x, .y, level)),
      perc_cis = map(boot_matrix, ~ percentile_ci(.x, level))
    ) %>%
    # Unnest results with `names_sep` to avoid name collisions
    unnest(c(wald_cis, perc_cis), names_sep = "_")
}

# builds one approach's labeled subset from the single shared cis_result_full
# (adapted from run_bootstrap.R's build_cis_result -- same exact-match
# labeling logic, so multi-dot inc_type names like "inc.tac.wt.lasso" or
# "inc.tac.msd.hcprop.age.wealth" no longer collide the way they did under
# substr()/separate(), which only ever kept the piece up to the first
# remaining dot and silently dropped everything after it).
#
# Unlike before, fixed_cutoffs_df / lasso_fixed_cutoffs_df now have one row
# PER COUNTRY (not a single pooled value), so gamma_cv/cutoff_cv are
# attached via a left_join on country (spec$cutoffs_df) rather than a
# scalar -- matching run_bootstrap.R's per-sim cutoffs_df join pattern.
#
# msd = 0 pulls the all-diarrhea columns (tac.*.num / inc.tac.*, the original
# behavior); msd = 1 pulls their MSD counterparts, which follow the same
# naming convention with "msd." inserted after "tac.". The resulting rows
# are tagged with a gems_msd flag (1 = MSD, 0 = all diarrhea) so both sets
# can be distinguished after being bound together. "denom" is the same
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
    mutate(result_type = case_when(grepl("inc.", inc_type) ~ "incidence",
                                   grepl(".num", inc_type) ~ "numerator",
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
    out <- out %>% left_join(spec$cutoffs_df %>% select(country, gamma_cv, cutoff_cv), by = "country")
  }

  out %>% mutate(hc_adjustment = if_else(inc_type == "overall", spec$label, NA_character_),
                 gems_msd = msd)
}

# 'observed' point estimates using complete data ----

obs_est <- inc_fun(df.m.boot,unique(df.m.boot$id2))

obs_est_df <- as.data.frame(obs_est) %>% 
  mutate(sim = 0) 

# bootstrap with parallelization (future.apply) ----

# Set up the parallel backend (adjust the strategy if needed)
plan(multisession, workers = parallel::detectCores() - 1)
set.seed(2024)

# number of bootstrap replicates
R <- 1000

TIC <- Sys.time()
boot_results <- future_lapply(1:R, future.seed = TRUE,
                              function(i) {
                                boot_fun(df.m.boot)  # Run boot_fun on resampled data
                              })
TOC <- Sys.time()

# Combine bootstrap results for the current subset
boot_results_df <- bind_rows(boot_results, .id = "sim")

# Reset the future plan to sequential (optional cleanup)
plan(sequential)

# results with CIs ----

# add 'observed' point estimates (sim = 0)
results_df2 <- boot_results_df %>% 
  mutate(sim = as.numeric(sim)) %>% 
  add_row(obs_est_df)

cis_result_full <- estimate_cis(results_df2) %>% 
  select(-boot_matrix)

# each healthcare-seeking approach's "overall" row comes from a specific
# pair of inc_type values in cis_result_full (its numerator and its
# incidence column); the two CV-truncation approaches additionally carry
# their per-country gamma_cv/cutoff_cv values computed earlier.
approach_specs <- list(
  list(label = "hc_prop",                  num_type = "tac.hcprop.num",             inc_type_val = "inc.tac.hcprop"),
  list(label = "hc_prop_age",              num_type = "tac.hcprop.age.num",         inc_type_val = "inc.tac.hcprop.age"),
  list(label = "hc_prop_age_wealth",       num_type = "tac.hcprop.age.wealth.num",  inc_type_val = "inc.tac.hcprop.age.wealth"),
  list(label = "ps_weight",                num_type = "tac.wt.num",                 inc_type_val = "inc.tac.wt"),
  list(label = "ps_weight_trunc99",        num_type = "tac.wt99.num",               inc_type_val = "inc.tac.wt99"),
  list(label = "ps_weight_trunc95",        num_type = "tac.wt95.num",               inc_type_val = "inc.tac.wt95"),
  list(label = "ps_weight_trunc_cv",       num_type = "tac.wtcv.num",               inc_type_val = "inc.tac.wtcv",
       cutoffs_df = fixed_cutoffs_df),
  list(label = "ps_weight_lasso",          num_type = "tac.wt.lasso.num",           inc_type_val = "inc.tac.wt.lasso"),
  list(label = "ps_weight_trunc99_lasso",  num_type = "tac.wt99.lasso.num",         inc_type_val = "inc.tac.wt99.lasso"),
  list(label = "ps_weight_trunc95_lasso",  num_type = "tac.wt95.lasso.num",         inc_type_val = "inc.tac.wt95.lasso"),
  list(label = "ps_weight_trunc_cv_lasso", num_type = "tac.wtcv.lasso.num",         inc_type_val = "inc.tac.wtcv.lasso",
       cutoffs_df = lasso_fixed_cutoffs_df)
)

# gems_msd distinguishes the outcome: 0 = all diarrhea (original
# estimates), 1 = MSD (moderate-to-severe diarrhea, cases with
# gems_msd == 1). Each approach contributes both subsets, bound together.
cis_result <- bind_rows(
  lapply(approach_specs, function(spec) {
    bind_rows(
      build_cis_result(spec, full = cis_result_full, msd = 0),
      build_cis_result(spec, full = cis_result_full, msd = 1)
    )
  })
) |> 
  mutate(est = unlist(est))


# save data ----
saveRDS(cis_result,here::here("output","methods manuscript",
                              "boot_all_results.RDS"))

# save runtime ----
time.df <- data.frame(method = "Bootstrap",
                      time = as.numeric(TOC - TIC, units = "secs"),
                      date = Sys.Date())

if (!file.exists(here::here("output","methods manuscript","runtimes.csv"))) {
  # Write with headers for the first time
  write.table(time.df, here::here("output","methods manuscript","runtimes.csv"), 
              sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  # Append without headers
  write.table(time.df, here::here("output","methods manuscript","runtimes.csv"), 
              sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

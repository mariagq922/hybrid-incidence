# ==============================================================================
# 5-mc-sims.R
#
# Monte Carlo confidence intervals on the REAL data. Updated from 5-mc-sims.R
# to match run_montecarlo.R (simulation version):
#   - healthcare-seeking adjustment uses the MAIN-TERMS propensity score model
#     (age, sex, fever_days, vomit_days, vomit_times, stools, blood, wealth
#     quintile, country; no interactions) -- same model as 4a-bootstrap-ps-wt-sens.R
#     with CROSS-VALIDATED truncation (Ju, Schwab & van der Laan 2019, sec 3.1)
#   - every incidence is computed for all diarrhea (gems_msd = 0) AND GEMS
#     moderate-to-severe diarrhea (gems_msd = 1)
#   - truncation cutoffs are FIXED (computed once from the whole data) and
#     applied to each Monte Carlo draw of the weights
#
# Real-data specifics kept from 5-mc-sims.R: results per country (7 sites),
# 1/p.tac TAC weighting, Poisson numerators by (country, years), area model
# weighted by `area`.
#
# Output (here::here("output", "methods manuscript")):
#   mc_norm_results_cv_trim.RDS   point estimates + MC 2.5% / 97.5% quantiles
#   runtimes.csv                  (appended)
# ==============================================================================

pacman::p_load(
  dplyr,
  tidyr,
  future.apply,
  progressr,
  stringr
)

# increase available storage
# options(future.globals.maxSize = 2 * 1024 * 1024 * 1024)  # 2 GB

# number of monte carlo simulations
my_mc_sims <- 10000

out_dir <- here::here("output", "methods manuscript")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# load data
df.m <- readRDS(here::here("data", "m-estim-data.Rds")) %>%
  filter(hus == 1 |
           (case == 1 & (age >= 6 & age < 36)) |
           (pop == 1 & agegroup == "6-35 months"))  %>%
  mutate(start_date = case_when(country == "Bangladesh" ~ as.Date("2022-06-21", format="%Y-%m-%d"),
                                country == "Kenya" ~ as.Date("2022-08-01", format="%Y-%m-%d"),
                                country == "Malawi" ~ as.Date("2022-08-03", format="%Y-%m-%d"),
                                country == "Mali" ~ as.Date("2022-08-16", format="%Y-%m-%d"),
                                country == "Pakistan" ~ as.Date("2022-08-25", format="%Y-%m-%d"),
                                country == "Peru" ~ as.Date("2022-08-09", format="%Y-%m-%d"),
                                country == "The Gambia" ~ as.Date("2022-08-16", format="%Y-%m-%d")),
         end_date = case_when(country == "Bangladesh" ~ as.Date("2024-06-20", format="%Y-%m-%d"),
                              country == "Kenya" ~ as.Date("2024-07-31", format="%Y-%m-%d"),
                              country == "Malawi" ~ as.Date("2024-08-02", format="%Y-%m-%d"),
                              country == "Mali" ~ as.Date("2024-08-15", format="%Y-%m-%d"),
                              country == "Pakistan" ~ as.Date("2024-08-24", format="%Y-%m-%d"),
                              country == "Peru" ~ as.Date("2024-08-08", format="%Y-%m-%d"),
                              country == "The Gambia" ~ as.Date("2024-08-15", format="%Y-%m-%d")),
         surv_years = as.numeric(end_date-start_date+1)/365.24)

stopifnot("gems_msd column not found in m-estim-data.Rds" = "gems_msd" %in% names(df.m))

################################################################################
########################## MODELS & CV TRUNCATION ##############################
################################################################################

# MAIN-TERMS propensity for healthcare seeking -- identical to
# ps_formula_main in 4a-bootstrap-ps-wt-sens.R (main effects only, no interactions)
ps_reg <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia +
  age +
  sex +
  fever_days +
  vomit_days +
  vomit_times +
  stools +
  blood +
  wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5

# CV-based adaptive PS truncation (Ju, Schwab & van der Laan 2019, sec 3.1;
# DOI: 10.1177/0962280218774817) -- identical to 4a-bootstrap-ps-wt-sens.R.
# Selects the truncation quantile gamma minimizing the V-fold cross-validated
# negative log-likelihood of the PS model (fit on hus == 1 data). repeats > 1
# averages the loss surface over independent fold splits before taking argmin.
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

################################################################################
########################## FUNCTIONS ###########################################
################################################################################

# Estimate means and sd for adjustment parameters ----
f.param <- function(d) {
  # Work directly on the entire dataset
  df <- d

  ### Propensity score for healthcare seeking weights (main terms)
  m.hus <- glm(ps_reg, data = df |> filter(hus == 1), family = binomial)

  df$p.ps <- predict(m.hus, newdata = df, type = "response")

  # Calculate prediction standard errors
  pred <- predict(m.hus, newdata = df, type = "link", se.fit = TRUE)
  df$se.ps <- pred$se.fit   # Standard errors of predicted values on the logit scale
  # Propagate SEs to the probability scale using the delta method
  df$var.ps <- pred$se.fit^2 * (df$p.ps * (1 - df$p.ps))^2
  df$sd.ps <- sqrt(df$var.ps)  # Standard deviation of the predicted probabilities

  ### Weight for % seeking care at EFGH
  m.efgh2 <- glm(hus_careseek_mad ~ countryKenya + countryMalawi + countryMali +
                   countryPakistan + countryPeru  + countryTheGambia,
                 data = df |> filter(hus == 1), family = binomial)
  m.efgh1 <- glm(hus_careseek_efgh ~ countryKenya + countryMalawi + countryMali +
                   countryPakistan + countryPeru  + countryTheGambia,
                 data = df |> filter(hus == 1), family = binomial)

  pred.efgh1 <- predict(m.efgh1, newdata = df, type = "response", se.fit = TRUE)
  pred.efgh2 <- predict(m.efgh2, newdata = df, type = "response", se.fit = TRUE)

  df$w.efgh1 <- pred.efgh1$fit
  df$w.efgh2 <- pred.efgh2$fit

  # Variance of predictions
  df$var.efgh1 <- pred.efgh1$se.fit^2
  df$var.efgh2 <- pred.efgh2$se.fit^2

  df$p.efgh <- df$w.efgh1 / df$w.efgh2

  # Delta method for variance
  df$var.efgh <- (df$var.efgh1 / df$w.efgh2^2) +
    ((df$w.efgh1^2 * df$var.efgh2) / df$w.efgh2^4)

  # Standard deviation
  df$sd.efgh <- sqrt(df$var.efgh)

  ### Denominator weight for % area enumerated
  m.area <- glm(cluster_complete ~ countryKenya + countryMalawi + countryMali +
                  countryPakistan + countryPeru  + countryTheGambia,
                data = df |> filter(pop == 1),
                weights = area)

  # Predict probabilities with standard errors
  pred.area <- predict(m.area, newdata = df, type = "response", se.fit = TRUE)

  # Save predicted probabilities
  df$p.area <- pred.area$fit

  # Variance of the linear predictor
  df$var.eta <- pred.area$se.fit^2

  # Variance on the probability scale using the delta method
  df$var.area <- (df$p.area * (1 - df$p.area))^2 * df$var.eta

  # Standard deviation of the probability
  df$sd.area <- sqrt(df$var.area)

  # Return the modified data frame
  return(df)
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

# Incidence by country from a data frame that already has w.area, w.efgh and
# trim_wt (CV-truncated PS weight). poisson = TRUE draws Poisson numerators
# (Monte Carlo); FALSE uses their expectation (point estimate). Used for both,
# so point estimates and draws are computed the same way.
# Returns long: country, key (crude / enroll / efgh / overall, each also with
# an "msd_" prefix for GEMS MSD), inc (per 100 py).
inc_from_weights <- function(my_data, poisson = TRUE) {
  draw_or_sum <- if (poisson) {
    function(x) rpois(1, lambda = sum(x, na.rm = TRUE))
  } else {
    function(x) sum(x, na.rm = TRUE)
  }

  my_data |>
    ungroup() |>
    mutate(
      wt.d = ifelse(pop == 1, raw_denom * w.area * enum_weight, 0),
      is_num = tw > 0,
      n_crude   = ifelse(is_num, tw, 0),
      n_enroll  = ifelse(is_num, w_enroll * tw, 0),
      n_efgh    = ifelse(is_num, w_enroll * w.efgh * tw, 0),
      n_overall = ifelse(is_num, w_enroll * w.efgh * trim_wt * tw, 0),
      n_msd_crude   = n_crude * gems_msd,
      n_msd_enroll  = n_enroll * gems_msd,
      n_msd_efgh    = n_efgh * gems_msd,
      n_msd_overall = n_overall * gems_msd
    ) |>
    group_by(country, years) |>
    summarise(
      denom = sum(wt.d, na.rm = TRUE),
      across(starts_with("n_"), draw_or_sum),
      .groups = "drop"
    ) |>
    group_by(country) |>
    summarise(
      denom = sum(denom),
      across(starts_with("n_"), ~ sum(.x * (1 / years))),
      .groups = "drop"
    ) |>
    pivot_longer(cols = starts_with("n_"), names_to = "key",
                 names_prefix = "n_", values_to = "num") |>
    mutate(inc = 100 * num / denom) |>
    select(country, key, inc)
}

# Monte Carlo simulation drawing from normal distributions ----
f.mc.normal <- function(data, mc_sim = 1000) {
  # Set up progress bar
  p <- progressor(along = 1:mc_sim)

  # Run simulations in parallel
  mc_results <- future_lapply(1:mc_sim, function(i) {

    # Simulate adjustment factors from normal distributions
    my_data <- data |>
      group_by(country) |>
      mutate(
        sim.p.area = ifelse(p.area < 1,
                            logistic_sample(mean = p.area, sd = sd.area, n = 1), 1),
        sim.p.efgh = logistic_sample(mean = p.efgh, sd = sd.efgh, n = 1),
        sim.p.ps = logistic_sample(mean = p.ps, sd = sd.ps, n = n())
      ) |>
      ungroup()

    # Error check for invalid `p` values
    if (any(my_data$sim.p.area < 0 | my_data$sim.p.area > 1, na.rm = TRUE) ||
        any(my_data$sim.p.efgh < 0 | my_data$sim.p.efgh > 1, na.rm = TRUE) ||
        any(my_data$sim.p.ps < 0 | my_data$sim.p.ps > 1, na.rm = TRUE)) {
      stop("Invalid values detected in simulated probabilities: p.area, p.efgh, or p.ps are outside [0, 1].")
    }

    my_data <- my_data |>
      mutate(
        w.area = 1 / sim.p.area,
        w.efgh = 1 / sim.p.efgh,
        # truncate the drawn weights at the FIXED CV cutoff (by country)
        trim_wt = pmin(1 / sim.p.ps, cutoff_cv)
      )

    inc.df <- inc_from_weights(my_data, poisson = TRUE)

    p()  # Update progress bar
    return(inc.df)
  }, future.seed = TRUE)  # Ensure reproducibility across workers

  # Combine results into a single data frame
  bind_rows(mc_results, .id = "mc_sim")
}

################################################################################
################### RUN SIMULATIONS ############################################
################################################################################

# set seed ----
set.seed(2025)

# Fit models, add mean and sd for each parameter ----
df.p <- f.param(df.m)

# fixed, once-only CV-selected truncation cutoffs ----
# gamma is selected on the pooled hus == 1 data; the cutoff (weight scale,
# 1/ps) is the gamma-quantile of the case weights within each country.
# Same seed, grid (0.90-0.99), V = 5 and repeats = 50 as the bootstrap's
# compute_fixed_cutoffs(), so gamma_cv / cutoff_cv match the bootstrap's exactly.
set.seed(2024)
gamma_cv <- select_gamma_cv(ps_reg, df.m |> filter(hus == 1),
                            gammas = seq(0.90, 0.99, by = 0.01),
                            V = 5, repeats = 50, direction = "lower")
set.seed(2025)  # MC stream for the draws
cutoffs <- df.p |>
  filter(case == 1) |>
  mutate(wt = 1 / p.ps) |>
  group_by(country) |>
  summarise(cutoff_cv = unname(quantile(wt, gamma_cv, na.rm = TRUE)), .groups = "drop")
message("CV-selected gamma = ", gamma_cv)
print(cutoffs)

df.m2 <- df.p |>
  filter(hus != 1) |>
  left_join(cutoffs, by = "country") |>
  mutate(
    w_enroll = ifelse(is.na(w_enroll), 0, w_enroll),
    gems_msd = ifelse(is.na(gems_msd), 0, gems_msd),
    # 1/p.tac for TAC-positive cases only; 0 otherwise
    tw = ifelse(case %in% 1 & tac_pos %in% 1, 1 / p.tac, 0)
  ) |>
  select(country, p.tac, tw,
         p.area, var.area, sd.area,
         p.efgh, var.efgh, sd.efgh,
         p.ps, var.ps, sd.ps,
         pop, raw_denom, enum_weight, case, years,
         tac_pos, w_enroll, gems_msd, cutoff_cv)

# point estimates ----
split_key <- function(x) {
  x |>
    mutate(gems_msd = as.integer(startsWith(key, "msd_")),
           inc_type = sub("^msd_", "", key)) |>
    select(-key)
}

point_ests <- df.m2 |>
  mutate(w.area = 1 / p.area,
         w.efgh = 1 / p.efgh,
         trim_wt = pmin(1 / p.ps, cutoff_cv)) |>
  inc_from_weights(poisson = FALSE) |>
  split_key() |>
  rename(est = inc)

# Run Monte Carlo simulation drawing from normal distribution -----

handlers(global = TRUE)
plan(multisession, workers = parallel::detectCores() - 1)

tic.n <- Sys.time()
with_progress({
  mc_normal <- f.mc.normal(df.m2, mc_sim = my_mc_sims)
})
toc.n <- Sys.time()

plan(sequential)

norm_cis <- mc_normal |>
  split_key() |>
  group_by(country, gems_msd, inc_type) |>
  summarise(ci_lower = quantile(inc, probs = 0.025),
            ci_upper = quantile(inc, probs = 0.975),
            .groups = "drop")

rm(mc_normal)

# join with point estimates, add labels ----
mc_norm_cis <- point_ests |>
  left_join(norm_cis, by = c("country", "gems_msd", "inc_type")) |>
  left_join(cutoffs, by = "country") |>
  mutate(hc_adjustment = if_else(inc_type == "overall", "ps_weight_trunc_cv", NA_character_),
         gamma_cv = gamma_cv) |>
  select(country, inc_type, gems_msd, hc_adjustment,
         est, ci_lower, ci_upper, gamma_cv, cutoff_cv) |>
  arrange(gems_msd, country, inc_type)

print(mc_norm_cis |> filter(inc_type == "overall"))

# save runtime ----
time.df1 <- data.frame(method = "Monte Carlo (normal; main-terms PS, CV trimmed, all + MSD)",
                       time = as.numeric(toc.n - tic.n, units = "secs"),
                       date = Sys.Date())

rt_path <- file.path(out_dir, "runtimes.csv")
write.table(time.df1, rt_path, sep = ",", row.names = FALSE,
            col.names = !file.exists(rt_path), append = file.exists(rt_path))

# save data ----
saveRDS(mc_norm_cis, file.path(out_dir, "mc_norm_results_cv_trim.RDS"))

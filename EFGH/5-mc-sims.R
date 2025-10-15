# load packages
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

# load data
df.m <- readRDS(here::here("data","m-estim-data.Rds")) %>% 
  filter(hus == 1 |
           (case == 1 & (age >= 6 & age < 36)) |
           (pop == 1 & agegroup == "6-35 months"))  

################################################################################
########################## FUNCTIONS ###########################################
################################################################################

# Estimate means and sd for adjustment parameters ----
f.param <- function(d) {
  # Work directly on the entire dataset
  df <- d
  
  ### Propensity score for healthcare seeking weights
  m.hus <- glm(hus_careseek_mad ~ countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia +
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
                 stools*(wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5),
               data = df |> filter(hus == 1), family = binomial)
  
  df$p.ps <- predict(m.hus, newdata = df, type = "response")
  df$v.ps <- df$p.ps * (1 - df$p.ps)
  df$sd.ps <- sqrt(df$v.ps)
  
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
  # Fit the model
  m.area <- glm(cluster_complete ~ countryKenya + countryMalawi + countryMali +
                  countryPakistan + countryPeru  + countryTheGambia, 
                data = df |> filter(pop == 1), 
                weights = area)
  
  # Predict probabilities with standard errors
  pred.area <- predict(m.area, newdata = df, type = "response", se.fit = TRUE)
  
  # Save predicted probabilities
  df$p.area <- pred.area$fit
  
  # Variance of the linear predictor (logit scale)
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

# Monte Carlo simulation drawing from normal distributions ----
f.mc.normal <- function(data, mc_sim = 1000) {
  # Set up progress bar
  p <- progressor(along = 1:mc_sim)
  
  # Run simulations in parallel
  mc_results <- future_lapply(1:mc_sim, function(i) {
    # Clone the original data
    my_data <- data
    
    # Simulate adjustment factors from normal distributions
    my_data <- my_data |>
      group_by(country) |>
      mutate(
        sim.p.area = ifelse(p.area < 1,
                            logistic_sample(mean = p.area, sd = sd.area, n = 1),1),
        sim.p.efgh = logistic_sample(mean = p.efgh, sd = sd.efgh, n = 1),
        sim.p.ps = logistic_sample(mean = p.ps, sd = sd.ps, n = n())
      ) |>
      mutate(
        w.area = 1 / sim.p.area,
        w.efgh = 1 / sim.p.efgh,
        w.ps = 1 / sim.p.ps
      ) |>
      group_by(country,case) |>
      mutate(trim_wt = if_else(w.ps > quantile(w.ps, .95),
                               quantile(w.ps, .95), w.ps))|>
      ungroup() |>
      group_by(country) |>
      mutate(wt.d = ifelse(pop == 1, raw_denom * w.area * enum_weight, 0))
    
    # Error check for invalid `p` values
    if (any(my_data$sim.p.area < 0 | my_data$sim.p.area > 1, na.rm = TRUE) ||
        any(my_data$sim.p.efgh < 0 | my_data$sim.p.efgh > 1, na.rm = TRUE) ||
        any(my_data$sim.p.ps < 0 | my_data$sim.p.ps > 1, na.rm = TRUE)) {
      stop("Invalid values detected in simulated probabilities: p.area, p.efgh, or p.ps are outside [0, 1].")
    }
    
    inc.df <- my_data |>
      group_by(country, years) |>
      summarise(
        denom = sum(wt.d),
        # Sample numerators from Poisson distributions
        tac.crude.num = rpois(1, lambda = sum((1/p.tac) * tac_pos)), 
        tac.enroll.num = rpois(1, lambda = sum((1/p.tac) * w_enroll * tac_pos)),  
        tac.efgh.num = rpois(1, lambda = sum((1/p.tac) * w_enroll * w.efgh * tac_pos)), 
        tac.num = rpois(1, lambda = sum((1/p.tac) * w_enroll * w.efgh * trim_wt * tac_pos)),
        .groups = "drop"  # Explicitly drop grouping
      ) |> 
      group_by(country) |> 
      summarise(
        denom = sum(denom),
        tac.crude.num = sum(tac.crude.num * (1/years)), 
        tac.enroll.num = sum(tac.enroll.num * (1/years)), 
        tac.efgh.num = sum(tac.efgh.num * (1/years)), 
        tac.num = sum(tac.num * (1/years)),
        .groups = "drop"  # Explicitly drop grouping
      ) |> 
      mutate(
        inc.tac.crude = 100 * tac.crude.num / denom,
        inc.tac.enroll = 100 * tac.enroll.num / denom,
        inc.tac.efgh = 100 * tac.efgh.num / denom,
        inc.tac = 100 * tac.num / denom
      )  
    
    # Apply incidence calculation with adjusted weights
    p()  # Update progress bar
    return(inc.df)
  }, future.seed = TRUE)  # Ensure reproducibility across workers
  
  # Combine results into a single data frame
  mc_results_df <- bind_rows(mc_results, .id = "mc_sim")
  
  return(mc_results_df)
}

################################################################################
################### RUN SIMULATIONS ############################################
################################################################################

# set seed ----
set.seed(2025)

# Add mean and sd for each parameter ----
df.m2 <- f.param(df.m) %>% 
  filter(hus != 1) %>% 
  select(country,p.tac,
         p.area, var.area, sd.area, 
         p.efgh, var.efgh, sd.efgh, 
         p.ps, var.ps, sd.ps,
         pop, raw_denom, enum_weight, case, years,
         tac_pos, w_enroll)

# point estimates for each simulation ----
point_ests <- df.m2 |>
  group_by(country,case) |> 
  mutate(wt = 1/p.ps,
         trim_wt = if_else(wt > quantile(wt, .95),
                           quantile(wt, .95), wt)) |> 
  ungroup() |>
  group_by(country) |>
  summarise(
    denom = sum(ifelse(pop == 1, raw_denom * 1 / p.area * enum_weight, 0)),
    tac.crude.num = sum((1/p.tac) * (1/years) * tac_pos),
    tac.enroll.num = sum((1/p.tac) * w_enroll * (1/years) * tac_pos),
    tac.efgh.num = sum((1/p.tac) * w_enroll * (1/p.efgh) * (1/years) * tac_pos),
    tac.num = sum((1/p.tac) * w_enroll * (1/years) * (1/p.efgh) * trim_wt * tac_pos)
  ) |> 
  mutate(
    inc.tac.crude = 100 * tac.crude.num / denom,
    inc.tac.enroll = 100 * tac.enroll.num / denom,
    inc.tac.efgh = 100 * tac.efgh.num / denom,
    inc.tac = 100 * tac.num / denom
  ) |>
  select(country,starts_with("inc")) |>
  pivot_longer(cols = starts_with("inc"), 
               names_to = "inc_type", values_to = "est") |>
  mutate(inc_type = ifelse(inc_type == "inc.tac",
                           "overall",
                           substr(inc_type, 
                                  start = 9, stop = nchar(inc_type))))

# Run Monte Carlo simulation drawing from normal distribution -----

handlers(global = TRUE)
plan(multisession, workers = parallel::detectCores() - 1)

tic.n <- Sys.time()
with_progress({
  mc_normal <- f.mc.normal(df.m2, mc_sim = my_mc_sims)
})
toc.n <- Sys.time()

norm_cis <- mc_normal |>
  pivot_longer(cols = starts_with("inc"), 
               names_to = "inc_type", values_to = "est") |>
  mutate(inc_type = ifelse(inc_type == "inc.tac",
                           "overall",
                           substr(inc_type, 
                                  start = 9, stop = nchar(inc_type)))) |>
  group_by(country,inc_type) |>
  summarise(ci_lower = quantile(est, probs = 0.025),
            ci_upper = quantile(est, probs = 0.975))

rm(mc_normal)

# join with point estimates ----
mc_norm_cis <- point_ests %>% 
  left_join(norm_cis, by = c("country","inc_type"))

# save runtime ----
time.df1 <- data.frame(method = "Monte Carlo (normal)",
                       time = as.numeric(toc.n-tic.n, units = "secs"),
                       date = Sys.Date())

if (!file.exists(here::here("output","methods manuscript","runtimes.csv"))) {
  # Write with headers for the first time
  write.table(time.df1, here::here("output","methods manuscript","runtimes.csv"), 
              sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  # Append without headers
  write.table(time.df1, here::here("output","methods manuscript","runtimes.csv"), 
              sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# save data ----
saveRDS(mc_norm_cis,here::here("output","methods manuscript",
                               "mc_norm_results_trim.RDS"))

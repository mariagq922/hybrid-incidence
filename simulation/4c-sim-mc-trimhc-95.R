
# This script is meant to be called from 5-conf-ints

# increase available storage
options(future.globals.maxSize = 8 * 1024^3)  # 8 GiB

# number of monte carlo simulations
my_mc_sims <- 10000

################################################################################
########################## FUNCTIONS ###########################################
################################################################################

# Estimate means and sd for adjustment parameters ----
f.param <- function(d) {
  # Group by `sim` and process separately
  d2 <- d |> 
    group_by(sim) |> 
    group_modify(~ {
      sim.df <- .x  # Data for the current simulation group
      
      ### Propensity score for healthcare seeking weights
      m.hus <- glm(hus_careseek_mad ~ age +
                     fever_days +
                     vomit_days +
                     stools +
                     blood +
                     wealth_quintile,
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
      
      ### Weight for % seeking care at EFGH
      m.efgh2 <- glm(hus_careseek_mad ~ 1, 
                     data = sim.df |> filter(hus == 1), family = binomial)
      m.efgh1 <- glm(hus_careseek_efgh ~ 1, 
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
      # Fit the model
      m.area <- glm(cluster_complete ~ 1, 
                    data = sim.df |> filter(pop == 1), family = binomial)
      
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

# Monte Carlo simulation drawing from normal distributions ----
f.sim.mc.normal <- function(data, mc_sim = 1000) {
  library(future.apply)
  library(dplyr)
  
  # Set up progress bar
  p <- progressor(along = 1:mc_sim)
  
  # message("Starting Monte Carlo simulations...")
  
  # Run simulations in parallel
  mc_results <- future_lapply(1:mc_sim, function(i) {
    tryCatch({
      # message("Iteration: ", i)  # Debugging statement
      
      # Clone the original data
      sim_data <- data
      
      # Simulate adjustment factors from normal distributions
      sim_data <- sim_data |>
        group_by(sim) |>
        mutate(
          sim.p.area = logistic_sample(mean = p.area, sd = sd.area, n = 1),
          sim.p.efgh = logistic_sample(mean = p.efgh, sd = sd.efgh, n = 1),
          sim.p.ps = logistic_sample(mean = p.ps, sd = sd.ps, n = n())
        ) |>
        mutate(
          w.area = 1 / sim.p.area,
          w.efgh = 1 / sim.p.efgh,
          w.ps = 1 / sim.p.ps
        ) |>
        group_by(sim, case) |>
        mutate(trim_wt = if_else(w.ps > quantile(w.ps, .95),
                                 quantile(w.ps, .95), w.ps)) |>
        ungroup() |>
        group_by(sim) |>
        mutate(wt.d = ifelse(pop == 1, raw_denom * w.area * enum_weight, 0))
      
      # Error check for invalid `sim.p` values
      if (any(sim_data$sim.p.area < 0 | sim_data$sim.p.area > 1, na.rm = TRUE) ||
          any(sim_data$sim.p.efgh < 0 | sim_data$sim.p.efgh > 1, na.rm = TRUE) ||
          any(sim_data$sim.p.ps < 0 | sim_data$sim.p.ps > 1, na.rm = TRUE)) {
        stop("Invalid values detected in simulated probabilities: sim.p.area, sim.p.efgh, or sim.p.ps are outside [0, 1].")
      }
      
      # Ensure `years` is valid
      years <- unique(na.omit(sim_data$years[sim_data$case == 1])) 
      if (length(years) != 1) {
        message("Warning: Multiple or missing values for 'years' found.")
        years <- mean(years, na.rm = TRUE)
      }
      
      # Ensure denominator is nonzero
      denom <- sum(sim_data$wt.d)
      if (denom == 0) {
        message("Warning: Denominator is zero in iteration ", i)
        denom <- 1e-6  # Prevent division by zero
      }
      
      # message("Generating Poisson draws...")  # Debugging statement
      
      inc.df <- sim_data |>
        group_by(sim) |>
        summarise(
          denom = sum(wt.d),
          # Ensure lambda values are valid before Poisson sampling
          tac.crude.num = rpois(1, lambda = max(sum(tac_pos, na.rm = TRUE), 1e-6)),
          tac.enroll.num = rpois(1, lambda = max(sum(w_enroll * tac_pos, na.rm = TRUE), 1e-6)),
          tac.efgh.num = rpois(1, lambda = max(sum(w_enroll * w.efgh * tac_pos, na.rm = TRUE), 1e-6)),
          tac.num = rpois(1, lambda = max(sum(w_enroll * w.efgh * trim_wt * tac_pos, na.rm = TRUE), 1e-6))
        ) |>
        mutate(
          inc.tac.crude = 100 * tac.crude.num * (1 / years) / denom,
          inc.tac.enroll = 100 * tac.enroll.num * (1 / years) / denom,
          inc.tac.efgh = 100 * tac.efgh.num * (1 / years) / denom,
          inc.tac = 100 * tac.num * (1 / years) / denom
        )
      
      # message("Simulation complete for iteration: ", i)  # Debugging statement
      
      p()  # Update progress bar
      return(inc.df)
      
    }, error = function(e) {
      message("Error in iteration ", i, ": ", e$message)
      return(NULL)  # Skip failed iterations
    })
  }, future.seed = TRUE)  # Ensure reproducibility across workers
  
  # message("Simulations completed, now combining results...")
  
  # Remove NULL results (failed iterations)
  mc_results <- mc_results[!sapply(mc_results, is.null)]
  
  # Combine results into a single data frame
  mc_results_df <- bind_rows(mc_results, .id = "mc_sim")
  
  # message("Simulation process completed successfully.")
  
  return(mc_results_df)
}

################################################################################
################### RUN SIMULATIONS ############################################
################################################################################

# set seed ----
set.seed(2025)

# Add mean and sd for each parameter ----
obs_df2 <- f.param(obs_df) %>% 
  select(p.area, var.area, sd.area, 
         p.efgh, var.efgh, sd.efgh, 
         p.ps, var.ps, sd.ps,
         sim, pop, raw_denom, enum_weight, case, years,
         tac_pos, w_enroll)
obs_df2 <- as.data.table(obs_df2)

# point estimates for each simulation ----
years <- unique(obs_df2$years[obs_df2$case == 1])
point_ests <- obs_df2 |>
  group_by(sim,case) |> 
  mutate(wt = 1/p.ps,
         trim_wt = if_else(wt > quantile(wt, .95),
                           quantile(wt, .95), wt)) |> 
  ungroup() |>
  group_by(sim) |>
  summarise(
    denom = sum(ifelse(pop == 1, raw_denom * 1 / p.area * enum_weight, 0)),
    tac.crude.num = sum(tac_pos),
    tac.enroll.num = sum(w_enroll * tac_pos),
    tac.efgh.num = sum(w_enroll * 1 / p.efgh * tac_pos),
    tac.num = sum(w_enroll * 1 / p.efgh * trim_wt * tac_pos)
  ) |>
  mutate(
    inc.tac.crude = 100 * tac.crude.num * (1 / years) / denom,
    inc.tac.enroll = 100 * tac.enroll.num * (1 / years) / denom,
    inc.tac.efgh = 100 * tac.efgh.num * (1 / years) / denom,
    inc.tac = 100 * tac.num * (1 / years) / denom
  ) |>
  select(sim,starts_with("inc")) |>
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
  mc_normal <- f.sim.mc.normal(obs_df2, mc_sim = my_mc_sims)
})
toc.n <- Sys.time()

norm_cis <- mc_normal |>
  pivot_longer(
    cols = c(denom, starts_with("inc."), ends_with(".num")),
    names_to = "inc_type",
    values_to = "est"
  ) |>
  mutate(result_type = case_when(grepl("inc.",inc_type) ~ "incidence",
                                 grepl(".num",inc_type) ~ "numerator",
                                 inc_type == "denom" ~ "denominator"),
         inc_type = case_when(inc_type == "denom" ~ "denominator",
                              inc_type == "tac.crude.num" ~ "crude",
                              inc_type == "tac.enroll.num" ~ "enroll",
                              inc_type == "tac.efgh.num" ~ "efgh",
                              inc_type == "tac.num" ~ "overall",
                              inc_type == "inc.tac.crude" ~ "crude",
                              inc_type == "inc.tac.enroll" ~ "enroll",
                              inc_type == "inc.tac.efgh" ~ "efgh",
                              inc_type == "inc.tac" ~ "overall")) |>
  group_by(sim, result_type, inc_type) |>
  summarise(ci_lower = quantile(est, probs = 0.025),
            ci_upper = quantile(est, probs = 0.975)) |>
  ungroup()

rm(mc_normal)

# join with point estimates ----
mc_norm_cis <- point_ests %>% 
  left_join(norm_cis, by = c("sim","inc_type"))

# save runtime ----
time.df1 <- data.frame(method = "Monte Carlo (normal)",
                      scenario = str_extract(my.path, "(?<=/)[^/]+$"),
                      time = as.numeric(toc.n-tic.n, units = "secs"),
                      date = Sys.Date())

if (!file.exists(here::here("simulation","sim data","runtimes.csv"))) {
  # Write with headers for the first time
  write.table(time.df1, here::here("simulation","sim data","runtimes.csv"), 
              sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  # Append without headers
  write.table(time.df1, here::here("simulation","sim data","runtimes.csv"), 
              sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

    
# save data ----
saveRDS(mc_norm_cis,here::here(my.path,
                               paste0("mc_norm_ci_",Sys.Date(),".RDS")))

saveRDS(mc_norm_cis,here::here(my.path,
                               paste0("mc_norm_ci.RDS")))

gc()

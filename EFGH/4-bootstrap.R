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
                      paste0(country,"-",cluster_id))) 

# refresh dataset ----
df.m.boot <- df.m2

# function for incidence ----
inc_fun <- function(d, i) {
  boot_sample <- d
  
  ### estimate propensity scores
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
               data = boot_sample |> filter(boot_sample$hus==1), family = binomial)
  
  boot_sample$ps <- predict(m.hus, 
                            newdata = boot_sample, 
                            type = "response")
  
  # trim extreme weights
  boot_sample$wt <- 1/boot_sample$ps
  boot_sample <- boot_sample |>
    group_by(case,country) |>
    mutate(wt = if_else(wt > quantile(wt, .95),
                        quantile(wt, .95), wt)) |>
    ungroup()
  
  ### numerator weight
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
  
  # join with overall numerator weight
  boot_sample <- boot_sample |> 
    mutate(w.n.tac = w_enroll * w_efgh * wt * (1/p.tac) * (1/years) * tac_pos)
  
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
      tac.enroll.num = sum((1/p.tac) * w_enroll * (1/years) * tac_pos),
      tac.efgh.num = sum((1/p.tac) * w_enroll * w_efgh * (1/years) * tac_pos),
      tac.num = sum(w.n.tac * tac_pos)
    ) |> 
    mutate(
      inc.tac.crude = 100 * tac.crude.num / denom,
      inc.tac.enroll = 100 * tac.enroll.num / denom,
      inc.tac.efgh = 100 * tac.efgh.num / denom,
      inc.tac = 100 * tac.num / denom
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
    pivot_longer(cols = starts_with("inc."), names_to = "inc_type", values_to = "value") %>%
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

cis_result <- estimate_cis(results_df2) %>% 
  select(-boot_matrix) %>% 
  mutate(inc_type = substr(inc_type,5,100)) %>% 
  separate(inc_type, into = c("tac_culture","inc_type"), sep = "\\.") %>% 
  mutate(inc_type = ifelse(is.na(inc_type),"overall",inc_type)) %>% 
  select(-tac_culture)
  

# save data ----
saveRDS(cis_result,here::here("output","methods manuscript",
                              "boot_trim_results.RDS"))

# save runtime ----
time.df <- data.frame(method = "Bootstrap 95% trim",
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


# This script is meant to be called from 4-conf-ints

# increase available storage
options(future.globals.maxSize = 4 * 1024 * 1024 * 1024)  # 2 GB

# number of bootstrap replicates
R <- 1000

################################################################################
####### PREP & FUNCTIONS #######################################################
################################################################################

# prep data ----
obs_df2 <- as.data.table(obs_df)
obs_df2 <- obs_df2 %>% 
  mutate(data = case_when(hus == 1 ~ "Pop",
                          case == 1 ~ "Cases",
                          pop == 1 ~ "Pop"),
         strat = paste0(data," - ",sim)) %>% 
  mutate(strat = factor(strat)) %>% 
  mutate(id2 = ifelse(case == 1,
                      paste0(sim,"-case-",id),
                      paste0(sim,"-cluster-",id))) 

# refresh dataset ----
df.m.boot <- obs_df2

# function for incidence ----
inc_fun <- function(d, i) {
  # Group by `sim` and process separately
  tac_inc <- d |> 
    group_by(sim) |> 
    group_modify(~ {
      boot_sample <- .x  # Data for the current simulation group
      
      # Check if all rows with case == 1 have hus_careseek_mad == 0
      if (all(boot_sample$hus_careseek_mad[boot_sample$hus == 1] == 0) |
          all(boot_sample$hus_careseek_efgh[boot_sample$hus == 1] == 0)) {
        return(data.frame())  # Skip this bootstrap replicate
      }
      
      # Healthcare seeking using simple proportion
      hc.prop <- boot_sample |> 
        filter(hus == 1) |>
        summarise(hc.prop = mean(hus_careseek_mad))
      
      boot_sample$hc.prop <- hc.prop$hc.prop
      
      ### Estimate propensity scores
      m.hus <- glm(hus_careseek_mad ~ age +
                     fever_days +
                     vomit_days +
                     stools +
                     blood +
                     wealth_quintile,
                   data = boot_sample |> filter(hus == 1), family = binomial)
      
      boot_sample$ps <- predict(m.hus, newdata = boot_sample, type = "response")
      
      # ps weights
      boot_sample$wt <- 1/boot_sample$ps
      
      # trim weights at 99% and 95%
      boot_sample <- boot_sample |>
        group_by(case) |>
        mutate(wt99 = if_else(wt > quantile(wt, .99),
                            quantile(wt, .99), wt),
               wt95 = if_else(wt > quantile(wt, .95),
                              quantile(wt, .95), wt)) |>
        ungroup()
      
      ### Numerator weight
      m.efgh2 <- glm(hus_careseek_mad ~ 1, 
                     data = boot_sample |> filter(hus == 1), family = binomial)
      m.efgh1 <- glm(hus_careseek_efgh ~ 1, 
                     data = boot_sample |> filter(hus == 1), family = binomial)
      
      boot_sample$w.efgh2 <- predict(m.efgh2, newdata = boot_sample, type = "response")
      boot_sample$w.efgh1 <- predict(m.efgh1, newdata = boot_sample, type = "response")
      
      boot_sample$w_efgh <- 1/(boot_sample$w.efgh1 / boot_sample$w.efgh2)
      
      boot_sample <- boot_sample |> 
        mutate(w.n.tac.hc.prop = w_enroll * w_efgh * (1/hc.prop) * (1/years) * tac_pos,
               w.n.tac.wt = w_enroll * w_efgh * wt * (1/years) * tac_pos,
               w.n.tac.wt99 = w_enroll * w_efgh * wt99 * (1/years) * tac_pos,
               w.n.tac.wt95 = w_enroll * w_efgh * wt95 * (1/years) * tac_pos)
      
      ### Denominator weight
      m.area <- glm(cluster_complete ~ 1, 
                    data = boot_sample |> filter(pop == 1))
      
      boot_sample$p.area <- predict(m.area, newdata = boot_sample, type = "response")
      boot_sample$w.area <- 1 / boot_sample$p.area
      boot_sample$p.hh.enum <- 1/boot_sample$enum_weight
      
      boot_sample$wt.d <- ifelse(boot_sample$pop == 1,
                                 boot_sample$raw_denom * boot_sample$w.area * boot_sample$enum_weight,
                                 0)
      
      years <- unique(boot_sample$years[boot_sample$case == 1])
      ### Incidence
      boot_sample |> 
        summarise(
          mean_p_area = mean(p.area[pop == 1], na.rm = TRUE),
          mean_inv_enum_weight = mean(p.hh.enum[pop == 1 & cluster_complete == 1], na.rm = TRUE),
          mean_raw_denom = mean(raw_denom[pop == 1 & cluster_complete == 1], na.rm = TRUE),
          denom_cluster = sum(raw_denom * w.area),
          denom = sum(wt.d),
          tac.crude.num = sum(tac_pos),
          tac.enroll.num = sum(w_enroll * tac_pos),
          tac.efgh.num = sum(w_enroll * w_efgh * tac_pos),
          tac.hcprop.num = sum(w_enroll * w_efgh * (1/hc.prop) * tac_pos),
          tac.wt.num = sum(w_enroll * w_efgh * wt * tac_pos),
          tac.wt99.num = sum(w_enroll * w_efgh * wt99 * tac_pos),
          tac.wt95.num = sum(w_enroll * w_efgh * wt95 * tac_pos)
        ) |>
        mutate(
          inc.tac.crude = 100 * tac.crude.num * (1 / years) / denom,
          inc.tac.enroll = 100 * tac.enroll.num * (1 / years) / denom,
          inc.tac.efgh = 100 * tac.efgh.num * (1 / years) / denom,
          inc.tac.hcprop = 100 * tac.hcprop.num * (1 / years) / denom,
          inc.tac.wt = 100 * tac.wt.num * (1 / years) / denom,
          inc.tac.wt99 = 100 * tac.wt99.num * (1 / years) / denom,
          inc.tac.wt95 = 100 * tac.wt95.num * (1 / years) / denom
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
    # stratified by simulation and case vs population data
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
      # Calculate Wald and Percentile CIs for each result type
      wald_cis = map2(boot_matrix, est, ~ wald_log_ci(.x, .y, level)),
      perc_cis = map(boot_matrix, ~ percentile_ci(.x, level))
    ) %>%
    # Unnest results with `names_sep` to avoid name collisions
    unnest(c(wald_cis, perc_cis), names_sep = "_")
  
}


################################################################################
####### GENERATE CONFIDENCE INTERVALS ##########################################
################################################################################

# 'observed' point estimates using complete data ----
obs_est <- inc_fun(df.m.boot,unique(df.m.boot$id2))

obs_est_df <- as.data.frame(obs_est) %>% 
  mutate(boot = 0) 

# bootstrap with parallelization (future.apply) ----

# Set up the parallel backend (adjust the strategy if needed)
plan(multisession, workers = parallel::detectCores() - 1)
set.seed(2024)

# # no parallelization for debugging
# boot_results <- lapply(1:R, function(i) {
#   boot_fun(df.m.boot)  # Run boot_fun on resampled data
# })

# # no progress bar
# boot_results <- future_lapply(1:R, future.seed = TRUE,
#                               function(i) {
#                                 boot_fun(df.m.boot)  
#                               })

# Enable progress handlers
handlers(global = TRUE)

# Define the progress bar
handlers("progress")

# Wrap the parallel call with `progressr`'s `with_progress`
TIC <- Sys.time()
boot_results <- with_progress({
  p <- progressor(along = 1:R)  # Set up a progressor
  
  future_lapply(1:R, future.seed = TRUE, function(i) {
    p()  # Signal progress
    
    tic <- Sys.time()
    result <- boot_fun(df.m.boot)
    toc <- Sys.time()
    runtime <- toc - tic  
    
    # Return both result and runtime
    list(result = result, runtime = runtime)
  })
})
TOC <- Sys.time()

# Extract bootstrap results and runtimes
boot_results_list <- lapply(boot_results, `[[`, "result")
boot_runtimes <- lapply(boot_results, `[[`, "runtime")

# Combine bootstrap results into a single data frame
boot_results_df <- bind_rows(boot_results_list, .id = "boot")

# Create a data frame for runtimes
boot_runtimes_df <- data.frame(
  sim = seq_along(boot_runtimes),  # Simulation
  runtime = unlist(boot_runtimes)  # Extract runtimes
)

# Reset the future plan to sequential (optional cleanup)
plan(sequential)

# results with CIs ----

# add 'observed' point estimates (boot = 0)
results_df <- boot_results_df %>% 
  ungroup() %>% 
  mutate(boot = as.numeric(boot)) %>% 
  add_row(obs_est_df)

cis_result_hcprop <- estimate_cis(results_df, sim) %>% 
  select(-boot_matrix) %>% 
  filter(inc_type %in% c("denom",
                         "tac.crude.num","tac.enroll.num","tac.efgh.num","tac.hcprop.num",
                         "inc.tac.crude","inc.tac.enroll","inc.tac.efgh","inc.tac.hcprop")) %>% 
  mutate(result_type = case_when(grepl("inc.",inc_type) ~ "incidence",
                                 grepl(".num",inc_type) ~ "numerator",
                                 inc_type == "denom" ~ "denominator"),
         inc_type = case_when(inc_type == "denom" ~ "denominator",
                              inc_type == "tac.crude.num" ~ "crude",
                              inc_type == "tac.enroll.num" ~ "enroll",
                              inc_type == "tac.efgh.num" ~ "efgh",
                              inc_type == "tac.hcprop.num" ~ "overall",
                              inc_type == "inc.tac.crude" ~ "crude",
                              inc_type == "inc.tac.enroll" ~ "enroll",
                              inc_type == "inc.tac.efgh" ~ "efgh",
                              inc_type == "inc.tac.hcprop" ~ "overall")) 
  
cis_result_wt <- estimate_cis(results_df, sim) %>% 
  select(-boot_matrix) %>% 
  filter(inc_type %in% c("denom",
                         "tac.crude.num","tac.enroll.num","tac.efgh.num","tac.wt.num",
                         "inc.tac.crude","inc.tac.enroll","inc.tac.efgh","inc.tac.wt")) %>% 
  mutate(result_type = case_when(grepl("inc.",inc_type) ~ "incidence",
                                 grepl(".num",inc_type) ~ "numerator",
                                 inc_type == "denom" ~ "denominator"),
         inc_type = case_when(inc_type == "denom" ~ "denominator",
                              inc_type == "tac.crude.num" ~ "crude",
                              inc_type == "tac.enroll.num" ~ "enroll",
                              inc_type == "tac.efgh.num" ~ "efgh",
                              inc_type == "tac.wt.num" ~ "overall",
                              inc_type == "inc.tac.crude" ~ "crude",
                              inc_type == "inc.tac.enroll" ~ "enroll",
                              inc_type == "inc.tac.efgh" ~ "efgh",
                              inc_type == "inc.tac.wt" ~ "overall")) 

cis_result_wt99 <- estimate_cis(results_df, sim) %>% 
  select(-boot_matrix) %>% 
  filter(inc_type %in% c("denom",
                          "tac.crude.num","tac.enroll.num","tac.efgh.num","tac.wt99.num",
                          "inc.tac.crude","inc.tac.enroll","inc.tac.efgh","inc.tac.wt99")) %>% 
  mutate(result_type = case_when(grepl("inc.",inc_type) ~ "incidence",
                                 grepl(".num",inc_type) ~ "numerator",
                                 inc_type == "denom" ~ "denominator"),
         inc_type = case_when(inc_type == "denom" ~ "denominator",
                              inc_type == "tac.crude.num" ~ "crude",
                              inc_type == "tac.enroll.num" ~ "enroll",
                              inc_type == "tac.efgh.num" ~ "efgh",
                              inc_type == "tac.wt99.num" ~ "overall",
                              inc_type == "inc.tac.crude" ~ "crude",
                              inc_type == "inc.tac.enroll" ~ "enroll",
                              inc_type == "inc.tac.efgh" ~ "efgh",
                              inc_type == "inc.tac.wt99" ~ "overall")) 

cis_result_wt95 <- estimate_cis(results_df, sim) %>% 
  select(-boot_matrix) %>% 
  filter(inc_type %in% c("denom",
                         "tac.crude.num","tac.enroll.num","tac.efgh.num","tac.wt95.num",
                         "inc.tac.crude","inc.tac.enroll","inc.tac.efgh","inc.tac.wt95")) %>% 
  mutate(result_type = case_when(grepl("inc.",inc_type) ~ "incidence",
                                 grepl(".num",inc_type) ~ "numerator",
                                 inc_type == "denom" ~ "denominator"),
         inc_type = case_when(inc_type == "denom" ~ "denominator",
                              inc_type == "tac.crude.num" ~ "crude",
                              inc_type == "tac.enroll.num" ~ "enroll",
                              inc_type == "tac.efgh.num" ~ "efgh",
                              inc_type == "tac.wt95.num" ~ "overall",
                              inc_type == "inc.tac.crude" ~ "crude",
                              inc_type == "inc.tac.enroll" ~ "enroll",
                              inc_type == "inc.tac.efgh" ~ "efgh",
                              inc_type == "inc.tac.wt95" ~ "overall")) 
  
# save runtime ----
time.df <- data.frame(method = "Bootstrap",
                      scenario = str_extract(my.path, "(?<=/)[^/]+$"),
                      time = as.numeric(TOC - TIC, units = "secs"),
                      date = Sys.Date())

if (!file.exists(here::here("simulation","sim data","runtimes.csv"))) {
  # Write with headers for the first time
  write.table(time.df, here::here("simulation","sim data","runtimes.csv"),
              sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  # Append without headers
  write.table(time.df, here::here("simulation","sim data","runtimes.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# save data ----
obs_est_df2 <- obs_est_df %>% 
  select(-tac.hcprop.num,-tac.wt99.num,-tac.wt95.num,
         -inc.tac.hcprop,-inc.tac.wt99,-inc.tac.wt95) %>% 
  rename(tac.num = tac.wt.num,
         inc.tac = inc.tac.wt)
saveRDS(obs_est_df2,here::here(my.path,
                              paste0("obs_est_",Sys.Date(),".RDS")))
saveRDS(obs_est_df2,here::here(my.path,
                              paste0("obs_est.RDS")))

saveRDS(cis_result_hcprop,here::here(my.path,
                              paste0("sens_hc_prop_boot_ci_",Sys.Date(),".RDS")))
saveRDS(cis_result_hcprop,here::here(my.path,
                              paste0("sens_hc_prop_boot_ci.RDS")))

saveRDS(cis_result_wt,here::here(my.path,
                              paste0("boot_ci_",Sys.Date(),".RDS")))
saveRDS(cis_result_wt,here::here(my.path,
                              paste0("boot_ci.RDS")))

saveRDS(cis_result_wt99,here::here(my.path,
                              paste0("sens_hc_trim99_boot_ci_",Sys.Date(),".RDS")))
saveRDS(cis_result_wt99,here::here(my.path,
                              paste0("sens_hc_trim99_boot_ci.RDS")))

saveRDS(cis_result_wt95,here::here(my.path,
                              paste0("sens_hc_trim95_boot_ci_",Sys.Date(),".RDS")))
saveRDS(cis_result_wt95,here::here(my.path,
                              paste0("sens_hc_trim95_boot_ci.RDS")))

gc()
pacman::p_load(dplyr,
               tidyr,
               future.apply,
               progressr,
               purrr,
               furrr,
               data.table)

set.seed(2025)

# parameters
source(here::here("simulation","1-sim-param.R"))

# functions
source(here::here("simulation","2-functions.R"))

# Number of simulations
n_simulations <- 1000  

# increase available storage
options(future.globals.maxSize = 8 * 1024^3)  # 8 GiB

################################################################################
####### SELECT SCENARIO ########################################################
################################################################################
# AVERAGE scenario ----
# file path
my.path <- paste0("simulation/sim data/average")
# number of cases
my.cases <- n_cases
# level of careseeking
my.prop <- m_prop

# LOW CASES scenario ----
# file path
my.path <- paste0("simulation/sim data/low cases")
# number of cases
my.cases <- n_cases_low
# level of careseeking
my.prop <- m_prop

# HIGH CASES scenario ----
# file path
my.path <- paste0("simulation/sim data/high cases")
# number of cases
my.cases <- n_cases_high
# level of careseeking
my.prop <- m_prop

# LOW CARESEEKING scenario ----
# file path
my.path <- paste0("simulation/sim data/low careseek")
# number of cases
my.cases <- n_cases
# level of careseeking
my.prop <- m_prop_low

# HIGH CARESEEKING scenario ----
# file path
my.path <- paste0("simulation/sim data/high careseek")
# number of cases
my.cases <- n_cases
# level of careseeking
my.prop <- m_prop_high

# For testing: Run one simulation ----
one_sim_denom <- simulate_denom(n_clusters = n_clusters, 
                                p_cluster_enum = p_cluster_enum, 
                                min_hh = min_hh, 
                                max_hh = max_hh,
                                p_hh_enum = p_hh_enum, 
                                u5_p = u5_p, 
                                u5_num = u5_num,
                                diar = diar, 
                                stools_params = stools_params, 
                                fever_params = fever_params, 
                                vomit_params = vomit_params, 
                                blood_params = blood_params,
                                m_prop = my.prop, 
                                efgh_prop = efgh_prop,
                                cluster_care_sd = cluster_care_sd,
                                ind_care_sd = ind_care_sd)

one_sim_cases <- simulate_cases(n_cases = my.cases,
                                p_enroll = p_enroll,
                                stools_params = stools_params, 
                                fever_params = fever_params, 
                                vomit_params = vomit_params, 
                                blood_params = blood_params,
                                m_prop = my.prop,
                                efgh_prop = efgh_prop,
                                m_shig = m_shig,
                                n_fac = n_fac,
                                ind_care_sd = ind_care_sd)

################################################################################
####### ULTIMATE TRUTH ########################################################
################################################################################

# true % shigella among cases ----

plan(multisession)
handlers(global = TRUE)  # Enable global progress handler (e.g., for RStudio)

# Show progress bar while running
shigella_metrics <- with_progress({
  future_map_dfr(
    1:10,
    function(i) {
      true_shigella <- simulate_cases(
        n_cases = 1e7,
        p_enroll = p_enroll,
        stools_params = stools_params, 
        fever_params = fever_params, 
        vomit_params = vomit_params, 
        blood_params = blood_params,
        m_prop = my.prop,
        efgh_prop = efgh_prop,
        m_shig = m_shig,
        n_fac = n_fac,
        ind_care_sd = ind_care_sd
      )
      
      tibble(
        p_shigella = mean(true_shigella$tac_pos),
        p_mad = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad),
        p_efgh = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad * true_shigella$hus_careseek_efgh),
        p_enrolled = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad * true_shigella$hus_careseek_efgh * true_shigella$enrolled)
      )
    },
    .options = furrr_options(seed = TRUE),
    .progress = TRUE  # <-- Pass progress directly here
  )
})

# Average over simulations
avg_metrics <- shigella_metrics %>% summarise(across(everything(), mean))

plan(sequential)

# true denominator ----

# estimate 'true' mean number of kids <5y in HH with >1 kid <5y
sim_kids <- rpois(5e6, u5_num)
sim_kids[sim_kids == 0] <- 1
new_u5_num <- mean(sim_kids)

# estimate true denominator
true_denom <- n_clusters * mean(c(min_hh,max_hh)) * u5_p * new_u5_num * ((35-5)/60)

# true incidence ----
ultimate_true_df <- data.frame(
  true_denom = true_denom,
  all_num = my.cases * avg_metrics$p_shigella,
  care_num = my.cases * avg_metrics$p_mad,
  efgh_num = my.cases * avg_metrics$p_efgh,
  enroll_num = my.cases * avg_metrics$p_enrolled
) %>% 
  mutate(enroll_inc = 100*enroll_num/(true_denom * 2),
         efgh_inc = 100*efgh_num/(true_denom * 2),
         care_inc = 100*care_num/(true_denom * 2),
         all_inc = 100*all_num/(true_denom * 2))

ultimate_true_df2 <- data.frame(
  true_denom = true_denom,
  all_num = my.cases * shigella_metrics$p_shigella,
  care_num = my.cases * shigella_metrics$p_mad,
  efgh_num = my.cases * shigella_metrics$p_efgh,
  enroll_num = my.cases * shigella_metrics$p_enrolled
) %>% 
  mutate(enroll_inc = 100*enroll_num/(true_denom * 2),
         efgh_inc = 100*efgh_num/(true_denom * 2),
         care_inc = 100*care_num/(true_denom * 2),
         all_inc = 100*all_num/(true_denom * 2))

# save true data ----
saveRDS(ultimate_true_df,here::here(my.path,"ultimate_true_inc.RDS"))

################################################################################
####### RUN SIMULATIONS ########################################################
################################################################################

# Set up parallel plan ----
plan(multisession, workers = parallel::detectCores() - 3)

# Simulate denominators with progress bar ----
with_progress({
  p <- progressor(along = 1:n_simulations)
  denom_sims <- future_lapply(1:n_simulations, future.seed = TRUE, function(x) {
    p()  # Update progress
    simulate_denom(
      n_clusters = n_clusters, 
      p_cluster_enum = p_cluster_enum, 
      min_hh = min_hh, 
      max_hh = max_hh,
      p_hh_enum = p_hh_enum, 
      u5_p = u5_p, 
      u5_num = u5_num,
      diar = diar, 
      stools_params = stools_params, 
      fever_params = fever_params, 
      vomit_params = vomit_params, 
      blood_params = blood_params,
      m_prop = my.prop, 
      efgh_prop = efgh_prop,
      cluster_care_sd = cluster_care_sd,
      ind_care_sd = ind_care_sd
    )
  })
})

plan(sequential)
gc()

# clean up denominator data ----

denom_list <- map(1:3, ~ {
  map_dfr(seq_along(denom_sims), function(sim_index) {
    df <- denom_sims[[sim_index]][[.x]]
    df$sim <- sim_index  # Add the "sim" column
    df  # Return the data frame
  })
})
rm(denom_sims)
gc()

# Assign the resulting data frames
cluster_df <- as.data.table(denom_list[[1]])  # First objects combined
hh_df <- as.data.table(denom_list[[2]])  # Second objects combined
denom_df <- as.data.table(denom_list[[3]]) # Third objects combined

rm(denom_list)

# Shut down parallel backend
plan(sequential)
gc()

# Simulate cases with progress bar ----
plan(multisession, workers = parallel::detectCores() - 3)

with_progress({
  p <- progressor(along = 1:n_simulations)
  cases_sims <- rbindlist(future_lapply(1:n_simulations, future.seed = TRUE, function(x) {
    p()  # progressor call
    simulate_cases(
      n_cases = my.cases,
      p_enroll = p_enroll,
      stools_params = stools_params, 
      fever_params = fever_params, 
      vomit_params = vomit_params, 
      blood_params = blood_params,
      m_prop = my.prop,
      efgh_prop = efgh_prop,
      m_shig = m_shig,
      n_fac = n_fac,
      ind_care_sd = ind_care_sd
    )
  }), idcol = "sim")  # 'sim' column auto-added
  
})

plan(sequential)

# clean up case data ----
case_df <- cases_sims
rm(cases_sims)
gc()


################################################################################
####### CLEAN & SAVE SIMULATIONS ###############################################
################################################################################

# clean and save data ----
source(here::here("simulation","3a-clean-sims.R"))

# clean environment ----
rm(list = ls())
gc()

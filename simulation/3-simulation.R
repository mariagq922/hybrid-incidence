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
source(here::here("simulation","2-functions-diff-truth.R"))

# Calibrate other-site intercept range for the high-interaction scenario ----
# The same intercept range implies different marginal care-seeking under
# m_prop_hi_int (tripled stools x wealth interactions), so find the
# m_prop_hi_int intercepts giving the same marginal care-seeking that the
# default range endpoints give under m_prop2. Own seed so the RNG stream for
# the scenarios below is unaffected.
other_site_intercept_range_hi_int <- withr::with_seed(8317, {
  calib_covars <- make_calib_covariates(2e5, stools_params, fever_params,
                                        vomit_params, blood_params)
  calib_noise <- rnorm(nrow(calib_covars), mean = 0, sd = case_care_sd)

  target_p <- sapply(other_site_intercept_range, function(b0)
    marginal_careseek(m_prop2, b0, calib_covars, calib_noise))

  hi_int_range <- sapply(target_p, function(p)
    calibrate_intercept(m_prop_hi_int, p, calib_covars, calib_noise))

  message("Target marginal care-seeking (m_prop2 at default range): ",
          paste(round(target_p, 3), collapse = " - "))
  message("m_prop_hi_int other-site intercept range: ",
          paste(round(hi_int_range, 3), collapse = " to "),
          " (default: ", paste(round(other_site_intercept_range, 3), collapse = " to "), ")")
  hi_int_range
})

# Default number of simulations (can be overridden per-scenario)
n_simulations <- 1000

# increase available storage
options(future.globals.maxSize = 8 * 1024^3)  # 8 GiB

################################################################################
####### WORKER FUNCTIONS FOR PARALLEL SIMULATIONS #############################
################################################################################
# These are defined at the top level (not inside run_scenario) and take every
# needed value as an explicit argument. This matters for `future`: when a
# closure passed to future_map_dfr()/future_lapply() is defined *inside*
# another function, future has to serialize that entire enclosing function
# frame to ship to each worker (workers can't see a local frame the way they
# can see the shared global environment). That can silently balloon the
# exported globals to several GiB. Defining these workers at top level and
# passing values in via `...` avoids that entirely.

.sim_one_shigella_truth <- function(i, p_enroll, stools_params, fever_params,
                                     vomit_params, blood_params, m_prop,
                                     efgh_prop, m_shig, m_msd, n_fac, ind_care_sd) {
  true_shigella <- simulate_cases(
    n_cases = 1e7,
    p_enroll = p_enroll,
    stools_params = stools_params,
    fever_params = fever_params,
    vomit_params = vomit_params,
    blood_params = blood_params,
    m_prop = m_prop,
    efgh_prop = efgh_prop,
    m_shig = m_shig,
    m_msd = m_msd,
    n_fac = n_fac,
    ind_care_sd = ind_care_sd
  )

  tibble(
    p_shigella = mean(true_shigella$tac_pos),
    p_mad = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad),
    p_efgh = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad * true_shigella$hus_careseek_efgh),
    p_enrolled = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad * true_shigella$hus_careseek_efgh * true_shigella$enrolled),
    p_shigella_msd = mean(true_shigella$tac_pos * true_shigella$gems_msd),
    p_mad_msd = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad * true_shigella$gems_msd),
    p_efgh_msd = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad * true_shigella$hus_careseek_efgh * true_shigella$gems_msd),
    p_enrolled_msd = mean(true_shigella$tac_pos * true_shigella$hus_careseek_mad * true_shigella$hus_careseek_efgh * true_shigella$enrolled * true_shigella$gems_msd)
  )
}

.sim_one_denom <- function(x, p, n_clusters, p_cluster_enum, min_hh, max_hh,
                           p_hh_enum, u5_p, u5_num, diar, stools_params,
                           fever_params, vomit_params, blood_params, m_prop,
                           efgh_prop, cluster_care_sd, ind_care_sd,
                           m_prop_base, n_other_sites, other_intercept_range) {
  p()  # Update progress
  simulate_denom_summary(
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
    m_prop = m_prop,
    efgh_prop = efgh_prop,
    cluster_care_sd = cluster_care_sd,
    ind_care_sd = ind_care_sd,
    m_prop_base = m_prop_base,
    n_other_sites = n_other_sites,
    other_intercept_range = other_intercept_range
  )
}

.sim_one_case_batch <- function(x, p, n_cases, p_enroll, stools_params,
                                fever_params, vomit_params, blood_params,
                                m_prop, efgh_prop, m_shig, m_msd, n_fac,
                                ind_care_sd) {
  p()  # progressor call
  simulate_cases(
    n_cases = n_cases,
    p_enroll = p_enroll,
    stools_params = stools_params,
    fever_params = fever_params,
    vomit_params = vomit_params,
    blood_params = blood_params,
    m_prop = m_prop,
    efgh_prop = efgh_prop,
    m_shig = m_shig,
    m_msd = m_msd,
    n_fac = n_fac,
    ind_care_sd = ind_care_sd
  )
}

################################################################################
####### FUNCTION: RUN ONE SCENARIO ############################################
################################################################################

run_scenario <- function(my.path,
                          my.cases,
                          my.prop,
                          n_clusters_scenario = n_clusters,
                          n_simulations_scenario = n_simulations,
                          run_test_sim = FALSE,
                          m_prop_base_scenario = m_prop2,
                          n_other_sites_scenario = n_other_sites,
                          other_intercept_range_scenario = other_site_intercept_range) {

  message("=== Running scenario: ", my.path, " ===")

  # For testing: Run one simulation ----
  if (run_test_sim) {
    one_sim_denom <- simulate_denom(n_clusters = n_clusters_scenario,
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
                                     ind_care_sd = ind_care_sd,
                                     m_prop_base = m_prop_base_scenario,
                                     n_other_sites = n_other_sites_scenario,
                                     other_intercept_range = other_intercept_range_scenario)
    # careseeking among country == 1 (matches cases), as before
    print(mean(one_sim_denom[[3]]$hus_careseek_mad[one_sim_denom[[3]]$country == 1 &
                                                     one_sim_denom[[3]]$diarrhea == 1 &
                                                     one_sim_denom[[3]]$age >= 6 &
                                                     one_sim_denom[[3]]$age < 36]))
    # careseeking by site, for a quick sanity check on the other 6 sites
    print(one_sim_denom[[3]] %>%
            filter(diarrhea == 1, age >= 6, age < 36) %>%
            group_by(country) %>%
            summarise(mean_careseek = mean(hus_careseek_mad), n = n()))

    one_sim_cases <- simulate_cases(n_cases = my.cases,
                                     p_enroll = p_enroll,
                                     stools_params = stools_params,
                                     fever_params = fever_params,
                                     vomit_params = vomit_params,
                                     blood_params = blood_params,
                                     m_prop = my.prop,
                                     efgh_prop = efgh_prop,
                                     m_shig = m_shig,
                                     m_msd = m_msd,
                                     n_fac = n_fac,
                                     ind_care_sd = case_care_sd)  # cases: combined cluster + individual SD
  }

  ##############################################################################
  ####### ULTIMATE TRUTH ######################################################
  ##############################################################################

  # true % shigella among cases ----
  plan(multisession)
  handlers(global = TRUE)  # Enable global progress handler (e.g., for RStudio)

  shigella_metrics <- with_progress({
    future_map_dfr(
      1:10,
      .sim_one_shigella_truth,
      p_enroll = p_enroll,
      stools_params = stools_params,
      fever_params = fever_params,
      vomit_params = vomit_params,
      blood_params = blood_params,
      m_prop = my.prop,
      efgh_prop = efgh_prop,
      m_shig = m_shig,
      m_msd = m_msd,
      n_fac = n_fac,
      ind_care_sd = case_care_sd,  # cases: combined cluster + individual SD
      .options = furrr_options(seed = TRUE),
      .progress = TRUE
    )
  })

  # Average over simulations
  avg_metrics <- shigella_metrics %>% summarise(across(everything(), mean))

  plan(sequential)

  # true denominator ----
  sim_kids <- rpois(5e6, u5_num)
  sim_kids[sim_kids == 0] <- 1
  new_u5_num <- mean(sim_kids)

  true_denom <- n_clusters_scenario * mean(c(min_hh, max_hh)) * u5_p * new_u5_num * ((35 - 5) / 60)

  # true incidence ----
  ultimate_true_df <- data.frame(
    true_denom = true_denom,
    all_num = my.cases * avg_metrics$p_shigella,
    care_num = my.cases * avg_metrics$p_mad,
    efgh_num = my.cases * avg_metrics$p_efgh,
    enroll_num = my.cases * avg_metrics$p_enrolled,
    msd_all_num = my.cases * avg_metrics$p_shigella_msd,
    msd_care_num = my.cases * avg_metrics$p_mad_msd,
    msd_efgh_num = my.cases * avg_metrics$p_efgh_msd,
    msd_enroll_num = my.cases * avg_metrics$p_enrolled_msd
  ) %>%
    mutate(enroll_inc = 100 * enroll_num / (true_denom * 2),
           efgh_inc = 100 * efgh_num / (true_denom * 2),
           care_inc = 100 * care_num / (true_denom * 2),
           all_inc = 100 * all_num / (true_denom * 2),
           msd_enroll_inc = 100 * msd_enroll_num / (true_denom * 2),
           msd_efgh_inc = 100 * msd_efgh_num / (true_denom * 2),
           msd_care_inc = 100 * msd_care_num / (true_denom * 2),
           msd_all_inc = 100 * msd_all_num / (true_denom * 2))

  ultimate_true_df2 <- data.frame(
    true_denom = true_denom,
    all_num = my.cases * shigella_metrics$p_shigella,
    care_num = my.cases * shigella_metrics$p_mad,
    efgh_num = my.cases * shigella_metrics$p_efgh,
    enroll_num = my.cases * shigella_metrics$p_enrolled,
    msd_all_num = my.cases * shigella_metrics$p_shigella_msd,
    msd_care_num = my.cases * shigella_metrics$p_mad_msd,
    msd_efgh_num = my.cases * shigella_metrics$p_efgh_msd,
    msd_enroll_num = my.cases * shigella_metrics$p_enrolled_msd
  ) %>%
    mutate(enroll_inc = 100 * enroll_num / (true_denom * 2),
           efgh_inc = 100 * efgh_num / (true_denom * 2),
           care_inc = 100 * care_num / (true_denom * 2),
           all_inc = 100 * all_num / (true_denom * 2),
           msd_enroll_inc = 100 * msd_enroll_num / (true_denom * 2),
           msd_efgh_inc = 100 * msd_efgh_num / (true_denom * 2),
           msd_care_inc = 100 * msd_care_num / (true_denom * 2),
           msd_all_inc = 100 * msd_all_num / (true_denom * 2))

  # save true data ----
  dir.create(here::here(my.path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(ultimate_true_df, here::here(my.path, "ultimate_true_inc.RDS"))

  ##############################################################################
  ####### RUN SIMULATIONS ######################################################
  ##############################################################################

  # Simulate denominators with progress bar ----
  plan(multisession, workers = parallel::detectCores() - 3)

  with_progress({
    p <- progressor(along = 1:n_simulations_scenario)
    denom_sims <- future_lapply(
      1:n_simulations_scenario,
      .sim_one_denom,
      p = p,
      n_clusters = n_clusters_scenario,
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
      ind_care_sd = ind_care_sd,
      m_prop_base = m_prop_base_scenario,
      n_other_sites = n_other_sites_scenario,
      other_intercept_range = other_intercept_range_scenario,
      future.seed = TRUE
    )
  })

  plan(sequential)
  gc()

  # clean up denominator data ----
  # Each replicate already returned small, per-site-summarized objects
  # (pop_summary, hus_rows, true_denom) rather than full population microdata,
  # so this combine step is cheap regardless of n_other_sites.
  pop_summary_df <- rbindlist(lapply(seq_along(denom_sims), function(i) {
    df <- denom_sims[[i]]$pop_summary
    df$sim <- i
    df
  }))

  hus_rows_df <- rbindlist(lapply(seq_along(denom_sims), function(i) {
    df <- denom_sims[[i]]$hus_rows
    df$sim <- i
    df
  }))

  true_denom_df <- data.frame(
    sim = seq_along(denom_sims),
    true_denom = sapply(denom_sims, `[[`, "true_denom")
  )

  rm(denom_sims)
  gc()

  # Shut down parallel backend
  plan(sequential)
  gc()

  # Simulate cases with progress bar ----
  plan(multisession, workers = parallel::detectCores() - 3)

  with_progress({
    p <- progressor(along = 1:n_simulations_scenario)
    cases_sims <- rbindlist(future_lapply(
      1:n_simulations_scenario,
      .sim_one_case_batch,
      p = p,
      n_cases = my.cases,
      p_enroll = p_enroll,
      stools_params = stools_params,
      fever_params = fever_params,
      vomit_params = vomit_params,
      blood_params = blood_params,
      m_prop = my.prop,
      efgh_prop = efgh_prop,
      m_shig = m_shig,
      m_msd = m_msd,
      n_fac = n_fac,
      ind_care_sd = case_care_sd,  # cases: combined cluster + individual SD
      future.seed = TRUE
    ), idcol = "sim")  # 'sim' column auto-added
  })

  plan(sequential)

  # clean up case data ----
  case_df <- cases_sims
  rm(cases_sims)
  gc()

  ##############################################################################
  ####### CLEAN & SAVE SIMULATIONS #############################################
  ##############################################################################

  # clean and save data ----
  # local = TRUE so that 3a-clean-sims.R can see this function's local
  # objects (my.path, pop_summary_df, hus_rows_df, true_denom_df, case_df,
  # ultimate_true_df, ...)
  source(here::here("simulation", "3a-clean-sims.R"), local = TRUE)

  # clean up this scenario's objects before moving to the next one ----
  rm(list = setdiff(ls(), c("my.path")))
  gc()

  message("=== Finished scenario: ", my.path, " ===\n")
  invisible(NULL)
}

################################################################################
####### RUN A SCENARIO ########################################################
################################################################################

# Run ONE scenario at a time: place your cursor on the line for the scenario
# you want and run just that line.

run_scenario(my.path = "simulation/output/simulated datasets/average", my.cases = n_cases, my.prop = m_prop, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/low cases", my.cases = n_cases_low, my.prop = m_prop, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/high cases", my.cases = n_cases_high, my.prop = m_prop, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/low careseek", my.cases = n_cases, my.prop = m_prop_low, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/high careseek", my.cases = n_cases, my.prop = m_prop_high, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/low cases low careseek", my.cases = n_cases_low, my.prop = m_prop_low, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/low cases high careseek", my.cases = n_cases_low, my.prop = m_prop_high, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/high cases low careseek", my.cases = n_cases_high, my.prop = m_prop_low, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/high cases high careseek", my.cases = n_cases_high, my.prop = m_prop_high, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)

run_scenario(my.path = "simulation/output/simulated datasets/high interaction", my.cases = n_cases, my.prop = m_prop_hi_int, m_prop_base_scenario = m_prop_hi_int, other_intercept_range_scenario = other_site_intercept_range_hi_int, n_clusters_scenario = n_clusters, n_simulations_scenario = n_simulations)


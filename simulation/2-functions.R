# Function to simulate clusters
simulate_clusters <- function(n_clusters, p_cluster_enum, min_hh, max_hh) {
  clusters <- data.frame(
    ClusterID = 1:n_clusters,
    cluster_enum = rbinom(n_clusters, 1, p_cluster_enum),  # 1 if enumerated, 0 otherwise
    cluster_ses = sample(1:3, n_clusters, replace = TRUE)  # 1 for low income, 2 for middle, 3 for high
  )
  
  clusters <- clusters %>%
    mutate(Households = sample(min_hh:max_hh, n_clusters, replace = TRUE))
  
  return(clusters)
}

# Function to simulate households
simulate_households <- function(clusters, p_hh_enum, u5_p, u5_num) {
  households <- clusters %>%
    uncount(Households, .id = "HouseholdID") %>%
    group_by(ClusterID) %>%
    mutate(HouseholdID = row_number()) %>%
    ungroup() %>%
    mutate(hh_enum = ifelse(cluster_enum == 1,
                            rbinom(sum(cluster_enum == 1), 1, p_hh_enum), 0),  # 1 if enumerated, 0 otherwise
           # wealth quintile distribution based on cluster SES status
           wealth_quintile = case_when(
             cluster_ses == 1 ~ sample(1:3, size = n(), replace = TRUE),
             cluster_ses == 2 ~ sample(2:4, size = n(), replace = TRUE),
             cluster_ses == 3 ~ sample(3:5, size = n(), replace = TRUE)
           ),
           wealth_quintile = factor(wealth_quintile, levels = seq(1, 5))) %>%
    # Determine if each household has kids < 5 years
    mutate(HasU5 = rbinom(n(), 1, u5_p)) %>%
    group_by(HouseholdID) %>%
    mutate(U5Num = ifelse(HasU5 == 1, pmax(rpois(1, u5_num), 1), 0)) %>%
    ungroup()
  
  return(households)
}

# Function to simulate symptoms among children
simulate_symptoms <- function(children, stools_params, fever_params, vomit_params, blood_params) {
  children <- children %>%
    mutate(
      stools = case_when(
        diarrhea == 1 & age >= 6 & age < 12 ~ pmax(rpois(n(), stools_params[1]), 1),
        diarrhea == 1 & age >= 12 & age < 18 ~ pmax(rpois(n(), stools_params[2]), 1),
        diarrhea == 1 & age >= 18 & age < 24 ~ pmax(rpois(n(), stools_params[3]), 1),
        diarrhea == 1 & age >= 24 & age < 30 ~ pmax(rpois(n(), stools_params[4]), 1),
        diarrhea == 1 & age >= 30 & age < 36 ~ pmax(rpois(n(), stools_params[5]), 1),
        TRUE ~ 0
      ),
      fever_days = case_when(
        diarrhea == 1 & age >= 6 & age < 12 ~ rpois(n(), fever_params[1]),
        diarrhea == 1 & age >= 12 & age < 18 ~ rpois(n(), fever_params[2]),
        diarrhea == 1 & age >= 18 & age < 24 ~ rpois(n(), fever_params[3]),
        diarrhea == 1 & age >= 24 & age < 30 ~ rpois(n(), fever_params[4]),
        diarrhea == 1 & age >= 30 & age < 36 ~ rpois(n(), fever_params[5]),
        TRUE ~ 0
      ),
      vomit_days = case_when(
        diarrhea == 1 & age >= 6 & age < 12 ~ rpois(n(), vomit_params[1]),
        diarrhea == 1 & age >= 12 & age < 18 ~ rpois(n(), vomit_params[2]),
        diarrhea == 1 & age >= 18 & age < 24 ~ rpois(n(), vomit_params[3]),
        diarrhea == 1 & age >= 24 & age < 30 ~ rpois(n(), vomit_params[4]),
        diarrhea == 1 & age >= 30 & age < 36 ~ rpois(n(), vomit_params[5]),
        TRUE ~ 0
      ),
      blood = case_when(
        diarrhea == 1 & age >= 6 & age < 12 ~ rbinom(n(), 1, blood_params[1]),
        diarrhea == 1 & age >= 12 & age < 18 ~ rbinom(n(), 1, blood_params[2]),
        diarrhea == 1 & age >= 18 & age < 24 ~ rbinom(n(), 1, blood_params[3]),
        diarrhea == 1 & age >= 24 & age < 30 ~ rbinom(n(), 1, blood_params[4]),
        diarrhea == 1 & age >= 30 & age < 36 ~ rbinom(n(), 1, blood_params[5]),
        TRUE ~ 0
      )
    )
  
  return(children)
}

# Function to simulate children in catchment area
simulate_children <- function(households, diar, stools_params, fever_params, vomit_params, blood_params) {
  children <- households %>%
    filter(U5Num > 0) %>%
    uncount(U5Num, .id = "ChildID") %>%
    group_by(HouseholdID) %>%
    mutate(
      age = sample(0:59, n(), replace = TRUE),  # Assign age in months to children < 5 years
      diarrhea = rbinom(n(), 1, diar)  # 1 if reports diarrhea, 0 otherwise
    ) %>%
    ungroup()
  
  children <- simulate_symptoms(children, stools_params, fever_params, 
                                vomit_params, blood_params)
  
  return(children)
}

# Function to simulate healthcare seeking among cases
#
# Noise is added on the LOGIT scale (not the probability scale), so no
# clipping to [0, 1] is needed and care-seeking stays (very nearly) logistic
# in the m_prop terms after averaging over the noise.
#
# Cases aren't assigned to a simulated cluster, so `ind_care_sd` here should
# be the TOTAL logit-scale SD a HUS child gets from cluster + individual noise,
# i.e. sqrt(cluster_care_sd^2 + ind_care_sd^2) -- `case_care_sd` in
# 1-sim-param.R. Each case then gets one draw from the same distribution as a
# HUS child's combined cluster + individual effect, so cases and HUS children
# share the same marginal care-seeking curve.
simulate_careseek_ind <- function(children, m_prop, efgh_prop, ind_care_sd) {

  # Linear predictor (logit scale) from the care-seeking model
  eta <- predict(m_prop, newdata = children, type = "link")

  # Add logit-scale noise, then convert to a probability
  children$care_prob <- plogis(eta + rnorm(nrow(children), mean = 0, sd = ind_care_sd))

  # Simulate healthcare-seeking
  children$hus_careseek_mad <- 0
  children$hus_careseek_mad <- rbinom(nrow(children), 1, children$care_prob)

  # Simulate healthcare-seeking at an EFGH facility among those who seek care
  children$hus_careseek_efgh <- 0
  children$hus_careseek_efgh[children$hus_careseek_mad == 1] <- rbinom(sum(children$hus_careseek_mad == 1), 1, efgh_prop)

  return(children)
}

# Function to simulate healthcare seeking in the population
#
# Cluster (proxy for distance to facility) and individual (unmeasured
# factors) variability are both normal random effects on the LOGIT scale:
#   P(seek care) = plogis(eta + b_cluster + e_individual)
# with b_cluster ~ N(0, cluster_care_sd^2) shared by all children in a
# cluster and e_individual ~ N(0, ind_care_sd^2) per child.
simulate_careseek_cluster <- function(children, m_prop, efgh_prop,
                                      cluster_care_sd, ind_care_sd) {
  # Linear predictor (logit scale) from the care-seeking model
  eta <- predict(m_prop, newdata = children, type = "link")

  # Get unique clusters
  clusters <- unique(children$ClusterID)

  # One random effect per cluster (logit scale, mean 0), mapped to each child
  cluster_re <- rnorm(length(clusters), mean = 0, sd = cluster_care_sd)
  children$cluster_re <- cluster_re[match(children$ClusterID, clusters)]

  # Add cluster + individual logit-scale noise, then convert to a probability
  children$adjusted_care_prob <- plogis(eta + children$cluster_re +
                                          rnorm(nrow(children), mean = 0, sd = ind_care_sd))

  # Care probability is 0 for children without diarrhea
  children$adjusted_care_prob[children$diarrhea == 0] <- 0

  # Simulate care-seeking based on adjusted probabilities
  children$hus_careseek_mad <- 0
  children$hus_careseek_mad[children$diarrhea == 1] <- rbinom(sum(children$diarrhea == 1), 1, children$adjusted_care_prob[children$diarrhea == 1])

  children$hus_careseek_efgh <- 0
  children$hus_careseek_efgh[children$hus_careseek_mad == 1] <- rbinom(sum(children$hus_careseek_mad == 1), 1, efgh_prop)

  return(children)
}

# Simulate one denominator site (one country's worth of clusters/households/children)
# cluster_id_offset keeps ClusterID unique once sites are combined
simulate_one_denom_site <- function(n_clusters, p_cluster_enum, min_hh, max_hh,
                                    p_hh_enum, u5_p, u5_num,
                                    diar, stools_params, fever_params,
                                    vomit_params, blood_params,
                                    site_m_prop, efgh_prop, cluster_care_sd, ind_care_sd,
                                    country_id, cluster_id_offset) {
  clusters <- simulate_clusters(n_clusters, p_cluster_enum, min_hh, max_hh)
  clusters$ClusterID <- clusters$ClusterID + cluster_id_offset
  clusters$country <- country_id

  households <- simulate_households(clusters, p_hh_enum, u5_p, u5_num)
  children <- simulate_children(households, diar, stools_params, fever_params,
                                vomit_params, blood_params)

  children <- simulate_careseek_cluster(children, site_m_prop, efgh_prop,
                                        cluster_care_sd, ind_care_sd)

  return(list(clusters, households, children))
}

# Simulate complete denominator across all sites:
# - country == 1 uses `m_prop` as passed in (m_prop / m_prop_low / m_prop_high,
#   depending on scenario) -- unchanged from the original single-site behavior.
# - countries 2:(1 + n_other_sites) are additional denominator-only sites whose
#   healthcare-seeking model is identical to `m_prop_base` except the intercept,
#   which is redrawn from Uniform(other_intercept_range) independently for each
#   site on every call (i.e. every simulation replicate).
simulate_denom <- function(n_clusters, p_cluster_enum, min_hh, max_hh,
                           p_hh_enum, u5_p, u5_num,
                           diar, stools_params, fever_params, 
                           vomit_params, blood_params,
                           m_prop, efgh_prop, cluster_care_sd, ind_care_sd,
                           m_prop_base = NULL,
                           n_other_sites = 6,
                           other_intercept_range = c(log(0.025), log(0.25))) {

  # country == 1: matches cases, uses the scenario-specific m_prop
  site_results <- list(
    simulate_one_denom_site(n_clusters, p_cluster_enum, min_hh, max_hh,
                            p_hh_enum, u5_p, u5_num,
                            diar, stools_params, fever_params,
                            vomit_params, blood_params,
                            site_m_prop = m_prop, efgh_prop = efgh_prop,
                            cluster_care_sd = cluster_care_sd, ind_care_sd = ind_care_sd,
                            country_id = 1, cluster_id_offset = 0)
  )

  # countries 2:(1 + n_other_sites): denominator-only sites with a random intercept
  if (n_other_sites > 0) {
    if (is.null(m_prop_base)) {
      stop("m_prop_base must be supplied to simulate additional (country 2+) sites.")
    }
    for (k in seq_len(n_other_sites)) {
      country_id <- 1 + k
      site_m_prop <- m_prop_base
      site_m_prop$coefficients[1] <- runif(1,
                                           min = other_intercept_range[1],
                                           max = other_intercept_range[2])
      site_results[[country_id]] <- simulate_one_denom_site(
        n_clusters, p_cluster_enum, min_hh, max_hh,
        p_hh_enum, u5_p, u5_num,
        diar, stools_params, fever_params,
        vomit_params, blood_params,
        site_m_prop = site_m_prop, efgh_prop = efgh_prop,
        cluster_care_sd = cluster_care_sd, ind_care_sd = ind_care_sd,
        country_id = country_id, cluster_id_offset = k * n_clusters
      )
    }
  }

  clusters_all   <- bind_rows(lapply(site_results, `[[`, 1))
  households_all <- bind_rows(lapply(site_results, `[[`, 2))
  children_all   <- bind_rows(lapply(site_results, `[[`, 3))

  return(list(clusters_all, households_all, children_all))

}

# Reduce one site's raw clusters/households/children down to just what the
# downstream obs_df/true_df pipeline needs:
#  - pop_summary: one row per cluster (hh_total, hh_enum, raw_denom)
#  - hus_rows: one row per child who is in an enumerated household, in the
#    target age range, and reporting diarrhea (this is the subset actually
#    used to model/estimate careseeking -- typically a small fraction of
#    the full simulated population)
#  - true_denom_n: count of all children age 6-35 (unfiltered by enumeration),
#    used for the true-incidence denominator
# Doing this inside the worker (per site, per replicate) means the full
# population microdata for a site is discarded as soon as it's summarized,
# instead of being carried across all 1000 simulation replicates.
summarize_denom_site <- function(clusters, households, children, country_id) {

  kids_by_hh <- children %>%
    filter(age >= 6 & age <= 35) %>%
    count(ClusterID, HouseholdID, name = "kids")

  pop_summary <- households %>%
    select(ClusterID, cluster_enum, HouseholdID, hh_enum) %>%
    left_join(kids_by_hh, by = c("ClusterID", "HouseholdID")) %>%
    mutate(kids = ifelse(is.na(kids) | hh_enum == 0, 0, kids)) %>%
    group_by(ClusterID, cluster_enum) %>%
    summarise(hh_total = n(),
              hh_enum = sum(hh_enum),
              raw_denom = sum(kids),
              .groups = "drop") %>%
    rename(cluster_complete = cluster_enum, id = ClusterID) %>%
    mutate(raw_denom = ifelse(cluster_complete == 0, 0, raw_denom),
           hh_enum = ifelse(cluster_complete == 0, 999, hh_enum),
           hh_total = ifelse(cluster_complete == 0, 999, hh_total),
           enum_weight = ifelse(cluster_complete == 0, 1, 1 / (hh_enum / hh_total)),
           country = country_id)

  hus_rows <- children %>%
    filter(hh_enum == 1, age >= 6, age <= 35, diarrhea == 1) %>%
    select(ClusterID, wealth_quintile, age, stools, fever_days, vomit_days,
           blood, hus_careseek_mad, hus_careseek_efgh) %>%
    rename(id = ClusterID) %>%
    mutate(country = country_id)

  true_denom_n <- sum(children$age >= 6 & children$age <= 35)

  list(pop_summary = pop_summary, hus_rows = hus_rows, true_denom_n = true_denom_n)
}

# Memory-lean version of simulate_denom(): same generative process (country 1
# via `m_prop`, countries 2:(1+n_other_sites) via `m_prop_base` with a fresh
# random intercept), but each site's raw clusters/households/children are
# summarized and discarded immediately rather than being combined across
# sites and returned in full. Use this in place of simulate_denom() whenever
# running many replicates (e.g. inside the parallel simulation loop).
simulate_denom_summary <- function(n_clusters, p_cluster_enum, min_hh, max_hh,
                                   p_hh_enum, u5_p, u5_num,
                                   diar, stools_params, fever_params,
                                   vomit_params, blood_params,
                                   m_prop, efgh_prop, cluster_care_sd, ind_care_sd,
                                   m_prop_base = NULL,
                                   n_other_sites = 6,
                                   other_intercept_range = c(log(0.025), log(0.25))) {

  simulate_and_summarize <- function(site_m_prop, country_id, cluster_id_offset) {
    site <- simulate_one_denom_site(n_clusters, p_cluster_enum, min_hh, max_hh,
                                    p_hh_enum, u5_p, u5_num,
                                    diar, stools_params, fever_params,
                                    vomit_params, blood_params,
                                    site_m_prop = site_m_prop, efgh_prop = efgh_prop,
                                    cluster_care_sd = cluster_care_sd, ind_care_sd = ind_care_sd,
                                    country_id = country_id, cluster_id_offset = cluster_id_offset)
    summarize_denom_site(site[[1]], site[[2]], site[[3]], country_id)
    # `site` (the full clusters/households/children for this one site) goes
    # out of scope here and is eligible for garbage collection immediately,
    # rather than being held until all 7 sites have been generated.
  }

  site_summaries <- list(
    simulate_and_summarize(m_prop, country_id = 1, cluster_id_offset = 0)
  )

  if (n_other_sites > 0) {
    if (is.null(m_prop_base)) {
      stop("m_prop_base must be supplied to simulate additional (country 2+) sites.")
    }
    for (k in seq_len(n_other_sites)) {
      country_id <- 1 + k
      site_m_prop <- m_prop_base
      site_m_prop$coefficients[1] <- runif(1,
                                           min = other_intercept_range[1],
                                           max = other_intercept_range[2])
      site_summaries[[country_id]] <- simulate_and_summarize(
        site_m_prop, country_id = country_id, cluster_id_offset = k * n_clusters
      )
    }
  }

  pop_summary_all <- bind_rows(lapply(site_summaries, `[[`, "pop_summary"))
  hus_rows_all    <- bind_rows(lapply(site_summaries, `[[`, "hus_rows"))
  true_denom      <- site_summaries[[1]]$true_denom_n  # country == 1 only

  return(list(pop_summary = pop_summary_all, hus_rows = hus_rows_all, true_denom = true_denom))

}

# INTERCEPT CALIBRATION 

# HUS-like covariate sample (age 6-35, diarrhea == 1) for calibrating
# care-seeking intercepts. Wealth quintile follows the cluster-SES mixture in
# simulate_households(): P(q1..q5) = 1/9, 2/9, 3/9, 2/9, 1/9.
make_calib_covariates <- function(n, stools_params, fever_params,
                                  vomit_params, blood_params) {
  covars <- data.frame(
    diarrhea = 1,
    age = sample(6:35, n, replace = TRUE),
    wealth_quintile = factor(sample(1:5, n, replace = TRUE,
                                    prob = c(1, 2, 3, 2, 1) / 9),
                             levels = seq(1, 5))
  )
  simulate_symptoms(covars, stools_params, fever_params,
                    vomit_params, blood_params)
}

# Marginal care-seeking (averaged over covariates and logit-scale noise) for
# `model` with its intercept replaced by `intercept`
marginal_careseek <- function(model, intercept, covars, noise) {
  eta0 <- predict(model, newdata = covars, type = "link") - coef(model)[1]
  mean(plogis(eta0 + intercept + noise))
}

# Intercept for `model` that yields marginal care-seeking `target_p`.
# `noise` should be a fixed vector of N(0, total_sd^2) draws (common random
# numbers), the same length as nrow(covars).
calibrate_intercept <- function(model, target_p, covars, noise,
                                interval = c(-15, 10)) {
  eta0 <- predict(model, newdata = covars, type = "link") - coef(model)[1]
  uniroot(function(b0) mean(plogis(eta0 + b0 + noise)) - target_p,
          interval = interval, tol = 1e-8)$root
}

# Function to simulate Shigella probability
simulate_shigella <- function(children, m_shig) {
  children$shig_prob <- predict(m_shig, newdata = children, type = "response")
  children$tac_pos <- rbinom(nrow(children), 1, children$shig_prob)
  
  return(children)
}

# Function to simulate MSD
simulate_msd <- function(children, m_msd) {
  children$msd_prob <- ifelse(children$blood == 1, 1, 
                              predict(m_msd, newdata = children, type = "response"))
  children$gems_msd <- ifelse(children$blood == 1, 1, 
                              rbinom(nrow(children), 1, children$msd_prob))
  
  return(children)
}

# Simulate cases
simulate_cases <- function(n_cases,p_enroll,
                           stools_params, fever_params, 
                           vomit_params, blood_params,
                           m_prop, efgh_prop, m_shig, m_msd, 
                           n_fac, ind_care_sd) {
  cases <- data.frame(
    caseID = 1:n_cases,
    diarrhea = 1,
    age = sample(6:35, n_cases, replace = TRUE),
    country = 1
  )
  
  cases <- cases |>
    mutate(wealth_quintile = sample(1:5, n_cases, replace = TRUE),
           wealth_quintile = factor(wealth_quintile, levels = seq(1, 5)))
  
  cases <- simulate_symptoms(cases, stools_params, fever_params, 
                             vomit_params, blood_params)
  
  cases <- simulate_careseek_ind(cases, m_prop, efgh_prop, ind_care_sd)
  cases <- simulate_shigella(cases, m_shig)
  cases <- simulate_msd(cases, m_msd)
  
  cases <- cases %>% 
    # randomly assign facility ID
    mutate(facID = ifelse(hus_careseek_efgh == 1,
                          sample(1:n_fac, n(), replace = TRUE),
                          0)) %>% 
    # 1 if enrolled, 0 otherwise
    mutate(enrolled = ifelse(hus_careseek_efgh == 1,
                             rbinom(sum(hus_careseek_efgh == 1), 1, p_enroll),
                             0))  
  
  return(cases)
}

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
simulate_careseek_ind <- function(children, m_prop, efgh_prop, ind_care_sd) {
  
  # Predict the baseline probability of care-seeking
  children$care_prob <- predict(m_prop, newdata = children, type = "response")
  
  # Apply individual-level variability by adding random noise
  # Ensure probabilities remain between 0 and 1
  children$care_prob <- pmin(pmax(children$care_prob + rnorm(nrow(children), mean = 0, sd = ind_care_sd), 0), 1)
  
  # Simulate healthcare-seeking 
  children$hus_careseek_mad <- 0
  children$hus_careseek_mad <- rbinom(nrow(children), 1, children$care_prob)
  
  # Simulate healthcare-seeking at an EFGH facility among those who seek care
  children$hus_careseek_efgh <- 0
  children$hus_careseek_efgh[children$hus_careseek_mad == 1] <- rbinom(sum(children$hus_careseek_mad == 1), 1, efgh_prop)
  
  return(children)
}

# Function to simulate healthcare seeking in the population
simulate_careseek_cluster <- function(children, m_prop, efgh_prop, 
                                      cluster_care_sd, ind_care_sd) {
  # Predict care-seeking probability based on the model
  children$care_prob <- predict(m_prop, newdata = children, type = "response")
  
  # Set care probability to 0 for children without diarrhea
  children$care_prob[children$diarrhea == 0] <- 0
  
  # Get unique clusters
  clusters <- unique(children$ClusterID)
  
  # Generate random factors for each cluster (centered around 1)
  cluster_factors <- rnorm(length(clusters), mean = 1, sd = cluster_care_sd) # Adjust `sd` as needed for variability
  cluster_factors <- cluster_factors / mean(cluster_factors)    # Normalize to ensure the mean is 1
  
  # Map the cluster factors to each child
  children$cluster_factor <- cluster_factors[match(children$ClusterID, clusters)]
  
  # Adjust care probabilities by the cluster factor
  children$adjusted_care_prob <- children$care_prob * children$cluster_factor
  
  # Apply individual-level variability by adding random noise
  # Ensure probabilities remain between 0 and 1
  children$adjusted_care_prob <- pmin(pmax(children$adjusted_care_prob + rnorm(nrow(children), mean = 0, sd = ind_care_sd), 0), 1)
  
  # Simulate care-seeking based on adjusted probabilities
  children$hus_careseek_mad <- 0
  children$hus_careseek_mad[children$diarrhea == 1] <- rbinom(sum(children$diarrhea == 1), 1, children$adjusted_care_prob[children$diarrhea == 1])
  
  children$hus_careseek_efgh <- 0
  children$hus_careseek_efgh[children$hus_careseek_mad == 1] <- rbinom(sum(children$hus_careseek_mad == 1), 1, efgh_prop)
  
  return(children)
}

# Simulate complete denominator
simulate_denom <- function(n_clusters, p_cluster_enum, min_hh, max_hh,
                           p_hh_enum, u5_p, u5_num,
                           diar, stools_params, fever_params, 
                           vomit_params, blood_params,
                           m_prop, efgh_prop, cluster_care_sd,ind_care_sd) {
  clusters <- simulate_clusters(n_clusters, p_cluster_enum, min_hh, max_hh)
  households <- simulate_households(clusters, p_hh_enum, u5_p, u5_num)
  children <- simulate_children(households, diar, stools_params, fever_params, 
                                vomit_params, blood_params)
  
  children <- simulate_careseek_cluster(children, m_prop, efgh_prop, 
                                        cluster_care_sd,ind_care_sd)
  
  return(list(clusters, households, children))
  
}

# Function to simulate Shigella probability
simulate_shigella <- function(children, m_shig) {
  children$shig_prob <- predict(m_shig, newdata = children, type = "response")
  children$tac_pos <- rbinom(nrow(children), 1, children$shig_prob)
  
  return(children)
}

# Simulate cases
simulate_cases <- function(n_cases,p_enroll,
                           stools_params, fever_params, 
                           vomit_params, blood_params,
                           m_prop, efgh_prop, m_shig, n_fac,
                           ind_care_sd) {
  cases <- data.frame(
    caseID = 1:n_cases,
    diarrhea = 1,
    age = sample(6:35, n_cases, replace = TRUE)
  )
  
  cases <- cases |>
    mutate(wealth_quintile = sample(1:5, n_cases, replace = TRUE),
           wealth_quintile = factor(wealth_quintile, levels = seq(1, 5)))
  
  cases <- simulate_symptoms(cases, stools_params, fever_params, 
                             vomit_params, blood_params)
  
  cases <- simulate_careseek_ind(cases, m_prop, efgh_prop, ind_care_sd)
  cases <- simulate_shigella(cases, m_shig)
  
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

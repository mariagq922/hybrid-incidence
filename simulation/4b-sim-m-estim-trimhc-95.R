
# This script is meant to be called from 4-conf-ints

################################################################################
####### FORMAT DATA ############################################################
################################################################################

# format data ----
df.m <- obs_df %>% 
  mutate(id2 = ifelse(case == 1,
                      id+10000,
                      id+20000))
df.tac <- df.m %>% 
  filter(pop == 1 |
           hus == 1 |
           (case == 1 & tac_pos == 1)) 

################################################################################
############# M-ESTIMATION FUNCTIONS ###########################################
################################################################################
# Define all regression models  ----
# use separate dataset for this
df.inc <- df.m %>% 
  filter(sim == 1)

# propensity for healthcare seeking
mestim_reg <- hus_careseek_mad ~ age +
  fever_days +
  vomit_days +
  stools +
  blood +
  wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5

# pull names for coefficients
terms_obj <- terms(mestim_reg)
term_labels <- attr(terms_obj, "term.labels")
coef_names <- c("(Intercept)", term_labels)

# healthcare seeking at EFGH (numerator and denominator)
efgh_denom_reg <- hus_careseek_mad ~ 1
efgh_num_reg <- hus_careseek_efgh ~ 1

# proportion area enumerated
area_reg <- cluster_complete ~ 1

# Function for estimating individual parameters ----

f.param <- function(data,
                    mestim_reg,
                    efgh_denom_reg,
                    efgh_num_reg,
                    area_reg) {
  # Propensity for healthcare seeking weight 
  m.ps <- glm(mestim_reg, data = data |> filter(hus == 1), family = binomial)
  
  # mean propensity scores among HUS and cases
  data$ps <- predict(m.ps, newdata = data, type = "response")
  data$wt <- 1 / data$ps
  trim_cutoff <- quantile(data$wt[data$case == 1], 0.95, na.rm = TRUE)  
  data <- data %>% 
    group_by(case) %>% 
    mutate(trim_wt = if_else(wt > trim_cutoff,
                             trim_cutoff, wt))  %>% 
    ungroup()
  
  mean.ps.hus <-summary(subset(data,data$hus == 1)$ps)[4]
  mean.ps.case <-summary(subset(data,data$case == 1)$ps)[4]
  
  # Weights for seeking care at EFGH among all those seeking care 
  m.efgh2 <- glm(efgh_denom_reg, data = data |> filter(hus == 1), family = binomial)
  m.efgh1 <- glm(efgh_num_reg, data = data |> filter(hus == 1), family = binomial)
  
  data$w.efgh2 <- predict(m.efgh2, newdata = data, type = "response")
  data$w.efgh1 <- predict(m.efgh1, newdata = data, type = "response")
  
  data$w.efgh.model <- 1/(data$w.efgh1/data$w.efgh2)
  
  # Weights for proportion area enumerated 
  m.area <- glm(area_reg, 
                data = data %>% 
                  filter(pop == 1))
  
  data$p.area <- predict(m.area, newdata = data, type = "response")
  data$w.area.model <- 1/(data$p.area)
  
  area.vec <- data %>% 
    filter(pop == 1) %>% 
    select(w.area.model) %>% 
    distinct() %>% 
    as.vector()
  
  # multiply weights 
  data <- data |> 
    mutate(w.n.tac = w_enroll * w.efgh.model * trim_wt * tac_pos,
           w.n.tac.time = w_enroll * w.efgh.model * trim_wt * (1/years) * tac_pos,
           w.d = raw_denom * enum_weight * w.area.model * pop) |>
    mutate(w.d = ifelse(is.na(w.d),0,w.d))
  
  # sum weights and estimate TAC incidence 
  tac.inc <- data |> 
    summarise(
      denom = sum(w.d),
      tac.crude.num = sum(tac_pos),
      tac.enroll.num = sum(w_enroll * tac_pos),
      tac.efgh.num = sum(w_enroll * w.efgh.model * tac_pos),
      tac.num = sum(w.n.tac),
      tac.crude.num.time = sum((1/years) * tac_pos),
      tac.enroll.num.time = sum(w_enroll * (1/years) * tac_pos),
      tac.efgh.num.time = sum(w_enroll * w.efgh.model * (1/years) * tac_pos),
      tac.num.time = sum(w.n.tac.time)
    ) |> 
    mutate(
      inc.tac.crude = log(tac.crude.num.time / denom),
      inc.tac.enroll = log(tac.enroll.num.time / denom),
      inc.tac.efgh = log(tac.efgh.num.time / denom),
      inc.tac = log(tac.num.time / denom)
    )
  
  # Assemble TAC root vector 
  tac.root.vec <- c(
    coef(m.efgh2),
    coef(m.efgh1),
    coef(m.ps),
    as.vector(tac.inc$tac.crude.num.time),
    as.vector(tac.inc$tac.enroll.num.time),
    as.vector(tac.inc$tac.efgh.num.time),
    as.vector(tac.inc$tac.num.time),
    coef(m.area),
    as.vector(tac.inc$denom),
    as.vector(tac.inc$inc.tac.crude),
    as.vector(tac.inc$inc.tac.enroll),
    as.vector(tac.inc$inc.tac.efgh),
    as.vector(tac.inc$inc.tac),
    as.vector(tac.inc$tac.crude.num),
    as.vector(tac.inc$tac.enroll.num),
    as.vector(tac.inc$tac.efgh.num),
    as.vector(tac.inc$tac.num)
  )
  
  return(list(tac.root.vec,trim_cutoff))
}

# M-estimation function with clustering & my_grab_psiFUN ----
my_grab_psiFUN <- function (object, data, ...) 
{
  X <- stats::model.matrix(object$formula, data = data, ...)
  Y <- as.numeric(stats::model.frame(grab_response_formula(object), 
                                     data = data)[[1]])
  hus <- data$hus
  n <- length(Y)
  p <- length(stats::coef(object))
  phi <- as.numeric(summary(object)$dispersion[1])
  family <- object$family$family
  link <- object$family$link
  invlnk <- object$family$linkinv
  varfun <- object$family$variance
  function(theta) {
    lp <- drop(X %*% theta)
    f <- invlnk(lp)
    r <- Y - f
    V <- phi * diag(varfun(f), nrow = n, ncol = n)
    if (link == "identity") {
      D <- X
    }
    else if (link == "logit") {
      xlp <- stats::dlogis(lp)
      D <- apply(X, 2, function(x) x * xlp)
      if (!is.matrix(D)) {
        D <- matrix(D, nrow = 1)
      }
    }
    else {
      stop("grab_psiFUN.glm not yet implemented for this link")
    }
    t(D) %*% diag(hus, nrow = length(hus)) %*% solve(V) %*% (r)
  }
}

inc_tac_ef <- function(data,ps_formula,efgh_denom_formula,efgh_num_formula,
                       area_formula,
                       total_row, trim.cutoff){    
  
  # for propensity score model
  Y_mad <- data$hus_careseek_mad
  X_ps <- grab_design_matrix(data, rhs_formula = grab_fixed_formula(ps_formula))
  ps_scores <- my_grab_psiFUN(ps_formula, data)
  
  # for EFGH careseeking weight
  Y_efgh <- data$hus_careseek_efgh
  X_efgh_denom <- model.matrix(efgh_denom_formula,
                               data = data, drop = FALSE)
  nrow_X_efgh_denom <- nrow(X_efgh_denom)
  X_efgh_num <- model.matrix(efgh_num_formula,
                             data = data, drop = FALSE)
  nrow_X_efgh_num <- nrow(X_efgh_num)
  
  # numerator screening + enrollment weight
  w_enroll <- data$w_enroll 
  
  # for HH enumeration weight
  enum_weight <- data$enum_weight
  
  # for area enumeration weight
  Y_cluster <- data$cluster_complete
  X_area <- model.matrix(area_formula,
                         data = data, drop = FALSE)
  nrow_X_area <- nrow(X_area)
  
  # raw population denominator
  raw_denom <- data$raw_denom
  
  # facility surveillance time
  years <- data$years
  
  # indicators for each dataset
  case <- data$case
  hus <- data$hus
  pop <- data$pop
  
  total_n <- total_row 
  
  trim <- trim.cutoff
  
  family <- binomial()
  function(theta){
    # parameters to be estimated
    beta <- theta[3:12]
    
    # healthcare seeking at EFGH facility denominator weight
    lp_efgh_denom <- drop(X_efgh_denom %*% theta[1])
    mu_efgh_denom <- family$linkinv(lp_efgh_denom)
    Dt_efgh_denom <- crossprod(X_efgh_denom, diag(mu_efgh_denom, nrow = nrow_X_efgh_denom))
    W_efgh_denom <- diag(family$variance(mu_efgh_denom), nrow = nrow_X_efgh_denom)
    V_efgh_denom <- W_efgh_denom  # No correlation structure, assume independence
    ef_efgh_denom <- Dt_efgh_denom %*% diag(hus, nrow = length(hus)) %*% solve(V_efgh_denom, (Y_mad - mu_efgh_denom))
    
    # healthcare seeking at EFGH facility EFGH numerator weight
    lp_efgh_num <- drop(X_efgh_num %*% theta[2])
    mu_efgh_num <- family$linkinv(lp_efgh_num)
    Dt_efgh_num <- crossprod(X_efgh_num, diag(mu_efgh_num, nrow = nrow_X_efgh_num))
    W_efgh_num <- diag(family$variance(mu_efgh_num), nrow = nrow_X_efgh_num)
    V_efgh_num <- W_efgh_num  # No correlation structure, assume independence
    ef_efgh_num <- Dt_efgh_num %*% diag(hus, nrow = length(hus)) %*% solve(V_efgh_num, (Y_efgh - mu_efgh_num))
    
    # Propensity scores for healthcare seeking
    ps <- plogis(drop(X_ps %*% beta))
    
    # Trim weights 1/ps at the 95th percentile, considering only rows where case == 1
    wt <- 1 / ps
    # Apply trimming only for case == 1, keeping other weights unchanged
    trim_wt <- ifelse(case == 1, pmin(wt, trim), wt)
    
    # Numerator equations
    ef_num_crude <- sum((1 / years) * total_n*case - theta[13])
    ef_num_enr <- sum(w_enroll * (1 / years) * total_n*case - theta[14])
    ef_num_efgh <- sum(w_enroll * (1 / (mu_efgh_num / mu_efgh_denom)) * (1 / years) * total_n*case - theta[15])
    ef_num <- sum(w_enroll * (1 / (mu_efgh_num / mu_efgh_denom)) * trim_wt * (1 / years) * total_n*case - theta[16])
    
    # Proportion of area enumerated
    mu_area <- drop(X_area %*% theta[17])
    ef_area <- crossprod(X_area, (Y_cluster - mu_area) * pop)
    
    # Denominator equation
    ef_denom <- sum(raw_denom * enum_weight * (1 / mu_area) * total_n * pop - theta[18])
    
    # Incidence equations
    ef_inc_crude <- log(theta[13] / theta[18]) - theta[19]
    ef_inc_enr <- log(theta[14] / theta[18]) - theta[20]
    ef_inc_efgh <- log(theta[15] / theta[18]) - theta[21]
    ef_inc <- log(theta[16] / theta[18]) - theta[22]
    
    # Case count equations
    ef_num_crude_noyr <- sum(total_n*case - theta[23])
    ef_num_enr_noyr <- sum(w_enroll * total_n*case - theta[24])
    ef_num_efgh_noyr <- sum(w_enroll * (1 / (mu_efgh_num / mu_efgh_denom)) * total_n*case - theta[25])
    ef_num_noyr <- sum(w_enroll * (1 / (mu_efgh_num / mu_efgh_denom)) * trim_wt * total_n*case - theta[26])
    
    
    return(c(ef_efgh_denom, ef_efgh_num, ps_scores(beta),
             ef_num_crude, ef_num_enr, ef_num_efgh, ef_num,
             ef_area, ef_denom,
             ef_inc_crude, ef_inc_enr, ef_inc_efgh, ef_inc,
             ef_num_crude_noyr, ef_num_enr_noyr, ef_num_efgh_noyr, ef_num_noyr))
    
  }
}

################################################################################
############# ALL SIMS: M-ESTIMATION LOOP ######################################
################################################################################

# Run M-estmation ----

# number of simulations
max.sim <- max(df.tac$sim)

# Set up the plan for parallelization
plan(multisession)  # Use multiple R sessions for parallelization

# Enable progress bar
handlers(global = TRUE)  # Set up global handlers for progress bars
handlers("progress")  # Use a text-based progress bar

# Function for each simulation
run_sim_geex <- function(i, df.tac) {
  df.sim <- df.tac |> filter(sim == i)
  
  param.results <- f.param(data = df.sim,
                           mestim_reg,
                           efgh_denom_reg,
                           efgh_num_reg,
                           area_reg)
  
  sim.root.vec <- param.results[[1]]
  
  trim.cutoff <- param.results[[2]]
  
  m.ps <- glm(mestim_reg, data = df.sim %>% filter(hus == 1), family = binomial)
  
  total_row <- nrow(df.sim)
  
  tic <- Sys.time()
  mestr_tac <- geex::m_estimate(estFUN = inc_tac_ef,       # Function of estimating functions
                                data = df.sim %>% 
                                  select(id2,case,pop,hus,
                                         hus_careseek_mad,hus_careseek_efgh,
                                         age,fever_days,vomit_days,
                                         stools,blood,
                                         starts_with("wealth_"),
                                         cluster_complete,
                                         w_enroll,years,
                                         raw_denom,enum_weight) %>% 
                                  ungroup(), 
                                outer_args = list(m.ps,efgh_denom_reg,efgh_num_reg,
                                                  area_reg,
                                                  total_row,
                                                  trim.cutoff),
                                units = "id2",
                                root_control = setup_root_control(start = sim.root.vec))   # Set starting values
  toc <- Sys.time()
  runtime <- toc - tic  # Calculate runtime
  
  beta_geex <- roots(mestr_tac)             # Extract roots
  se_geex <- sqrt(diag(vcov(mestr_tac)))    # Extract finite sample variance and take sqrt to get se
  
  ests_geex <- as.data.frame(cbind("beta" = beta_geex,
                                   "se" = se_geex)) %>%
    mutate(lcl = beta - 1.96 * se,
           ucl = beta + 1.96 * se)
  
  row.names(ests_geex) <- c("W denom",
                            "W num",
                            coef_names,
                            "NumCrude",
                            "NumEnr",
                            "NumEFGH",
                            "Num",
                            "Area beta",
                            "Denom",
                            "IncCrude",
                            "IncEnr",
                            "IncEFGH",
                            "Inc",
                            "CaseCrude",
                            "CaseEnr",
                            "CaseEFGH",
                            "Case"
                            )
  
  # Return results and runtime as a list
  list(results = ests_geex, runtime = runtime)
}

# Run simulations in parallel with `future_lapply` and progress bar
TIC <- Sys.time()
with_progress({
  progressr::progressor(steps = max.sim) -> p  # Set up progressor
  
  results <- future_lapply(seq(1, max.sim), function(i) {
    p()  # Update progress bar
    run_sim_geex(i, df.tac)
  })
})
TOC <- Sys.time()
TOC-TIC

# Extract results and runtimes into separate lists
m_results <- lapply(results, `[[`, "results")
m_times <- lapply(results, `[[`, "runtime")

# bind results into data frame ----

# Convert m_results list into a single data frame
df_results <- bind_rows(lapply(seq_along(m_results), function(sim) {
  # Extract the results for the current simulation
  sim_results <- m_results[[sim]]
  
  # Filter for the required incidence types
  sim_results_filtered <- sim_results %>%
    rownames_to_column(var = "inc_type") %>%  # Convert row names to a column
    filter(inc_type %in% c("Denom",
                           "CaseCrude","CaseEnr","CaseEFGH","Case",
                           "IncCrude", "IncEnr", "IncEFGH", "Inc")) %>%  # Keep relevant rows
    mutate(
      sim = sim,  # Add simulation number
      result_type = case_when(grepl("Inc",inc_type) ~ "incidence",
                              grepl("Case",inc_type) ~ "numerator",
                              inc_type == "Denom" ~ "denominator"),
      inc_type = case_when(
        inc_type == "Denom" ~ "denominator",
        inc_type == "CaseCrude" ~ "crude",
        inc_type == "CaseEnr" ~ "enroll",
        inc_type == "CaseEFGH" ~ "efgh",
        inc_type == "Case" ~ "overall",
        inc_type == "IncCrude" ~ "crude",
        inc_type == "IncEnr" ~ "enroll",
        inc_type == "IncEFGH" ~ "efgh",
        inc_type == "Inc" ~ "overall"
      ),
      est = ifelse(result_type == "incidence",exp(beta) * 100,beta),          # Rename beta to est
      ci_lower = ifelse(result_type == "incidence",exp(lcl) * 100,lcl),      # Rename lcl to ci_lower
      ci_upper = ifelse(result_type == "incidence",exp(ucl) * 100,ucl)       # Rename ucl to ci_upper
    ) %>%
    select(sim, result_type, inc_type, est, ci_lower, ci_upper)  # Keep relevant columns
  
  return(sim_results_filtered)
}))

# bind times into data frame ----
df_times <- data.frame(
  sim = seq_along(m_times),  # Simulation number
  runtime = unlist(m_times)  # Extract runtimes from the list
)

# save runtime ----
time.df <- data.frame(method = "M-estimation",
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

# Save M-estmation results ----
saveRDS(df_results,here::here(my.path,
                             paste0("geex_ci_",Sys.Date(),".RDS")))

saveRDS(df_times, here::here(my.path,
                             paste0("geex_times_",Sys.Date(),".RDS")))

saveRDS(df_results,here::here(my.path,
                              paste0("geex_ci.RDS")))

saveRDS(df_times, here::here(my.path,
                             paste0("geex_times.RDS")))

gc()

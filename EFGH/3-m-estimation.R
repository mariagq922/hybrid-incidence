# load data and packages -----
pacman::p_load(dplyr,
               ggplot2,
               geex,
               tibble,
               stringr,
               geepack)
df.m <- readRDS(here::here("data","m-estim-data.Rds"))
set.seed(2938475)
################################################################################
############# SUBSETTING THE DATA ##############################################
################################################################################

# STEP 1: subset denominator ----
## Choose between all ages (6-35 months) or a finer age group
## If using finer age group, also subset cases
## Options include: 6-8 months, 9-11 months, 12-17 months, 18-23 months, 24-35 months

select.age <- "6-35 months" ## EDIT THIS ONLY
min.age <- as.numeric(sub("-.*", "", select.age))
max.age <- as.numeric(sub(".*-(\\d+).*", "\\1", select.age))

df.m <- df.m %>% 
  filter(hus == 1 |
           (case == 1 & (age >= min.age & age < max.age+1)) |
           (pop == 1 & agegroup == select.age)) %>% 
  select(-agegroup) #m-estimation doesn't like character-type variables


# STEP 2: Make dataset for TAC positives & add clustering ID ----
df.tac <- df.m %>% 
  filter(pop == 1 |
           hus == 1 |
           (case == 1 & tac_pos == 1)) %>% 
  mutate(country.num = as.numeric(country),
         id2 = ifelse(case == 1,
                      id+90000,
                      id+(country.num * 10000))) %>% 
  select(-country,-country.num,-wealth_quintile)

################################################################################
############# ESTIMATING INDIVIDUAL PARAMETERS #################################
################################################################################

# Define all regression models (also used in geex) ----
# use separate dataset for this
df.inc <- df.m

# propensity for healthcare seeking
mestim_reg <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia +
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
  stools*(wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5)

# pull names for coefficients
terms_obj <- terms(mestim_reg)
term_labels <- attr(terms_obj, "term.labels")
coef_names <- c("(Intercept)", term_labels)

# healthcare seeking at EFGH (numerator and denominator)
efgh_denom_reg <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru  + countryTheGambia
efgh_num_reg <- hus_careseek_efgh ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru  + countryTheGambia

# proportion area enumerated
area_reg <- cluster_complete ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru  + countryTheGambia

# Propensity for healthcare seeking weight -----

m.ps <- glm(mestim_reg, data = df.inc %>% filter(hus == 1), family = binomial)

# mean propensity scores among HUS and cases
df.inc$ps <- predict(m.ps, newdata = df.inc, type = "response")
df.inc$wt <- 1 / df.inc$ps
cutoffs <- df.inc %>% 
  filter(case == 1) %>% 
  group_by(country) %>% 
  summarise(cut = quantile(wt, .95))
cut.vec <- cutoffs$cut
df.inc <- df.inc %>% 
  group_by(case,country) %>% 
  mutate(trim_wt = if_else(wt > quantile(wt, .95),
                           quantile(wt, .95), wt))  %>% 
  ungroup()

mean.ps.hus <-summary(subset(df.inc,df.inc$hus == 1)$ps)[4]
mean.ps.case <-summary(subset(df.inc,df.inc$case == 1)$ps)[4]

# Weights for seeking care at EFGH among all those seeking care ----
m.efgh2 <- glm(efgh_denom_reg, data = df.inc %>% filter(hus == 1), family = binomial)
m.efgh1 <- glm(efgh_num_reg, data = df.inc %>% filter(hus == 1), family = binomial)

df.inc$w.efgh2 <- predict(m.efgh2, newdata = df.inc, type = "response")
df.inc$w.efgh1 <- predict(m.efgh1, newdata = df.inc, type = "response")

df.inc$w.efgh.model <- 1/(df.inc$w.efgh1/df.inc$w.efgh2)

# Weights for proportion area enumerated ----
m.area <- glm(area_reg, 
              data = df.inc %>% 
                filter(pop == 1), 
              weights = area)

df.inc$p.area <- predict(m.area, newdata = df.inc, type = "response")
df.inc$w.area.model <- 1/(df.inc$p.area)

area.vec <- df.inc %>% 
  filter(pop == 1) %>% 
  select(w.area.model) %>% 
  distinct() %>% 
  as.vector()

# multiply weights -----

df.inc <- df.inc |> 
  mutate(w.n.tac = w_enroll * w.efgh.model * trim_wt * (1/p.tac) * tac_pos,
         w.n.cul = w_enroll * w.efgh.model * trim_wt * culture_pos,
         w.n.tac.time = w_enroll * w.efgh.model * trim_wt * (1/p.tac) * (1/years) * tac_pos,
         w.n.cul.time = w_enroll * w.efgh.model * trim_wt * (1/years) * culture_pos,
         w.d = raw_denom * enum_weight * w.area.model * pop) |>
  mutate(w.d = ifelse(is.na(w.d),0,w.d))

# sum weights and estimate TAC incidence ----
tac.inc <- df.inc |> 
  group_by(country) |> 
  summarise(
    denom = sum(w.d),
    tac.crude.num = sum((1/p.tac) * tac_pos),
    tac.enroll.num = sum((1/p.tac) * w_enroll * tac_pos),
    tac.efgh.num = sum((1/p.tac) * w_enroll * w.efgh.model * tac_pos),
    tac.num = sum(w.n.tac),
    tac.crude.num.time = sum((1/p.tac) * (1/years) * tac_pos),
    tac.enroll.num.time = sum((1/p.tac) * w_enroll * (1/years) * tac_pos),
    tac.efgh.num.time = sum((1/p.tac) * w_enroll * w.efgh.model * (1/years) * tac_pos),
    tac.num.time = sum(w.n.tac.time)
  ) |> 
  mutate(
    inc.tac.crude = log(tac.crude.num.time / denom),
    inc.tac.enroll = log(tac.enroll.num.time / denom),
    inc.tac.efgh = log(tac.efgh.num.time / denom),
    inc.tac = log(tac.num.time / denom)
  )

# Assemble TAC root vector ----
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
  as.vector(tac.inc$inc.tac)
)


################################################################################
############# M-ESTIMATION FOR TAC #############################################
################################################################################
# Define M-estimation function for TAC ----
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
                       total_row,cutoffs){    
  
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
  
  # TAC info
  p.tac <- data$p.tac # % with valid TAC result
  
  # for HH enumeration weight
  enum_weight <- data$enum_weight
  
  # for area enumeration weight
  area <- data$area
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
  
  # country indicators
  bang <- data$countryBangladesh
  kenya <- data$countryKenya
  malawi <- data$countryMalawi
  mali <- data$countryMali
  pak <- data$countryPakistan
  peru <- data$countryPeru
  gambia <- data$countryTheGambia
  
  total_n <- total_row 
  cut.bang <- cutoffs[1]
  cut.kenya <- cutoffs[2]
  cut.malawi <- cutoffs[3]
  cut.mali <- cutoffs[4]
  cut.pak <- cutoffs[5]
  cut.peru <- cutoffs[6]
  cut.gambia <- cutoffs[7]
  
  family <- binomial()
  
  function(theta){
    
    # parameters to be estimated
    beta_efgh_denom <- theta[1:7]
    beta_efgh_num <- theta[8:14]
    beta <- theta[15:86]
    num_crude <- theta[87:93]
    num_enr <- theta[94:100]
    num_efgh <- theta[101:107]
    num <- theta[108:114]
    beta_area <- theta[115:121]
    denom <- theta[122:128]
    inc_crude <- theta[129:135]
    inc_enr <- theta[136:142]
    inc_efgh <- theta[143:149]
    inc <- theta[150:156]
    
    # weight for careseeking at efgh computed within m-estimator for variance
    ## estimating function for number who sought care anywhere (HUS)
    lp_efgh_denom <- drop(X_efgh_denom %*% beta_efgh_denom)
    mu_efgh_denom <- family$linkinv(lp_efgh_denom)
    Dt_efgh_denom <- crossprod(X_efgh_denom, diag(mu_efgh_denom, nrow = nrow_X_efgh_denom))
    W_efgh_denom <- diag(family$variance(mu_efgh_denom), nrow = nrow_X_efgh_denom)
    V_efgh_denom <- W_efgh_denom  # No correlation structure, assume independence
    ef_efgh_denom <- Dt_efgh_denom %*% diag(hus, nrow = length(hus)) %*% solve(V_efgh_denom, (Y_mad - mu_efgh_denom))
    ## estimating function for number who sought care at EFGH (HUS)
    lp_efgh_num <- drop(X_efgh_num %*% beta_efgh_num)
    mu_efgh_num <- family$linkinv(lp_efgh_num)
    Dt_efgh_num <- crossprod(X_efgh_num, diag(mu_efgh_num, nrow = nrow_X_efgh_num))
    W_efgh_num <- diag(family$variance(mu_efgh_num), nrow = nrow_X_efgh_num)
    V_efgh_num <- W_efgh_num  # No correlation structure, assume independence
    ef_efgh_num <- Dt_efgh_num %*% diag(hus, nrow = length(hus)) %*% solve(V_efgh_num, (Y_efgh - mu_efgh_num))
    
    # logistic regression model for propensity scores
    ps <- plogis(drop(X_ps %*% beta))
    
    # Trim weights 1/ps at the 95th percentile, considering only rows where case == 1
    wt <- 1 / ps
    # Apply trimming only for case == 1, keeping other weights unchanged
    wt_bang <- ifelse(bang == 1, pmin(wt, cut.bang), wt)
    wt_kenya <- ifelse(kenya == 1, pmin(wt, cut.kenya), wt)
    wt_malawi <- ifelse(malawi == 1, pmin(wt, cut.malawi), wt)
    wt_mali <- ifelse(mali == 1, pmin(wt, cut.mali), wt)
    wt_pak <- ifelse(pak == 1, pmin(wt, cut.pak), wt)
    wt_peru <- ifelse(peru == 1, pmin(wt, cut.peru), wt)
    wt_gambia <- ifelse(gambia == 1, pmin(wt, cut.gambia), wt)
    
    # TAC numerator equations: Crude
    ef_num_crude_bang   <- sum(bang * (1/p.tac) * (1/years) * case *total_n - num_crude[1])
    ef_num_crude_kenya  <- sum(kenya * (1/p.tac) * (1/years) * case *total_n - num_crude[2])
    ef_num_crude_malawi <- sum(malawi * (1/p.tac) * (1/years) * case *total_n - num_crude[3])
    ef_num_crude_mali   <- sum(mali * (1/p.tac) * (1/years) * case *total_n - num_crude[4])
    ef_num_crude_pak    <- sum(pak * (1/p.tac) * (1/years) * case *total_n - num_crude[5])
    ef_num_crude_peru   <- sum(peru * (1/p.tac) * (1/years) * case *total_n - num_crude[6])
    ef_num_crude_gambia <- sum(gambia * (1/p.tac) * (1/years) * case *total_n - num_crude[7])
    
    # TAC numerator equations: Enrollment adjusted
    ef_num_enr_bang   <- sum(bang*w_enroll * (1/p.tac) * (1/years) * case *total_n - num_enr[1])
    ef_num_enr_kenya  <- sum(kenya*w_enroll * (1/p.tac) * (1/years) * case *total_n - num_enr[2])
    ef_num_enr_malawi <- sum(malawi*w_enroll * (1/p.tac) * (1/years) * case *total_n - num_enr[3])
    ef_num_enr_mali   <- sum(mali*w_enroll * (1/p.tac) * (1/years) * case *total_n - num_enr[4])
    ef_num_enr_pak    <- sum(pak*w_enroll * (1/p.tac) * (1/years) * case *total_n - num_enr[5])
    ef_num_enr_peru   <- sum(peru*w_enroll * (1/p.tac) * (1/years) * case *total_n - num_enr[6])
    ef_num_enr_gambia <- sum(gambia*w_enroll * (1/p.tac) * (1/years) * case *total_n - num_enr[7])
    
    # TAC numerator equations: Adjusted for care seeking at EFGH
    ef_num_efgh_bang   <- sum(bang*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * (1/p.tac) * (1/years) * case *total_n - num_efgh[1])
    ef_num_efgh_kenya  <- sum(kenya*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * (1/p.tac) * (1/years) * case *total_n - num_efgh[2])
    ef_num_efgh_malawi <- sum(malawi*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * (1/p.tac) * (1/years) * case *total_n - num_efgh[3])
    ef_num_efgh_mali   <- sum(mali*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * (1/p.tac) * (1/years) * case *total_n - num_efgh[4])
    ef_num_efgh_pak    <- sum(pak*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * (1/p.tac) * (1/years) * case *total_n - num_efgh[5])
    ef_num_efgh_peru   <- sum(peru*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * (1/p.tac) * (1/years) * case *total_n - num_efgh[6])
    ef_num_efgh_gambia <- sum(gambia*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * (1/p.tac) * (1/years) * case *total_n - num_efgh[7])
    
    # TAC numerator equations: Fully Adjusted
    ef_num_bang   <- sum(bang*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * wt_bang * (1/p.tac) * (1/years) * case *total_n - num[1])
    ef_num_kenya  <- sum(kenya*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * wt_kenya * (1/p.tac) * (1/years) * case *total_n - num[2])
    ef_num_malawi <- sum(malawi*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * wt_malawi * (1/p.tac) * (1/years) * case *total_n - num[3])
    ef_num_mali   <- sum(mali*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * wt_mali * (1/p.tac) * (1/years) * case *total_n - num[4])
    ef_num_pak    <- sum(pak*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * wt_pak * (1/p.tac) * (1/years) * case *total_n - num[5])
    ef_num_peru   <- sum(peru*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * wt_peru * (1/p.tac) * (1/years) * case *total_n - num[6])
    ef_num_gambia <- sum(gambia*w_enroll * (1/(mu_efgh_num/mu_efgh_denom)) * wt_gambia * (1/p.tac) * (1/years) * case *total_n - num[7])
    
    # weight for proportion area enumerated
    mu_area <- drop(X_area %*% beta_area)
    ef_area <- crossprod(X_area,(area * (Y_cluster - mu_area)) * pop)
    
    # denominator equations
    ef_denom_bang   <- sum(bang*raw_denom * enum_weight * (1/mu_area) * total_n * pop - denom[1])
    ef_denom_kenya  <- sum(kenya*raw_denom * enum_weight * (1/mu_area) * total_n * pop - denom[2])
    ef_denom_malawi <- sum(malawi*raw_denom * enum_weight * (1/mu_area) * total_n * pop - denom[3])
    ef_denom_mali   <- sum(mali*raw_denom * enum_weight * (1/mu_area) * total_n * pop - denom[4])
    ef_denom_pak    <- sum(pak*raw_denom * enum_weight * (1/mu_area) * total_n * pop - denom[5])
    ef_denom_peru   <- sum(peru*raw_denom * enum_weight * (1/mu_area) * total_n * pop - denom[6])
    ef_denom_gambia <- sum(gambia*raw_denom * enum_weight * (1/mu_area) * total_n * pop - denom[7])
    
    # incidence equations: Crude
    ef_inc_crude_bang <- log(num_crude[1]/denom[1]) - inc_crude[1]
    ef_inc_crude_kenya <- log(num_crude[2]/denom[2]) - inc_crude[2]
    ef_inc_crude_malawi <- log(num_crude[3]/denom[3]) - inc_crude[3]
    ef_inc_crude_mali <- log(num_crude[4]/denom[4]) - inc_crude[4]
    ef_inc_crude_pak <- log(num_crude[5]/denom[5]) - inc_crude[5]
    ef_inc_crude_peru <- log(num_crude[6]/denom[6]) - inc_crude[6]
    ef_inc_crude_gambia <- log(num_crude[7]/denom[7]) - inc_crude[7]
    
    # incidence equations: Enrollment adjusted
    ef_inc_enr_bang <- log(num_enr[1]/denom[1]) - inc_enr[1]
    ef_inc_enr_kenya <- log(num_enr[2]/denom[2]) - inc_enr[2]
    ef_inc_enr_malawi <- log(num_enr[3]/denom[3]) - inc_enr[3]
    ef_inc_enr_mali <- log(num_enr[4]/denom[4]) - inc_enr[4]
    ef_inc_enr_pak <- log(num_enr[5]/denom[5]) - inc_enr[5]
    ef_inc_enr_peru <- log(num_enr[6]/denom[6]) - inc_enr[6]
    ef_inc_enr_gambia <- log(num_enr[7]/denom[7]) - inc_enr[7]
    
    # incidence equations: Adjusted for careseeking at EFGH
    ef_inc_efgh_bang <- log(num_efgh[1]/denom[1]) - inc_efgh[1]
    ef_inc_efgh_kenya <- log(num_efgh[2]/denom[2]) - inc_efgh[2]
    ef_inc_efgh_malawi <- log(num_efgh[3]/denom[3]) - inc_efgh[3]
    ef_inc_efgh_mali <- log(num_efgh[4]/denom[4]) - inc_efgh[4]
    ef_inc_efgh_pak <- log(num_efgh[5]/denom[5]) - inc_efgh[5]
    ef_inc_efgh_peru <- log(num_efgh[6]/denom[6]) - inc_efgh[6]
    ef_inc_efgh_gambia <- log(num_efgh[7]/denom[7]) - inc_efgh[7]
    
    # incidence equations: Fully adjusted
    ef_inc_bang <- log(num[1]/denom[1]) - inc[1]
    ef_inc_kenya <- log(num[2]/denom[2]) - inc[2]
    ef_inc_malawi <- log(num[3]/denom[3]) - inc[3]
    ef_inc_mali <- log(num[4]/denom[4]) - inc[4]
    ef_inc_pak <- log(num[5]/denom[5]) - inc[5]
    ef_inc_peru <- log(num[6]/denom[6]) - inc[6]
    ef_inc_gambia <- log(num[7]/denom[7]) - inc[7]
    
    return(c(ef_efgh_denom,ef_efgh_num,
             ps_scores(beta),
             ef_num_crude_bang,ef_num_crude_kenya,
             ef_num_crude_malawi,ef_num_crude_mali,
             ef_num_crude_pak,ef_num_crude_peru,
             ef_num_crude_gambia,
             ef_num_enr_bang,ef_num_enr_kenya,
             ef_num_enr_malawi,ef_num_enr_mali,
             ef_num_enr_pak,ef_num_enr_peru,
             ef_num_enr_gambia,
             ef_num_efgh_bang,ef_num_efgh_kenya,
             ef_num_efgh_malawi,ef_num_efgh_mali,
             ef_num_efgh_pak,ef_num_efgh_peru,
             ef_num_efgh_gambia,
             ef_num_bang,ef_num_kenya,
             ef_num_malawi,ef_num_mali,
             ef_num_pak,ef_num_peru,
             ef_num_gambia,
             ef_area,
             ef_denom_bang,ef_denom_kenya,
             ef_denom_malawi,ef_denom_mali,
             ef_denom_pak,ef_denom_peru,
             ef_denom_gambia,
             ef_inc_crude_bang,ef_inc_crude_kenya,
             ef_inc_crude_malawi,ef_inc_crude_mali,
             ef_inc_crude_pak,ef_inc_crude_peru,
             ef_inc_crude_gambia,
             ef_inc_enr_bang,ef_inc_enr_kenya,
             ef_inc_enr_malawi,ef_inc_enr_mali,
             ef_inc_enr_pak,ef_inc_enr_peru,
             ef_inc_enr_gambia,
             ef_inc_efgh_bang,ef_inc_efgh_kenya,
             ef_inc_efgh_malawi,ef_inc_efgh_mali,
             ef_inc_efgh_pak,ef_inc_efgh_peru,
             ef_inc_efgh_gambia,
             ef_inc_bang,ef_inc_kenya,
             ef_inc_malawi,ef_inc_mali,
             ef_inc_pak,ef_inc_peru,
             ef_inc_gambia
    ))
    
  }
}

# OPTION 1: Run M-estimation (roots & variance) ----
total_row <- nrow(df.tac)

tic <- Sys.time()
mestr_tac <- geex::m_estimate(estFUN = inc_tac_ef,       # Function of estimating functions
                          data = df.tac %>% 
                            select(case,pop,hus,id2,
                                   hus_careseek_mad,hus_careseek_efgh,
                                   starts_with("country"),
                                   age,sex,fever_days,vomit_days,
                                   vomit_times,stools,blood,
                                   starts_with("wealth_"),
                                   cluster_complete,area,
                                   w_enroll,p.tac,years,
                                   raw_denom,enum_weight) %>% 
                            ungroup(), 
                          outer_args = list(m.ps,efgh_denom_reg,efgh_num_reg,
                                            area_reg,
                                            total_row,cut.vec),
                          units = "id2",
                          root_control = setup_root_control(start = tac.root.vec))   # Set starting values
toc <- Sys.time()
toc-tic

# # OPTION 2: Run M-estimation (variance only) ----
# total_row <- nrow(df.tac)
# 
# tic.var <- Sys.time()
# mestr_tac_var <- geex::m_estimate(estFUN = inc_tac_ef,       # Function of estimating functions
#                           data = df.tac %>% 
#                             select(case,pop,hus,id2,
#                                    hus_careseek_mad,hus_careseek_efgh,
#                                    starts_with("country"),
#                                    age,sex,fever_days,vomit_days,
#                                    vomit_times,stools,blood,
#                                    starts_with("wealth_"),
#                                    cluster_complete,area,
#                                    w_enroll,p.tac,years,
#                                    raw_denom,enum_weight) %>% 
#                             ungroup(), 
#                           outer_args = list(m.ps,efgh_denom_reg,efgh_num_reg,
#                                             area_reg,
#                                             total_row,cut.vec),
#                           units = "id2",
#                           compute_roots = FALSE,
#                           roots = unname(tac.root.vec))   # Pre-estimated roots
# toc.var <- Sys.time()
# toc.var-tic.var

# Output M-estimation results ----
beta_geex <- roots(mestr_tac)             # Extract roots
se_geex <- sqrt(diag(vcov(mestr_tac)))    # Extract finite sample variance and take sqrt to get se

ests_geex <-as.data.frame(cbind("beta"=beta_geex,
                                "se"=se_geex)) %>%
  mutate(lcl = beta - 1.96*se,
         ucl = beta + 1.96*se)

row.names(ests_geex) <- c("W1 denom","W2 denom","W3 denom","W4 denom","W5 denom","W6 denom","W7 denom",
                          "W1 num","W2 num","W3 num","W4 num","W5 num","W6 num","W7 num",
                          coef_names,
                          "NumCrude: Bangladesh","NumCrude: Kenya","NumCrude: Malawi",
                          "NumCrude: Mali","NumCrude: Pakistan","NumCrude: Peru","NumCrude: The Gambia",
                          "NumEnr: Bangladesh","NumEnr: Kenya","NumEnr: Malawi",
                          "NumEnr: Mali","NumEnr: Pakistan","NumEnr: Peru","NumEnr: The Gambia",
                          "NumEFGH: Bangladesh","NumEFGH: Kenya","NumEFGH: Malawi",
                          "NumEFGH: Mali","NumEFGH: Pakistan","NumEFGH: Peru","NumEFGH: The Gambia",
                          "Num: Bangladesh","Num: Kenya","Num: Malawi",
                          "Num: Mali","Num: Pakistan","Num: Peru","Num: The Gambia",
                          "Area beta1","Area beta2","Area beta3","Area beta4",
                          "Area beta5","Area beta6","Area beta7",
                          "Denom: Bangladesh","Denom: Kenya","Denom: Malawi",
                          "Denom: Mali","Denom: Pakistan","Denom: Peru","Denom: The Gambia",
                          "IncCrude: Bangladesh","IncCrude: Kenya","IncCrude: Malawi",
                          "IncCrude: Mali","IncCrude: Pakistan","IncCrude: Peru","IncCrude: The Gambia",
                          "IncEnr: Bangladesh","IncEnr: Kenya","IncEnr: Malawi",
                          "IncEnr: Mali","IncEnr: Pakistan","IncEnr: Peru","IncEnr: The Gambia",
                          "IncEFGH: Bangladesh","IncEFGH: Kenya","IncEFGH: Malawi",
                          "IncEFGH: Mali","IncEFGH: Pakistan","IncEFGH: Peru","IncEFGH: The Gambia",
                          "Inc: Bangladesh","Inc: Kenya","Inc: Malawi",
                          "Inc: Mali","Inc: Pakistan","Inc: Peru","Inc: The Gambia"
                          )

print("M-Estimation, by geex")
print(round(ests_geex,3))

### check if same as input root vector ----
round_geex <- round(ests_geex$beta,6)
round_root <- round(tac.root.vec,6)
compare <- data.frame(round_geex = (round_geex),
                      round_root = round_root) %>% 
  mutate(label = rownames(ests_geex)) %>% 
  mutate(round_geex = ifelse(grepl("Inc",label),exp(round_geex)*100,round_geex),
         round_root = ifelse(grepl("Inc",label),exp(round_root)*100,round_root)) %>% 
  mutate(diff = round_geex - round_root)


# Save M-estmation results ----
saveRDS(ests_geex,here::here("output","methods manuscript",
                             paste0("geex_results_trim.RDS")))

# Format confidence interval data ----

inc_results <- ests_geex %>%
  rownames_to_column(var = "type") %>%  # Convert row names to a column
  filter(grepl("Inc",type)) %>%  # Keep relevant rows
  mutate(
    inc_type = str_extract(type, "^[^:]+"),  
    country = str_extract(type, "(?<=: ).*$"),
    inc_type = case_when(
      inc_type == "IncCrude" ~ "Enrolled in study",
      inc_type == "IncEnr" ~ "Sought care at\nstudy facilities",
      inc_type == "IncEFGH" ~ "Sought care",
      inc_type == "Inc" ~ "Total"
    ),
    est = exp(beta) * 100,          # Rename beta to est
    ci_lower = exp(lcl) * 100,      # Rename lcl to ci_lower
    ci_upper = exp(ucl) * 100       # Rename ucl to ci_upper
  ) %>%
  select(country, inc_type, est, ci_lower, ci_upper)  # Keep relevant columns

saveRDS(inc_results,here::here("output","methods manuscript",
                             "geex_ci_results_trim.RDS"))

# save runtime ----
time.df <- data.frame(method = "M-estimation (trimmed)",
                      time = as.numeric(toc - tic, units = "secs"),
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

time.df2 <- data.frame(method = "M-estimation (variance only, trimmed)",
                      time = as.numeric(toc.var - tic.var, units = "secs"),
                      date = Sys.Date())

if (!file.exists(here::here("output","methods manuscript","runtimes.csv"))) {
  # Write with headers for the first time
  write.table(time.df2, here::here("output","methods manuscript","runtimes.csv"), 
              sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  # Append without headers
  write.table(time.df2, here::here("output","methods manuscript","runtimes.csv"), 
              sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}



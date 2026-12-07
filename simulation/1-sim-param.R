# Load required packages ----
pacman::p_load(dplyr,
               tidyr)

# Set random seed for reproducibility
set.seed(123)

## number of clusters
n_clusters <- 500
## proportion of clusters enumerated
p_cluster_enum <- 0.6
## number of households per cluster (uniform distribution)
min_hh <- 100
max_hh <- 200
## proportion of HH enumerated
p_hh_enum <- 0.97
## proportion of HH with 1+ kid <5y
u5_p <- 0.4
## average number of kids <5y in HH with 1+ kid <5y
u5_num <- 1.4
## proportion of kids 6-35m reporting diarrhea
diar <- 0.1

# symptoms by age group (6-11,12-17,18-23,24-29,30-35)
## average number of loose stools on worst day
stools_params <- c(4.8,4.6,4.5,4.4,4.5)
## probability of blood by age
blood_params <- c(0.05,0.07,0.08,0.10,0.09)
## average days with fever
fever_params <- c(1.5,1.3,1.3,1.3,1.2)
## average days with vomit
vomit_params <- c(0.8,0.7,0.5,0.5,0.5)

# ## probability of healthcareseeking among HUS
# df.m <- readRDS(here::here("data","m-estim-data.Rds"))
# model.mad <- hus_careseek_mad ~ age +
#   fever_days +
#   vomit_days +
#   stools +
#   blood +
#   wealth_quintile +
#   age * fever_days + 
#   age * vomit_days + 
#   age * stools +
#   age * wealth_quintile + 
#   fever_days * vomit_days + 
#   fever_days * stools +
#   fever_days * blood +
#   fever_days * wealth_quintile +
#   stools * blood + 
#   stools * wealth_quintile
# m_prop <- glm(model.mad,
#               data = df.m %>% filter(hus==1), 
#               family = binomial)
# # Remove only the components containing original data, keep everything else for predict()
# m_prop2 <- m_prop
# m_prop2$model <- NULL          # Remove model frame (original data)
# m_prop2$data <- NULL           # Remove data if stored
# m_prop2$residuals <- NULL      # Remove residuals
# m_prop2$fitted.values <- NULL  # Remove fitted values
# m_prop2$effects <- NULL        # Remove effects
# m_prop2$y <- NULL              # Remove response variable
# m_prop2$linear.predictors <- NULL  # Remove linear predictors
# m_prop2$weights <- NULL        # Remove weights (if present)
# m_prop2$prior.weights <- NULL  # Remove prior weights
# saveRDS(m_prop2, here::here("data","m_prop.Rds"))
m_prop <- readRDS(here::here("data","m_prop.Rds"))

# low and high careseeking by just shifting the intercept
# m_prop_low <- m_prop2
# m_prop_low$coefficients[1] <- log(0.025)
# saveRDS(m_prop_low, here::here("data","m_prop_low.Rds"))
m_prop_low <- readRDS(here::here("data","m_prop_low.Rds"))

# m_prop_high <- m_prop2
# m_prop_high$coefficients[1] <- log(0.25)
# saveRDS(m_prop_high, here::here("data","m_prop_high.Rds"))
m_prop_high <- readRDS(here::here("data","m_prop_high.Rds"))

# high interaction: multiply stools x wealth_quintile coefficients by 3
# (intercept and all other coefficients unchanged -> same average careseeking
# model, but a stronger stools-by-wealth interaction)
# m_prop_hi_int <- m_prop2
# m_prop_hi_int$coefficients[1] <- log(0.25)
# int_idx <- grepl("stools", names(m_prop_hi_int$coefficients)) &
#            grepl("wealth_quintile", names(m_prop_hi_int$coefficients))
# stopifnot(sum(int_idx) == 4)  # stools:wealth_quintile2..5
# m_prop_hi_int$coefficients[int_idx] <- 3 * m_prop_hi_int$coefficients[int_idx]
# saveRDS(m_prop_hi_int, here::here("data","m_prop_hi_int.Rds"))
m_prop_hi_int <- readRDS(here::here("data","m_prop_hi_int.Rds"))

## variability in healthcare seeking
## Both are SDs of normal random effects on the LOGIT scale of the
## care-seeking model (see simulate_careseek_cluster / simulate_careseek_ind):
##   P(seek care) = plogis(linear predictor + cluster effect + individual effect)
## by cluster: as proxy for distance to facility. SD 0.5 means ~95% of
## clusters have care-seeking odds between ~0.37x and ~2.7x the average.
cluster_care_sd <- 0.5
## by individual: as proxy for unmeasured factors
ind_care_sd <- 0.5
## total SD for cases, who aren't assigned to a simulated cluster: each case
## gets one draw with the same variance as a HUS child's cluster + individual
## effects combined, so cases and HUS share the same marginal care-seeking
## curve. Pass this (not ind_care_sd) as `ind_care_sd` when simulating cases.
case_care_sd <- sqrt(cluster_care_sd^2 + ind_care_sd^2)
## With total logit-scale variance s^2 = cluster_care_sd^2 + ind_care_sd^2,
## averaging over the noise shrinks every model coefficient by about
## 1 / sqrt(1 + 0.346 * s^2) -- ~0.92 at these values -- but leaves
## care-seeking (very nearly) logistic in the same terms.

## multi-site denominator simulation ----
## country == 1 is the currently simulated denominator (matches cases)
## countries 2:(1 + n_other_sites) are additional denominator-only sites
## number of additional denominator-only sites (total sites = 1 + n_other_sites)
n_other_sites <- 6
## range for the additional sites' healthcare-seeking model intercept,
## drawn fresh (uniform) for each site on every simulation replicate
other_site_intercept_range <- c(log(0.025), log(0.25))

## proportion who seek care at EFGH among those who seek care
efgh_prop <- 0.4

## number of EFGH facilities
n_fac <- 10

## facility cases
p_enroll <- 0.7
# calculating approximate total number of cases 
# to get at average tac incidence in EFGH (16.5 cases per 100 child-years)
n_cases <- 35000
n_cases_low <- 8000
n_cases_high <- n_cases * 3

## probability that diarrhea is due to Shigella
# propensity that pathogen is Shigella 
# model.shig <- tac_pos ~ age +
#   fever_days +
#   vomit_days +
#   stools +
#   blood +
#   wealth_quintile
# m_shig <- glm(model.shig,
#               data = df.m %>% filter(case==1), 
#               family = binomial)
# # Remove only the components containing original data, keep everything else for predict()
# m_shig2 <- m_shig
# m_shig2$model <- NULL          # Remove model frame (original data)
# m_shig2$data <- NULL           # Remove data if stored
# m_shig2$residuals <- NULL      # Remove residuals
# m_shig2$fitted.values <- NULL  # Remove fitted values
# m_shig2$effects <- NULL        # Remove effects
# m_shig2$y <- NULL              # Remove response variable
# m_shig2$linear.predictors <- NULL  # Remove linear predictors
# m_shig2$weights <- NULL        # Remove weights (if present)
# m_shig2$prior.weights <- NULL  # Remove prior weights
# saveRDS(m_shig2, here::here("data","m_shig.Rds"))
m_shig2 <- readRDS(here::here("data","m_shig.Rds"))

## probability that diarrhea is MSD
# propensity that diarrhea is MSD 
# filtered to those with no blood since all with blood are MSD
# model.msd <- gems_msd ~ age +
#                 fever_days +
#                 vomit_days +
#                 stools +
#                 wealth_quintile +
#                 tac_pos
# m_msd <- glm(model.msd,
#               data = df.m %>% filter(case==1 & blood == 0), 
#               family = binomial)
# # Remove only the components containing original data, keep everything else for predict()
# m_msd2 <- m_msd
# m_msd2$model <- NULL          # Remove model frame (original data)
# m_msd2$data <- NULL           # Remove data if stored
# m_msd2$residuals <- NULL      # Remove residuals
# m_msd2$fitted.values <- NULL  # Remove fitted values
# m_msd2$effects <- NULL        # Remove effects
# m_msd2$y <- NULL              # Remove response variable
# m_msd2$linear.predictors <- NULL  # Remove linear predictors
# m_msd2$weights <- NULL        # Remove weights (if present)
# m_msd2$prior.weights <- NULL  # Remove prior weights
# saveRDS(m_msd2, here::here("data","m_msd.Rds"))
m_msd2 <- readRDS(here::here("data","m_msd.Rds"))

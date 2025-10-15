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

## probability of healthcareseeking among HUS
# df.m <- readRDS(here::here("data","m-estim-data.Rds"))
# model.mad <- hus_careseek_mad ~ age +
#   fever_days +
#   vomit_days +
#   stools +
#   blood +
#   wealth_quintile
# m_prop <- glm(model.mad,
#               data = df.m %>% filter(hus==1), 
#               family = binomial)
# saveRDS(m_prop,here::here("data","m_prop.Rds"))
m_prop <- readRDS(here::here("data","m_prop.Rds"))

# low careseeking scenario
# m_prop_low <- glm(model.mad,
#               data = df.m %>% filter(hus==1 & country == "Mali"), 
#               family = binomial)
# saveRDS(m_prop_low,here::here("data","m_prop_low.Rds"))
m_prop_low <- readRDS(here::here("data","m_prop_low.Rds"))

# high careseeking scenario
# m_prop_high <- glm(model.mad,
#                   data = df.m %>% filter(hus==1 & country == "Pakistan"), 
#                   family = binomial)
# saveRDS(m_prop_high,here::here("data","m_prop_high.Rds"))
m_prop_high <- readRDS(here::here("data","m_prop_high.Rds"))

## variability in healthcare seeking 
## by cluster: as proxy for distance to facility
cluster_care_sd <- 0.1
## by individual: as proxy for unmeasured factors 
ind_care_sd <- 0.1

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
# saveRDS(m_shig,here::here("data","m_shig.Rds"))
m_shig <- readRDS(here::here("data","m_shig.Rds"))



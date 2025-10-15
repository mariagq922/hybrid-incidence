# load packages ----
pacman::p_load(
  dplyr,      # Data manipulation
  tidyr,      # Data reshaping
  purrr,      # Functional programming
  future.apply, # Parallelized lapply
  data.table, # Fast data manipulation
  progressr,  # Progress bar for parallel tasks 
  stringr,
  tibble,
  geex
)

set.seed(2025)

# increase available storage
options(future.globals.maxSize = 8 * 1024^3)  # 8 GiB

################################################################################
####### SELECT SCENARIO ########################################################
################################################################################
# AVERAGE scenario ----
my.path <- paste0("simulation/sim data/average")
obs_df <- readRDS(here::here(my.path,"obs_df.RDS"))
my.name <- "avg_"

# LOW CASES scenario ----
my.path <- paste0("simulation/sim data/low cases")
obs_df <- readRDS(here::here(my.path,"obs_df.RDS"))
my.name <- "lo_case_"

# HIGH CASES scenario ----
my.path <- paste0("simulation/sim data/high cases")
obs_df <- readRDS(here::here(my.path,"obs_df.RDS"))
my.name <- "hi_case_"

# LOW CARESEEKING scenario ----
my.path <- paste0("simulation/sim data/low careseek")
obs_df <- readRDS(here::here(my.path,"obs_df.RDS"))
my.name <- "lo_care_"

# HIGH CARESEEKING scenario ----
my.path <- paste0("simulation/sim data/high careseek")
obs_df <- readRDS(here::here(my.path,"obs_df.RDS"))
my.name <- "hi_care_"

################################################################################
####### GENERATE CONFIDENCE INTERVALS ##########################################
################################################################################

# bootstrap ----
source(here::here("simulation","4a-sim-boot-all.R"))
rm(list = setdiff(ls(), c("my.path", "obs_df", "my.name")))

# m-estimation ----
source(here::here("simulation","4b-sim-m-estim-trimhc-95.R"))
rm(list = setdiff(ls(), c("my.path", "obs_df", "my.name")))

# monte carlo ----
source(here::here("simulation","4c-sim-mc-trimhc-95.R"))
rm(list = setdiff(ls(), c("my.path", "obs_df", "my.name")))

# clean and join data ----
source(here::here("simulation","4d-clean-join-results.R"))

# clean environment ----
rm(list = ls())

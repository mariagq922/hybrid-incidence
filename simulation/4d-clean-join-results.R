
# This script is meant to be called from 4-conf-ints

################################################################################
####### LOAD DATA ##############################################################
################################################################################

# load data ----
ult_true_df <- readRDS(here::here(my.path,"ultimate_true_inc.RDS"))
true_df <- readRDS(here::here(my.path,"true_inc.RDS"))
obs_est_df <- readRDS(here::here(my.path,paste0("obs_est.RDS")))
boot_ci_df <- readRDS(here::here(my.path,paste0("boot_ci.RDS")))
geex_ci_df <- readRDS(here::here(my.path,paste0("geex_ci.RDS")))
mc_norm_ci_df <- readRDS(here::here(my.path,paste0("mc_norm_ci.RDS")))

# analyses of healthcare seeking weights
boot_ci_prop_df <- readRDS(here::here(my.path,paste0("sens_hc_prop_boot_ci.RDS")))
boot_ci_trim99_df <- readRDS(here::here(my.path,paste0("sens_hc_trim99_boot_ci.RDS")))
boot_ci_trim95_df <- readRDS(here::here(my.path,paste0("sens_hc_trim95_boot_ci.RDS")))

################################################################################
# observed vs true case counts and denominator ----

# clean observed data
obs_df <- obs_est_df %>% 
  select(sim,denom,starts_with("tac")) %>% 
  rename(obs_denom = denom) %>% 
  pivot_longer(cols = c(obs_denom, starts_with("tac")),
               names_to = "case_type",values_to = "obs") %>% 
  mutate(case_type = factor(case_type,
                           levels = c("tac.crude.num","tac.enroll.num",
                                      "tac.efgh.num","tac.num",
                                      "obs_denom"),
                           labels = c("Enrolled cases",
                                      "Cases at\nstudy facilities",
                                      "Cases who\nsought care",
                                      "Total cases",
                                      "Denominator")))

# clean true data (simulation-specific)
true_df2 <- true_df %>% 
  select(sim,true_denom,
         enroll_num,efgh_num,care_num,all_num) %>% 
  pivot_longer(cols = c(true_denom,ends_with("num")),
               names_to = "case_type",values_to = "true") %>% 
  mutate(case_type = factor(case_type,
                            levels = c("enroll_num","efgh_num",
                                       "care_num","all_num",
                                       "true_denom"),
                            labels = c("Enrolled cases",
                                       "Cases at\nstudy facilities",
                                       "Cases who\nsought care",
                                       "Total cases",
                                       "Denominator")))

# ultimate truth
ult_true_df2 <- ult_true_df %>% 
  select(true_denom,
         enroll_num,efgh_num,care_num,all_num) %>% 
  pivot_longer(cols = c(true_denom,ends_with("num")),
               names_to = "case_type",values_to = "true") %>% 
  mutate(case_type = factor(case_type,
                            levels = c("enroll_num","efgh_num",
                                       "care_num","all_num",
                                       "true_denom"),
                            labels = c("Enrolled cases",
                                       "Cases at\nstudy facilities",
                                       "Cases who\nsought care",
                                       "Total cases",
                                       "Denominator")))

# Merge the true data with observed data
merged_df <- merge(true_df2, obs_df, by = c("sim","case_type")) %>% 
  mutate(sim = as.numeric(sim)) 

# Calculate the relative difference 
merged_df <- merged_df %>%
  mutate(rel.diff = ((obs - true)/true) * 100) %>% 
  arrange(case_type,-rel.diff)

# save data
saveRDS(merged_df,here::here("simulation","clean data",
                             paste0(my.name,"counts.Rds")))

################################################################################
# merge incidence confidence interval data ----
boot.wald <- boot_ci_df %>% 
  select(sim, result_type, inc_type, est, wald_cis_lower, wald_cis_upper) %>% 
  rename(ci_lower = wald_cis_lower,
         ci_upper = wald_cis_upper) %>% 
  mutate(est = unlist(est),
         type = "Bootstrap Wald")

boot.perc <- boot_ci_df %>% 
  select(sim, result_type, inc_type, est, perc_cis_lower, perc_cis_upper) %>% 
  rename(ci_lower = perc_cis_lower,
         ci_upper = perc_cis_upper) %>% 
  mutate(est = unlist(est),
         type = "Bootstrap percentile")

boot.wald.prop <- boot_ci_prop_df %>% 
  select(sim, result_type, inc_type, est, wald_cis_lower, wald_cis_upper) %>% 
  rename(ci_lower = wald_cis_lower,
         ci_upper = wald_cis_upper) %>% 
  mutate(est = unlist(est),
         type = "Boot. Wald (HC %)")

boot.perc.prop <- boot_ci_prop_df %>% 
  select(sim, result_type, inc_type, est, perc_cis_lower, perc_cis_upper) %>% 
  rename(ci_lower = perc_cis_lower,
         ci_upper = perc_cis_upper) %>% 
  mutate(est = unlist(est),
         type = "Boot. perc. (HC %)")

boot.wald.trim99 <- boot_ci_trim99_df %>% 
  select(sim, result_type, inc_type, est, wald_cis_lower, wald_cis_upper) %>% 
  rename(ci_lower = wald_cis_lower,
         ci_upper = wald_cis_upper) %>% 
  mutate(est = unlist(est),
         type = "Boot. Wald (trim wt. 99%)")

boot.perc.trim99 <- boot_ci_trim99_df %>% 
  select(sim, result_type, inc_type, est, perc_cis_lower, perc_cis_upper) %>% 
  rename(ci_lower = perc_cis_lower,
         ci_upper = perc_cis_upper) %>% 
  mutate(est = unlist(est),
         type = "Boot. perc. (trim wt. 99%)")

boot.wald.trim95 <- boot_ci_trim95_df %>% 
  select(sim, result_type, inc_type, est, wald_cis_lower, wald_cis_upper) %>% 
  rename(ci_lower = wald_cis_lower,
         ci_upper = wald_cis_upper) %>% 
  mutate(est = unlist(est),
         type = "Boot. Wald (trim wt. 95%)")

boot.perc.trim95 <- boot_ci_trim95_df %>% 
  select(sim, result_type, inc_type, est, perc_cis_lower, perc_cis_upper) %>% 
  rename(ci_lower = perc_cis_lower,
         ci_upper = perc_cis_upper) %>% 
  mutate(est = unlist(est),
         type = "Boot. perc. (trim wt. 95%)")

geex.ci <- geex_ci_df %>% 
  mutate(type = "M-estimation")

mc.norm.ci <- mc_norm_ci_df %>% 
  mutate(type = "Monte Carlo (normal)")

ci.df <- boot.wald %>% 
  add_row(boot.perc) %>% 
  add_row(geex.ci) %>% 
  add_row(mc.norm.ci) %>% 
  add_row(boot.wald.prop) %>% 
  add_row(boot.perc.prop) %>% 
  add_row(boot.wald.trim99) %>% 
  add_row(boot.perc.trim99) %>% 
  add_row(boot.wald.trim95) %>% 
  add_row(boot.perc.trim95) 

# format true incidence data ----
true_df2 <- true_df %>% 
  # select(enroll_inc,efgh_inc,care_inc,all_inc) %>% 
  pivot_longer(
    !sim,                 # All columns except `sim`
    names_to = "inc_type",       # Name of the new column for incidence types
    values_to = "true_est"       # Name of the new column for values
  ) %>% 
  mutate(result_type = case_when(grepl("inc",inc_type) ~ "incidence",
                                 grepl("num",inc_type) ~ "numerator",
                                 inc_type == "true_denom" ~ "denominator"),
         inc_type = case_when(inc_type == "enroll_inc" ~ "crude",
                              inc_type == "efgh_inc" ~ "enroll",
                              inc_type == "care_inc" ~ "efgh",
                              inc_type == "all_inc" ~ "overall",
                              inc_type == "enroll_num" ~ "crude",
                              inc_type == "efgh_num" ~ "enroll",
                              inc_type == "care_num" ~ "efgh",
                              inc_type == "all_num" ~ "overall",
                              inc_type == "true_denom" ~ "denominator"))

# merge data for assessing conf int coverage for incidence estimates -----
merged_ci_df <- ci.df %>% 
  left_join(true_df2, by = c("sim","result_type","inc_type")) %>% 
  mutate(inc_type = factor(inc_type,
                           levels = c("denominator","crude","enroll","efgh","overall"),
                           labels = c("Denominator",
                                      "Enrolled",
                                      "Sought care at\nstudy facilities",
                                      "Sought care",
                                      "Total")),
         type = factor(type)) %>% 
  mutate(est_diff = est - true_est,
         ci_lower_diff = ci_lower - true_est,
         ci_upper_diff = ci_upper - true_est) %>% 
  arrange(result_type,inc_type,est_diff) %>% 
  group_by(inc_type,type) %>% 
  mutate(sim2 = row_number()) %>% 
  ungroup()

# save data ----
saveRDS(merged_ci_df, here::here("simulation","clean data",
                                 paste0(my.name,"inc.Rds")))

# load packages ----
pacman::p_load(dplyr,
               labelled,
               lubridate)

# load data ----
data.path <- c("...")
hus.df <- readRDS(paste0(data.path,"PE_HUS_Final.Rds"))
hus.wealth <- readRDS(paste0(data.path,"PE_HUS_Wealth.Rds"))
hus.care <- readRDS(paste0(data.path,"PE_HUS_Careseek.Rds"))

# join careseeking and wealth ----
hus.df <- hus.df %>%
  left_join(hus.care %>% 
              select(link_key,hus_careseek_mad,hus_careseek_efgh),
            by = "link_key") %>%
  left_join(hus.wealth, by = "pop_hh_id")

# subset eligible households from HUS ----
# filter for having children <5 years (pop_u5, 1=Yes)
# filter for reporting diarrhea in the past 2 weeks (pop_diarrh_2weeks, 1=Yes)
# there should be one row per child enumerated
df <- hus.df %>% 
  filter(pop_u5 == 1,
         pop_age >= 6 & pop_age < 36,
         pop_diarrh_2weeks == 1)


df <- df %>% 
  select(pop_hh_id, pop_country, pop_cluster_id,
         pop_age, pop_sex,
         pop_num_residents, pop_u5_num,
         wlthp_ga_loc,ends_with("loc"),
         hus_diarrh_start, hus_diarrh_start_dt, hus_diarrh_start_days,
         hus_diarrh_end, hus_diarrh_end_dt, hus_diarrh_end_days,
         hus_fever, hus_fever_days,
         hus_vomit, hus_vomit_days, hus_vomit_times,
         hus_stools, hus_blood,
         final_index,final_quintile,
         starts_with("hus_careseek"),
         hus_care, hus_care_in, hus_care_in_dt,
         hus_care_out_dt, hus_care_fac,
         hus_admitted, hus_advice_hospt) 

# format HUS data ----

### nicely formatted and labeled data for tables
factor_yn <- function(x) {
  factor(x,levels = c(0,1),labels = c("No","Yes"))
}

factor_yndk <- function(x) {
  factor(x,levels = c(2,1),labels = c("No","Yes"))
}

df.care <- df %>% 
  filter(!is.na(hus_careseek_mad)) %>% 
  mutate_at(vars("hus_careseek_mad","hus_careseek_efgh","hus_care",
                 "hus_admitted","hus_advice_hospt"),
            factor_yn) %>% 
  mutate_at(vars("hus_fever","hus_vomit","hus_blood"),
            factor_yndk) %>% 
  mutate(pop_sex = factor(pop_sex,
                          levels = c(2,1),
                          labels = c("Male","Female")),
         pop_country = factor(pop_country,
                              levels = c(1,2,3,4,5,6,7),
                              labels = c("Bangladesh","Kenya",
                                         "Malawi","Mali","Pakistan",
                                         "Peru","The Gambia")),
         final_quintile = factor(final_quintile,
                                 levels = c(1,2,3,4,5))) %>% 
  mutate(hus_vomit_days = ifelse(hus_vomit_days == 999,NA,hus_vomit_days),
         hus_vomit_times = ifelse(hus_vomit_times == 999,NA,hus_vomit_times),
         hus_fever_days = ifelse(hus_fever_days == 999,NA,hus_fever_days),
         hus_stools = ifelse(hus_stools == 999,NA,hus_stools)) %>% 
  mutate(hus_vomit_days = ifelse(hus_vomit=="No",0,hus_vomit_days),
         hus_vomit_times = ifelse(hus_vomit=="No",0,hus_vomit_times),
         hus_fever_days = ifelse(hus_fever=="No",0,hus_fever_days)) %>% 
  set_variable_labels(pop_age = "Age",
                      pop_sex = "Sex",
                      hus_fever = "Any fever",
                      hus_fever_days = "Number of days with fever",
                      hus_vomit = "Any vomit",
                      hus_vomit_days = "Number of days with vomiting",
                      hus_vomit_times = "Number of times child vomited on day of most vomiting",
                      hus_stools = "Number of loose stools on worst day of diarrhea",
                      hus_blood = "Blood in stool",
                      final_index = "Wealth index",
                      final_quintile = "Wealth quintile",
                      hus_care = "Sought care outside the home",
                      hus_careseek_mad = "Sought care at medical facility",
                      hus_careseek_efgh = "Sought care at EFGH facility",
                      hus_admitted = "Admitted to the hospital",
                      hus_advice_hospt = "Clinical team advised hospitalization",
                      pop_country = "Country")

# data for M-estimation ----
### REQUIREMENTS FOR GEEX FUNCTION:
# Variables have to be numeric, not factors (use dummy variables for categorical variables)
# There should be no missing data in any of the variables used (use indicator variables to subset as needed)

# to convert to numeric categories
# set to: 0=No, 1=Yes, NA=missing 
factor_123 <- function(x) {
  case_when(x == 2 ~ 0, 
            x == 1 ~ 1,
            x == 3 ~ NA_integer_)
}


# HUS data
df.m.hus <- df %>% 
  filter(!is.na(hus_careseek_mad)) %>% 
  mutate(hus_vomit_days = ifelse(hus_vomit_days == 999,NA,hus_vomit_days),
         hus_vomit_times = ifelse(hus_vomit_times == 999,NA,hus_vomit_times),
         hus_fever_days = ifelse(hus_fever_days == 999,NA,hus_fever_days),
         hus_stools = ifelse(hus_stools == 999,NA,hus_stools)) %>% 
  mutate(hus_vomit_days = ifelse(hus_vomit==2,0,hus_vomit_days),
         hus_vomit_times = ifelse(hus_vomit==2,0,hus_vomit_times),
         hus_fever_days = ifelse(hus_fever==2,0,hus_fever_days)) %>% 
  select(hus_careseek_mad,
         hus_careseek_efgh,
         pop_country,
         pop_cluster_id,
         pop_age,pop_sex,
         hus_fever, # remove later, for imputation only
         hus_fever_days,
         hus_vomit, # remove later, for imputation only
         hus_vomit_days, hus_vomit_times,
         hus_stools, hus_blood,
         final_quintile
  ) %>% 
  rename(age = pop_age,
         sex = pop_sex,
         country = pop_country,
         cluster_id = pop_cluster_id,
         fever_days = hus_fever_days,
         vomit_days = hus_vomit_days,
         vomit_times = hus_vomit_times,
         stools = hus_stools,
         blood = hus_blood,
         wealth_quintile = final_quintile) %>% 
  #recode sex to match case data (male=1, female=2)
  mutate(sex = ifelse(sex == 1, 2, 1)) %>% 
  #recode blood so no=0, yes=1
  mutate_at(vars("blood"),factor_123) %>% 
  mutate(w_enroll = 0,
         area = 1,
         cluster_complete = 0,
         hh_total = 999,
         hh_enum = 999,
         enum_weight = 0,
         raw_denom = 0,
         agegroup = "na",
         hus = 1,
         case = 0,
         pop = 0,
         pid = 999999,
         years = 999,
         monthly_years = 999,
         enroll_my = my("01-2000"),
         tac_weight = 0,
         p.tac = 1,
         culture_pos = 0,
         tac_pos = 0
  ) %>% 
  mutate(id = cluster_id)

# site-stratified mean imputation for missing data ----
summary(df.m.hus)

# Filter columns with any missing data
missing_columns <- colnames(df.m.hus)[colSums(is.na(df.m.hus)) > 0]

# Subset the data frame to include only columns with missing data
missing <- df.m.hus[, c("country",missing_columns)]

missing <- missing %>% 
  group_by(country) %>% 
  summarise_all(~sum(is.na(.)))
missing

df.m.hus <- df.m.hus %>% 
  group_by(country) %>% 
  mutate(hus_fever = case_when(hus_fever==1~1,
                               hus_fever==2~0,
                               hus_fever==3~NA)) %>% 
  mutate(blood = ifelse(is.na(blood), mean(blood, na.rm = TRUE), blood),
         hus_fever = ifelse(is.na(hus_fever), median(hus_fever, na.rm = TRUE), hus_fever),
         stools = ifelse(is.na(stools), median(stools, na.rm = TRUE), stools)) %>% 
  ungroup() %>% 
  group_by(country,hus_vomit) %>% 
  mutate(vomit_days = ifelse(is.na(vomit_days), 
                             median(vomit_days, 
                                    na.rm = TRUE), vomit_days),
         vomit_times = ifelse(is.na(vomit_times), 
                              median(vomit_times, 
                                     na.rm = TRUE), vomit_times)) %>% 
  ungroup() %>% 
  group_by(country,hus_fever) %>% 
  mutate(fever_days = ifelse(is.na(fever_days), 
                             median(fever_days, 
                                    na.rm = TRUE), fever_days)) %>% 
  ungroup() %>% 
  select(-hus_fever,-hus_vomit)
summary(df.m.hus)

# save data ----
saveRDS(df.care,here::here("data","HUS_formatted.Rds"))
saveRDS(df.m.hus,here::here("data","HUS_m_estimation.Rds"))

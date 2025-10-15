# load packages ----
pacman::p_load(dplyr,
               labelled,
               lubridate)

# update case, denom, and hus data if needed
# source('R/0a-cases-formatting.R')
# source('R/0b-denominator-formatting.R')
# source('R/0c-HUS-formatting.R')
# source('R/0d-subgroup-indicators.R')

# load data ----
data.path <- c("...")
shigella.df <- readRDS(paste0(data.path,"DCS_shigella.Rds")) 
denom.df <- readRDS(here::here("data","denom.RDS"))
enr.df <- readRDS(here::here("data","cases.RDS"))
df.care <- readRDS(here::here("data","HUS_formatted.RDS"))
df.m.hus <- readRDS(here::here("data","HUS_m_estimation.Rds"))
ind.df <- readRDS(here::here("data","indicators.Rds"))

# functions for formatting variables ----
factor_yn <- function(x) {
  factor(x,levels = c(0,1),labels = c("No","Yes"))
}

factor_yndk <- function(x) {
  factor(x,levels = c(2,1),labels = c("No","Yes"))
}

# to convert to numeric categories
# set to: 0=No, 1=Yes, NA=missing 
factor_123 <- function(x) {
  case_when(x == 2 ~ 0, 
            x == 1 ~ 1,
            x == 3 ~ NA_integer_)
}

# format case data ----------
case.df <- enr.df %>% 
  mutate(enroll_diar_blood = ifelse(scr_diar_blood == 1,1,enroll_diar_blood)) %>% 
  mutate(enroll_diar_blood = ifelse(scr_diar_blood == 0 &
                                      enroll_diar_blood == 3,
                                    2,enroll_diar_blood)) %>% 
  mutate(enroll_diar_blood = ifelse(scr_diar_blood == 1 &
                                      enroll_diar_blood == 3,
                                    1,enroll_diar_blood)) %>% 
  mutate_at(vars("enroll_diar_fever","enroll_diar_vom"),
            factor_yn) %>% 
  mutate_at(vars("enroll_diar_blood"),
            factor_yndk) %>% 
  mutate(sex = factor(sex,
                      levels = c("Male","Female")),
         enroll_site = factor(enroll_site,
                              levels = c(1,2,3,4,5,6,7),
                              labels = c("Bangladesh","Kenya",
                                         "Malawi","Mali","Pakistan",
                                         "Peru","The Gambia")),
         final_quintile = factor(final_quintile,
                                 levels = c(1,2,3,4,5))) %>% 
  mutate(enroll_diar_vom_days = ifelse(enroll_diar_vom=="No",0,enroll_diar_vom_days),
         enroll_diar_vom_num = ifelse(enroll_diar_vom=="No",0,enroll_diar_vom_num),
         enroll_diar_fever_days = ifelse(enroll_diar_fever=="No",0,enroll_diar_fever_days),
         enroll_diar_blood_days = ifelse(enroll_diar_blood=="No",0,enroll_diar_blood)) %>% 
  set_variable_labels(age_months = "Age",
                      sex = "Sex",
                      enroll_diar_fever = "Any fever",
                      enroll_diar_fever_days = "Number of days with fever",
                      enroll_diar_vom = "Any vomit",
                      enroll_diar_vom_days = "Number of days with vomiting",
                      enroll_diar_vom_num = "Number of times child vomited on day of most vomiting",
                      enroll_diar_loose_num = "Number of loose stools on worst day of diarrhea",
                      enroll_diar_blood = "Blood in stool",
                      enroll_diar_blood_days = "Number of days with blood in stool",
                      final_index = "Wealth index",
                      final_quintile = "Wealth quintile",
                      enroll_site = "Country")



# data for M-estimation ----

# case data
df.m.case <- enr.df %>% 
  mutate(sex = case_when(sex == "Male" ~ 1,
                         sex == "Female" ~ 2)) %>% 
  mutate(enroll_diar_blood = ifelse(scr_diar_blood == 1,1,enroll_diar_blood)) %>% 
  mutate(enroll_diar_blood = ifelse(scr_diar_blood == 0 &
                                      enroll_diar_blood == 3,
                                    2,enroll_diar_blood)) %>% 
  mutate(enroll_diar_blood = ifelse(scr_diar_blood == 1 &
                                      enroll_diar_blood == 3,
                                    1,enroll_diar_blood)) %>% 
  mutate_at(vars("enroll_diar_blood"),
            factor_123) %>% 
  mutate(enroll_diar_vom_days = ifelse(enroll_diar_vom==0,0,enroll_diar_vom_days),
         enroll_diar_vom_num = ifelse(enroll_diar_vom==0,0,enroll_diar_vom_num),
         enroll_diar_fever_days = ifelse(enroll_diar_fever==0,0,enroll_diar_fever_days),
         enroll_diar_blood_days = ifelse(enroll_diar_blood==0,0,enroll_diar_blood)) %>% 
  select(id,pid,age_months,sex,enroll_site,
         enroll_diar_fever_days,enroll_diar_vom_days,enroll_diar_vom_num,
         enroll_diar_loose_num,enroll_diar_blood,
         final_quintile,w_enroll,
         years,monthly_years,enroll_my,
         tac_weight,p.tac,
         culture_pos,tac_pos) %>% 
  rename(age = age_months,
         country = enroll_site,
         fever_days = enroll_diar_fever_days,
         vomit_days = enroll_diar_vom_days,
         vomit_times = enroll_diar_vom_num,
         stools = enroll_diar_loose_num,
         blood = enroll_diar_blood,
         wealth_quintile = final_quintile,
         ) %>% 
  #mutate(wealth_quintile = as.numeric(wealth_quintile)) %>% 
  mutate(hus_careseek_mad = 0,
         hus_careseek_efgh = 0,
         cluster_id = 0,
         area = 1,
         cluster_complete = 0,
         hh_total = 999,
         hh_enum = 999,
         enum_weight = 0,
         raw_denom = 0,
         agegroup = "na",
         hus = 0,
         case = 1,
         pop = 0)

# denominator data (all ages for now)
df.m.denom <- denom.df %>% 
  select(pop_country,pop_cluster_id,area,cluster_complete,
         hh_total,hh_enum,enum_weight,raw_denom,agegroup) %>% 
  rename(country = pop_country,
         cluster_id = pop_cluster_id) %>% 
  mutate(hus_careseek_mad = 0,
         hus_careseek_efgh = 0,
         age = 0,
         sex = 0,
         fever_days = 0,
         vomit_days = 0,
         vomit_times = 0,
         stools = 0,
         blood = 0,
         wealth_quintile = 1,
         w_enroll = 0,
         hus = 0,
         case = 0,
         pop = 1,
         pid = 999999,
         years = 999,
         monthly_years = 999,
         enroll_my = my("01-2000"),
         tac_weight = 0,
         p.tac = 1,
         culture_pos = 0,
         tac_pos = 0) %>% 
  mutate(raw_denom = ifelse(cluster_complete == 0, 0, raw_denom),
         hh_enum = ifelse(cluster_complete == 0, 999, hh_enum),
         hh_total = ifelse(cluster_complete == 0, 999, hh_total),
         enum_weight = ifelse(cluster_complete == 0, 1, enum_weight)) %>% 
  mutate(wealth_quintile = factor(wealth_quintile)) %>% 
  mutate(id = cluster_id)

# join all data
df.m <- df.m.hus %>% 
  add_row(df.m.case) %>% 
  add_row(df.m.denom) %>% 
  mutate(country = factor(country,
                          levels = c(1,2,3,4,5,6,7),
                          labels = c("Bangladesh","Kenya",
                                     "Malawi","Mali","Pakistan",
                                     "Peru","The Gambia"))) 

# Check rows with any missing data
missing_data <- df.m[!complete.cases(df.m), ]
## some HUS data missing clinical vars
## enumeration data only missing age_group (this is ok for non-completed clusters)

df.m <- df.m %>% 
  na.omit(.)

# Use model.matrix to create indicator variables for country
country_matrix <- model.matrix(~ country - 1, data = df.m)
country_df <- as.data.frame(country_matrix) %>% 
  rename(countryTheGambia = `countryThe Gambia`)

# Create indicator variables for wealth quintile
wealth_matrix <- model.matrix(~ wealth_quintile - 1, data = df.m)
wealth_df <- as.data.frame(wealth_matrix)

df.m <- df.m %>% 
  cbind(country_df) %>% 
  cbind(wealth_df) %>% 
  select(case,pop,hus,id,pid,agegroup,age,
         culture_pos,tac_pos,w_enroll,tac_weight,p.tac,
         cluster_id,cluster_complete,area,
         hh_enum,hh_total,enum_weight,raw_denom,
         years,monthly_years,enroll_my,
         hus_careseek_mad,hus_careseek_efgh,
         starts_with("country"),
         starts_with("wealth"),
         blood,stools,vomit_times,vomit_days,
         fever_days,sex)

# add subgroup indicators ----
df.m <- df.m %>% 
  left_join(ind.df,by="pid")

df.m[is.na(df.m)] <- 0

# save data ----
saveRDS(df.m,here::here("data","m-estim-data.Rds"))

# REMOVE extra data frames ----
rm(country_matrix,country_df,wealth_matrix,wealth_df,
   df.m.hus,df.m.case)

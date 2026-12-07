# load libraries ----
pacman::p_load(dplyr,
               labelled)

# load data ----
# source('R/0-data-cleaning-formatting.R')
data.path <- c("/Users/mariagarcia/Dropbox (Personal)/UW-UVA EFGH Shared Folder/Data requests/20250407 Final data for Maria/")
hus.df <- readRDS(paste0(data.path,"PE_HUS_Final.Rds"))
hus.care <- readRDS(paste0(data.path,"PE_HUS_Careseek.Rds"))
hus.wealth <- readRDS(paste0(data.path,"PE_HUS_Wealth.Rds"))
denom.df <- readRDS(here::here("data","denom.RDS"))
df.m <- readRDS(here::here("data","m-estim-data.Rds"))

# household structure ----
## estimates by country
hus.df %>% 
  filter(pop_hhold_consent ==1) %>% 
  select(pop_country,pop_hh_id,pop_u5,pop_u5_num) %>% 
  distinct() %>% 
  group_by(pop_country) %>% 
  summarise(num.hh = n(), # number of households per country
            prop.u5 = mean(pop_u5,na.rm = TRUE), # %HH with children <5y
            avg.u5 = mean(pop_u5_num,na.rm = TRUE)) # average num chilrden <5y in HH w/1+ child <5y

## averaged across countries 
hus.df %>% 
  filter(pop_hhold_consent ==1) %>% 
  select(pop_country,pop_hh_id,pop_u5,pop_u5_num) %>% 
  distinct() %>% 
  summarise(num.hh = n()/7,
            prop.u5 = mean(pop_u5,na.rm = TRUE),
            avg.u5 = mean(pop_u5_num,na.rm = TRUE))

# characteristics of enumerated clusters ----
## estimates by country
hus.df %>% 
  select(pop_country,pop_cluster_id,pop_hh_id,pop_hhold_consent) %>% 
  distinct() %>% 
  mutate(pop_hhold_consent = ifelse(pop_hhold_consent==1,1,0)) %>% 
  group_by(pop_country,pop_cluster_id) %>% 
  summarise(hh_num = n(),
            p_enum = sum(pop_hhold_consent,na.rm = TRUE)/n()) %>% 
  ungroup() %>% 
  group_by(pop_country) %>% 
  summarise(n_cluster = n(), # numer of clusters per country
            hh_med = median(hh_num), # median households per cluster
            p_enum = mean(p_enum)) # mean %HH enumerated per cluster

## averaged across countries
hus.df %>% 
  mutate(country_cluster = paste0(pop_country,"-",pop_cluster_id)) %>% 
  select(country_cluster,pop_hh_id,pop_hhold_consent) %>% 
  distinct() %>% 
  mutate(pop_hhold_consent = ifelse(pop_hhold_consent==1,1,0)) %>% 
  group_by(country_cluster) %>% 
  summarise(hh_num = n(),
            p_enum = sum(pop_hhold_consent,na.rm = TRUE)/n()) %>% 
  ungroup() %>% 
  summarise(n_cluster = n()/7, # numer of clusters
            hh_med = median(hh_num), # median households 
            p_enum = mean(p_enum)) # mean %HH enumerated 

# number of clusters ----
denom.df %>% 
  filter(agegroup == "6-35 months" | 
           cluster_complete == 0) %>% 
  group_by(pop_country) %>% 
  summarise(num = n(), # number of clusters per country
            p_enum = mean(cluster_complete)) # % clusters enumerated per country

denom.df %>% 
  filter(agegroup == "6-35 months" | 
           cluster_complete == 0) %>% 
  ungroup() %>% 
  summarise(num = n()/7, # number of clusters 
            p_enum = mean(cluster_complete)) # % clusters enumerated 

# characteristics of kids 6-35m in catchment area ----

# % who had diarrhea
hus.df %>% 
  filter(pop_u5 == 1,
         pop_age >= 6 & pop_age < 36) %>% 
  mutate(pop_diarrh_2weeks = ifelse(pop_diarrh_2weeks == 1,1,0)) %>% 
  group_by(pop_country) %>% 
  summarise(avg_diar = mean(pop_diarrh_2weeks,na.rm = TRUE)) # % diarrhea

kids <- df.m %>% 
  filter(hus == 1) %>% 
  mutate(agegrp = case_when(age < 6 ~ "0-5 months",
                            age < 12 ~ "6-11 months",
                            age < 18 ~ "12-17 months",
                            age < 24 ~ "18-23 months",
                            age < 30 ~ "24-29 months",
                            age < 36 ~ "30-35 months",
                            TRUE ~ "36-59 months")) %>% 
  mutate(agegrp = factor(agegrp,
                         levels = c("0-5 months",
                                    "6-11 months",
                                    "12-17 months",
                                    "18-23 months",
                                    "24-29 months",
                                    "30-35 months",
                                    "36-59 months")))

# clinical characteristics by age
clin.char <- kids %>% 
  group_by(agegrp) %>% 
  summarise(stools = mean(stools),
            blood = mean(blood),
            fever = mean(fever_days),
            vomit = mean(vomit_days))

clin.char

# proportion seeking care at EFGH
hus.df %>%
  left_join(hus.care %>% 
              select(link_key,hus_careseek_mad,hus_careseek_efgh),
            by = "link_key") %>%
  filter(pop_u5 == 1,
         pop_age >= 6 & pop_age < 36,
         pop_diarrh_2weeks == 1) %>% 
  filter(hus_careseek_mad == 1) %>% 
  group_by(pop_country) %>% 
  summarise(avg_care = mean(hus_careseek_efgh,na.rm = TRUE)) # % seek care at EFGH

# propensity to seek care 
m.prop <- glm(hus_careseek_mad ~ age +
              fever_days +
              vomit_days +
              stools +
              blood +
              wealth_quintile +
              age * fever_days + 
              age * vomit_days + 
              age * stools +
              age * wealth_quintile + 
              fever_days * vomit_days + 
              fever_days * stools +
              fever_days * blood +
              fever_days * wealth_quintile +
              stools * blood + 
              stools * wealth_quintile,
              data = df.m %>% filter(hus==1), 
              family = binomial)

# cases ----
# number of cases per site
df.m %>% 
  filter(case == 1) %>% 
  group_by(country) %>% 
  summarise(n = n(),
            w_enroll = mean(w_enroll))

# propensity that pathogen is Shigella 
m.shig <- glm(tac_pos ~ age +
                fever_days +
                vomit_days +
                stools +
                blood +
                wealth_quintile,
              data = df.m %>% filter(case==1), 
              family = binomial)

# propensity that case is MSD 
# filtered to those with no blood since all with blood are MSD
m.msd <- glm(gems_msd ~ age +
                fever_days +
                vomit_days +
                stools +
                wealth_quintile +
                tac_pos,
              data = df.m %>% filter(case==1 & blood == 0), 
              family = binomial)

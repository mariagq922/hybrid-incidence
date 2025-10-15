# libraries ----
pacman::p_load("dplyr",
               "tidyr")

# data ----
data.path <- c("...")

# cluster completion
cluster_comp <- readRDS(paste0(data.path,"PE_ClusterCompletion.Rds")) %>% 
  mutate(pop_cluster_id=clcom_cluster_id) 

# clusters
bangladesh <- read.csv(paste0(data.path,"bg_v3.csv")) %>% 
  mutate(country=1) %>% select(country, ClusterID, Area_m3)
kenya <- read.csv(paste0(data.path,"ke.csv")) %>% 
  mutate(country=2) %>% select(country, ClusterID, Area_m3)
malawi <- read.csv(paste0(data.path,"mw.csv")) %>% 
  mutate(country=3) %>%  rename(ClusterID=Cluster_id) %>% select(country, ClusterID, Area_m3)
mali <- read.csv(paste0(data.path,"ml_v3.csv")) %>% 
  mutate(country=4) %>% select(country, ClusterID, Area_m3)
pakistan <- read.csv(paste0(data.path,"pk_v7.csv")) %>% 
  mutate(country=5) %>% select(country, ClusterID, Area_m3)
peru <- read.csv(paste0(data.path,"pe_v3.csv")) %>% 
  mutate(country=6) %>% rename(Area_m3=Area__m3_) %>% select(country, ClusterID, Area_m3)
gambia <- read.csv(paste0(data.path,"gm_v4.csv")) %>% 
  mutate(country=7) %>%  rename(ClusterID=NewCluster) %>% select(country, ClusterID, Area_m3)
clusters <- bind_rows(bangladesh, kenya, malawi, mali, peru, pakistan, gambia) %>%
  rename(clcom_country=country) %>% 
  distinct() %>% 
  # to resolve merging issue with cluster IDs
  mutate(ClusterID = as.character(ClusterID)) %>% 
  mutate(ClusterID = as.numeric(ClusterID))
rm(bangladesh,kenya,malawi,mali,pakistan,peru,gambia)

# HUS
pehus <- readRDS(paste0(data.path,"PE_HUS_Final.Rds"))

############################################
######## BUILD DENOMINATOR #################
############################################
# Prep cluster completion dataset ----
# clusters where clcom_households %in% c(3,4) were selected for enumeration but 
# could not actually be enumerated due to weather, security, etc
# so removing those to be considered not enumerated 
cluster_comp2 <- cluster_comp %>%
  filter(!(clcom_households %in% c(3,4))) %>% 
  select(clcom_country, clcom_cluster_id,clcom_subcluster_id) %>%
  rename(pop_cluster_id=clcom_cluster_id, pop_subcluster_id=clcom_subcluster_id) %>%
  mutate(cluster_complete=1,
         pop_country=clcom_country) %>% 
  distinct()

# Compute number of children under-five enumerated ----
raw_denom_site <- pehus %>%
  left_join(cluster_comp2, by = c("pop_country", "pop_cluster_id","pop_subcluster_id")) %>% 
  filter(cluster_complete==1) %>% # Only keep records from completed clusters
  filter(pop_age>=6 & pop_age <36) %>% # Keep kids 6-35 months
  group_by(pop_country,pop_cluster_id) %>%
  summarise(n = n()) %>%
  rename(raw_denom=n) %>% 
  mutate(agegroup = "6-35 months")

# SUB_GROUPS
# SUBGROUP 1 - by age
age_denom_site <- pehus %>%
  left_join(cluster_comp2, by = c("pop_country", "pop_cluster_id","pop_subcluster_id")) %>% 
  filter(cluster_complete==1) %>% # Only keep records from completed clusters
  filter(pop_age>=6 & pop_age <36) %>% # Keep kids 6-35 months
  mutate(agegroup=ifelse(pop_age>=6  & pop_age <9, 1,
                           ifelse(pop_age>=9  & pop_age <12,2,     
                                  ifelse(pop_age>=12 & pop_age <18,3,
                                         ifelse(pop_age>=18 & pop_age <24,4,
                                                ifelse(pop_age>=24 & pop_age <36,5,NA)))))) %>%
  mutate(agegroup = factor(agegroup,levels = c(1,2,3,4,5),
                             labels = c("6-8 months",
                                        "9-11 months",
                                        "12-17 months",
                                        "18-23 months",
                                        "24-35 months"))) %>% 
  group_by(pop_country, pop_cluster_id, agegroup) %>%
  summarise(n = n()) %>%
  rename(raw_denom=n)

raw_denom <- bind_rows(raw_denom_site,age_denom_site)

# Create proportion of households enumerated variable by site ----
pop_enum_stats <- pehus %>%
  full_join(cluster_comp2, by = c("pop_country", "pop_cluster_id","pop_subcluster_id")) %>% 
  filter(cluster_complete==1) %>% # Only keep records from completed clusters
  mutate(enumerated=ifelse(pop_hhold_consent==2 | pop_hhold_approach %in% c(3,4),0,1)) %>% # Create variable that marks households as completed
  select(pop_country, pop_cluster_id, pop_hh_id, enumerated, pop_hhold_approach, pop_hhold_consent) %>% 
  distinct() %>% 
  group_by(pop_country, pop_cluster_id, enumerated) %>% 
  summarise(n = n()) %>%
  mutate(n = ifelse(is.na(enumerated),0,n)) %>% 
  mutate(enumerated = ifelse(is.na(enumerated),1,enumerated)) %>% 
  mutate(enumerated = case_when(enumerated == 1 ~ "hh_enum",
                                enumerated == 0 ~ "non_enum")) %>% 
  pivot_wider(names_from = enumerated,values_from = n) %>% 
  mutate(hh_total = sum(hh_enum,non_enum,na.rm = TRUE)) %>% 
  select(-non_enum) %>% 
  mutate(enum_weight = ifelse(hh_total>0,1/(hh_enum/hh_total),1))

# Cluster area adjustment ----

enum_area <- clusters %>% 
  full_join(cluster_comp2, by = c("clcom_country","ClusterID" = "pop_cluster_id")) %>% 
  mutate(cluster_complete = ifelse(is.na(cluster_complete),0,cluster_complete)) %>% 
  select(clcom_country,ClusterID,cluster_complete,Area_m3) %>% 
  rename(pop_cluster_id = ClusterID,
         area = Area_m3,
         pop_country = clcom_country)  

# All denominator data ----

# Start with 6-35 month olds
denom.all <- enum_area %>% 
  full_join(pop_enum_stats,by = c("pop_country","pop_cluster_id")) %>% 
  mutate(country_cluster = paste0(pop_country,"-",pop_cluster_id))

# Expand data frame to add rows for each age group
unique_agegroups <- unique(raw_denom$agegroup)

denom <- denom.all %>%
  tidyr::crossing(agegroup = unique_agegroups) %>% 
  full_join(raw_denom, by = c("pop_country","pop_cluster_id","agegroup")) %>% 
  mutate(raw_denom = ifelse(cluster_complete==1 & is.na(raw_denom),0,raw_denom))

saveRDS(denom,file=here::here("data","denom.RDS"))

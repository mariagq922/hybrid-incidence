
# This script is meant to be called from 3-simulation.R
# assume 2 years of surveillance

################################################################################
################ Estimate true incidence #######################################
################################################################################

# estimate true cases ----
true_case_df2 <- case_df |> 
  mutate(enroll_num = enrolled*tac_pos,
         efgh_num = hus_careseek_efgh*tac_pos,
         care_num = hus_careseek_mad*tac_pos,
         all_num = tac_pos) |>
  group_by(sim) |> 
  summarise(enroll_num = sum(enroll_num),
            efgh_num = sum(efgh_num),
            care_num = sum(care_num),
            all_num = sum(all_num))

# estimate true denominator ----
true_denom_df <- denom_df |> 
  filter(age >= 6 & age <= 35) |> 
  group_by(sim) |> 
  summarise(true_denom = n())

# estimate true incidence ----
true_df <- true_case_df2 |> 
  left_join(true_denom_df,by = "sim") |> 
  mutate(enroll_inc = 100*enroll_num/(true_denom * 2),
         efgh_inc = 100*efgh_num/(true_denom * 2),
         care_inc = 100*care_num/(true_denom * 2),
         all_inc = 100*all_num/(true_denom * 2))

# save true data ----
saveRDS(true_df,here::here(my.path,"true_inc.RDS"))

################################################################################
######### Format data to estimate observed incidence ###########################
################################################################################

# healthcare utilization data ----
sim_hus <- denom_df |> 
  filter(hh_enum == 1) |> # enumerated households
  filter(age >= 6 & age <= 35) |> # kids in target age range
  filter(diarrhea == 1) |> # kids reporting diarrhea
  select(sim,ClusterID,wealth_quintile,age,stools,fever_days,vomit_days,
         blood,hus_careseek_mad,hus_careseek_efgh) |> 
  rename(id = ClusterID) |> 
  mutate(hus = 1,
         case = 0,
         pop = 0,
         w_enroll = 0,
         cluster_complete = 0,
         hh_total = 999,
         hh_enum = 999,
         enum_weight = 0,
         raw_denom = 0,
         years = 999,
         tac_pos = 0)

# population enumeration data ----
# to estimate number of kids in target age range (vs all <5y)
sum_kids <- denom_df |> 
  filter(age >= 6 & age <= 35) |> 
  group_by(sim,ClusterID,HouseholdID) |> 
  summarise(kids = n())

sim_denom <- hh_df |> 
  select(sim,ClusterID,cluster_enum,HouseholdID,hh_enum) |> 
  left_join(sum_kids, by = c("sim","ClusterID","HouseholdID")) |> 
  mutate(kids = ifelse(is.na(kids) | hh_enum == 0,0,kids)) |> 
  ungroup() |> 
  group_by(sim,ClusterID,cluster_enum) |> 
  summarise(hh_total = n(),
            hh_enum = sum(hh_enum),
            raw_denom = sum(kids)) |> 
  rename(cluster_complete = cluster_enum,
         id = ClusterID) |> 
  mutate(raw_denom = ifelse(cluster_complete == 0, 0, raw_denom),
         hh_enum = ifelse(cluster_complete == 0, 999, hh_enum),
         hh_total = ifelse(cluster_complete == 0, 999, hh_total),
         enum_weight = ifelse(cluster_complete == 0, 1, 1/(hh_enum/hh_total))) |> 
  ungroup() |> 
  mutate(hus_careseek_mad = 0,
         hus_careseek_efgh = 0,
         age = 0,
         fever_days = 0,
         vomit_days = 0,
         stools = 0,
         blood = 0,
         wealth_quintile = 1,
         wealth_quintile = factor(wealth_quintile),
         w_enroll = 0,
         hus = 0,
         case = 0,
         pop = 1,
         years = 999,
         tac_pos = 0)
  
# facility case data ----
sim_case <- case_df |> 
  filter(hus_careseek_efgh == 1) |> 
  group_by(sim) |> 
  mutate(id = row_number()) |> 
  group_by(sim,facID) |> 
  mutate(w_enroll = 1/mean(enrolled)) |> 
  ungroup() |> 
  filter(enrolled == 1) |> 
  select(sim,id,age,fever_days,vomit_days,stools,blood,
         wealth_quintile,tac_pos,w_enroll) |> 
  mutate(hus_careseek_mad = 0,
         hus_careseek_efgh = 0,
         cluster_complete = 0,
         hh_total = 999,
         hh_enum = 999,
         enum_weight = 0,
         raw_denom = 0,
         hus = 0,
         case = 1,
         pop = 0,
         years = 2)

# join data ----
obs_df <- sim_case |> 
  add_row(sim_denom) |> 
  add_row(sim_hus)

# add indicator variables for wealth quintile 
wealth_matrix <- model.matrix(~ wealth_quintile - 1, data = obs_df)
wealth_df <- as.data.frame(wealth_matrix)

obs_df <- obs_df |> 
  cbind(wealth_df) |> 
  select(sim,case,pop,hus,id,age,
         tac_pos,w_enroll,
         cluster_complete,
         hh_enum,hh_total,enum_weight,raw_denom,
         years,
         hus_careseek_mad,hus_careseek_efgh,
         starts_with("wealth"),
         blood,stools,vomit_days,fever_days)

# save observed data ----
saveRDS(obs_df,here::here(my.path,"obs_df.RDS"))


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
         all_num = tac_pos,
         msd_enroll_num = enrolled*tac_pos*gems_msd,
         msd_efgh_num = hus_careseek_efgh*tac_pos*gems_msd,
         msd_care_num = hus_careseek_mad*tac_pos*gems_msd,
         msd_all_num = tac_pos*gems_msd) |>
  group_by(sim) |> 
  summarise(enroll_num = sum(enroll_num),
            efgh_num = sum(efgh_num),
            care_num = sum(care_num),
            all_num = sum(all_num),
            msd_enroll_num = sum(msd_enroll_num),
            msd_efgh_num = sum(msd_efgh_num),
            msd_care_num = sum(msd_care_num),
            msd_all_num = sum(msd_all_num))

# estimate true incidence ----
# true_denom_df is built in 3-simulation-diff-truth.R directly from each
# replicate's country == 1 child count (age 6-35), before any other-site
# data is generated -- so it's already restricted to country == 1.
true_df <- true_case_df2 |> 
  left_join(true_denom_df,by = "sim") |> 
  mutate(enroll_inc = 100*enroll_num/(true_denom * 2),
         efgh_inc = 100*efgh_num/(true_denom * 2),
         care_inc = 100*care_num/(true_denom * 2),
         all_inc = 100*all_num/(true_denom * 2),
         msd_enroll_inc = 100*msd_enroll_num/(true_denom * 2),
         msd_efgh_inc = 100*msd_efgh_num/(true_denom * 2),
         msd_care_inc = 100*msd_care_num/(true_denom * 2),
         msd_all_inc = 100*msd_all_num/(true_denom * 2))

# save true data ----
saveRDS(true_df,here::here(my.path,"true_inc.RDS"))

################################################################################
######### Format data to estimate observed incidence ###########################
################################################################################

# healthcare utilization data ----
# hus_rows_df is already filtered (enumerated households, age 6-35, diarrhea==1)
# and already covers all 7 countries -- built per-replicate in
# 3-simulation-diff-truth.R to avoid carrying full population microdata.
sim_hus <- hus_rows_df |> 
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
         tac_pos = 0,
         gems_msd = 999)

# population enumeration data ----
# pop_summary_df is already aggregated to one row per cluster (hh_total,
# hh_enum, raw_denom, enum_weight) and already covers all 7 countries.
sim_denom <- pop_summary_df |> 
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
         tac_pos = 0,
         gems_msd = 999)
  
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
         wealth_quintile,tac_pos,gems_msd,w_enroll,country) |> 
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
  select(sim,case,pop,hus,id,age,country,
         tac_pos,gems_msd,w_enroll,
         cluster_complete,
         hh_enum,hh_total,enum_weight,raw_denom,
         years,
         hus_careseek_mad,hus_careseek_efgh,
         starts_with("wealth"),
         blood,stools,vomit_days,fever_days)

# save observed data ----
saveRDS(obs_df,here::here(my.path,"obs_df.RDS"))

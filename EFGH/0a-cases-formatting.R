# load packages ----
pacman::p_load(dplyr,
               tidyr,
               labelled,
               lubridate)

# load data ----
data.path <- c("...")
enr.df <- readRDS(paste0(data.path,"DCS_04_enrollment.Rds"))
scr.df <- readRDS(paste0(data.path,"DCS_02_screening.Rds"))
anthro.df <- readRDS(paste0(data.path,"DCS_anthro.Rds"))
wealth.df <- readRDS(paste0(data.path,"DCS_wealth_index.Rds"))
b_factor <- readRDS(paste0(data.path,"b_factor_2025-04-04.Rds"))
mult.enr <- readRDS(paste0(data.path,"DCS_multiple_enrollments.Rds"))
tac.df <- readRDS(paste0(data.path,"DCS_tac_automated.Rds")) 
shigella.df <- readRDS(paste0(data.path,"DCS_shigella.Rds")) 
tac.wt.df <- readRDS(paste0(data.path,"TAC_weight_2025-04-04.Rds"))

# multiple enrollments ----
mult.enr <- mult.enr %>% 
  mutate(id = row_number()) %>% 
  select(id,pid1,pid2,pid3,pid4) %>% 
  pivot_longer(cols = starts_with("pid"),
               names_to = "id_num",
               values_to = "pid") %>% 
  select(id,pid) %>% 
  filter(!is.na(pid)) %>% 
  group_by(id) %>% 
  mutate(pid_num = n())

# B factor (screening + enrollment) adjustment ----
b_factor <- b_factor %>% 
  filter(!is.na(fac_id)) %>% 
  rename(blood = b_dysentery) %>% 
  select(enroll_site,fac_id,b_factor_weight,blood) %>% 
  rename(w_enroll = b_factor_weight)

# format case data ----------
enr2.df <- enr.df %>% 
  select(pid,enroll_site,enroll_date,enroll_ai_num_child,
         starts_with("enroll_diar"),
         enroll_cond,enroll_cond_eyes,enroll_cond_eyes_ap,
         enroll_cond_drink,enroll_cond_skin,enroll_cond_dehyd) %>% 
  left_join(anthro.df %>% 
              select(pid,sex,enr_age_months,serial_id),
            by = "pid") %>% 
  rename(age_months = enr_age_months) %>% 
  left_join(scr.df %>%
              select(serial_id,scr_diar_blood),
            by = "serial_id") %>%
  left_join(wealth.df %>% 
              select(pid,final_index,final_quintile),
            by = "pid") %>% 
  mutate(final_quintile = as.numeric(gsub("[^0-9]", "", final_quintile)),
         final_quintile = factor(final_quintile)) %>% 
  # facility ID 
  mutate(fac_id=substr(serial_id,1,2), 
         fac_id=ifelse(fac_id %in% c(16,17,18,19,81,82,83),14,fac_id)) %>% 
  # add surveillance time per facility 
  mutate(days=case_when(# Overall facility-specific follow-up time
    fac_id==12                          ~ as.numeric(as.Date("06/20/2024", format="%m/%d/%Y")-as.Date("7/1/2022", format="%m/%d/%Y")+1),
    fac_id %in% c(14,15)                ~ as.numeric(as.Date("06/20/2024", format="%m/%d/%Y")-as.Date("6/21/2022", format="%m/%d/%Y")+1),
    fac_id %in% c(21,22,24,25,27,29)    ~ as.numeric(as.Date("07/31/2024", format="%m/%d/%Y")-as.Date("8/1/2022", format="%m/%d/%Y")+1),
    fac_id==31                          ~ as.numeric(as.Date("08/02/2024", format="%m/%d/%Y")-as.Date("8/3/2022", format="%m/%d/%Y")+1),
    fac_id %in% c(41,42,43,44,71,72)    ~ as.numeric(as.Date("08/15/2024", format="%m/%d/%Y")-as.Date("8/16/2022", format="%m/%d/%Y")+1),
    fac_id %in% c(61,62,63,64,65)       ~ as.numeric(as.Date("08/08/2024", format="%m/%d/%Y")-as.Date("8/9/2022", format="%m/%d/%Y")+1),
    fac_id==51                          ~ as.numeric(as.Date("08/24/2024", format="%m/%d/%Y")-as.Date("9/26/2022", format="%m/%d/%Y")+1),
    fac_id==52                          ~ as.numeric(as.Date("08/24/2024", format="%m/%d/%Y")-as.Date("10/15/2022", format="%m/%d/%Y")+1),
    fac_id %in% c(53,56)                ~ as.numeric(as.Date("08/24/2024", format="%m/%d/%Y")-as.Date("8/25/2022", format="%m/%d/%Y")+1),
    fac_id==54                          ~ as.numeric(as.Date("08/24/2024", format="%m/%d/%Y")-as.Date("9/5/2022", format="%m/%d/%Y")+1),
    fac_id==55                          ~ as.numeric(as.Date("08/24/2024", format="%m/%d/%Y")-as.Date("8/30/2022", format="%m/%d/%Y")+1)
  ),
  years=days/365.256366
  ) %>% 
  # surveillance time for monthly incidence estimates
  mutate(
    year = year(enroll_date),
    month = month(enroll_date, label = FALSE)
  ) %>% 
  mutate(
    monthly_days = case_when(
      fac_id %in% c(14,15) & month==6 & year==2022             ~ 10,
      fac_id==31 & month==8 & year==2022                       ~ 29,
      fac_id %in% c(41,42,43,44,71,72) & month==8 & year==2022 ~ 16,
      fac_id %in% c(61,62,63,64,65) & month==8 & year==2022    ~ 23,
      fac_id==51 & month==9 & year==2022                       ~ 6,
      fac_id==52 & month==10 & year==2022                      ~ 17,
      fac_id %in% c(53,56) & month==8 & year==2022             ~ 7,
      fac_id==54 & month==9 & year==2022                       ~ 26,
      fac_id==55 & month==8 & year==2022                       ~ 2,
      fac_id %in% c(12,13,14,15) & month==6 & year==2024       ~ 20,
      fac_id==31 & month==8 & year==2024                       ~ 2,
      fac_id %in% c(41,42,43,44,71,72) & month==8 & year==2024 ~ 15,
      fac_id %in% c(61,62,63,64,65) & month==8 & year==2024    ~ 8,
      fac_id %in% c(51,52,53,54,55,56) & month==8 & year==2024 ~ 24,
      # facility and month-specific follow-up time
      month %in% c(6,9,11,4)                                   ~ 30,
      month %in% c(7,8,10,12,1,3,5)                            ~ 31,
      month==2 & year %in% c(2022,2023)                        ~ 28,
      month==2 & year==2024                                    ~ 29
    ),
    monthly_years = monthly_days/365.256366,
    enroll_date = ymd(enroll_date),  
    enroll_my = floor_date(enroll_date, "month")
  ) %>% 
  # add screening/enrollment weights
  left_join(b_factor,by = c("enroll_site","fac_id","scr_diar_blood" = "blood")) %>% 
  left_join(mult.enr,by="pid") %>% 
  # add indicator for missing vs non-missing tac results
  left_join(tac.wt.df %>% 
              select(enroll_site,month,tac_weight),by = c("enroll_site","month")) %>% 
  mutate(p.tac = 1/tac_weight) %>% 
  left_join(shigella.df %>% 
              select(pid,culture_shigella_positive,tac_shigella_attributable),
            by = "pid") %>% 
  rename(culture_pos = culture_shigella_positive,
         tac_pos = tac_shigella_attributable) %>% 
  mutate(culture_pos = ifelse(is.na(culture_pos),0,culture_pos),
         tac_pos = ifelse(is.na(tac_pos),0,tac_pos))

saveRDS(enr2.df,here::here("data","cases.RDS"))

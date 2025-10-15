# libraries ----
pacman::p_load(lubridate,
               dplyr)

# data ----
data.path <- c("...")
shigella.df <- readRDS(paste0(data.path,"DCS_shigella.Rds")) 
severe.df <- readRDS(paste0(data.path,"DCS_severity_scores.Rds"))
anthro.df <- readRDS(paste0(data.path,"DCS_anthro.Rds")) |> 
  select(pid,enroll_date,enr_age_months)

# shigella species/serotypes ----
shigella.df2 <- shigella.df |>
  select(-culture_shigella_positive,
         -tac_shigella_attributable,
         -culture_available,-tac_available,
         -positive_tac_or_culture,-tac_shigella_detected,
         -culture_total_serotypes,-tac_total_serotypes,
         -shigella_cat) |>
  mutate(culture_Flex = as.integer(rowSums(across(starts_with("culture_Flex"))) > 0),
         culture_biv = ifelse(culture_Flex2a == 1 |
                                culture_Sonnei == 1,1,0),
         culture_quad = ifelse(culture_Flex2a == 1 |
                                 culture_Flex3a == 1 |
                                 culture_Flex6 == 1 |
                                 culture_Sonnei == 1,1,0),
         culture_alt_quad = ifelse(culture_Flex1b == 1 |
                                     culture_Flex2a == 1 |
                                     culture_Flex3a == 1 |
                                     culture_Sonnei == 1,1,0),
         tac_Flex = as.integer(rowSums(across(starts_with("tac_Flex"))) > 0),
         tac_biv = ifelse(tac_Flex2a == 1 |
                            tac_Sonnei == 1,1,0),
         tac_quad = ifelse(tac_Flex2a == 1 |
                             tac_Flex3a == 1 |
                             tac_Flex6 == 1 |
                             tac_Sonnei == 1,1,0),
         tac_alt_quad = ifelse(tac_Flex1b == 1 |
                                 tac_Flex2a == 1 |
                                 tac_Flex3a == 1 |
                                 tac_Sonnei == 1,1,0)) |>
  select(pid,starts_with("culture"),starts_with("tac"))

# severity classifications ----
severe.df2 <- severe.df |>
  select(pid,
         dysentery,
         hosp_during_episode,
         gems_msd,
         gems_shig,
         mvs_classification,
         mvs_or_dysentery,
         clark_classification,
         maled_classification) |>
  mutate(watery = ifelse(dysentery==0,1,0),
         gems_lsd = ifelse(gems_msd=="Less-severe",1,0),
         gems_msd = ifelse(gems_msd=="Moderate-to-severe",1,0),
         gems_shig_mild = ifelse(gems_shig == "Mild",1,0),
         gems_shig_mod = ifelse(gems_shig == "Moderate",1,0),
         gems_shig_sev = ifelse(gems_shig == "Severe",1,0),
         mvs_mild = ifelse(mvs_classification == "Mild",1,0),
         mvs_mod = ifelse(mvs_classification == "Moderate",1,0),
         mvs_sev = ifelse(mvs_classification == "Severe",1,0),
         mvs_or_dysentery = ifelse(mvs_or_dysentery == "Moderate/Severe or Dysentery",1,0),
         clark_mild = ifelse(clark_classification == "Mild",1,0),
         clark_sev = ifelse(clark_classification == "Moderate to Severe",1,0),
         maled_nonsev = ifelse(maled_classification == "Non-Severe",1,0),
         maled_sev = ifelse(maled_classification == "Severe",1,0)) |>
  select(pid,
         dysentery,watery,
         hosp_during_episode,
         gems_lsd,gems_msd,
         gems_shig_mild,gems_shig_mod,gems_shig_sev,
         mvs_mild,mvs_mod,mvs_sev,
         mvs_or_dysentery,
         clark_mild,clark_sev,
         maled_nonsev,maled_sev)

# age groups ----
age.df <- anthro.df |>
  rename(age = enr_age_months) |>
  mutate(age6to8   = ifelse(age>=6  & age <9, 1,0),
         age9to11  = ifelse(age>=9  & age <12,1,0),
         age12to17 = ifelse(age>=12 & age <18,1,0),
         age18to23 = ifelse(age>=18 & age <24,1,0),
         age24to35 = ifelse(age>=24 & age <36,1,0)) |>
  select(-enroll_date,-age)

# months ----
# Step 1: Create the year, month, and month_year columns
month.df <- anthro.df |>
  mutate(
    year = year(enroll_date),
    month = month(enroll_date, label = TRUE),
    month_year = paste0(month, "_", year)
  ) |>
  mutate(month_year = as.factor(month_year))

# Step 2: Apply model.matrix() to create dummy variables for month_year
dummy_vars <- model.matrix(~ month_year - 1, data = month.df) |> as.data.frame()
colnames(dummy_vars) <- gsub("month_year", "", colnames(dummy_vars))

# Step 3: Combine the dummy variables with the original dataframe
month.df <- bind_cols(month.df, dummy_vars) |>
  select(-enroll_date,-enr_age_months,
         -year,-month,-month_year)

# assembiling all indicators ----
ind.df <- shigella.df2 |>
  full_join(severe.df2,by="pid") |>
  full_join(age.df,by="pid") |>
  full_join(month.df,by="pid")

# save indicator data ----
saveRDS(ind.df,here::here("data","indicators.RDS"))

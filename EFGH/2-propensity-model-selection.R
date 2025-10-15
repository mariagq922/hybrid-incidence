# load data and packages -----
pacman::p_load(dplyr,
               gtsummary,
               ggplot2,
               glmnet,
               gglasso,
               splines,
               tidymodels,
               gridExtra,
               hrbrthemes,
               ggthemes,
               foreach,
               doParallel,
               labelled)
# source('R/1-data-cleaning-formatting.R')
data.path <- c("...")
df.care <- readRDS(here::here("data","HUS_formatted.RDS"))
enr.df <- readRDS(here::here("data","cases.RDS"))

# format case data ----------

factor_yn <- function(x) {
  factor(x,levels = c(0,1),labels = c("No","Yes"))
}

factor_yndk <- function(x) {
  factor(x,levels = c(2,1),labels = c("No","Yes"))
}

## pull age and sex from screening dataset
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

# data for variable selection models ----
# exclude all missing data
# keep only variables to consider in model
df.care2 <- df.care %>% 
  select(-pop_hh_id,-wlthp_ga_loc,-pop_cluster_id,
         -starts_with("hus_diarrh_"),-starts_with("hus_care_"),
         -hus_care,
         # -hus_careseek_efgh,
         -hus_admitted,-hus_advice_hospt) %>% 
  mutate(hus_careseek_mad = ifelse(as.character(hus_careseek_mad) == "Yes",1,0))


df.care3 <- df.care2 %>% 
  select(# excluding subjective variables
          # distribution of these suggests they are measured v differently 
          # between cases and HUS
         -hus_sunken_eyes, -hus_wrinkled_skin, 
         -hus_nodrink, -hus_drinks, -hus_thirsty, 
         -hus_lethargy, -hus_irritable,
         # number of residents was not asked to cases
         -pop_num_residents, -pop_u5_num,
         # exclude wealth index in favor of wealth quinties (resolves positivity issues)
         -final_index
         ) %>% 
  mutate(hus_blood = ifelse(hus_blood == "Yes",1,0))

# site-stratified mean imputation for missing vars in HUS data ----
summary(df.care3)

# Filter columns with any missing data
missing_columns <- colnames(df.care3)[colSums(is.na(df.care3)) > 0]

# Subset the data frame to include only columns with missing data
missing <- df.care3[, c("pop_country",missing_columns)]

missing.ind <- missing[!complete.cases(missing),] 

missing <- missing %>% 
  group_by(pop_country) %>% 
  summarise_all(~sum(is.na(.)))
missing

df.care3 <- df.care3 %>% 
  group_by(pop_country) %>% 
  mutate(hus_fever = ifelse(hus_fever=="Yes",1,0)) %>% 
  mutate(hus_blood = ifelse(is.na(hus_blood), mean(hus_blood, na.rm = TRUE), hus_blood),
         hus_fever = ifelse(is.na(hus_fever), median(hus_fever, na.rm = TRUE), hus_fever),
         hus_stools = ifelse(is.na(hus_stools), median(hus_stools, na.rm = TRUE), hus_stools)) %>% 
  ungroup() %>% 
  group_by(pop_country,hus_vomit) %>% 
  mutate(hus_vomit_days = ifelse(is.na(hus_vomit_days), 
                                 median(hus_vomit_days, 
                                        na.rm = TRUE), hus_vomit_days),
         hus_vomit_times = ifelse(is.na(hus_vomit_times), 
                                  median(hus_vomit_times, 
                                         na.rm = TRUE), hus_vomit_times)) %>% 
  ungroup() %>% 
  group_by(pop_country,hus_fever) %>% 
  mutate(hus_fever_days = ifelse(is.na(hus_fever_days), 
                                 median(hus_fever_days, 
                                        na.rm = TRUE), hus_fever_days)) %>% 
  ungroup() 
summary(df.care3)

# HUS data to run in LASSO ----
df.select <- df.care3 %>% 
  select(-hus_fever,-hus_vomit) %>% 
  select(-hus_careseek_efgh)

# group lasso to keep categorical variables together ----

# Create a matrix of predictors, including all two-way interactions
x <- model.matrix(hus_careseek_mad ~ .^2, data = df.select)[, -1]
y <- as.numeric(df.select$hus_careseek_mad)

# specify groups
set.groups <- data.frame(v = names(as.data.frame(x))) 

# Split the character variable using ":"
split_data <- strsplit(set.groups$v, ":")

# Create two new variables based on the split
set.groups$v1 <- sapply(split_data, "[", 1)
set.groups$v2 <- sapply(split_data, "[", 2)

set.groups1 <- set.groups %>% 
  mutate(v1 = ifelse(grepl("pop_country",v1),substr(v1,1,11),v1),
         v2 = ifelse(grepl("pop_country",v2),substr(v2,1,11),v2)) %>% 
  mutate(v1 = ifelse(grepl("final_quintile",v1),substr(v1,1,14),v1),
         v2 = ifelse(grepl("final_quintile",v2),substr(v2,1,14),v2)) %>% 
  mutate(v1 = ifelse(grepl("cond_drink",v1),substr(v1,1,10),v1),
         v2 = ifelse(grepl("cond_drink",v2),substr(v2,1,10),v2)) %>% 
  mutate(v1 = ifelse(v1 %in% c("condWell/Alert",
                               "condRestless/Irritable",
                               "condLethargic or Unconscious"),substr(v1,1,4),v1),
         v2 = ifelse(v2 %in% c("condWell/Alert",
                               "condRestless/Irritable",
                               "condLethargic or Unconscious"),substr(v2,1,4),v2)) %>% 
  mutate(v3 = paste0(v1,":",v2)) %>% 
  mutate(v3 = ifelse(is.na(v2),"main terms",v3)) %>% 
  mutate(grp = as.numeric(factor(v3,levels = unique(v3))))

groups <- as.vector(set.groups1$grp)

# Setup parallelization
num_cores <- parallel::detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)

# cross-validated lasso with parallelization
set.seed(123)  # For reproducibility
lasso_grp <- cv.gglasso(x = x, y = y, nfolds = 10, group = groups)

# Stop the cluster after computation
stopCluster(cl)

# to run without parallelization
# lasso_grp <- cv.gglasso(x,y,nfolds = 10, group = groups)
summary(lasso_grp)

plot(lasso_grp)

# more regularization
pre=coef(lasso_grp$gglasso.fit,s=lasso_grp$lambda.1se)

coefs = as.matrix(pre) 
ix = which(abs(coefs[,1]) > 0)
length(ix) 

coefs[ix,1, drop=FALSE]

# less regularization
pre=coef(lasso_grp$gglasso.fit,s=lasso_grp$lambda.min)

coefs = as.matrix(pre) 
ix = which(abs(coefs[,1]) > 0)
length(ix) 

coefs[ix,1, drop=FALSE]

# rename variables across HUS and enrollment data to be the same ----
df.ps.hus <- df.care3 %>% 
  rename(age = pop_age,
         sex = pop_sex,
         country = pop_country,
         fever_days = hus_fever_days,
         vomit_days = hus_vomit_days,
         vomit_times = hus_vomit_times,
         stools = hus_stools,
         blood = hus_blood,
         #wealth_index = final_index,
         wealth_quintile = final_quintile
         ) %>% 
  # converting blood to numeric for mean imputation of missing data
  set_variable_labels(age = "Age",
                      sex = "Sex",
                      fever_days = "Number of days with fever",
                      vomit_days = "Number of days with vomiting",
                      vomit_times = "Number of times child vomited on day of most vomiting",
                      stools = "Number of loose stools on worst day of diarrhea",
                      blood = "Blood in stool",
                      wealth_quintile = "Wealth quintile",
                      country = "Country")

df.ps.case <- case.df %>% 
  rename(age = age_months,
         country = enroll_site,
         u5_num = enroll_ai_num_child,
         fever_days = enroll_diar_fever_days,
         vomit_days = enroll_diar_vom_days,
         vomit_times = enroll_diar_vom_num,
         stools = enroll_diar_loose_num,
         blood = enroll_diar_blood,
         wealth_index = final_index,
         wealth_quintile = final_quintile,
         cond = enroll_cond,
         cond_drink = enroll_cond_drink
         ) %>% 
  select(pid,age,sex,country,
         u5_num,
         fever_days,vomit_days,vomit_times,
         stools,blood,wealth_index,wealth_quintile,
         cond,cond_drink) %>% 
  # converting blood to numeric for mean imputation of missing data
  mutate(blood = ifelse(blood == "Yes",1,0)) %>% 
  set_variable_labels(age = "Age",
                      sex = "Sex",
                      u5_num = "Number <5yo in HH",
                      fever_days = "Number of days with fever",
                      vomit_days = "Number of days with vomiting",
                      vomit_times = "Number of times child vomited on day of most vomiting",
                      stools = "Number of loose stools on worst day of diarrhea",
                      blood = "Blood in stool",
                      wealth_index = "Wealth index",
                      wealth_quintile = "Wealth quintile",
                      country = "Country")

# site-stratified mean imputation for missing vars ----
summary(df.ps.case)

# Filter columns with any missing data
missing_columns <- colnames(df.ps.case)[colSums(is.na(df.ps.case)) > 0]

# Subset the data frame to include only columns with missing data
missing <- df.ps.case[, c("country","pid",missing_columns)]

missing.pid <- missing[!complete.cases(missing),] 

missing <- missing %>% 
  group_by(country) %>% 
  summarise_all(~sum(is.na(.)))
missing

df.ps.case2 <- df.ps.case %>% 
  left_join(case.df %>% select(pid,enroll_diar_vom,enroll_diar_fever),by = "pid") %>% 
  mutate(sex_num = ifelse(sex == "Female",2,1)) %>% 
  group_by(country) %>% 
  mutate(sex_num = ifelse(is.na(sex_num), median(sex_num, na.rm = TRUE), sex_num),
         age = ifelse(is.na(age), median(age, na.rm = TRUE), age),
         blood = ifelse(is.na(blood), mean(blood, na.rm = TRUE), blood)) %>% 
  mutate(sex = case_when(is.na(sex) & sex_num == 2 ~ "Female",
                         is.na(sex) & sex_num == 1 ~ "Male",
                         TRUE ~ sex)) %>% 
  ungroup() %>% 
  group_by(country,enroll_diar_vom) %>% 
  mutate(vomit_days = ifelse(is.na(vomit_days), median(vomit_days, na.rm = TRUE), vomit_days),
         vomit_times = ifelse(is.na(vomit_times), median(vomit_times, na.rm = TRUE), vomit_times)) %>% 
  ungroup() %>% 
  group_by(country,enroll_diar_fever) %>% 
  mutate(fever_days = ifelse(is.na(fever_days), median(fever_days, na.rm = TRUE), fever_days)) %>% 
  ungroup() %>% 
  select(-sex_num,-enroll_diar_vom,-enroll_diar_fever)
summary(df.ps.case2)

# check for no more missingness
df.ps.case2[!complete.cases(df.ps.case2),] 

df.ps.case <- df.ps.case2

# propensity scores in case data ----
m.hus <- glm(hus_careseek_mad ~ country +
               age +
               sex +
               fever_days +
               vomit_days +
               vomit_times +
               stools +
               blood +
               wealth_quintile +
               country*age +
               country*fever_days +
               country*vomit_days +
               country*vomit_times +
               country*stools +
               age*sex +
               age*fever_days +
               age*vomit_days +
               age*vomit_times +
               age*stools +
               age*wealth_quintile +
               fever_days*vomit_days +
               fever_days*vomit_times +
               fever_days*stools +
               fever_days*blood +
               fever_days*wealth_quintile +
               vomit_days*vomit_times +
               vomit_times*blood +
               stools*blood +
               stools*wealth_quintile ,
             data = df.ps.hus, family = binomial)

df.ps.case$ps <- predict(m.hus, newdata = df.ps.case, type = "response")

summary(df.ps.case$ps)

# generate weights for cases ----

# weights
df.ps.case$wt <- 1/df.ps.case$ps
summary(df.ps.case$wt)

# trimmed weights
quantile(df.ps.case$wt, 0.95)
df.ps.case <- df.ps.case %>% 
  group_by(country) %>% 
  mutate(wt_trim = if_else(wt > quantile(wt, .95),
                           quantile(wt, .95),
                           wt)) %>% 
  ungroup()
summary(df.ps.case$wt_trim)

# add ps and weights to hus data ----
df.ps.hus$ps <- predict(m.hus, newdata = df.ps.hus, type = "response")
df.ps.hus$wt <- 1/df.ps.hus$ps
df.ps.hus <- df.ps.hus %>% 
  group_by(country) %>% 
  mutate(wt_trim = if_else(wt > quantile(wt, .95),
                           quantile(wt, .95),
                           wt)) %>% 
  ungroup()
# save data ----
saveRDS(df.ps.case ,
        file = here::here("data","enrollment_ps_weights.Rds"))

saveRDS(df.ps.hus ,
        file = here::here("data","hus_ps_weights.Rds"))

saveRDS(df.ps.case %>% 
          select(pid,ps,wt,wt_trim),
        file = here::here("data","enrollment_ps_weights_20250408.Rds"))


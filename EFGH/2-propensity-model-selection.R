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
#
# Logistic-loss group lasso over all main effects and two-way interactions.
# Same method as the simulation pipeline
# (simulation/4a-propensity-model-selection/run_model_selection.R), except
# with 10-fold CV:
#   - y coded -1/1, as gglasso's logistic loss requires
#   - each model.matrix column mapped to its formula term by position (the
#     "assign" attribute), not by parsing column names
#   - every column standardized (gglasso doesn't do this itself)
#   - main-effects group unpenalized (pf = 0); main effects are always kept
# cv.gglasso is single-threaded: it never used the old doParallel cluster,
# so that setup has been removed.

# model.matrix() silently drops rows with NA, which would misalign x and y
stopifnot("df.select has missing values -- impute or drop them first" =
            !anyNA(df.select))

# Create a matrix of predictors, including all two-way interactions
tf <- terms(hus_careseek_mad ~ .^2, data = df.select)
term_labels <- attr(tf, "term.labels")  # e.g. "pop_age", "pop_country:pop_age"
term_order  <- attr(tf, "order")        # 1 = main effect, 2 = interaction

mm <- model.matrix(tf, data = df.select)
col_term_idx <- attr(mm, "assign")[-1]  # term index per column, intercept dropped
x <- mm[, -1, drop = FALSE]
col_terms <- term_labels[col_term_idx]  # formula term for every column of x

# Outcome coded -1/1 for gglasso's logistic loss
y_raw <- df.select$hus_careseek_mad
y01 <- if (is.factor(y_raw)) as.integer(y_raw) - 1L else as.integer(y_raw)
stopifnot("hus_careseek_mad must be binary (0/1) with both outcomes present" =
            setequal(unique(y01), c(0L, 1L)))
y <- ifelse(y01 == 1L, 1, -1)
stopifnot("x and y have different row counts" = nrow(x) == length(y))

# Standardize every column (mean 0, SD 1). Constant columns keep SD 1 so they
# center to zeros and never enter the model, without moving any columns.
x_center <- colMeans(x)
x_sd <- apply(x, 2, sd)
x_sd[x_sd == 0] <- 1
x <- scale(x, center = x_center, scale = x_sd)

# Groups: all main-effect columns form one group; each two-way interaction
# (with all of its dummy columns) forms its own group. model.matrix keeps each
# term's columns contiguous, so these ids are consecutive as gglasso requires.
group_label <- ifelse(term_order[col_term_idx] == 1, "main terms", col_terms)
groups <- as.integer(factor(group_label, levels = unique(group_label)))
stopifnot("group ids must be consecutive (each group's columns contiguous)" =
            !is.unsorted(groups) && all(diff(groups) %in% c(0L, 1L)))

# Penalty weights: default sqrt(group size), but 0 for the main-effects group
# (they're forced into the propensity model anyway)
pf <- sqrt(as.numeric(table(groups)))
pf[unique(group_label) == "main terms"] <- 0

# cross-validated group lasso, logistic loss, lambda chosen by CV deviance
set.seed(123)  # For reproducibility
lasso_grp <- cv.gglasso(x = x, y = y, group = groups, nfolds = 10,
                        loss = "logit", pred.loss = "loss", pf = pf)
summary(lasso_grp)
lasso_grp$lambda.min
lasso_grp$lambda.1se

plot(lasso_grp)

# Selected coefficients (back-transformed to the original column scale) and
# the formula terms they belong to, at a given lambda
selected_at <- function(cv_fit, s) {
  coefs <- as.matrix(coef(cv_fit$gglasso.fit, s = s))
  coefs_no_int <- coefs[rownames(coefs) != "(Intercept)", 1, drop = FALSE]
  stopifnot("coefficient rows don't line up with the columns of x" =
              nrow(coefs_no_int) == ncol(x) &&
              (is.null(rownames(coefs_no_int)) ||
                 identical(rownames(coefs_no_int), colnames(x))))
  ix <- which(abs(coefs_no_int[, 1]) > 0)
  list(coefs = coefs_no_int[ix, 1, drop = FALSE] / x_sd[ix],
       terms = unique(col_terms[ix]))
}

# more regularization
sel_1se <- selected_at(lasso_grp, lasso_grp$lambda.1se)
setdiff(sel_1se$terms, term_labels[term_order == 1])  # interactions selected
sel_1se$coefs

# less regularization -- used for the propensity model below, as in the
# simulations
sel_min <- selected_at(lasso_grp, lasso_grp$lambda.min)
setdiff(sel_min$terms, term_labels[term_order == 1])  # interactions selected
sel_min$coefs

# Propensity-model formula: every main effect + interactions selected at
# lambda.min, renamed to the analysis variable names used in df.ps.hus /
# df.ps.case (see the rename below)
var_rename <- c(pop_age         = "age",
                pop_sex         = "sex",
                pop_country     = "country",
                hus_fever_days  = "fever_days",
                hus_vomit_days  = "vomit_days",
                hus_vomit_times = "vomit_times",
                hus_stools      = "stools",
                hus_blood       = "blood",
                final_quintile  = "wealth_quintile")

rename_term <- function(term) {
  parts <- strsplit(term, ":", fixed = TRUE)[[1]]
  unmapped <- setdiff(parts, names(var_rename))
  if (length(unmapped) > 0) {
    stop("No analysis name for: ", paste(unmapped, collapse = ", "),
         " -- add it to var_rename")
  }
  paste(var_rename[parts], collapse = ":")
}

ps_terms <- unique(c(term_labels[term_order == 1], sel_min$terms))
ps_formula <- reformulate(vapply(ps_terms, rename_term, character(1),
                                 USE.NAMES = FALSE),
                          response = "hus_careseek_mad")
ps_formula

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
# Logistic model with the lasso-selected formula (all main effects +
# interactions selected at lambda.min above)
m.hus <- glm(ps_formula, data = df.ps.hus, family = binomial)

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


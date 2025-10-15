# load libraries ----
pacman::p_load(dplyr,
               tidyr,
               ggplot2,
               openxlsx)

# load data ----
counts.df1 <- readRDS(here::here("simulation","clean data","avg_counts.Rds")) %>% 
  mutate(cases = "Average", careseek = "Average")
inc.df1 <- readRDS(here::here("simulation","clean data","avg_inc.Rds")) %>% 
  mutate(cases = "Average", careseek = "Average")
counts.df2 <- readRDS(here::here("simulation","clean data","lo_case_counts.Rds")) %>% 
  mutate(cases = "Low", careseek = "Average")
inc.df2 <- readRDS(here::here("simulation","clean data","lo_case_inc.Rds")) %>% 
  mutate(cases = "Low", careseek = "Average")
counts.df3 <- readRDS(here::here("simulation","clean data","hi_case_counts.Rds")) %>% 
  mutate(cases = "High", careseek = "Average")
inc.df3 <- readRDS(here::here("simulation","clean data","hi_case_inc.Rds")) %>% 
  mutate(cases = "High", careseek = "Average")
counts.df4 <- readRDS(here::here("simulation","clean data","lo_care_counts.Rds")) %>% 
  mutate(cases = "Average", careseek = "Low")
inc.df4 <- readRDS(here::here("simulation","clean data","lo_care_inc.Rds")) %>% 
  mutate(cases = "Average", careseek = "Low")
counts.df5 <- readRDS(here::here("simulation","clean data","hi_care_counts.Rds")) %>% 
  mutate(cases = "Average", careseek = "High")
inc.df5 <- readRDS(here::here("simulation","clean data","hi_care_inc.Rds")) %>% 
  mutate(cases = "Average", careseek = "High")

# join data ----
counts.df <- counts.df1 %>% 
  add_row(counts.df2) %>% 
  add_row(counts.df3) %>% 
  add_row(counts.df4) %>% 
  add_row(counts.df5) 

inc.df <- inc.df1 %>% 
  add_row(inc.df2) %>% 
  add_row(inc.df3) %>% 
  add_row(inc.df4) %>% 
  add_row(inc.df5) 

rm(list = setdiff(ls(), c("counts.df","inc.df")))

# Figure: True vs observed incidence rates and confidence intervals ----
inc.df2 <- inc.df %>% 
  filter(result_type == "incidence",
         type %in% c("Boot. perc. (trim wt. 95%)","Boot. Wald (trim wt. 95%)",
                     "M-estimation","Monte Carlo (normal)")) %>%
  mutate(scenario = paste0(cases," cases,\n",careseek," careseeking")) %>% 
  mutate(ci_upper = ifelse(ci_upper > 100, 100,
                           ci_upper),
         type = factor(type, levels = c("M-estimation",
                                        "Boot. perc. (trim wt. 95%)",
                                        "Boot. Wald (trim wt. 95%)",
                                        "Monte Carlo (normal)"),
                       labels = c("M-estimation",
                                  "Bootstrap percentile",
                                  "Bootstrap Wald",
                                  "Monte Carlo"))) %>% 
  group_by(cases,careseek,inc_type,type) %>% 
  arrange(cases,careseek,inc_type,type,est) %>% 
  mutate(sim2 = row_number())

ggplot(inc.df2, 
       aes(y = sim2, x = est, color = inc_type)) +
  geom_point(size = 0.1,alpha = 0.3) +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper, color = inc_type), 
                alpha = 0.1) +
  scale_x_log10() +  # Apply log scale to x-axis
  coord_cartesian(xlim = c(0.3, 75)) +  # Set limits without filtering data
  paletteer::scale_color_paletteer_d("MetBrewer::Kandinsky")+
  facet_grid(scenario ~ type, scales = "free_x") +
  labs(y = 'Simulation', x = 'Incidence per 100 person-years',
       color = "Incidence type") +
  theme_bw() +
  theme(axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(),
        legend.position = "bottom") 

ggsave(here::here("simulation", "figures", "all_inc.png"), 
       height = 8, width = 8)


# Tables: Assessing coverage, precision, and bias ----
coverage <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  mutate(cov = ifelse(ci_lower_diff < 0 & ci_upper_diff > 0,1,0)) %>% 
  group_by(cases,careseek,type,inc_type) %>% 
  summarise(cov = mean(cov)) %>% 
  mutate(cov = paste0(sprintf("%.0f", 100*cov),"%")) %>% 
  pivot_wider(names_from = "type",values_from = "cov") %>% 
  select(cases,careseek,inc_type,
         `M-estimation`,`Boot. perc. (trim wt. 95%)`,
         `Boot. Wald (trim wt. 95%)`,`Monte Carlo (normal)`)

#coverage for cases and denominator
coverage.num <- inc.df %>% 
  filter(result_type != "incidence") %>% 
  mutate(cov = ifelse(ci_lower_diff < 0 & ci_upper_diff > 0,1,0)) %>% 
  rename(num_type = inc_type) %>% 
  group_by(cases,careseek,type,num_type) %>% 
  summarise(cov = mean(cov)) %>% 
  mutate(cov = paste0(sprintf("%.0f", 100*cov),"%")) %>% 
  pivot_wider(names_from = "type",values_from = "cov") %>% 
  select(cases,careseek,num_type,
         `M-estimation`,
         `Boot. perc. (trim wt. 95%)`,
         `Boot. Wald (trim wt. 95%)`)

precision <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  mutate(width = ci_upper - ci_lower) %>% 
  group_by(cases,careseek,type,inc_type) %>% 
  summarise(median.width = median(width),
            width.25 = quantile(width,probs = 0.25),
            width.75 = quantile(width,probs = 0.75)) %>% 
  mutate(width = paste0(sprintf("%.2f", median.width), " (IQR: ",
                        sprintf("%.2f", width.25), "-", sprintf("%.2f", width.75), ")")) %>% 
  select(-median.width,-width.25,-width.75) %>% 
  pivot_wider(names_from = "type",values_from = "width") %>% 
  select(cases,careseek,inc_type,
         `M-estimation`,`Boot. perc. (trim wt. 95%)`,
         `Boot. Wald (trim wt. 95%)`,`Monte Carlo (normal)`)

mse <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  mutate(
    # Back-transform CIs to log scale
    ci_lower_log = log(ci_lower),
    ci_upper_log = log(ci_upper),
    
    # Standard error on log scale
    se_log = (ci_upper_log - ci_lower_log) / (2 * 1.96),
    
    # Delta method to estimate variance on original scale
    se_original = est * se_log,                 # SE on original scale
    variance = se_original^2          # Variance on original scale
  ) %>% 
  group_by(sim,cases,careseek,type,inc_type) %>%
  summarise(
    # Weighted MSE for each simulation
    wmse = sum((1 / variance) * (true_est - est)^2) / sum(1 / variance),
    .groups = "drop"
  ) %>% 
  group_by(cases,careseek,type,inc_type) %>%
  summarise(
    # Summary of WMSE across simulations (mean and confidence intervals)
    mean_wmse = mean(wmse),
    ci_lower = quantile(wmse, probs = 0.025),
    ci_upper = quantile(wmse, probs = 0.975)
  )  %>% 
  mutate(wmse = paste0(
    sprintf("%.2f",mean_wmse), " (95% CI: ",
    sprintf("%.2f",ci_lower), "-",
    sprintf("%.2f",ci_upper), ")"
  )) %>% 
  select(cases,careseek,type,inc_type,wmse) %>% 
  pivot_wider(names_from = "type",values_from = "wmse") %>% 
  select(cases,careseek,inc_type,
         `M-estimation`,`Boot. perc. (trim wt. 95%)`,
         `Boot. Wald (trim wt. 95%)`,`Monte Carlo (normal)`)
  
bias <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  filter(type == "Boot. perc. (trim wt. 95%)") %>% 
  rename(num_type = inc_type) %>% 
  group_by(cases, careseek, num_type) %>% 
  summarise(
    true.inc.mean = mean(true_est),
    true.inc.min = min(true_est),
    true.inc.max = max(true_est),
    obs.inc.mean = mean(est),
    obs.inc.min = min(est),
    obs.inc.max = max(est),
    bias.mean = mean((est-true_est)/true_est),
    bias.sd = sd((est-true_est)/true_est),
    n = n(),  # Count the number of observations
    bias.lower = bias.mean - 1.96 * (bias.sd / sqrt(n)),  # Lower 95% CI
    bias.upper = bias.mean + 1.96 * (bias.sd / sqrt(n)),  # Upper 95% CI
    .groups = "drop"
  ) %>% 
  mutate(bias2 = paste0(
    sprintf("%.2f",bias.mean*100), "%\n(95% CI: ",
    sprintf("%.2f",bias.lower*100), ", ",
    sprintf("%.2f",bias.upper*100), ")"
  ),
  true.inc = paste0(sprintf("%.2f",true.inc.mean), " (",
                    sprintf("%.2f",true.inc.min), "-",
                    sprintf("%.2f",true.inc.max), ")"),
  obs.inc = paste0(sprintf("%.2f",obs.inc.mean), " (",
                   sprintf("%.2f",obs.inc.min), "-",
                   sprintf("%.2f",obs.inc.max), ")")) %>% 
  select(cases,careseek,num_type,true.inc,obs.inc,bias2)

bias.num <- inc.df %>% 
  filter(result_type != "incidence") %>% 
  filter(type == "Boot. perc. (trim wt. 95%)") %>% 
  group_by(cases, careseek, inc_type) %>% 
  summarise(
    true.inc.mean = mean(true_est),
    true.inc.min = min(true_est),
    true.inc.max = max(true_est),
    obs.inc.mean = mean(est),
    obs.inc.min = min(est),
    obs.inc.max = max(est),
    bias.mean = mean((est-true_est)/true_est),
    bias.sd = sd((est-true_est)/true_est),
    n = n(),  # Count the number of observations
    bias.lower = bias.mean - 1.96 * (bias.sd / sqrt(n)),  # Lower 95% CI
    bias.upper = bias.mean + 1.96 * (bias.sd / sqrt(n)),  # Upper 95% CI
    .groups = "drop"
  ) %>% 
  mutate(bias2 = paste0(
    sprintf("%.2f",bias.mean*100), "%\n(95% CI: ",
    sprintf("%.2f",bias.lower*100), ", ",
    sprintf("%.2f",bias.upper*100), ")"
  ),
  true.inc = paste0(sprintf("%.2f",true.inc.mean), " (",
                    sprintf("%.2f",true.inc.min), "-",
                    sprintf("%.2f",true.inc.max), ")"),
  obs.inc = paste0(sprintf("%.2f",obs.inc.mean), " (",
                   sprintf("%.2f",obs.inc.min), "-",
                   sprintf("%.2f",obs.inc.max), ")")) %>% 
  select(cases,careseek,inc_type,true.inc,obs.inc,bias2)

bias.sens <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  filter(type %in% c("Bootstrap percentile",
                     "Boot. perc. (trim wt. 99%)",
                     "Boot. perc. (trim wt. 95%)",
                     "Boot. perc. (HC %)") &
         inc_type == "Total") %>% 
  mutate(type = factor(type,
                       levels = c("Bootstrap percentile",
                                  "Boot. perc. (trim wt. 99%)",
                                  "Boot. perc. (trim wt. 95%)",
                                  "Boot. perc. (HC %)"),
                       labels = c("PS weights",
                                  "PS weights trimmed at 99%",
                                  "PS weights trimmed at 95%",
                                  "Marginal care seeking %"))) %>% 
  group_by(cases, careseek, type) %>% 
  summarise(
    true.inc.mean = mean(true_est),
    true.inc.min = min(true_est),
    true.inc.max = max(true_est),
    obs.inc.mean = mean(est),
    obs.inc.min = min(est),
    obs.inc.max = max(est),
    bias.mean = mean((est-true_est)/true_est),
    bias.sd = sd((est-true_est)/true_est),
    n = n(),  # Count the number of observations
    bias.lower = bias.mean - 1.96 * (bias.sd / sqrt(n)),  # Lower 95% CI
    bias.upper = bias.mean + 1.96 * (bias.sd / sqrt(n)),  # Upper 95% CI
    .groups = "drop"
  ) %>% 
  mutate(bias2 = paste0(
    sprintf("%.2f",bias.mean*100), "%\n(95% CI: ",
    sprintf("%.2f",bias.lower*100), ", ",
    sprintf("%.2f",bias.upper*100), ")"
  ),
  true.inc = paste0(sprintf("%.2f",true.inc.mean), "\n(",
                    sprintf("%.2f",true.inc.min), "-",
                    sprintf("%.2f",true.inc.max), ")"),
  obs.inc = paste0(sprintf("%.2f",obs.inc.mean), "\n(",
                   sprintf("%.2f",obs.inc.min), "-",
                   sprintf("%.2f",obs.inc.max), ")")) %>% 
  select(cases,careseek,type,true.inc,obs.inc,bias2)

coverage.sens.perc <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  filter(type %in% c("Bootstrap percentile",
                     "Boot. perc. (trim wt. 99%)",
                     "Boot. perc. (trim wt. 95%)",
                     "Boot. perc. (HC %)") &
           inc_type == "Total") %>% 
  mutate(type = factor(type,
                       levels = c("Bootstrap percentile",
                                  "Boot. perc. (trim wt. 99%)",
                                  "Boot. perc. (trim wt. 95%)",
                                  "Boot. perc. (HC %)"),
                       labels = c("PS weights",
                                  "PS weights trimmed at 99%",
                                  "PS weights trimmed at 95%",
                                  "Marginal care seeking %"))) %>% 
  mutate(cov.perc = ifelse(ci_lower_diff < 0 & ci_upper_diff > 0,1,0)) %>% 
  group_by(cases,careseek,type) %>% 
  summarise(cov.perc = mean(cov.perc)) %>% 
  mutate(cov.perc = paste0(sprintf("%.0f", 100*cov.perc),"%")) 

precision.sens.perc <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  filter(type %in% c("Bootstrap percentile",
                     "Boot. perc. (trim wt. 99%)",
                     "Boot. perc. (trim wt. 95%)",
                     "Boot. perc. (HC %)") &
           inc_type == "Total") %>% 
  mutate(type = factor(type,
                       levels = c("Bootstrap percentile",
                                  "Boot. perc. (trim wt. 99%)",
                                  "Boot. perc. (trim wt. 95%)",
                                  "Boot. perc. (HC %)"),
                       labels = c("PS weights",
                                  "PS weights trimmed at 99%",
                                  "PS weights trimmed at 95%",
                                  "Marginal care seeking %"))) %>% 
  mutate(width = ci_upper - ci_lower) %>% 
  # mutate(cc = paste0(cases,"-",careseek)) %>% 
  group_by(cases,careseek,type) %>% 
  summarise(median.width = median(width),
            width.25 = quantile(width,probs = 0.25),
            width.75 = quantile(width,probs = 0.75)) %>% 
  mutate(width.perc = paste0(sprintf("%.2f", median.width), "\n(IQR: ",
                        sprintf("%.2f", width.25), "-", sprintf("%.2f", width.75), ")")) %>% 
  select(-median.width,-width.25,-width.75) 

coverage.sens.wald <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  filter(type %in% c("Bootstrap Wald",
                     "Boot. Wald (trim wt. 99%)",
                     "Boot. Wald (trim wt. 95%)",
                     "Boot. Wald (HC %)") &
           inc_type == "Total") %>% 
  mutate(type = factor(type,
                       levels = c("Bootstrap Wald",
                                  "Boot. Wald (trim wt. 99%)",
                                  "Boot. Wald (trim wt. 95%)",
                                  "Boot. Wald (HC %)"),
                       labels = c("PS weights",
                                  "PS weights trimmed at 99%",
                                  "PS weights trimmed at 95%",
                                  "Marginal care seeking %"))) %>% 
  mutate(cov.wald = ifelse(ci_lower_diff < 0 & ci_upper_diff > 0,1,0)) %>% 
  group_by(cases,careseek,type) %>% 
  summarise(cov.wald = mean(cov.wald)) %>% 
  mutate(cov.wald = paste0(sprintf("%.0f", 100*cov.wald),"%")) 

precision.sens.wald <- inc.df %>% 
  filter(result_type == "incidence") %>% 
  filter(type %in% c("Bootstrap Wald",
                     "Boot. Wald (trim wt. 99%)",
                     "Boot. Wald (trim wt. 95%)",
                     "Boot. Wald (HC %)") &
           inc_type == "Total") %>% 
  mutate(type = factor(type,
                       levels = c("Bootstrap Wald",
                                  "Boot. Wald (trim wt. 99%)",
                                  "Boot. Wald (trim wt. 95%)",
                                  "Boot. Wald (HC %)"),
                       labels = c("PS weights",
                                  "PS weights trimmed at 99%",
                                  "PS weights trimmed at 95%",
                                  "Marginal care seeking %"))) %>% 
  mutate(width = ci_upper - ci_lower) %>% 
  # mutate(cc = paste0(cases,"-",careseek)) %>% 
  group_by(cases,careseek,type) %>% 
  summarise(median.width = median(width),
            width.25 = quantile(width,probs = 0.25),
            width.75 = quantile(width,probs = 0.75)) %>% 
  mutate(width.wald = paste0(sprintf("%.2f", median.width), "\n(IQR: ",
                             sprintf("%.2f", width.25), "-", sprintf("%.2f", width.75), ")")) %>% 
  select(-median.width,-width.25,-width.75) 

all.sens <- bias.sens %>% 
  left_join(coverage.sens.perc, by = c("cases","careseek","type")) %>% 
  left_join(precision.sens.perc, by = c("cases","careseek","type")) %>% 
  left_join(coverage.sens.wald, by = c("cases","careseek","type")) %>% 
  left_join(precision.sens.wald, by = c("cases","careseek","type")) 

# save tables to excel ----
wb <- createWorkbook()
addWorksheet(wb, "Coverage")
writeData(wb, "Coverage", coverage)
addWorksheet(wb, "Precision")
writeData(wb, "Precision", precision)
addWorksheet(wb, "MSE")
writeData(wb, "MSE", mse)
addWorksheet(wb, "Bias")
writeData(wb, "Bias", bias)
addWorksheet(wb, "PS Sens")
writeData(wb, "PS Sens", all.sens)

saveWorkbook(wb, here::here("simulation","tables",
                            paste0("covg_precision_",Sys.Date(),".xlsx")), 
             overwrite = TRUE)

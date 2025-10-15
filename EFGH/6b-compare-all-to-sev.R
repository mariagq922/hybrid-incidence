# load data and packages -----
pacman::p_load(dplyr,
               tidyr,
               ggplot2,
               paletteer)
all.df <- readRDS(here::here("output","boot_all_agegrps_2025-04-08.RDS"))
sev.df <- readRDS(here::here("output","boot_severity_subsets_2025-04-08.RDS")) 

# filter and join data ----
all.df <- all.df %>% 
  filter(tac_culture == "tac" &
           agegrp == "6-35 months" & 
           inc_type %in% c("efgh","overall") &
           country != "Total") %>% 
  select(country,inc_type,est,wald_cis_lower,wald_cis_upper) %>% 
  mutate(outcome = "All diarrhea")

sev.df <- sev.df %>% 
  filter(tac_culture == "tac" &
           sevgrp == "gems_msd" & 
           inc_type %in% c("efgh","overall") &
           country != "Total") %>% 
  select(country,inc_type,est,wald_cis_lower,wald_cis_upper) %>% 
  mutate(outcome = "MSD")

df <- all.df %>% 
  add_row(sev.df) %>% 
  mutate(inc_type = factor(inc_type,levels = c("efgh","overall"),
                           labels = c("Cases who\nsought care",
                                      "All cases")),
         est = unlist(est))

# plot ---
ggplot(data = df, mapping = aes(x = inc_type, y = est, color = country, group = country)) +
  geom_point(size = 1.5, position = position_dodge(0.5)) +
  geom_line(position = position_dodge(0.5)) +  # Add dodge for alignment
  geom_errorbar(aes(ymin = wald_cis_lower, ymax = wald_cis_upper),
                width = 0.2, position = position_dodge(0.5)) +
  facet_grid(country ~ outcome, scales = "free")+
  theme_bw()+
  labs(x = "Incidence type",
       y = "Cases per 100 person-years",
       color = "Country")
ggsave(here::here("plots","methods_compare_all_vs_msd.jpg"),
       height = 8, width = 5)

# ratio ----
df.ratio <- all.df %>% 
  add_row(sev.df) %>% 
  mutate(est = unlist(est)) %>% 
  select(-starts_with("wald")) %>% 
  pivot_wider(names_from = "inc_type", values_from = "est") %>% 
  mutate(ratio = overall/efgh) %>% 
  mutate(p.inc = ratio - 1)

ggplot(data = df.ratio, mapping = aes(x = outcome, y = p.inc, color = country,
                                      group = country))+
  geom_point(size = 1.5) +
  geom_line()+
  scale_y_continuous(labels = scales::percent_format(),
                     breaks = seq(0,8,by=1))+
  theme_bw()+
  labs(x = "",y = "% increase in incidence after\nadjusting for healthcare seeking",
         color = "Country")
ggsave(here::here("plots","methods_all_vs_msd_perc_increase.jpg"),
       height = 5, width = 4)

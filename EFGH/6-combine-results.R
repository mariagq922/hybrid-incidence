# load data and packages -----
pacman::p_load(dplyr,
               tidyr,
               ggplot2,
               paletteer,
               patchwork)
geex.df <- readRDS(here::here("output","methods manuscript","geex_ci_results_trim.RDS"))
boot.trim.df <- readRDS(here::here("output","methods manuscript","boot_trim_results.RDS")) 
mcnorm.df <- readRDS(here::here("output","methods manuscript","mc_norm_results_trim.RDS")) 

# clean & join data ----
boot.df <- boot.trim.df %>% 
  mutate(inc_type = factor(inc_type,
                           levels = c("crude","enroll","efgh","overall"),
                           labels = c("Enrolled in study",
                                      "Sought care at\nstudy facilities",
                                      "Sought care",
                                      "Total"))) 

boot.perc <- boot.df %>% 
  select(-starts_with("wald")) %>% 
  rename(ci_lower = perc_cis_lower,
         ci_upper = perc_cis_upper) %>% 
  mutate(type = "Bootstrap percentile",
         est = unlist(est))

boot.wald <- boot.df %>% 
  select(-starts_with("perc")) %>% 
  rename(ci_lower = wald_cis_lower,
         ci_upper = wald_cis_upper) %>% 
  mutate(est = as.numeric(est),
         type = "Bootstrap Wald",
         est = unlist(est))

geex.ci <- geex.df %>% 
  mutate(type = "M-estimation")

mc.norm.ci <- mcnorm.df %>% 
  mutate(type = "Monte Carlo",
         inc_type = factor(inc_type,
                           levels = c("crude","enroll","efgh","overall"),
                           labels = c("Enrolled in study",
                                      "Sought care at\nstudy facilities",
                                      "Sought care",
                                      "Total")))

ci.df <- boot.wald %>% 
  add_row(boot.perc) %>% 
  add_row(geex.ci) %>% 
  add_row(mc.norm.ci) %>% 
  mutate(type = factor(type, levels = c("M-estimation",
                                        "Bootstrap percentile",
                                        "Bootstrap Wald",
                                        "Monte Carlo")),
         inc_type = factor(inc_type,
                           levels = c("Enrolled in study",
                                      "Sought care at\nstudy facilities",
                                      "Sought care",
                                      "Total"),
                           labels = c("Enrolled\nin study",
                                      "Sought care at\nstudy facilities",
                                      "Sought care",
                                      "Total"))) 

# figure all estimates log scale ----
ggplot(ci.df, aes(x = inc_type, y = est, color = type))+
  geom_point(size = 1.5, position = position_dodge(0.5)) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper, x = inc_type,
                    color = type), 
                width = 0.2, position = position_dodge(0.5))+
  facet_wrap(vars(country),ncol = 3)+
  paletteer::scale_color_paletteer_d("ButterflyColors::historis_acheronta")+
  scale_y_log10() +
  theme_bw()+
  labs(x = "Incidence type",y = "Shigella diarrhea per 100 person-years",
       color = "Variance method")+
  theme(legend.position = "inside", 
        legend.position.inside = c(0.8,0.1),
        axis.text.x = element_text(angle = 45, hjust = 1))  
ggsave(here::here("plots","methods_inc_CI_compare_log.jpg"), height = 8, width = 8)

# CI width table ----
width.df <- ci.df %>% 
  mutate(w = ci_upper - ci_lower) %>% 
  select(inc_type,country,est,w,type) %>% 
  mutate(inc_type = factor(inc_type,
                           levels = c("Enrolled\nin study",
                                      "Sought care at\nstudy facilities",
                                      "Sought care",
                                      "Total")),
         type = as.character(type),
         est = round(est,2),
         w = round(w,2)) %>% 
  pivot_wider(names_from = type,values_from = w) %>% 
  arrange(inc_type, country) 

write.csv(width.df,here::here("output","methods manuscript","ci_widths_efgh.csv"),
          row.names = FALSE)
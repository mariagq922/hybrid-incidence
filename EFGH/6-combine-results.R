# load data and packages -----
pacman::p_load(dplyr, tidyr, ggplot2, paletteer, patchwork)
geex.df <- readRDS(here::here(
     "output",
     "methods manuscript",
     "geex_ci_results_trim.RDS"
))
# boot.df <- readRDS(here::here("output","methods manuscript","boot_results.RDS"))
boot.trim.df <- readRDS(here::here(
     "output",
     "methods manuscript",
     "boot_trim_results.RDS"
))
mcnorm.df <- readRDS(here::here(
     "output",
     "methods manuscript",
     "mc_norm_results_trim.RDS"
))
# mcbeta.df <- readRDS(here::here("output","methods manuscript","mc_beta_results.RDS"))

# clean & join data ----
boot.df <- boot.trim.df %>%
     mutate(
          inc_type = factor(
               inc_type,
               levels = c("crude", "enroll", "efgh", "overall"),
               labels = c(
                    "Enrolled in study",
                    "Sought care at\nstudy facilities",
                    "Sought care",
                    "Total"
               )
          )
     )

boot.perc <- boot.df %>%
     select(-starts_with("wald")) %>%
     rename(ci_lower = perc_cis_lower, ci_upper = perc_cis_upper) %>%
     mutate(type = "Bootstrap percentile", est = unlist(est))

boot.wald <- boot.df %>%
     select(-starts_with("perc")) %>%
     rename(ci_lower = wald_cis_lower, ci_upper = wald_cis_upper) %>%
     mutate(est = as.numeric(est), type = "Bootstrap Wald", est = unlist(est))

geex.ci <- geex.df %>%
     mutate(type = "M-estimation")

mc.norm.ci <- mcnorm.df %>%
     mutate(
          type = "Monte Carlo",
          inc_type = factor(
               inc_type,
               levels = c("crude", "enroll", "efgh", "overall"),
               labels = c(
                    "Enrolled in study",
                    "Sought care at\nstudy facilities",
                    "Sought care",
                    "Total"
               )
          )
     )

# mc.beta.ci <- mcbeta.df %>%
#   mutate(type = "Monte Carlo (beta)",
#          inc_type = factor(inc_type,
#                            levels = c("crude","enroll","overall"),
#                            labels = c("Enrolled in study",
#                                       "Sought care at\nstudy facilities",
#                                       "Total")))

ci.df <- boot.wald %>%
     add_row(boot.perc) %>%
     add_row(geex.ci) %>%
     add_row(mc.norm.ci) %>%
     # add_row(mc.beta.ci)
     mutate(
          type = factor(
               type,
               levels = c(
                    "M-estimation",
                    "Bootstrap percentile",
                    "Bootstrap Wald",
                    "Monte Carlo"
               )
          ),
          inc_type = factor(
               inc_type,
               levels = c(
                    "Enrolled in study",
                    "Sought care at\nstudy facilities",
                    "Sought care",
                    "Total"
               ),
               labels = c(
                    "Enrolled\nin study",
                    "Sought care at\nstudy facilities",
                    "Sought care",
                    "Total"
               )
          )
     )

# boot.trim.df <- boot.trim.df %>%
#   mutate(inc_type = factor(inc_type,
#                            levels = c("crude","enroll","overall"),
#                            labels = c("Enrolled in study",
#                                       "Sought care at\nstudy facilities",
#                                       "Total")))
#
# boot.trim.perc <- boot.trim.df %>%
#   select(-starts_with("wald")) %>%
#   rename(ci_lower = perc_cis_lower,
#          ci_upper = perc_cis_upper) %>%
#   mutate(type = "Boot. perc. 95% trim",
#          est = unlist(est))
#
# boot.trim.wald <- boot.trim.df %>%
#   select(-starts_with("perc")) %>%
#   rename(ci_lower = wald_cis_lower,
#          ci_upper = wald_cis_upper) %>%
#   mutate(est = as.numeric(est),
#          type = "Boot. Wald 95% trim",
#          est = unlist(est))
#
# wt.df <- boot.wald %>%
#   add_row(boot.perc) %>%
#   add_row(boot.trim.wald) %>%
#   add_row(boot.trim.perc) %>%
#   filter(inc_type == "Total") %>%
#   mutate(type = factor(type, levels = c("Bootstrap percentile",
#                                         "Bootstrap Wald",
#                                         "Boot. perc. 95% trim",
#                                         "Boot. Wald 95% trim")))

# figure all estimates ----
ggplot(ci.df, aes(x = inc_type, y = est, color = type)) +
     geom_point(size = 1.5, position = position_dodge(0.5)) +
     geom_errorbar(
          aes(ymin = ci_lower, ymax = ci_upper, x = inc_type, color = type),
          width = 0.2,
          position = position_dodge(0.5)
     ) +
     facet_wrap(vars(country), ncol = 4, scales = "free") +
     paletteer::scale_color_paletteer_d("ButterflyColors::historis_acheronta") +
     theme_bw() +
     labs(
          x = "Incidence type",
          y = "Shigella diarrhea per 100 person-years",
          color = "Variance method"
     ) +
     theme(
          legend.position = "inside",
          legend.position.inside = c(0.9, 0.2),
          axis.text.x = element_text(angle = 45, hjust = 1)
     )
ggsave(
     here::here("plots", "methods_inc_CI_compare.jpg"),
     height = 6,
     width = 10
)

# figure all estimates log scale ----
ggplot(ci.df, aes(x = inc_type, y = est, color = type)) +
     geom_point(size = 1.5, position = position_dodge(0.5)) +
     geom_errorbar(
          aes(ymin = ci_lower, ymax = ci_upper, x = inc_type, color = type),
          width = 0.2,
          position = position_dodge(0.5)
     ) +
     facet_wrap(vars(country), ncol = 3) +
     paletteer::scale_color_paletteer_d("ButterflyColors::historis_acheronta") +
     scale_y_log10() +
     theme_bw() +
     labs(
          x = "Incidence type",
          y = "Shigella diarrhea per 100 person-years",
          color = "Variance method"
     ) +
     theme(
          legend.position = "inside",
          legend.position.inside = c(0.8, 0.1),
          axis.text.x = element_text(angle = 45, hjust = 1)
     )
ggsave(
     here::here("plots", "methods_inc_CI_compare_log.jpg"),
     height = 8,
     width = 8
)

# separate panels by incidence type ----
p1 <- ggplot(
     ci.df %>% filter(inc_type == "Enrolled\nin study"),
     aes(x = inc_type, y = est, color = type)
) +
     geom_point(size = 1.5, position = position_dodge(0.5)) +
     geom_errorbar(
          aes(ymin = ci_lower, ymax = ci_upper, x = inc_type, color = type),
          width = 0.2,
          position = position_dodge(0.5)
     ) +
     facet_wrap(vars(country), ncol = 1, scales = "free_y") +
     paletteer::scale_color_paletteer_d("ButterflyColors::historis_acheronta") +
     theme_bw() +
     labs(
          x = "Incidence type",
          y = "Shigella diarrhea per 100 person-years",
          color = "Variance method"
     ) +
     theme(legend.position = "right", axis.title.x = element_blank())

p2 <- ggplot(
     ci.df %>% filter(inc_type == "Sought care"),
     aes(x = inc_type, y = est, color = type)
) +
     geom_point(size = 1.5, position = position_dodge(0.5)) +
     geom_errorbar(
          aes(ymin = ci_lower, ymax = ci_upper, x = inc_type, color = type),
          width = 0.2,
          position = position_dodge(0.5)
     ) +
     facet_wrap(vars(country), ncol = 1, scales = "free_y") +
     paletteer::scale_color_paletteer_d("ButterflyColors::historis_acheronta") +
     theme_bw() +
     labs(
          x = "Incidence type",
          y = "Shigella diarrhea per 100 person-years",
          color = "Variance method"
     ) +
     theme(
          legend.position = "right",
          axis.title.y = element_blank(),
          axis.title.x = element_blank()
     )

p3 <- ggplot(
     ci.df %>% filter(inc_type == "Sought care at\nstudy facilities"),
     aes(x = inc_type, y = est, color = type)
) +
     geom_point(size = 1.5, position = position_dodge(0.5)) +
     geom_errorbar(
          aes(ymin = ci_lower, ymax = ci_upper, x = inc_type, color = type),
          width = 0.2,
          position = position_dodge(0.5)
     ) +
     facet_wrap(vars(country), ncol = 1, scales = "free_y") +
     paletteer::scale_color_paletteer_d("ButterflyColors::historis_acheronta") +
     theme_bw() +
     labs(
          x = "Incidence type",
          y = "Shigella diarrhea per 100 person-years",
          color = "Variance method"
     ) +
     theme(
          legend.position = "right",
          axis.title.y = element_blank(),
          axis.title.x = element_blank()
     )

p4 <- ggplot(
     ci.df %>% filter(inc_type == "Total"),
     aes(x = inc_type, y = est, color = type)
) +
     geom_point(size = 1.5, position = position_dodge(0.5)) +
     geom_errorbar(
          aes(ymin = ci_lower, ymax = ci_upper, x = inc_type, color = type),
          width = 0.2,
          position = position_dodge(0.5)
     ) +
     facet_wrap(vars(country), ncol = 1, scales = "free_y") +
     paletteer::scale_color_paletteer_d("ButterflyColors::historis_acheronta") +
     theme_bw() +
     labs(
          x = "Incidence type",
          y = "Shigella diarrhea per 100 person-years",
          color = "Variance method"
     ) +
     theme(
          legend.position = "right",
          axis.title.y = element_blank(),
          axis.title.x = element_blank()
     )

# Combine plots with patchwork
combined_plot <- (p1 | p2 | p3 | p4) +
     plot_layout(guides = "collect") &
     theme(legend.position = "right")

# Display the plot
print(combined_plot)

ggsave(
     here::here("plots", "methods_inc_CI_split_panels.jpg"),
     height = 10,
     width = 8
)

# CI width table ----
width.df <- ci.df %>%
     mutate(w = ci_upper - ci_lower) %>%
     select(inc_type, country, est, w, type) %>%
     mutate(
          inc_type = factor(
               inc_type,
               levels = c(
                    "Enrolled\nin study",
                    "Sought care at\nstudy facilities",
                    "Sought care",
                    "Total"
               )
          ),
          type = as.character(type),
          est = round(est, 2),
          w = round(w, 2)
     ) %>%
     pivot_wider(names_from = type, values_from = w) %>%
     arrange(inc_type, country)

write.csv(
     width.df,
     here::here("output", "methods manuscript", "ci_widths_efgh.csv"),
     row.names = FALSE
)


# figure total incidence only ----
ggplot(
     ci.df %>%
          filter(inc_type == "Total"),
     aes(x = country, y = est, color = type)
) +
     geom_point(size = 1.5, position = position_dodge(0.5)) +
     geom_errorbar(
          aes(ymin = ci_lower, ymax = ci_upper, x = country, color = type),
          width = 0.2,
          position = position_dodge(0.5)
     ) +
     scale_y_continuous(breaks = seq(0, 80, by = 10)) +
     paletteer::scale_color_paletteer_d("waRhol::skull_76_2") +
     theme_bw() +
     labs(
          x = "Country",
          y = "Shigella diarrhea per 100 person-years",
          color = "Variance method"
     ) +
     theme(legend.position = "bottom")
ggsave(
     here::here("plots", "methods_inc_CI_compare_total.jpg"),
     height = 4,
     width = 7
)

# figure total incidence only (slightly modfied for ASTMH) ----
ggplot(
     ci.df %>%
          filter(inc_type == "Total"),
     aes(x = country, y = est, color = type)
) +
     geom_point(size = 1.5, position = position_dodge(0.5)) +
     geom_errorbar(
          aes(ymin = ci_lower, ymax = ci_upper, x = country, color = type),
          width = 0.2,
          position = position_dodge(0.5)
     ) +
     scale_y_continuous(breaks = seq(0, 80, by = 10)) +
     paletteer::scale_color_paletteer_d("waRhol::skull_76_2") +
     theme_bw() +
     labs(
          x = "Country",
          y = "Shigella diarrhea\nper 100 person-years",
          color = "Uncertainty method"
     ) +
     theme(legend.position = "right")
ggsave(
     here::here("plots", "methods_inc_CI_compare_total2.jpg"),
     height = 3,
     width = 6
)

# # compare using trimmed weights ----
# ggplot(wt.df, aes(x = inc_type, y = est, color = type))+
#   geom_point(size = 1.5, position = position_dodge(0.5)) +
#   geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper, x = inc_type,
#                     color = type),
#                 width = 0.2, position = position_dodge(0.5))+
#   facet_wrap(vars(country),ncol = 3, scales = "free")+
#   paletteer::scale_color_paletteer_d("ButterflyColors::historis_acheronta")+
#   theme_bw()+
#   labs(x = "Incidence type",y = "Shigella diarrhea per 100 person-years",
#        color = "Variance method")+
#   theme(legend.position = "inside",
#         legend.position.inside = c(0.8,0.1))
# ggsave(here::here("plots","methods_inc_wt_compare.jpg"), height = 8, width = 8)

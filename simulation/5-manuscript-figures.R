# ==============================================================================
# 5c-manuscript-figures.R
#
# Manuscript figures built from the cleaned simulation results. Borrows from
# 5a-plot_bias_by_hc_adjustment.R and 5b-plot-uncertainty.R.
#
#   Figure 1 (figure1_bias):     bias in total incidence by HC adjustment
#        - drops the 99% and 95% truncation approaches
#        - average-case-count scenarios only; color = care-seeking level
#        - facet rows: gems_msd; facet cols: hc_adjustment_cat
#   Figure 2 (figure2_coverage): CI coverage (Total incidence), main terms PS
#        model w/ CV truncation only; x = scenario; facet rows = gems_msd;
#        fill = CI method; shaded 94-96% band, y-axis 60-100%
#   Figure 3 (figure3_width):    CI width, same filter/layout as figure 2
#   Figure 4 (figure4_coverage_vs_width): coverage vs. median CI width, same
#        subset as figures 2-3, one point per scenario x method
#   Figure 7 (figure7_all_vs_msd_perc_increase): real-data % increase in
#        incidence after adjusting for healthcare seeking (Total vs. Sought
#        care), All diarrhea vs. MSD; main terms PS w/ CV truncation, same
#        real-data input as figure 5 (adapted from 6b-compare-all-to-sev.R)
#
# Inputs  (simulation/clean data/):
#   bootstrap_inc_all_scenarios.Rds
#   uncertainty_summary_all_scenarios.Rds
#   uncertainty_by_sim_all_scenarios.Rds
# Figures 5 and 7 input: output/methods manuscript/clean data/bootstrap_inc_clean.Rds
# Outputs (simulation/figures/manuscript/): PNGs, each saved right after it is made
# ==============================================================================

library(dplyr)
library(ggplot2)
library(here)

fig_dir <- here::here("simulation", "figures", "manuscript")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

save_fig <- function(p, name, width, height) {
  path <- file.path(fig_dir, paste0(name, ".png"))
  ggsave(path, p, width = width, height = height, dpi = 300)
  message("Saved ", path)
}

save_fig_pdf <- function(p, name, width, height) {
  path <- file.path(fig_dir, paste0(name, ".pdf"))
  ggsave(path, p, width = width, height = height, device = "pdf")
  message("Saved ", path)
}

# color-blind friendly (Okabe-Ito) palette for the uncertainty methods, shared
# by figures 2-4 and 6. Defined up here (not inside the figures 2-4 setup) so
# figure 6 still works when run on its own.
method_values <- c("Bootstrap percentile" = "#E69F00",
                   "Bootstrap Wald"       = "#56B4E9",
                   "M-estimation"         = "#009E73",
                   "Monte Carlo"          = "#CC79A7")

# ==============================================================================
# Figure 1: bias by HC adjustment approach
# ==============================================================================
all_results <- readRDS(here::here("simulation", "clean data", "bootstrap_inc_all_scenarios.Rds"))

plot_df <- all_results %>%
  filter(result_type == "incidence",
         inc_type == "Total",
         ci_kind == "Percentile",
         grepl("^Average cases", scenario),                  # average case counts only
         !grepl("99%|95%", hc_adjustment))                   # drop 99th/95th truncation

# median +/- IQR of bias across sims (robust to the few sims with huge weights)
bias_summary <- plot_df %>%
  group_by(scenario, hc_adjustment, hc_adjustment_cat, gems_msd) %>%
  summarise(
    bias.median = median(bias, na.rm = TRUE),
    bias.lower  = quantile(bias, 0.25, na.rm = TRUE),
    bias.upper  = quantile(bias, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    careseek_level = case_when(
      grepl("average care seeking$", scenario)              ~ "Average",
      grepl("high care seeking$", scenario)                 ~ "High",
      grepl("low care seeking$", scenario)                  ~ "Low",
      grepl("high-interaction care seeking$", scenario)     ~ "Interaction"
    ),
    careseek_level = factor(careseek_level,
                            levels = c("High", "Average", "Low", "Interaction"))
  ) |> 
  filter(hc_adjustment_cat != "True PS model")

p1 <- ggplot(bias_summary,
             aes(x = hc_adjustment, y = bias.median, color = careseek_level)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(aes(ymin = bias.lower, ymax = bias.upper),
                  position = position_dodge(width = 0.7), size = 0.4, fatten = 3) +
  facet_grid(rows = vars(gems_msd), cols = vars(hc_adjustment_cat),
             scales = "free_x", space = "free_x") +
  # display label: "(trunc. CV)" -> "(truncated)", then wrap
  scale_x_discrete(labels = function(x) {
    x <- sub("(trunc. CV)", "(truncated)", x, fixed = TRUE)
    stringr::str_wrap(x, width = 20)   # adjust width to taste
  }) +
  scale_y_continuous(labels = scales::percent) +
  scale_color_viridis_d(option = "D", end = 0.85) +
  coord_cartesian(ylim = c(-0.10, 0.30)) +
  labs(x = "Healthcare-seeking adjustment approach",
       y = "Bias (median, IQR)",
       color = "Care seeking level") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),  # no rotation
        strip.text.y = element_text(angle = 0),
        legend.position = "bottom")

save_fig(p1, "figure1_bias", width = 7, height = 6)
save_fig_pdf(p1, "Figure2", width = 7, height = 6)

# ==============================================================================
# Shared setup for figures 2-4: main terms PS model, CV truncation only
# ==============================================================================
summary_df <- readRDS(here::here("simulation", "clean data", "uncertainty_summary_all_scenarios.Rds"))
by_sim_df  <- readRDS(here::here("simulation", "clean data", "uncertainty_by_sim_all_scenarios.Rds"))

keep_main_cv <- function(df) {
  df %>%
    filter(inc_type == "Total",
           hc_adjustment_cat == "Main terms PS model",
           hc_adjustment == "PS weights (trunc. CV)")
}

# parse the scenario label into case-count level and care-seeking level, with
# factor levels set so scenarios order by cases first, then care seeking
add_scenario_levels <- function(df) {
  df %>%
    mutate(
      cases_level = case_when(
        grepl("^Average cases", scenario) ~ "Average",
        grepl("^High cases", scenario)    ~ "High",
        grepl("^Low cases", scenario)     ~ "Low"
      ),
      careseek_level = case_when(
        grepl("average care seeking$", scenario)           ~ "Average",
        grepl("high care seeking$", scenario)              ~ "High",
        grepl("low care seeking$", scenario)               ~ "Low",
        grepl("high-interaction care seeking$", scenario)  ~ "Interaction"
      ),
      cases_level    = factor(cases_level, levels = c("High", "Average", "Low")),
      careseek_level = factor(careseek_level,
                              levels = c("High", "Average", "Low", "Interaction"))
    )
}

# figures 2-4 exclude the "Interaction" care-seeking scenario
drop_interaction <- function(df) {
  df %>%
    filter(careseek_level != "Interaction") %>%
    mutate(careseek_level = droplevels(careseek_level))
}

cov_df   <- keep_main_cv(summary_df) %>% add_scenario_levels() %>% drop_interaction()
width_df <- keep_main_cv(by_sim_df)  %>% add_scenario_levels() %>% drop_interaction()

stopifnot("unparsed scenario labels" = !anyNA(cov_df$cases_level) && !anyNA(cov_df$careseek_level))

stopifnot("no rows left after filtering to main terms PS / trunc. CV" = nrow(cov_df) > 0)

method_fill  <- scale_fill_manual(name = "Uncertainty method", values = method_values)
method_color <- scale_color_manual(name = "Uncertainty method", values = method_values)

my_theme <- theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(angle = 0),
        panel.grid.minor = element_blank())

x_scen <- scale_x_discrete(labels = scales::label_wrap(18))

# ==============================================================================
# Figure 2: coverage
# ==============================================================================
p2 <- ggplot(cov_df, aes(x = careseek_level, y = coverage, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.94, ymax = 0.96,
           fill = "grey40", alpha = 0.25) +          # 94-96% band
  geom_hline(yintercept = 0.95, linetype = "dashed") +
  scale_y_continuous(breaks = seq(0.75, 1, 0.05),
                     labels = scales::label_percent(accuracy = 1)) +
  coord_cartesian(ylim = c(0.75, 1)) +
  method_fill +
  facet_grid(rows = vars(gems_msd), cols = vars(cases_level),
             scales = "free_x", space = "free_x",
             labeller = labeller(cases_level = function(x) paste(x, "cases"))) +
  labs(x = "Healthcare-seeking level", y = "Coverage of 95% CI or SI") +
  my_theme +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

save_fig(p2, "figure2_coverage", width = 7, height = 6)
save_fig_pdf(p2, "Figure3", width = 7, height = 6)

# ==============================================================================
# Figure 3: width
# ==============================================================================
# facet_wrap (not facet_grid) so the y-axis can differ in every panel, not just
# every row. Panels fill row-wise: gems_msd varies slowest, so with nrow = 2 the
# rows are All diarrhea / MSD and the columns are High / Average / Low cases.
width_plot_df <- width_df %>%
  mutate(panel = paste0(gems_msd, ": ", cases_level, " cases"),
         panel = factor(panel, levels = unique(panel[order(gems_msd, cases_level)])))

p3 <- ggplot(width_plot_df, aes(x = careseek_level, y = width, fill = method)) +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.7,
               outlier.size = 0.5, linewidth = 0.3) +
  method_fill +
  facet_wrap(vars(panel), nrow = n_distinct(width_plot_df$gems_msd),
             scales = "free") +
  labs(x = "Healthcare-seeking level", y = "CI or SI width") +
  my_theme +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

save_fig(p3, "figure3_width", width = 7, height = 6)
save_fig_pdf(p3, "Figure4", width = 7, height = 6)

# ==============================================================================
# Figure 4: coverage vs. median CI width
# One point per scenario x method (within gems_msd), same subset as figs 2-3.
# Shape = case-count level, parsed from the scenario label.
# ==============================================================================
median_width <- width_df %>%
  group_by(scenario, gems_msd, method) %>%
  summarise(median_width = median(width, na.rm = TRUE), .groups = "drop")

cov_width_df <- cov_df %>%
  select(scenario, gems_msd, method, coverage) %>%
  inner_join(median_width, by = c("scenario", "gems_msd", "method")) %>%
  add_scenario_levels()

p4 <- ggplot(cov_width_df,
             aes(x = median_width, y = coverage, color = method, shape = careseek_level)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.94, ymax = 0.96,
           fill = "grey40", alpha = 0.25) +
  geom_hline(yintercept = 0.95, linetype = "dashed") +
  geom_point(size = 3, alpha = 0.7) +
  scale_y_continuous(breaks = seq(0.75, 1, 0.05),
                     labels = scales::label_percent(accuracy = 1)) +
  coord_cartesian(ylim = c(0.75, 1)) +
  method_color +
  facet_grid(rows = vars(gems_msd), cols = vars(cases_level), scales = "free_x",
             labeller = labeller(cases_level = function(x) paste(x, "cases"))) +
  labs(x = "Median CI or SI width", y = "Coverage of 95% CI or SI", shape = "Healthcare-seeking level") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        legend.box = "vertical",   # stack the color and shape legends
        strip.text.y = element_text(angle = 0),
        panel.grid.minor = element_blank())

save_fig(p4, "figure4_coverage_vs_width", width = 10, height = 6)

# ==============================================================================
# Figure 5: real-data overall incidence (Wald bootstrap CIs) by HC
# adjustment approach, country (rows) x gems_msd (columns). Same as
# incidence_overall_by_hc_adjustment.png from 4c-viz-boot-hc-adjust-results.R,
# minus the 99% and 95% truncation approaches, with a different
# color-blind-friendly palette (Okabe-Ito) than figure 1's viridis.
# Input: output/methods manuscript/clean data/bootstrap_inc_clean.Rds
# ==============================================================================
real_path <- here::here("output", "methods manuscript", "clean data",
                        "bootstrap_inc_clean.Rds")
if (!file.exists(real_path)) {
  stop("Missing ", real_path, " -- run 4b-clean-bootstrap-hc-adjust-results.R first.")
}
real_results <- readRDS(real_path)

# approaches kept (99%/95% truncation dropped), prefixed by PS model type so
# same-named approaches ("PS weights") stay distinct on the x-axis
hc_adjustment_levels <- c(
  "Marginal care seeking %", "Care seeking % by age group", "Care seeking % by age group and wealth",
  "Main terms PS weights", "Main terms PS weights (truncated)",
  "Interaction PS weights", "Interaction PS weights (truncated)"
)

fig5_data <- real_results %>%
  filter(result_type == "incidence",
         inc_type == "Total",
         ci_kind == "Wald",
         !grepl("99%|95%", hc_adjustment)) %>%
  mutate(
    hc_adjustment = case_when(
      hc_adjustment_cat == "Marginal or stratified %" ~ as.character(hc_adjustment),
      hc_adjustment_cat == "Main terms PS model"      ~ paste0("Main terms ", hc_adjustment),
      hc_adjustment_cat == "Interaction PS model"     ~ paste0("Interaction ", hc_adjustment)
    ),
    hc_adjustment = sub("(trunc. CV)", "(truncated)", hc_adjustment, fixed = TRUE),
    hc_adjustment = factor(hc_adjustment, levels = hc_adjustment_levels),
    country = as.character(country),
    country = case_when(country == "Bangladesh" ~ "Bangladesh\n(22% healthcare-seeking)",
                        country == "Kenya"      ~ "Kenya\n(30% healthcare-seeking)",
                        country == "Malawi"     ~ "Malawi\n(49% healthcare-seeking)",
                        country == "Mali"       ~ "Mali\n(16% healthcare-seeking)",
                        country == "Pakistan"   ~ "Pakistan\n(55% healthcare-seeking)",
                        country == "Peru"       ~ "Peru\n(21% healthcare-seeking)",
                        country == "The Gambia" ~ "The Gambia\n(38% healthcare-seeking)"),
    country = factor(country, levels = c("Pakistan\n(55% healthcare-seeking)", 
                                         "Malawi\n(49% healthcare-seeking)", 
                                         "The Gambia\n(38% healthcare-seeking)",
                                         "Kenya\n(30% healthcare-seeking)", 
                                         "Bangladesh\n(22% healthcare-seeking)", 
                                         "Peru\n(21% healthcare-seeking)",
                                         "Mali\n(16% healthcare-seeking)"))
  )

stopifnot("unmatched hc_adjustment labels in figure 5 data" = !anyNA(fig5_data$hc_adjustment),
          "unmatched country labels in figure 5 data" = !anyNA(fig5_data$country))

# reference line per country x outcome: point estimate under the main terms PS
# model with CV truncation
ref_df <- fig5_data %>%
  filter(hc_adjustment == "Main terms PS weights (truncated)") %>%
  distinct(country, gems_msd, ref_est = est)

stopifnot("expected one reference estimate per country x gems_msd" =
            nrow(ref_df) == nrow(distinct(ref_df, country, gems_msd)))

p5 <- ggplot(fig5_data, aes(x = hc_adjustment, y = est, color = hc_adjustment_cat)) +
  geom_hline(data = ref_df, aes(yintercept = ref_est),
             linetype = "dashed", color = "grey30") +
  geom_pointrange(aes(ymin = ci_lower, ymax = ci_upper),
                  size = 0.4, linewidth = 0.6) +
  facet_grid(rows = vars(country), cols = vars(gems_msd), scales = "free_y") +
  # wrap long x labels so the angled left-most label doesn't run off the figure
  scale_x_discrete(labels = scales::label_wrap(25)) +
  # Okabe-Ito (blue, vermillion, bluish green)
  scale_color_manual(values = c("#0072B2", "#D55E00", "#009E73")) +
  labs(x = "Healthcare-seeking adjustment approach", y = "Incidence (per 100 person-years)",
       color = "Adjustment category") +
  theme_bw(base_size = 11) +
  # 90-degree labels: hjust = 1 pushes the end of the text up against the axis,
  # vjust = 0.5 centers each label under its tick (the default vjust = 1 is
  # what made them look offset)
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(angle = 0),
        legend.position = "bottom",
        panel.grid.minor = element_blank(),
        plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 20))

save_fig(p5, "figure5_efgh_hc_adjust", width = 9, height = 9)

# ==============================================================================
# Figure 6: real-data uncertainty method comparison for Total incidence, by
# country (log y-axis), with all diarrhea vs. MSD on the x-axis. Borrowed from
# the "figure all estimates log scale" block of 6-combine-results.R, with:
#   - Total incidence only, main terms PS model w/ CV truncation
#   - the same method colors as figures 2-4 (Okabe-Ito)
#   - % healthcare-seeking in each country label, as in figure 5
# Inputs (output/methods manuscript/): boot_all_results.RDS,
#   geex_ci_results_cv_trim.RDS, mc_norm_results_cv_trim.RDS
# ==============================================================================
res_dir <- here::here("output", "methods manuscript")

geex_df <- readRDS(file.path(res_dir, "geex_ci_results_cv_trim.RDS"))
boot_df <- readRDS(file.path(res_dir, "boot_all_results.RDS"))
mc_df   <- readRDS(file.path(res_dir, "mc_norm_results_cv_trim.RDS"))

# Per input file:
#  1. incidence results only (if the file has a result_type column)
#  2. Total incidence only ("overall" in the raw bootstrap/MC files, "Total"
#     once labeled -- both spellings are accepted), using the main terms PS
#     model w/ CV truncation (if the file has an hc_adjustment column)
#  3. drop the adjustment column and collapse repeated rows to unique rows
keep_total_main_cv <- function(df) {
  if ("result_type" %in% names(df)) {
    df <- filter(df, result_type == "incidence")
  }
  df <- filter(df, as.character(inc_type) %in% c("overall", "Total"))
  if ("hc_adjustment" %in% names(df)) {
    df <- df %>%
      filter(hc_adjustment == "ps_weight_trunc_cv") %>%
      select(-hc_adjustment)
  } else {
    message("Figure 6: no hc_adjustment column found in one input; using it as-is.")
  }
  stopifnot("no rows left after filtering to Total / main terms PS / trunc. CV" = nrow(df) > 0)
  distinct(df)
}

boot_df <- keep_total_main_cv(boot_df)

boot_perc <- boot_df %>%
  select(-starts_with("wald")) %>%
  rename(ci_lower = perc_cis_lower, ci_upper = perc_cis_upper) %>%
  mutate(type = "Bootstrap percentile", est = as.numeric(unlist(est)))

boot_wald <- boot_df %>%
  select(-starts_with("perc")) %>%
  rename(ci_lower = wald_cis_lower, ci_upper = wald_cis_upper) %>%
  mutate(type = "Bootstrap Wald", est = as.numeric(unlist(est)))

geex_ci <- keep_total_main_cv(geex_df) %>% mutate(type = "M-estimation")

mc_ci <- keep_total_main_cv(mc_df) %>% mutate(type = "Monte Carlo")

country_labels <- c(
  "Pakistan"   = "Pakistan\n(55% healthcare-seeking)",
  "Malawi"     = "Malawi\n(49% healthcare-seeking)",
  "The Gambia" = "The Gambia\n(38% healthcare-seeking)",
  "Kenya"      = "Kenya\n(30% healthcare-seeking)",
  "Bangladesh" = "Bangladesh\n(22% healthcare-seeking)",
  "Peru"       = "Peru\n(21% healthcare-seeking)",
  "Mali"       = "Mali\n(16% healthcare-seeking)"
)

fig6_data <- bind_rows(
  boot_wald %>% mutate(gems_msd = as.character(gems_msd)),
  boot_perc %>% mutate(gems_msd = as.character(gems_msd)),
  geex_ci   %>% mutate(gems_msd = as.character(gems_msd)),
  mc_ci     %>% mutate(gems_msd = as.character(gems_msd))
) %>%
  mutate(
    type = factor(type, levels = names(method_values)),
    # outcome is coded 0 = All diarrhea, 1 = MSD (already-labeled values are kept)
    gems_msd = case_when(gems_msd %in% c("0", "All diarrhea") ~ "All diarrhea",
                         gems_msd %in% c("1", "MSD")          ~ "MSD"),
    gems_msd = factor(gems_msd, levels = c("All diarrhea", "MSD")),
    country = factor(unname(country_labels[as.character(country)]),
                     levels = unname(country_labels))
  )

stopifnot("unmatched country labels in figure 6 data" = !anyNA(fig6_data$country),
          "gems_msd has missing values in figure 6 data" = !anyNA(fig6_data$gems_msd))

# sanity check: should be exactly one row per country x outcome x method
dup_check <- fig6_data %>% count(country, gems_msd, type) %>% filter(n > 1)
if (nrow(dup_check) > 0) {
  warning("Figure 6: ", nrow(dup_check), " country x outcome x method ",
          "combinations still have more than one row. Inspect `dup_check`.")
}

p6 <- ggplot(fig6_data, aes(x = gems_msd, y = est, color = type)) +
  geom_point(size = 1.5, position = position_dodge(0.5)) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                width = 0.2, position = position_dodge(0.5)) +
  facet_wrap(vars(country), ncol = 3) +
  scale_color_manual(name = "Uncertainty method", values = method_values) +
  scale_y_log10() +
  theme_bw() +
  labs(x = "Outcome",
       y = "Shigella diarrhea per 100 person-years") +
  theme(legend.position = "inside",
          legend.position.inside = c(0.8, 0.1))

save_fig(p6, "figure6_efgh_uncertainty", width = 6, height = 6)
save_fig_pdf(p6, "Figure6", width = 6, height = 6)

# ==============================================================================
# Figure 7: % increase in incidence after adjusting for healthcare seeking,
# All diarrhea vs. MSD, by country. Same plot as methods_all_vs_msd_perc_increase
# from 6b-compare-all-to-sev.R, but built from the real-data results used in
# figure 5 (`real_results`), main terms PS model w/ CV truncation.
# Ratio = Total incidence / Sought care incidence; % increase = ratio - 1.
# ==============================================================================
fig7_data <- real_results %>%
  filter(result_type == "incidence",
         ci_kind == "Wald",
         # Sought care rows have no HC adjustment (hc_adjustment is NA), so the
         # adjustment filter only applies to the Total rows
         (as.character(inc_type) == "Sought care" |
            (as.character(inc_type) == "Total" &
               hc_adjustment_cat == "Main terms PS model" &
               hc_adjustment == "PS weights (trunc. CV)"))) %>%
  mutate(inc_type = as.character(inc_type),
         est = as.numeric(unlist(est))) %>%
  distinct(country, gems_msd, inc_type, est) %>%
  tidyr::pivot_wider(names_from = "inc_type", values_from = "est") %>%
  mutate(ratio = Total / `Sought care`,
         p.inc = ratio - 1,
         gems_msd = factor(as.character(gems_msd), levels = c("All diarrhea", "MSD")),
         # same country order as figures 5-6 (descending healthcare seeking)
         country = factor(as.character(country), levels = names(country_labels)))

stopifnot("no rows for Sought care / Total in figure 7 data" = nrow(fig7_data) > 0,
          "unmatched country or outcome labels in figure 7 data" =
            !anyNA(fig7_data$country) && !anyNA(fig7_data$gems_msd),
          "expected one row per country x outcome in figure 7 data" =
            nrow(fig7_data) == nrow(distinct(fig7_data, country, gems_msd)),
          "missing Sought care or Total estimate in figure 7 data" = !anyNA(fig7_data$ratio))

p7 <- ggplot(fig7_data, aes(x = gems_msd, y = p.inc, color = country, group = country)) +
  geom_point(size = 1.5) +
  geom_line() +
  scale_y_continuous(labels = scales::percent_format(),
                     breaks = scales::breaks_width(1)) +   # a break every 100%
  # legend labels show % healthcare seeking (same text as figures 5-6, on one line)
  scale_color_discrete(labels = function(x) gsub("\n", " ", country_labels[x])) +
  theme_bw() +
  labs(x = "",
       y = "% increase in incidence after\nadjusting for healthcare seeking",
       color = "Country")

save_fig(p7, "figure7_all_vs_msd_perc_increase", width = 6.5, height = 5)
save_fig_pdf(p7, "Figure5", width = 6, height = 5)

# ==============================================================================
# 3-m-estimation.R
#
# M-estimation (geex) confidence intervals on the REAL data. Updated from
# 3-m-estimation.R to match run_mestimation.R (simulation version):
#   - healthcare-seeking adjustment uses the MAIN-TERMS propensity score model
#     (age, sex, fever_days, vomit_days, vomit_times, stools, blood, wealth
#     quintile, country; no interactions) -- same model as 4a-bootstrap-ps-wt-sens.R
#     with CROSS-VALIDATED truncation (Ju, Schwab & van der Laan 2019, sec 3.1)
#   - every incidence is estimated for all diarrhea (gems_msd = 0) AND
#     GEMS moderate-to-severe diarrhea (gems_msd = 1)
#   - the CV truncation cutoffs are FIXED (computed once from the whole data,
#     not differentiated in the estimating equations)
#
# Real-data specifics kept from 3-m-estimation.R: results per country (7 sites),
# 1/p.tac TAC weighting, age-group subsetting, area model weighted by `area`.
#
# Output (here::here("output", "methods manuscript")):
#   geex_results_cv_trim.RDS     all roots / SEs / Wald limits
#   geex_ci_results_cv_trim.RDS  incidence (per 100 py) + 95% CIs
#   runtimes.csv                 (appended)
# ==============================================================================

pacman::p_load(dplyr,
               tidyr,
               tibble,
               stringr,
               geex)

df.m <- readRDS(here::here("data", "m-estim-data.Rds"))
set.seed(2938475)

out_dir <- here::here("output", "methods manuscript")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot("gems_msd column not found in m-estim-data.Rds" = "gems_msd" %in% names(df.m))

################################################################################
############# SUBSETTING THE DATA ##############################################
################################################################################

# STEP 1: subset denominator ----
## Choose between all ages (6-35 months) or a finer age group
## Options include: 6-8 months, 9-11 months, 12-17 months, 18-23 months, 24-35 months

select.age <- "6-35 months" ## EDIT THIS ONLY
min.age <- as.numeric(sub("-.*", "", select.age))
max.age <- as.numeric(sub(".*-(\\d+).*", "\\1", select.age))

df.m <- df.m %>%
  filter(hus == 1 |
           (case == 1 & (age >= min.age & age < max.age + 1)) |
           (pop == 1 & agegroup == select.age)) %>%
  select(-agegroup)

# STEP 2: Make dataset for TAC positives & add clustering ID ----
df.tac <- df.m %>%
  filter(pop == 1 |
           hus == 1 |
           (case == 1 & tac_pos == 1)) %>%
  mutate(country.num = as.numeric(country),
         id2 = ifelse(case == 1,
                      id + 90000,
                      id + (country.num * 10000)))

country_levels <- c("Bangladesh", "Kenya", "Malawi", "Mali",
                    "Pakistan", "Peru", "The Gambia")
country_cols <- paste0("country", gsub(" ", "", country_levels))
stopifnot("country dummy columns missing" = all(country_cols %in% names(df.tac)))
n_c <- length(country_levels)

################################################################################
############# MODELS ###########################################################
################################################################################

# MAIN-TERMS propensity for healthcare seeking -- identical to
# ps_formula_main in 4a-bootstrap-ps-wt-sens.R (main effects only, no interactions)
mestim_reg <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia +
  age +
  sex +
  fever_days +
  vomit_days +
  vomit_times +
  stools +
  blood +
  wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5

# healthcare seeking at EFGH (numerator and denominator)
efgh_denom_reg <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru + countryTheGambia
efgh_num_reg <- hus_careseek_efgh ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru + countryTheGambia

# proportion area enumerated
area_reg <- cluster_complete ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru + countryTheGambia

################################################################################
############# CV-SELECTED TRUNCATION (fixed cutoffs) ###########################
################################################################################

# CV-based adaptive PS truncation (Ju, Schwab & van der Laan 2019, sec 3.1;
# DOI: 10.1177/0962280218774817) -- identical to 4a-bootstrap-ps-wt-sens.R.
# Selects the truncation quantile gamma minimizing the V-fold cross-validated
# negative log-likelihood of the PS model (fit on hus == 1 data). repeats > 1
# averages the loss surface over independent fold splits before taking argmin.
select_gamma_cv <- function(ps_formula, data, gammas = seq(0.90, 1, by = 0.01),
                            V = 5, repeats = 10, direction = c("lower", "upper")) {

  direction <- match.arg(direction)
  outcome_var <- all.vars(ps_formula)[1]
  n <- nrow(data)

  if (n < V * 10) return(max(gammas))

  cv_loss_reps <- replicate(repeats, {

    fold_id <- sample(rep(1:V, length.out = n))

    sapply(gammas, function(g) {

      fold_losses <- sapply(1:V, function(v) {
        train <- data[fold_id != v, ]
        valid <- data[fold_id == v, ]

        if (length(unique(train[[outcome_var]])) < 2) return(NA_real_)

        fit <- tryCatch(
          glm(ps_formula, data = train, family = binomial),
          error = function(e) NULL
        )
        if (is.null(fit)) return(NA_real_)

        p_train <- predict(fit, newdata = train, type = "response")
        p_valid <- predict(fit, newdata = valid, type = "response")

        if (direction == "upper") {
          cutoff <- quantile(p_train, g, na.rm = TRUE)
          p_valid_trunc <- pmin(p_valid, cutoff)
        } else {
          cutoff <- quantile(p_train, 1 - g, na.rm = TRUE)
          p_valid_trunc <- pmax(p_valid, cutoff)
        }
        p_valid_trunc <- pmin(pmax(p_valid_trunc, 1e-6), 1 - 1e-6)

        y_valid <- valid[[outcome_var]]
        -mean(y_valid * log(p_valid_trunc) + (1 - y_valid) * log(1 - p_valid_trunc), na.rm = TRUE)
      })

      mean(fold_losses, na.rm = TRUE)
    })
  })

  # cv_loss_reps is gammas x repeats; average across repeats (columns)
  cv_loss <- rowMeans(cv_loss_reps, na.rm = TRUE)

  if (all(is.na(cv_loss))) return(max(gammas))

  gammas[which.min(cv_loss)]
}

# gamma is selected ONCE on the pooled hus == 1 data; the cutoff on the weight
# scale (1/ps) is then the gamma-quantile of the case weights WITHIN EACH
# COUNTRY (as the original 3-m-estimation.R trimmed per country).
# Same seed, grid (0.90-0.99), V = 5 and repeats = 50 as the bootstrap's
# compute_fixed_cutoffs(), so gamma_cv / cutoff_cv match the bootstrap's exactly.
hus_data <- df.m %>% filter(hus == 1)
set.seed(2024)
gamma_cv <- select_gamma_cv(mestim_reg, hus_data, gammas = seq(0.90, 0.99, by = 0.01),
                            V = 5, repeats = 50, direction = "lower")

m.ps <- glm(mestim_reg, data = hus_data, family = binomial)

case_data <- df.m %>% filter(case == 1)
case_data$wt <- 1 / predict(m.ps, newdata = case_data, type = "response")
cutoffs <- case_data %>%
  group_by(country) %>%
  summarise(cutoff_cv = unname(quantile(wt, gamma_cv, na.rm = TRUE)), .groups = "drop")

cut.vec <- cutoffs$cutoff_cv[match(country_levels, as.character(cutoffs$country))]
stopifnot("a country has no cases to set a CV cutoff" = !anyNA(cut.vec))
cutoffs_tbl <- tibble(country = country_levels, cutoff_cv = cut.vec)

message("CV-selected gamma = ", gamma_cv)
print(cutoffs_tbl)

################################################################################
############# HELPERS ##########################################################
################################################################################

# With many covariates, design matrices are built ONCE on the whole data and
# handed to geex as plain numeric columns (geex calls the estimating function
# once per unit).
design_matrix <- function(f, data) {
  tt <- stats::delete.response(stats::terms(f))
  mf <- stats::model.frame(tt, data, na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mf)
  X[is.na(X)] <- 0  # rows that don't enter the block get zero weight
  X
}

# one score block: logistic (hus rows) or identity link (area model, weighted).
# Aliased columns are dropped, as glm() would.
fit_block <- function(X, y, cond, link = "logit", w = NULL) {
  ok <- which(cond & !is.na(y))
  if (link == "logit") {
    fit <- suppressWarnings(glm.fit(X[ok, , drop = FALSE], y[ok], family = binomial()))
    wt_all <- rep(1, nrow(X))
  } else {
    if (is.null(w)) w <- rep(1, nrow(X))
    w[is.na(w)] <- 0
    fit <- lm.wfit(X[ok, , drop = FALSE], y[ok], w[ok])
    wt_all <- w
  }
  keep <- !is.na(fit$coefficients)
  list(X = X[, keep, drop = FALSE],
       theta = unname(fit$coefficients[keep]),
       y = ifelse(is.na(y), 0, as.numeric(y)),
       ind = as.numeric(cond & !is.na(y)) * wt_all,
       link = link)
}

# weighted numerator sums (with 1/years), by country, for every (kind x msd) key
key_numtime <- function(d, Xs, th, spec) {
  C <- as.matrix(d[, spec$country_cols, drop = FALSE])
  w_efgh <- plogis(drop(Xs$efd %*% th$efd)) / plogis(drop(Xs$efn %*% th$efn))
  # weights truncated at the FIXED country-specific CV cutoff
  wt <- pmin(1 / plogis(drop(Xs$ps %*% th$ps)), d$cut_row)
  base <- list(crude   = d$inv_ptac,
               enroll  = d$w_enroll * d$inv_ptac,
               efgh    = d$w_enroll * w_efgh * d$inv_ptac,
               overall = d$w_enroll * w_efgh * wt * d$inv_ptac)
  keys <- spec$keys
  vapply(seq_len(nrow(keys)), function(i) {
    b <- base[[keys$kind[i]]]
    if (keys$msd[i] == 1) b <- b * d$gems_msd
    drop(crossprod(C, b * d$inv_years))
  }, numeric(ncol(C)))   # n_countries x n_keys
}

# M-estimation function (per unit / cluster). Same equations as 3-m-estimation.R:
#   score equations (careseeking models on hus == 1; area model on pop == 1),
#   per-country denominator, then per (kind x msd): numerator (with 1/years)
#   and log incidence, each by country.
inc_tac_ef <- function(data, spec) {
  blk <- spec$blocks
  Xs <- lapply(blk, function(b) as.matrix(data[, b$cols, drop = FALSE]))
  ys <- lapply(blk, function(b) data[[b$ycol]])
  inds <- lapply(blk, function(b) data[[b$indcol]])
  C <- as.matrix(data[, spec$country_cols, drop = FALSE])
  n <- nrow(data)
  total_n <- spec$total_n
  nk <- nrow(spec$keys)
  raw_dw <- data$raw_denom * data$enum_weight * data$pop

  function(theta) {
    th <- lapply(blk, function(b) theta[b$idx])

    ef_blocks <- lapply(names(blk), function(nm) {
      eta <- drop(Xs[[nm]] %*% th[[nm]])
      mu <- if (blk[[nm]]$link == "logit") plogis(eta) else eta
      drop(crossprod(Xs[[nm]], inds[[nm]] * (ys[[nm]] - mu)))
    })

    # denominator by country
    mu_area <- drop(Xs$area %*% th$area)
    den <- theta[spec$idx_denom]
    ef_denom <- total_n * drop(crossprod(C, raw_dw / mu_area)) - n * den

    # numerators and log incidences, by country, for every key
    nt <- theta[spec$idx_numtime]; dim(nt) <- dim(spec$idx_numtime)
    inc <- theta[spec$idx_inc];    dim(inc) <- dim(spec$idx_inc)
    NT <- key_numtime(data, Xs, th, spec)
    ef_nt <- total_n * NT - n * nt
    ef_inc <- log(nt / den) - inc      # den recycles down the country dimension

    c(unlist(ef_blocks), ef_denom, as.vector(rbind(ef_nt, ef_inc)))
  }
}

################################################################################
############# BUILD DATA + START VALUES ########################################
################################################################################

na0 <- function(x) ifelse(is.na(x), 0, x)

is_tac_case <- df.tac$case %in% 1 & df.tac$tac_pos %in% 1
hus1 <- df.tac$hus %in% 1
pop1 <- df.tac$pop %in% 1
n_all <- nrow(df.tac)
total_row <- n_all

geex_data <- data.frame(
  id2 = df.tac$id2,
  case = na0(df.tac$case),
  pop = as.numeric(pop1),
  hus = as.numeric(hus1),
  w_enroll = na0(df.tac$w_enroll),
  inv_years = ifelse(is.na(df.tac$years) | df.tac$years == 0, 0, 1 / df.tac$years),
  inv_ptac = ifelse(is_tac_case, 1 / df.tac$p.tac, 0),
  gems_msd = na0(df.tac$gems_msd),
  raw_denom = na0(df.tac$raw_denom),
  enum_weight = na0(df.tac$enum_weight)
)
for (cc in country_cols) geex_data[[cc]] <- as.numeric(df.tac[[cc]])
# country-specific fixed CV cutoff for every row
geex_data$cut_row <- drop(as.matrix(geex_data[, country_cols]) %*% cut.vec)

# score blocks, fit on the whole data (order = order of theta)
blocks <- list(
  efd = fit_block(design_matrix(efgh_denom_reg, df.tac), df.tac$hus_careseek_mad, hus1),
  efn = fit_block(design_matrix(efgh_num_reg, df.tac), df.tac$hus_careseek_efgh, hus1),
  ps = fit_block(design_matrix(mestim_reg, df.tac), df.tac$hus_careseek_mad, hus1),
  area = fit_block(design_matrix(area_reg, df.tac), df.tac$cluster_complete, pop1,
                   link = "identity", w = df.tac$area)
)

pos <- 0
blk_meta <- list()
coef_labels <- character(0)
for (nm in names(blocks)) {
  b <- blocks[[nm]]
  k <- ncol(b$X)
  Xb <- b$X
  coef_labels <- c(coef_labels, paste0(nm, ": ", colnames(Xb)))
  colnames(Xb) <- paste0("X_", nm, "_", seq_len(k))
  ycol <- paste0("y_", nm); indcol <- paste0("ind_", nm)
  geex_data <- cbind(geex_data, as.data.frame(Xb))
  geex_data[[ycol]] <- b$y
  geex_data[[indcol]] <- b$ind
  blk_meta[[nm]] <- list(cols = colnames(Xb), idx = pos + seq_len(k),
                         ycol = ycol, indcol = indcol, link = b$link)
  pos <- pos + k
}

# parameter layout: blocks | denominator (7 countries) |
#   for each (kind x msd) key: numerator (7), log incidence (7)
keys <- expand.grid(msd = 0:1, kind = c("crude", "enroll", "efgh", "overall"),
                    stringsAsFactors = FALSE)
nk <- nrow(keys)
key_start <- pos + n_c + 2 * n_c * (seq_len(nk) - 1)
spec <- list(
  blocks = blk_meta,
  keys = keys,
  country_cols = country_cols,
  total_n = total_row,
  idx_denom = pos + seq_len(n_c),
  idx_numtime = outer(seq_len(n_c), key_start, "+"),
  idx_inc = outer(seq_len(n_c), key_start, "+") + n_c
)
n_params <- pos + n_c + 2 * n_c * nk

# starting values: plug-in estimates
th0 <- lapply(blocks, `[[`, "theta")
Xs0 <- lapply(blocks, `[[`, "X")
C0 <- as.matrix(geex_data[, country_cols])
mu_area0 <- drop(Xs0$area %*% th0$area)
denom0 <- drop(crossprod(C0, geex_data$raw_denom * geex_data$enum_weight *
                           geex_data$pop / mu_area0))
nt0 <- key_numtime(geex_data, Xs0, th0, spec)
stopifnot("a (country x key) numerator is zero -- cannot take logs" = all(nt0 > 0))

tac.root.vec <- numeric(n_params)
for (nm in names(blocks)) tac.root.vec[blk_meta[[nm]]$idx] <- blocks[[nm]]$theta
tac.root.vec[spec$idx_denom] <- denom0
tac.root.vec[spec$idx_numtime] <- nt0
tac.root.vec[spec$idx_inc] <- log(sweep(nt0, 1, denom0, "/"))

param_labels <- character(n_params)
param_labels[seq_len(pos)] <- coef_labels
param_labels[spec$idx_denom] <- paste0("Denom: ", country_levels)
for (i in seq_len(nk)) {
  tag <- paste0(keys$kind[i], "|msd", keys$msd[i])
  param_labels[spec$idx_numtime[, i]] <- paste0("Num[", tag, "]: ", country_levels)
  param_labels[spec$idx_inc[, i]] <- paste0("Inc[", tag, "]: ", country_levels)
}

################################################################################
############# M-ESTIMATION #####################################################
################################################################################

tic <- Sys.time()
mestr_tac <- geex::m_estimate(estFUN = inc_tac_ef,
                              data = geex_data,
                              outer_args = list(spec),
                              units = "id2",
                              root_control = setup_root_control(start = tac.root.vec))
toc <- Sys.time()
print(toc - tic)

beta_geex <- roots(mestr_tac)
se_geex <- sqrt(diag(vcov(mestr_tac)))

ests_geex <- as.data.frame(cbind("beta" = beta_geex, "se" = se_geex)) %>%
  mutate(lcl = beta - 1.96 * se,
         ucl = beta + 1.96 * se)
row.names(ests_geex) <- param_labels

# check that the roots stayed at the plug-in start (incidence scale)
inc_idx <- as.vector(spec$idx_inc)
message("max |root - start| on incidence scale (per 100 py): ",
        signif(max(abs(exp(beta_geex[inc_idx]) * 100 - exp(tac.root.vec[inc_idx]) * 100)), 3))

saveRDS(ests_geex, file.path(out_dir, "geex_results_cv_trim.RDS"))

################################################################################
############# FORMAT CONFIDENCE INTERVALS ######################################
################################################################################

inc_results <- bind_rows(lapply(seq_len(nk), function(i) {
  ii <- spec$idx_inc[, i]
  tibble(country = country_levels,
         inc_type = keys$kind[i],
         gems_msd = keys$msd[i],
         beta = beta_geex[ii],
         se = se_geex[ii])
})) %>%
  mutate(est = exp(beta) * 100,                   # incidence estimated on log scale
         ci_lower = exp(beta - 1.96 * se) * 100,
         ci_upper = exp(beta + 1.96 * se) * 100,
         hc_adjustment = if_else(inc_type == "overall", "ps_weight_trunc_cv", NA_character_),
         inc_label = case_when(inc_type == "crude" ~ "Enrolled in study",
                               inc_type == "enroll" ~ "Sought care at\nstudy facilities",
                               inc_type == "efgh" ~ "Sought care",
                               inc_type == "overall" ~ "Total"),
         gamma_cv = gamma_cv) %>%
  left_join(cutoffs_tbl, by = "country") %>%
  select(country, inc_type, inc_label, gems_msd, hc_adjustment,
         est, ci_lower, ci_upper, gamma_cv, cutoff_cv)

print(inc_results %>% filter(inc_type == "overall"))

saveRDS(inc_results, file.path(out_dir, "geex_ci_results_cv_trim.RDS"))

# save runtime ----
time.df <- data.frame(method = "M-estimation (main-terms PS, CV trimmed, all + MSD)",
                      time = as.numeric(toc - tic, units = "secs"),
                      date = Sys.Date())
rt_path <- file.path(out_dir, "runtimes.csv")
write.table(time.df, rt_path, sep = ",", row.names = FALSE,
            col.names = !file.exists(rt_path), append = file.exists(rt_path))

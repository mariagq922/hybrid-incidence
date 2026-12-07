# ==============================================================================
# 3-m-estimation-deli.R
#
# Same M-estimation as 3-m-estimation.R (geex), but solved with the `deli`
# package (R port of Python's delicatessen; Zivich et al. 2022) in response to
# reviewer comment. Model, weights, CV truncation, parameter layout and outputs
# are unchanged; only the estimating-equation interface differs:
#
#   geex : estFUN(data) returns a function of theta giving ONE VECTOR per unit
#          (cluster), called once per unit by geex.
#   deli : psi(theta) returns ONE p x n MATRIX of contributions at once
#          (rows = parameters, columns = observations), fully vectorised.
#          Row-level contributions are collapsed to clusters (id2) with
#          deli::aggregate_efuncs() so the sandwich variance is cluster-robust,
#          exactly as geex's units = "id2".
#
# Speed: the solver and the bread (Jacobian) only need the SUMMED equations, so
# we pass `summed_equations` (row sums of the same contributions, no cluster
# aggregation) to MEstimator(). The meat uses the one full p x n evaluation.
#
# Output (here::here("output", "methods manuscript")):
#   deli_results_cv_trim.RDS     all roots / SEs / Wald limits
#   deli_ci_results_cv_trim.RDS  incidence (per 100 py) + 95% CIs
#   runtimes.csv                 (appended)
# If the geex outputs exist, a max-abs-difference check is printed.
# ==============================================================================

pacman::p_load(dplyr,
               tidyr,
               tibble,
               stringr,
               numDeriv,   # only used by the optional Jacobian check
               deli)

df.m <- readRDS(here::here("data", "m-estim-data.Rds"))
set.seed(2938475)

out_dir <- here::here("output", "methods manuscript")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot("gems_msd column not found in m-estim-data.Rds" = "gems_msd" %in% names(df.m))

################################################################################
############# SUBSETTING THE DATA ##############################################
################################################################################

select.age <- "6-35 months" ## EDIT THIS ONLY
min.age <- as.numeric(sub("-.*", "", select.age))
max.age <- as.numeric(sub(".*-(\\d+).*", "\\1", select.age))

df.m <- df.m %>%
  filter(hus == 1 |
           (case == 1 & (age >= min.age & age < max.age + 1)) |
           (pop == 1 & agegroup == select.age)) %>%
  select(-agegroup)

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

mestim_reg <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali + countryPakistan + countryPeru + countryTheGambia +
  age +
  sex +
  fever_days +
  vomit_days +
  vomit_times +
  stools +
  blood +
  wealth_quintile2 + wealth_quintile3 + wealth_quintile4 + wealth_quintile5

efgh_denom_reg <- hus_careseek_mad ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru + countryTheGambia
efgh_num_reg <- hus_careseek_efgh ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru + countryTheGambia

area_reg <- cluster_complete ~ countryKenya + countryMalawi + countryMali +
  countryPakistan + countryPeru + countryTheGambia

################################################################################
############# CV-SELECTED TRUNCATION (fixed cutoffs) ###########################
################################################################################

# Ju, Schwab & van der Laan (2019) sec 3.1 -- identical to 3-m-estimation.R /
# 4a-bootstrap-ps-wt-sens.R.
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

  cv_loss <- rowMeans(cv_loss_reps, na.rm = TRUE)
  if (all(is.na(cv_loss))) return(max(gammas))
  gammas[which.min(cv_loss)]
}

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

design_matrix <- function(f, data) {
  tt <- stats::delete.response(stats::terms(f))
  mf <- stats::model.frame(tt, data, na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mf)
  X[is.na(X)] <- 0
  X
}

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

# Row-level weighted numerator terms (with 1/years), one column per
# (country x key), in the same order as spec$idx_numtime (country fastest).
# Returns an N x (n_c * n_keys) matrix; summing a column over rows gives what
# geex's key_numtime() returned.
key_numtime_rows <- function(d, Xs, th, spec) {
  C <- spec$C
  w_efgh <- plogis(drop(Xs$efd %*% th$efd)) / plogis(drop(Xs$efn %*% th$efn))
  wt <- pmin(1 / plogis(drop(Xs$ps %*% th$ps)), d$cut_row)   # FIXED CV cutoff
  base <- list(crude   = d$inv_ptac,
               enroll  = d$w_enroll * d$inv_ptac,
               efgh    = d$w_enroll * w_efgh * d$inv_ptac,
               overall = d$w_enroll * w_efgh * wt * d$inv_ptac)
  keys <- spec$keys
  nk <- nrow(keys)
  out <- matrix(0, nrow(d), n_c * nk)
  for (i in seq_len(nk)) {
    b <- base[[keys$kind[i]]]
    if (keys$msd[i] == 1) b <- b * d$gems_msd
    out[, (i - 1) * n_c + seq_len(n_c)] <- C * (b * d$inv_years)
  }
  out
}

# Row-level estimating-equation contributions: a p x N matrix (p = n_params).
# Same equations as geex's inc_tac_ef; geex's per-unit "n" becomes 1 per row,
# and rows are collapsed to clusters afterwards.
ee_rows <- function(theta, d, Xs, ys, inds, spec) {
  blk <- spec$blocks
  N <- nrow(d)
  out <- matrix(0, spec$n_params, N)
  th <- lapply(blk, function(b) theta[b$idx])

  # score equations (logit blocks on hus rows; identity-link area model)
  for (nm in names(blk)) {
    eta <- drop(Xs[[nm]] %*% th[[nm]])
    mu <- if (blk[[nm]]$link == "logit") plogis(eta) else eta
    # per-block constant scale (1 for the logit blocks; 1 / mean `area` weight for
    # the weighted area model) -- sandwich-invariant, improves FD conditioning
    out[blk[[nm]]$idx, ] <- spec$block_scale[[nm]] * t(Xs[[nm]] * (inds[[nm]] * (ys[[nm]] - mu)))
  }

  # denominator by country
  mu_area <- drop(Xs$area %*% th$area)
  den <- theta[spec$idx_denom]
  # NOTE: the denominator, numerator and log-incidence equations are divided by
  # total_n relative to geex. Rescaling an equation by a constant leaves the roots
  # and the sandwich variance unchanged, but keeps values O(1)-O(1e3) instead of
  # O(1e8) so deli's finite-difference bread is not swamped by rounding error.
  out[spec$idx_denom, ] <- t(spec$C * (spec$raw_dw / mu_area)) - den / spec$total_n

  # numerators and log incidences for every (kind x msd) key
  nt <- theta[spec$idx_numtime]            # vector, length n_c * n_keys
  inc <- theta[spec$idx_inc]
  NT <- key_numtime_rows(d, Xs, th, spec)
  out[as.vector(spec$idx_numtime), ] <- t(NT) - nt / spec$total_n
  out[as.vector(spec$idx_inc), ] <- (log(nt / rep(den, times = ncol(spec$idx_inc))) - inc) / spec$total_n
  out
}

################################################################################
############# BUILD DATA + START VALUES ########################################
################################################################################

na0 <- function(x) ifelse(is.na(x), 0, x)

is_tac_case <- df.tac$case %in% 1 & df.tac$tac_pos %in% 1
hus1 <- df.tac$hus %in% 1
pop1 <- df.tac$pop %in% 1
total_row <- nrow(df.tac)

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
geex_data$cut_row <- drop(as.matrix(geex_data[, country_cols]) %*% cut.vec)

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
  coef_labels <- c(coef_labels, paste0(nm, ": ", colnames(b$X)))
  blk_meta[[nm]] <- list(idx = pos + seq_len(k), link = b$link)
  pos <- pos + k
}

# parameter layout: blocks | denominator (7 countries) |
#   for each (kind x msd) key: numerator (7), log incidence (7)
keys <- expand.grid(msd = 0:1, kind = c("crude", "enroll", "efgh", "overall"),
                    stringsAsFactors = FALSE)
nk <- nrow(keys)
key_start <- pos + n_c + 2 * n_c * (seq_len(nk) - 1)
n_params <- pos + n_c + 2 * n_c * nk

# everything the estimating function needs is fixed data: build it ONCE
C_mat <- as.matrix(geex_data[, country_cols])
spec <- list(
  blocks = blk_meta,
  keys = keys,
  C = C_mat,
  total_n = total_row,
  raw_dw = geex_data$raw_denom * geex_data$enum_weight * geex_data$pop,
  n_params = n_params,
  idx_denom = pos + seq_len(n_c),
  idx_numtime = outer(seq_len(n_c), key_start, "+"),
  idx_inc = outer(seq_len(n_c), key_start, "+") + n_c
)
Xs_all <- lapply(blocks, `[[`, "X")
ys_all <- lapply(blocks, `[[`, "y")
inds_all <- lapply(blocks, `[[`, "ind")

# rescale the weighted area score so its entries are O(1) (logit blocks unchanged)
spec$block_scale <- lapply(names(blocks), function(nm) {
  if (blocks[[nm]]$link == "logit") return(1)
  1 / mean(inds_all[[nm]][inds_all[[nm]] > 0])
})
names(spec$block_scale) <- names(blocks)
message("area weight summary (pop rows): ",
        paste(signif(summary(inds_all$area[inds_all$area > 0]), 3), collapse = " | "),
        "; scale = ", signif(spec$block_scale$area, 3))

# starting values: plug-in estimates
th0 <- lapply(blocks, `[[`, "theta")
mu_area0 <- drop(Xs_all$area %*% th0$area)
denom0 <- drop(crossprod(C_mat, spec$raw_dw / mu_area0))
nt0 <- colSums(key_numtime_rows(geex_data, Xs_all, th0, spec))
dim(nt0) <- c(n_c, nk)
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
names(tac.root.vec) <- param_labels

################################################################################
############# M-ESTIMATION (deli) ##############################################
################################################################################

# full p x n_clusters contributions (used for the meat and start-value check)
psi <- function(theta) {
  ee <- ee_rows(theta, geex_data, Xs_all, ys_all, inds_all, spec)
  deli::aggregate_efuncs(ee, group = geex_data$id2)   # cluster-robust, = geex units = "id2"
}

# row sums of the same equations (what the solver and the bread actually use);
# the sum over rows equals the sum over clusters, so no aggregation is needed
psi_sums <- function(theta) {
  rowSums(ee_rows(theta, geex_data, Xs_all, ys_all, inds_all, spec))
}

# Closed-form Jacobian of psi_sums (the summed estimating equations) w.r.t. theta.
# Every block has a simple derivative, so no finite differences are needed:
#   score blocks     : -scale * X' diag(ind * dmu/deta) X          (block diagonal)
#   denominator[c]   : -1 on its own D_c;  -X_area' (C_c * raw_dw / mu_area^2) on area
#   numerator[c,k]   : -1 on its own Num;  crude/enroll do not depend on any model;
#                      efgh/overall depend on the efd / efn blocks through
#                      w = plogis(eta_efd)/plogis(eta_efn):
#                        dw/dtheta_efd =  w (1 - p_efd) X_efd,  dw/dtheta_efn = -w (1 - p_efn) X_efn
#                      overall also on the ps block through the truncated weight
#                      wt = min(1/p_ps, cutoff): dwt/deta = -(1 - p_ps)/p_ps if untruncated, else 0
#   log incidence    : d/dNum = 1/Num,  d/dD_c = -1/D_c,  d/dInc = -1
jac_closed <- function(theta, d, Xs, ys, inds, spec) {
  blk <- spec$blocks
  C <- spec$C
  keys <- spec$keys
  P <- spec$n_params
  J <- matrix(0, P, P)
  th <- lapply(blk, function(b) theta[b$idx])

  # score blocks
  for (nm in names(blk)) {
    eta <- drop(Xs[[nm]] %*% th[[nm]])
    dmu <- if (blk[[nm]]$link == "logit") {
      p <- plogis(eta)
      p * (1 - p)
    } else 1
    J[blk[[nm]]$idx, blk[[nm]]$idx] <-
      -spec$block_scale[[nm]] * crossprod(Xs[[nm]], Xs[[nm]] * (inds[[nm]] * dmu))
  }

  # denominators
  mu_area <- drop(Xs$area %*% th$area)
  for (cc in seq_len(n_c)) {
    r <- spec$idx_denom[cc]
    J[r, r] <- -1
    J[r, blk$area$idx] <- -drop(crossprod(Xs$area, C[, cc] * spec$raw_dw / mu_area^2))
  }

  # numerators and log incidences
  p_d <- plogis(drop(Xs$efd %*% th$efd))
  p_n <- plogis(drop(Xs$efn %*% th$efn))
  w <- p_d / p_n
  p_ps <- plogis(drop(Xs$ps %*% th$ps))
  wt <- pmin(1 / p_ps, d$cut_row)
  dwt_deta <- ifelse(1 / p_ps < d$cut_row, -(1 - p_ps) / p_ps, 0)
  g0 <- d$w_enroll * d$inv_ptac * d$inv_years

  for (i in seq_len(nrow(keys))) {
    kind <- keys$kind[i]
    gm <- if (keys$msd[i] == 1) g0 * d$gems_msd else g0
    for (cc in seq_len(n_c)) {
      rn <- spec$idx_numtime[cc, i]
      ri <- spec$idx_inc[cc, i]
      rd <- spec$idx_denom[cc]
      J[rn, rn] <- -1
      if (kind %in% c("efgh", "overall")) {
        mult <- if (kind == "overall") wt else 1
        J[rn, blk$efd$idx] <- drop(crossprod(Xs$efd, C[, cc] * gm * mult * w * (1 - p_d)))
        J[rn, blk$efn$idx] <- -drop(crossprod(Xs$efn, C[, cc] * gm * mult * w * (1 - p_n)))
        if (kind == "overall") {
          J[rn, blk$ps$idx] <- drop(crossprod(Xs$ps, C[, cc] * gm * w * dwt_deta))
        }
      }
      J[ri, rn] <- 1 / theta[rn]
      J[ri, rd] <- -1 / theta[rd]
      J[ri, ri] <- -1
    }
  }
  J
}

tic <- Sys.time()
mestr_tac <- deli::MEstimator(stacked_equations = psi,
                              init = tac.root.vec,
                              summed_equations = psi_sums,
                              # deli's built-in check uses a tight absolute tolerance;
                              # psi_sums and psi are the same equations but sum in a
                              # different order, so large offsetting terms (e.g. the
                              # `area`-weighted score) differ at ~1e-5. Replaced by a
                              # scale-aware check below.
                              check_summed_equations = FALSE) |>
  deli::estimate()
toc <- Sys.time()
print(toc - tic)

beta_deli <- unname(coef(mestr_tac))

# scale-aware check that psi_sums is the same system as psi at the solution
ee_hat <- ee_rows(beta_deli, geex_data, Xs_all, ys_all, inds_all, spec)
sum_full <- rowSums(ee_hat)
sum_fast <- psi_sums(beta_deli)
scale_ee <- pmax(rowSums(abs(ee_hat)), 1)
rel_diff <- max(abs(sum_full - sum_fast) / scale_ee)
message("max relative |psi_sums - rowSums(psi)| = ", signif(rel_diff, 3),
        "; max relative residual at root = ", signif(max(abs(sum_full) / scale_ee), 3))
stopifnot("psi_sums does not match the stacked equations" = rel_diff < 1e-8)
# Sandwich variance: bread from the CLOSED-FORM Jacobian, meat from the cluster-level
# psi. (deli's estimate() computes its own variance by finite differences with a
# default step of 1e-9; for this problem that was inaccurate -- entries that must be
# exactly 1 came back as 0.3-3.7 -- so the reported variance is built here.)
t_cf0 <- Sys.time()
bread_cf <- -jac_closed(beta_deli, geex_data, Xs_all, ys_all, inds_all, spec)
meat_cf <- tcrossprod(psi(beta_deli))
bread_inv <- solve(bread_cf)
vcov_cf <- bread_inv %*% meat_cf %*% t(bread_inv)
t_cf <- as.numeric(Sys.time() - t_cf0, units = "secs")

# OPTIONAL validation of the closed form against numDeriv (the method geex uses).
# Takes ~10+ s, so it is excluded from the reported runtime. Set FALSE to skip.
check_jacobian <- TRUE
if (check_jacobian) {
  bread_nd <- -numDeriv::jacobian(psi_sums, beta_deli)
  # compare each entry to the largest entry in its row, so tiny entries are not
  # judged on their own (finite differences cannot resolve them)
  row_scale <- apply(abs(bread_nd), 1, max)
  rel_jac <- abs(bread_cf - bread_nd) / row_scale
  message("closed-form vs numDeriv bread: max |diff| / row-max = ", signif(max(rel_jac), 3))
  if (max(rel_jac) > 1e-4) {
    ij <- arrayInd(order(rel_jac, decreasing = TRUE)[1:8], dim(rel_jac))
    print(data.frame(equation = param_labels[ij[, 1]], wrt = param_labels[ij[, 2]],
                     closed = bread_cf[ij], numDeriv = bread_nd[ij],
                     rel_diff = rel_jac[ij]), digits = 3)
    stop("closed-form Jacobian disagrees with numDeriv; see the table above")
  }
  vcov_nd <- solve(bread_nd) %*% meat_cf %*% t(solve(bread_nd))
  message("max relative difference in incidence SEs, closed form vs numDeriv: ",
          signif(max(abs(sqrt(diag(vcov_cf)[as.vector(spec$idx_inc)]) /
                           sqrt(diag(vcov_nd)[as.vector(spec$idx_inc)]) - 1)), 3))
}

vcov_deli <- vcov_cf
message("incidence SEs, max relative difference closed form vs deli estimate() (dx 1e-9): ",
        signif(max(abs(sqrt(diag(vcov_cf)[as.vector(spec$idx_inc)]) /
                         sqrt(diag(vcov(mestr_tac))[as.vector(spec$idx_inc)]) - 1)), 3))

# reported runtime = deli solve (incl. its own variance) + closed-form variance
run_secs <- as.numeric(toc - tic, units = "secs") + t_cf
message("deli runtime counted for comparison with geex: ", round(run_secs, 1), " s")
var_deli <- diag(vcov_deli)

# Negative variances ~ 0 are rounding noise on parameters whose true variance is 0
# (e.g. a country where every cluster is fully enumerated => zero area residuals).
tol <- 1e-10 * max(var_deli, na.rm = TRUE)
noise <- which(is.finite(var_deli) & var_deli < 0 & abs(var_deli) < tol)
if (length(noise)) {
  message("Setting ", length(noise), " numerically-zero negative variance(s) to 0: ",
          paste(param_labels[noise], collapse = "; "))
  message("cluster_complete: n distinct values among pop rows, by country:")
  print(tapply(df.tac$cluster_complete[pop1], as.character(df.tac$country[pop1]),
               function(x) length(unique(x))))
  var_deli[noise] <- 0
}
bad <- which(!is.finite(var_deli) | var_deli < 0)
if (length(bad)) {
  warning(length(bad), " parameter(s) with genuinely negative/NA variance: ",
          paste(param_labels[bad], collapse = "; "), call. = FALSE)
}
se_deli <- sqrt(var_deli)

ests_deli <- data.frame(beta = beta_deli, se = se_deli) %>%
  mutate(lcl = beta - 1.96 * se,
         ucl = beta + 1.96 * se)
row.names(ests_deli) <- param_labels

# roots should stay at the plug-in start (incidence scale)
inc_idx <- as.vector(spec$idx_inc)
message("max |root - start| on incidence scale (per 100 py): ",
        signif(max(abs(exp(beta_deli[inc_idx]) * 100 - exp(tac.root.vec[inc_idx]) * 100)), 3))

saveRDS(ests_deli, file.path(out_dir, "deli_results_cv_trim.RDS"))

################################################################################
############# FORMAT CONFIDENCE INTERVALS ######################################
################################################################################

inc_results <- bind_rows(lapply(seq_len(nk), function(i) {
  ii <- spec$idx_inc[, i]
  tibble(country = country_levels,
         inc_type = keys$kind[i],
         gems_msd = keys$msd[i],
         beta = beta_deli[ii],
         se = se_deli[ii])
})) %>%
  mutate(est = exp(beta) * 100,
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

saveRDS(inc_results, file.path(out_dir, "deli_ci_results_cv_trim.RDS"))

# optional: agreement with the geex run -----------------------------------------
geex_path <- file.path(out_dir, "geex_ci_results_cv_trim.RDS")
if (file.exists(geex_path)) {
  g <- readRDS(geex_path)
  cmp <- inner_join(g, inc_results,
                    by = c("country", "inc_type", "gems_msd"),
                    suffix = c("_geex", "_deli"))
  message("geex vs deli, max abs difference (per 100 py): est = ",
          signif(max(abs(cmp$est_geex - cmp$est_deli)), 3),
          "; CI lower = ", signif(max(abs(cmp$ci_lower_geex - cmp$ci_lower_deli)), 3),
          "; CI upper = ", signif(max(abs(cmp$ci_upper_geex - cmp$ci_upper_deli)), 3))
}

# save runtime ----
time.df <- data.frame(method = "M-estimation deli (main-terms PS, CV trimmed, all + MSD)",
                      time = run_secs,
                      date = Sys.Date())
rt_path <- file.path(out_dir, "runtimes.csv")
write.table(time.df, rt_path, sep = ",", row.names = FALSE,
            col.names = !file.exists(rt_path), append = file.exists(rt_path))

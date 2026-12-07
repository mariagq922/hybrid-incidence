# ==============================================================================
# run_mestimation.R
#
# HPC job script for M-estimation confidence intervals (adapted from
# 4b1-sim-m-estim-trimhc-95.R). One call = ONE simulation from ONE scenario,
# run on a SINGLE process -- no internal parallelization. Unlike bootstrap
# and Monte Carlo, M-estimation's per-sim cost is one geex::m_estimate() fit,
# not thousands of replicates, so there's no inner loop worth parallelizing;
# parallelism across sims comes entirely from separate SLURM array tasks.
#
# Output uses 4 healthcare-seeking approaches (main-terms PS, main-terms PS +
# CV truncation, LASSO PS, LASSO PS + CV truncation; see
# make_approach_specs_core() in conf_int_shared.R) x gems_msd (0 = all
# diarrhea, 1 = MSD), with hc_adjustment, gems_msd, gamma_cv and cutoff_cv
# columns, matching the same approaches in run_bootstrap.R.
# (CIs are ci_lower / ci_upper -- Wald intervals from the sandwich variance.)
#
# The CV truncation cutoffs are treated as FIXED, computed once from the
# whole sim's data -- they are not differentiated in the estimating
# equations.
#
# Two modes, same as run_model_selection.R:
#   1. SINGLE-SIM MODE (cluster): sim comes from an explicit sim_index arg,
#      or from SLURM_ARRAY_TASK_ID under `sbatch --array=1-N`.
#   2. RUN-ALL MODE (local/sequential): omit sim_index and it runs every sim
#      for the scenario one after another, then auto-combines.
#
# Usage:
#   Rscript run_mestimation.R <scenario> [sim_index]
# ==============================================================================

.libPaths(c("~/Rlibs", .libPaths()))

library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(tibble)
library(geex)
library(here)

here::i_am("simulation/4b-conf-ints/run_mestimation.R")
source(here::here("simulation/scenario_config.R"))
source(here::here("simulation/4b-conf-ints/conf_int_shared.R"))

# ---------------------------------------------------------------------------
# 1. Command args: which scenario, which sim (if any)
# ---------------------------------------------------------------------------
cargs <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript run_mestimation.R <scenario> [sim_index]" = length(cargs) >= 1)

scenario <- cargs[[1]]
this_scenario <- get_scenario(scenario, scenario_lookup)
my.path <- get_project_sim_path(this_scenario)  # simulated datasets live on project storage, not the home repo
my.name <- this_scenario$name

explicit_idx <- if (length(cargs) >= 2) suppressWarnings(as.integer(cargs[[2]])) else NA
slurm_idx <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA)))
array_idx <- if (!is.na(explicit_idx)) explicit_idx else slurm_idx
run_all <- is.na(array_idx)

# ---------------------------------------------------------------------------
# 2. Load this scenario's data and its per-sim LASSO formulas (same source
# run_bootstrap.R reads)
# ---------------------------------------------------------------------------
message("Loading ", file.path(my.path, "obs_df.RDS"), " ...")
obs_df_full <- readRDS(file.path(my.path, "obs_df.RDS"))
message("Loaded obs_df: ", nrow(obs_df_full), " rows")

sims <- sort(unique(obs_df_full$sim))

model_formulas <- readRDS(
  here::here("simulation/output/model_formulas_by_sim", paste0("model_formulas_by_sim_", scenario, ".rds"))
)
failed_lasso_sims <- names(model_formulas)[sapply(model_formulas, function(m) !is.null(m$error))]
if (length(failed_lasso_sims) > 0) {
  warning(length(failed_lasso_sims), " sim(s) have no LASSO formula (model selection failed): ",
          paste(failed_lasso_sims, collapse = ", "))
}
lasso_formulas_by_sim <- lapply(
  model_formulas[setdiff(names(model_formulas), failed_lasso_sims)],
  function(m) m$formula
)

out_dir <- get_project_conf_int_dir("mestimation", scenario)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

################################################################################
####### MODEL FORMULAS (same as run_bootstrap.R) ###############################
################################################################################

# propensity for healthcare seeking (main terms; bootstrap Approach 3)
mestim_reg <- hus_careseek_mad ~ age +
  fever_days +
  vomit_days +
  stools +
  blood +
  wealth_quintile +
  factor(country)

# healthcare seeking at EFGH (numerator and denominator)
efgh_denom_reg <- hus_careseek_mad ~ factor(country)
efgh_num_reg <- hus_careseek_efgh ~ factor(country)

# proportion area enumerated
area_reg <- cluster_complete ~ 1

################################################################################
####### FUNCTIONS (from 4b1-sim-m-estim-trimhc-95.R, extended) ################
################################################################################

# With many careseeking models (and factor() terms in them), the design
# matrices are built ONCE on the whole sim's data and handed to geex as plain
# numeric columns. geex calls the estimating function once per unit (cluster /
# case), and calling model.matrix() on a single unit would drop factor levels
# that unit doesn't contain.

# full-data design matrix for a (two- or one-sided) formula ----
design_matrix <- function(f, data) {
  tt <- stats::delete.response(stats::terms(f))
  mf <- stats::model.frame(tt, data, na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mf)
  X[is.na(X)] <- 0  # only non-hus/non-case rows can be incomplete; they get zero weight
  X
}

# fit one score block (logistic, or identity link for the area model); aliased
# columns are dropped, as glm() would ----
fit_block <- function(X, y, cond, link = "logit") {
  ok <- which(cond & !is.na(y))
  fit <- if (link == "logit") {
    suppressWarnings(glm.fit(X[ok, , drop = FALSE], y[ok], family = binomial()))
  } else {
    lm.fit(X[ok, , drop = FALSE], y[ok])
  }
  keep <- !is.na(fit$coefficients)
  list(X = X[, keep, drop = FALSE],
       theta = unname(fit$coefficients[keep]),
       y = ifelse(is.na(y), 0, as.numeric(y)),
       ind = as.numeric(cond & !is.na(y)),
       link = link)
}

# Weighted sums (with and without 1/years) for every (kind x msd) key, given
# block design matrices (Xs) and coefficients (th) for the rows in `dat` ----
target_sums <- function(dat, Xs, th, spec) {
  # EFGH weight
  p_efd <- plogis(drop(Xs$efd %*% th$efd))
  p_efn <- plogis(drop(Xs$efn %*% th$efn))
  w_efgh <- p_efd / p_efn

  p_model <- list()
  for (m in c("ps", "lasso")) {
    p_model[[m]] <- plogis(drop(Xs[[m]] %*% th[[m]]))
  }

  case <- dat$case
  base <- list(crude = case,
               enroll = dat$w_enroll * case,
               efgh = dat$w_enroll * w_efgh * case)
  for (sp in spec$specs) {
    wt <- 1 / p_model[[sp$model]]
    # truncate case weights at the fixed CV cutoff
    if (sp$trunc != "none") {
      wt <- ifelse(case == 1, pmin(wt, spec$cut[[sp$model]][[sp$trunc]]), wt)
    }
    base[[spec_kind(sp)]] <- dat$w_enroll * w_efgh * wt * case
  }

  keys <- spec$keys
  numtime <- numeric(nrow(keys)); num <- numeric(nrow(keys))
  for (i in seq_len(nrow(keys))) {
    b <- base[[keys$kind[i]]]
    if (keys$msd[i] == 1) b <- b * dat$gems_msd
    numtime[i] <- sum(b * (1 / dat$years))
    num[i] <- sum(b)
  }
  list(numtime = numtime, num = num)
}

# M-estimation function with clustering ----
# The estimating functions are the same as the original's, for every block:
#   - logistic score equations (careseeking models, restricted to hus == 1)
#     and the area model (identity link, pop == 1 & country == 1)
#   - denominator, then for every (kind x msd): the numerator with 1/years,
#     the numerator without it, and the log incidence
# parameter positions are in spec (blocks' idx, idx_denom, idx_numtime, ...).
inc_tac_ef <- function(data, spec) {
  blk <- spec$blocks
  Xs <- lapply(blk, function(b) as.matrix(data[, b$cols, drop = FALSE]))
  ys <- lapply(blk, function(b) data[[b$ycol]])
  inds <- lapply(blk, function(b) data[[b$indcol]])
  n <- nrow(data)
  total_n <- spec$total_n
  # raw population denominator, restricted to country == 1's population
  raw_dw <- data$raw_denom * data$enum_weight * data$pop_c1

  function(theta) {
    th <- lapply(blk, function(b) theta[b$idx])

    # score equations
    ef_blocks <- lapply(names(blk), function(nm) {
      eta <- drop(Xs[[nm]] %*% th[[nm]])
      mu <- if (blk[[nm]]$link == "logit") plogis(eta) else eta
      drop(crossprod(Xs[[nm]], inds[[nm]] * (ys[[nm]] - mu)))
    })

    # Denominator equation
    ef_denom <- total_n * sum(raw_dw / th$area) - n * theta[spec$idx_denom]

    # Numerator equations (with and without 1/years) and incidence equations
    ts <- target_sums(data, Xs, th, spec)
    ef_t <- as.vector(rbind(
      total_n * ts$numtime - n * theta[spec$idx_numtime],
      total_n * ts$num - n * theta[spec$idx_num],
      log(theta[spec$idx_numtime] / theta[spec$idx_denom]) - theta[spec$idx_inc]
    ))

    c(unlist(ef_blocks), ef_denom, ef_t)
  }
}

################################################################################
####### PER-SIM RUN + CHECKPOINT ###############################################
################################################################################

run_sim_geex <- function(s, df.m) {

  # prep data ---- (same as run_bootstrap.R)
  df.sim <- as.data.frame(df.m) %>%
    mutate(country = factor(country, levels = 1:7))

  lasso_formula <- lasso_formulas_by_sim[[as.character(s)]]
  if (is.null(lasso_formula)) {
    stop("No LASSO-selected formula found for sim ", s,
         " -- check model_formulas_by_sim_", scenario, ".rds")
  }

  # fixed (once-per-sim, whole-data) CV-selected truncation cutoffs ----
  # Same seed, data and call order as run_bootstrap.R, so gamma_cv / cutoff_cv
  # match the bootstrap's exactly.
  set.seed(2024 + s)
  fixed_cutoffs_df <- compute_fixed_cutoffs(df.sim)
  lasso_fixed_cutoffs_df <- compute_fixed_cutoffs(df.sim, ps_formula = lasso_formulas_by_sim)
  specs <- make_approach_specs_core(fixed_cutoffs_df, lasso_fixed_cutoffs_df)

  # ---- score blocks, fit on the whole sim's data (order = order of theta) ----
  hus1 <- df.sim$hus == 1
  n_all <- nrow(df.sim)
  blocks <- list(
    efd = fit_block(design_matrix(efgh_denom_reg, df.sim), df.sim$hus_careseek_mad, hus1),
    efn = fit_block(design_matrix(efgh_num_reg, df.sim), df.sim$hus_careseek_efgh, hus1),
    ps = fit_block(design_matrix(mestim_reg, df.sim), df.sim$hus_careseek_mad, hus1),
    lasso = fit_block(design_matrix(lasso_formula, df.sim), df.sim$hus_careseek_mad, hus1),
    # pop == 1 rows span all 7 sites; the denominator stays restricted to
    # country == 1's population
    area = fit_block(matrix(1, n_all, 1), df.sim$cluster_complete,
                     df.sim$pop == 1 & df.sim$country == 1, link = "identity")
  )

  # ---- fixed CV truncation cutoffs on the weight scale (same as
  # run_bootstrap.R's) ----
  cut <- list(ps    = list(cv = fixed_cutoffs_df$cutoff_cv),
              lasso = list(cv = lasso_fixed_cutoffs_df$cutoff_cv))

  # ---- rows used in the estimating equations (as the original: population,
  # HUS, and TAC-positive cases) ----
  keep <- which(df.sim$pop == 1 | df.sim$hus == 1 | (df.sim$case == 1 & df.sim$tac_pos == 1))
  total_row <- length(keep)

  # data handed to geex: base columns + each block's X / y / indicator
  geex_data <- data.frame(
    id2 = df.sim$id2[keep],
    case = df.sim$case[keep],
    w_enroll = df.sim$w_enroll[keep],
    years = df.sim$years[keep],
    gems_msd = df.sim$gems_msd[keep],
    raw_denom = ifelse(is.na(df.sim$raw_denom[keep]), 0, df.sim$raw_denom[keep]),
    enum_weight = ifelse(is.na(df.sim$enum_weight[keep]), 0, df.sim$enum_weight[keep]),
    pop_c1 = as.numeric(df.sim$pop[keep] == 1 & df.sim$country[keep] == 1)
  )
  pos <- 0
  blk_meta <- list()
  for (nm in names(blocks)) {
    b <- blocks[[nm]]
    k <- ncol(b$X)
    Xb <- b$X[keep, , drop = FALSE]
    colnames(Xb) <- paste0("X_", nm, "_", seq_len(k))
    ycol <- paste0("y_", nm); indcol <- paste0("ind_", nm)
    geex_data <- cbind(geex_data, as.data.frame(Xb))
    geex_data[[ycol]] <- b$y[keep]
    geex_data[[indcol]] <- b$ind[keep]
    blk_meta[[nm]] <- list(cols = colnames(Xb), idx = pos + seq_len(k),
                           ycol = ycol, indcol = indcol, link = b$link)
    pos <- pos + k
  }

  # ---- parameter layout: blocks, denominator, then (numerator with 1/years,
  # numerator, log incidence) for every (kind x msd) key ----
  kinds <- c("crude", "enroll", "efgh", vapply(specs, spec_kind, character(1)))
  keys <- expand.grid(msd = 0:1, kind = kinds, stringsAsFactors = FALSE)
  keys$num_name <- ci_name(keys$kind, keys$msd, "num")
  keys$inc_name <- ci_name(keys$kind, keys$msd, "inc")
  nk <- nrow(keys)
  idx_denom <- pos + 1
  key_start <- idx_denom + 3 * (seq_len(nk) - 1)
  spec <- list(
    blocks = blk_meta,
    specs = specs,
    keys = keys,
    cut = cut,
    total_n = total_row,
    idx_denom = idx_denom,
    idx_numtime = key_start + 1,
    idx_num = key_start + 2,
    idx_inc = key_start + 3
  )
  n_params <- idx_denom + 3 * nk

  # ---- starting values: the plug-in estimates ----
  sim.root.vec <- numeric(n_params)
  for (nm in names(blocks)) sim.root.vec[blk_meta[[nm]]$idx] <- blocks[[nm]]$theta
  Xs0 <- lapply(blocks, function(b) b$X[keep, , drop = FALSE])
  th0 <- lapply(blocks, `[[`, "theta")
  denom0 <- sum(geex_data$raw_denom * geex_data$enum_weight * geex_data$pop_c1 / th0$area)
  ts0 <- target_sums(geex_data, Xs0, th0, spec)
  sim.root.vec[idx_denom] <- denom0
  sim.root.vec[spec$idx_numtime] <- ts0$numtime
  sim.root.vec[spec$idx_num] <- ts0$num
  sim.root.vec[spec$idx_inc] <- log(ts0$numtime / denom0)

  mestr_tac <- geex::m_estimate(estFUN = inc_tac_ef,       # Function of estimating functions
                                data = geex_data,
                                outer_args = list(spec),
                                units = "id2",
                                root_control = setup_root_control(start = sim.root.vec))   # Set starting values

  beta_geex <- roots(mestr_tac)             # Extract roots
  se_geex <- sqrt(diag(vcov(mestr_tac)))    # Extract finite sample variance and take sqrt to get se

  # label the target parameters with run_bootstrap.R's names
  metric <- rep(NA_character_, n_params)
  metric[idx_denom] <- "denom"
  metric[spec$idx_num] <- keys$num_name
  metric[spec$idx_inc] <- keys$inc_name

  mest_full <- as.data.frame(cbind("beta" = beta_geex,
                                   "se" = se_geex)) %>%
    mutate(inc_type = metric,
           lcl = beta - 1.96 * se,
           ucl = beta + 1.96 * se) %>%
    filter(!is.na(inc_type)) %>%
    mutate(is_inc = startsWith(inc_type, "inc."),
           sim = s,  # actual sim id
           est = ifelse(is_inc, exp(beta) * 100, beta),       # incidence is estimated on the log scale
           ci_lower = ifelse(is_inc, exp(lcl) * 100, lcl),
           ci_upper = ifelse(is_inc, exp(ucl) * 100, ucl)) %>%
    select(sim, inc_type, est, ci_lower, ci_upper)

  # label each healthcare-seeking approach (all-diarrhea and MSD), same as
  # run_bootstrap.R
  bind_rows(
    lapply(specs, function(spec) {
      bind_rows(
        build_cis_result(spec, full = mest_full, msd = 0),
        build_cis_result(spec, full = mest_full, msd = 1)
      )
    })
  )
}

run_and_checkpoint_one <- function(idx) {
  stopifnot(
    "sim_index is out of range for this scenario's sims" =
      idx >= 1 && idx <= length(sims)
  )
  s <- sims[idx]
  result_path <- file.path(out_dir, paste0(my.name, "sim_", s, ".rds"))

  # Skip only if this sim already has a SUCCESSFUL result in the current
  # 4-approach format (see is_core_format()); older-format / failed / unreadable
  # checkpoints are rerun.
  if (file.exists(result_path)) {
    prev <- tryCatch(readRDS(result_path), error = function(e) NULL)
    if (!is.null(prev) && is.null(prev$error) && is_core_format(prev$df_results)) {
      message("[", scenario, "] m-estimation sim ", s, " already done -- skipping.")
      return(invisible(NULL))
    }
    message("[", scenario, "] m-estimation sim ", s,
            " has a failed, unreadable or old-format checkpoint -- rerunning.")
  }

  # format data for this sim only ----
  df.m <- obs_df_full %>%
    filter(sim == s) %>%
    mutate(id2 = ifelse(case == 1,
                        id+10000,
                        id+20000))

  t0 <- Sys.time()
  res <- tryCatch(
    {
      # (4b1's original version looped over multiple sims with
      # `bind_rows(lapply(seq_along(m_results), function(sim) {...}))`, using
      # the loop INDEX as the "sim" column -- only correct because sims
      # happened to be numbered 1..max.sim with no gaps. With exactly one
      # sim per job here, that index would always be 1 regardless of which
      # sim actually ran, so `sim` is set explicitly from `s` instead.)
      df_results <- run_sim_geex(s, df.m)

      list(sim = s, df_results = df_results)
    },
    error = function(e) list(sim = s, error = conditionMessage(e))
  )
  saveRDS(res, result_path)

  status <- if (is.null(res$error)) "ok" else paste("ERROR:", res$error)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  message(sprintf("[%s] scenario=%s sim=%s finished in %ss -- %s",
                   format(Sys.time(), "%H:%M:%S"), scenario, s, elapsed, status))
  invisible(NULL)
}

if (run_all) {
  message("No sim_index given and SLURM_ARRAY_TASK_ID not set -- running all ",
          length(sims), " sim(s) for scenario '", scenario, "' sequentially.")
  for (idx in seq_along(sims)) run_and_checkpoint_one(idx)

  message("All sims finished for scenario '", scenario, "' -- combining results...")
  source(here::here("simulation/4b-conf-ints/combine_conf_int_functions.R"))
  combine_mestimation_results(scenario, scenario_lookup)

} else {
  run_and_checkpoint_one(array_idx)
}

# ==============================================================================
# run_model_selection.R
#
# HPC job script for cross-validated group-lasso model selection.
#
# Two modes, chosen automatically based on how you call it:
#
#   1. SINGLE-SIM MODE (for the cluster): one call = ONE simulation from ONE
#      scenario, chosen by an explicit sim_index arg or by SLURM_ARRAY_TASK_ID
#      (set automatically by `sbatch --array=1-N`). Meant to be launched many
#      times in parallel via submit_model_selection_jobs.sh.
#
#   2. RUN-ALL MODE (for local/sequential use): if you give a scenario but no
#      sim_index, AND SLURM_ARRAY_TASK_ID isn't set (i.e. you're not running
#      under `sbatch --array`), it runs every sim for that scenario one after
#      another, then automatically combines the results (equivalent to also
#      running combine_model_selection_results.R). This replaces the old
#      workflow of manually uncommenting one of nine "scenario" chunks and
#      foreach-ing over all ~1000 sims inside a single long local session --
#      useful for testing on a laptop, but on the actual HPC you almost
#      always want single-sim mode so sims run in parallel across jobs.
#
# Usage:
#   Rscript run_model_selection.R <scenario> [sim_index]
#
#   <scenario>    Required. One of the names in scenario_config.R:
#                 average, low_cases, high_cases, low_careseek, high_careseek,
#                 low_cases_low_careseek, low_cases_high_careseek,
#                 high_cases_low_careseek, high_cases_high_careseek
#
#   [sim_index]   Optional. 1-based index into the sorted vector of sim ids
#                 present in this scenario's obs_df (NOT the raw sim id
#                 itself). Omit it to trigger run-all mode locally, e.g.:
#                   Rscript run_model_selection.R average
#                 Or give it to test/run just one sim, e.g.:
#                   Rscript run_model_selection.R average 7
#                 On the cluster it's normally left out and comes from
#                 SLURM_ARRAY_TASK_ID instead.
# ==============================================================================

# Personal library: some packages here (gglasso) aren't in the cluster's
# shared R library. Install into ~/Rlibs, and this makes every script --
# interactive, array job, or combine job -- check there first. Prepending
# (rather than replacing .libPaths()) keeps access to anything already
# available cluster-wide too.
.libPaths(c("~/Rlibs", .libPaths()))

library(gglasso)
library(dplyr)
library(here)
# NOTE: foreach/doParallel are no longer needed here. The original script
# parallelized ACROSS sims with a local PSOCK cluster inside one long R
# session; that parallelism now comes from SLURM running many single-sim
# jobs at once, so each job itself stays single-threaded (matches the
# original comment that cv.gglasso's CV folds should stay single-threaded).

here::i_am("simulation/4a-propensity-model-selection/run_model_selection.R")
source(here::here("simulation/scenario_config.R"))

# ---------------------------------------------------------------------------
# Runs the group lasso pipeline for a single sim's data and returns the
# selected coefficients + resulting formula.
# ---------------------------------------------------------------------------
run_one_sim <- function(s, df_hus) {

  df_hus <- df_hus %>% select(-sim)  # drop the grouping column before model.matrix
  message("  n rows = ", nrow(df_hus))

  # Build the terms object explicitly so each model.matrix column can be
  # mapped back to the formula term it came from via attr(, "assign"),
  # instead of parsing column names. Name parsing breaks as soon as one
  # variable name is a prefix of another (e.g. "age" vs "age_group") or a
  # factor level makes a dummy name ambiguous.
  tf <- terms(hus_careseek_mad ~ .^2, data = df_hus)
  term_labels <- attr(tf, "term.labels")  # e.g. "age", "age:wealth_quintile"
  term_order  <- attr(tf, "order")        # 1 = main effect, 2 = interaction

  mm <- model.matrix(tf, data = df_hus)
  col_term_idx <- attr(mm, "assign")[-1]  # term index per column, intercept dropped
  x <- mm[, -1, drop = FALSE]
  col_terms <- term_labels[col_term_idx]  # formula term for every column of x

  # Logistic loss: gglasso's loss = "logit" requires y coded as -1 / 1
  # (NOT 0 / 1). Accept a 0/1 numeric, logical, or 2-level factor outcome
  # (for a factor, the second level is treated as the event).
  y_raw <- df_hus$hus_careseek_mad
  y01 <- if (is.factor(y_raw)) as.integer(y_raw) - 1L else as.integer(y_raw)
  stopifnot(
    "hus_careseek_mad must be binary (0/1) with both outcomes present" =
      setequal(unique(y01), c(0L, 1L))
  )
  y <- ifelse(y01 == 1L, 1, -1)

  # model.matrix() silently drops rows with NA in any predictor, which would
  # leave x and y misaligned. Fail loudly instead.
  stopifnot(
    "x and y have different row counts -- check for NAs in predictors" =
      nrow(x) == length(y)
  )
  message("  model.matrix built: ", nrow(x), " rows x ", ncol(x), " columns; ",
          sum(y == 1), " events")

  # Standardize every column of x (mean 0, sd 1). gglasso does NOT do this
  # internally, so without it a group's penalty depends on its units: e.g.
  # stools:fever_days products are on a much larger scale than 0/1 dummies.
  # Constant columns (sd 0 -- e.g. an interaction of two dummies that never
  # co-occur in this sim) get sd set to 1, so they center to all zeros and
  # simply never enter the model; this keeps x's columns in place, which the
  # position-based term mapping relies on.
  x_center <- colMeans(x)
  x_sd <- apply(x, 2, sd)
  x_sd[x_sd == 0] <- 1
  x <- scale(x, center = x_center, scale = x_sd)

  # Groups: all main-effect columns form one group ("main terms"); each
  # two-way interaction term (with all of its dummy columns, e.g. every
  # wealth_quintile level x stools) forms its own group. model.matrix keeps
  # each term's columns contiguous, and terms appear in increasing order, so
  # these group ids are consecutive as gglasso requires.
  group_label <- ifelse(term_order[col_term_idx] == 1, "main terms", col_terms)
  groups <- as.integer(factor(group_label, levels = unique(group_label)))
  stopifnot(
    "group ids must be consecutive (each group's columns contiguous)" =
      !is.unsorted(groups) && all(diff(groups) %in% c(0L, 1L))
  )

  # Penalty weights per group: gglasso's default is sqrt(group size). The
  # main-effects group gets weight 0 (unpenalized) because every main effect
  # is forced into the final formula anyway -- penalizing them would only
  # distort which interactions get selected. Interaction groups keep the
  # default weight.
  pf <- sqrt(as.numeric(table(groups)))
  pf[unique(group_label) == "main terms"] <- 0

  # cross-validated group lasso with LOGISTIC loss (single-threaded --
  # parallelism happens ACROSS jobs on the cluster, not inside this call).
  # pred.loss = "loss" picks lambda by CV logistic loss (deviance-like);
  # "misclass" is the alternative but is noisier for selection.
  # nfolds = 5. pf is passed through to
  # the full fit and to every fold's fit.
  message("  starting cv.gglasso (logit; ", length(unique(groups)), " groups, 5 folds)...")
  set.seed(123)
  lasso_grp <- cv.gglasso(x = x, y = y, group = groups, nfolds = 5,
                          loss = "logit", pred.loss = "loss", pf = pf)
  message("  cv.gglasso done")

  pre <- coef(lasso_grp$gglasso.fit, s = lasso_grp$lambda.min)
  coefs <- as.matrix(pre)

  # Rows of coefs_no_int are in the same order as the columns of x, so the
  # selected row positions index straight into col_terms.
  coefs_no_int <- coefs[rownames(coefs) != "(Intercept)", 1, drop = FALSE]
  # Guard the position-based mapping: there must be exactly one coefficient
  # per column of x, in the same order.
  stopifnot(
    "coefficient rows don't line up with the columns of x" =
      nrow(coefs_no_int) == ncol(x) &&
      (is.null(rownames(coefs_no_int)) || identical(rownames(coefs_no_int), colnames(x)))
  )
  ix <- which(abs(coefs_no_int[, 1]) > 0)
  # Back-transform to the original (unstandardized) column scale so the
  # saved coefficients mean the same thing they did before standardizing.
  # Only the selection (which ones are non-zero) drives the formula.
  selected_coefs <- coefs_no_int[ix, 1, drop = FALSE] / x_sd[ix]

  selected_terms <- unique(col_terms[ix])

  # Always include every main effect, regardless of whether the group lasso
  # selected it on its own or as part of an interaction. This also means the
  # formula is never intercept-only.
  main_terms <- term_labels[term_order == 1]
  selected_terms <- unique(c(selected_terms, main_terms))

  model_formula <- reformulate(selected_terms, response = "hus_careseek_mad")

  # By default this formula's environment is run_one_sim()'s local execution
  # environment -- which includes df_hus, x, y, groups, etc. saveRDS() would
  # serialize all of that alongside the formula, bloating the checkpoint
  # file for no benefit (glm() looks up formula terms in `data =` first, so
  # it never needs this environment). baseenv() keeps the formula fully
  # usable while dropping that dead weight.
  environment(model_formula) <- baseenv()

  list(sim = s, coefs = selected_coefs, formula = model_formula)
}

# ---------------------------------------------------------------------------
# 1. Command args: which scenario, which sim (if any)
# ---------------------------------------------------------------------------
cargs <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript run_model_selection.R <scenario> [sim_index]" = length(cargs) >= 1)

scenario <- cargs[[1]]
this_scenario <- get_scenario(scenario, scenario_lookup)
my.path <- get_project_sim_path(this_scenario)  # simulated datasets live on project storage, not the home repo
my.name <- this_scenario$name

explicit_idx <- if (length(cargs) >= 2) suppressWarnings(as.integer(cargs[[2]])) else NA
slurm_idx <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA)))
array_idx <- if (!is.na(explicit_idx)) explicit_idx else slurm_idx

# Neither an explicit sim_index arg nor SLURM_ARRAY_TASK_ID was given ->
# we're being run locally/sequentially, not as one task of a cluster array.
run_all <- is.na(array_idx)

# ---------------------------------------------------------------------------
# 2. Load this scenario's data
# ---------------------------------------------------------------------------
message("Loading ", file.path(my.path, "obs_df.RDS"), " ...")
obs_df <- readRDS(file.path(my.path, "obs_df.RDS"))
message("Loaded obs_df: ", nrow(obs_df), " rows")

df_hus_all <- obs_df %>%
  filter(hus == 1) %>%
  select(sim, age, hus_careseek_mad, wealth_quintile, blood, stools, vomit_days, fever_days, country) %>%
  # country == 1 is the site that matches cases; countries 2:N are the
  # additional denominator-only sites. Factor-encoding (rather than leaving
  # it numeric) makes model.matrix dummy-code it with country == 1 as the
  # reference level, so it's treated as a categorical site effect.
  mutate(country = factor(country))

sims <- sort(unique(df_hus_all$sim))

out_dir <- get_project_checkpoint_dir(scenario)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 3. Run + checkpoint ONE sim, given its 1-based index into `sims`. Used for
# both single-sim mode (called once) and run-all mode (called in a loop).
# Skips and returns early only if this sim already has a SUCCESSFUL result,
# so a resubmitted/rerun job never redoes finished work but does retry sims
# that previously errored (or whose checkpoint file is unreadable).
# ---------------------------------------------------------------------------
run_and_checkpoint_one <- function(idx) {
  stopifnot(
    "sim_index is out of range for this scenario's sims" =
      idx >= 1 && idx <= length(sims)
  )
  s <- sims[idx]
  result_path <- file.path(out_dir, paste0(my.name, "sim_", s, ".rds"))

  if (file.exists(result_path)) {
    prev <- tryCatch(readRDS(result_path), error = function(e) NULL)
    if (!is.null(prev) && is.null(prev$error)) {
      message("[", scenario, "] sim ", s, " already done -- skipping.")
      return(invisible(NULL))
    }
    message("[", scenario, "] sim ", s, " has a failed or unreadable checkpoint (",
            if (is.null(prev)) "unreadable file" else prev$error, ") -- rerunning.")
  }

  df_hus_s <- df_hus_all %>% filter(sim == s)

  t0 <- Sys.time()
  res <- tryCatch(
    run_one_sim(s, df_hus_s),
    error = function(e) list(sim = s, error = conditionMessage(e))
  )
  saveRDS(res, result_path)

  status <- if (is.null(res$error)) "ok" else paste("ERROR:", res$error)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  message(sprintf("[%s] scenario=%s sim=%s finished in %ss -- %s",
                   format(Sys.time(), "%H:%M:%S"), scenario, s, elapsed, status))
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# 4. Dispatch: run-all mode loops over every sim then auto-combines; single-
# sim mode (the normal cluster path) runs just the one sim this job owns.
# ---------------------------------------------------------------------------
if (run_all) {

  message("No sim_index given and SLURM_ARRAY_TASK_ID not set -- running all ",
          length(sims), " sim(s) for scenario '", scenario, "' sequentially.")

  for (idx in seq_along(sims)) run_and_checkpoint_one(idx)

  message("All sims finished for scenario '", scenario, "' -- combining results...")
  source(here::here("simulation/4a-propensity-model-selection/combine_functions.R"))
  combine_scenario_results(scenario, scenario_lookup)

} else {

  run_and_checkpoint_one(array_idx)

}

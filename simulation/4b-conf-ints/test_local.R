# ==============================================================================
# test_local.R
#
# Local smoke test: run ONE simulation (default sim 1) through run_bootstrap.R,
# run_mestimation.R and run_montecarlo.R, then compare their point estimates.
#
# The three run_*.R scripts are NOT edited. This driver makes a patched COPY of
# each in a temp folder that
#   - reads obs_df.RDS from your local simulated-datasets folder instead of
#     get_project_sim_path() (an HPC path),
#   - writes checkpoints to ./local_test_out/<method>/ instead of
#     get_project_conf_int_dir() (an HPC path),
#   - takes the scenario / sim index from the settings below instead of the
#     command line,
#   - uses few bootstrap replicates / Monte Carlo draws and few workers (point
#     estimates don't depend on them; only the CIs do, and they're not compared).
# and runs each copy in its own R process.
#
# Usage (from anywhere inside the repo):
#   Rscript simulation/4b-conf-ints/test_local.R
# or source() it in RStudio. Edit the settings below first.
# ==============================================================================

.libPaths(c("~/Rlibs", .libPaths()))
library(dplyr)
library(here)
here::i_am("simulation/4b-conf-ints/test_local.R")

# ---- settings (EDIT THESE) ---------------------------------------------------
SCENARIO  <- "average"   # same string you'd pass to Rscript run_bootstrap.R
SIM_INDEX <- 1                      # position in the sorted list of sims (1 = first sim)

# folder holding the simulated datasets (relative to the repo root, or absolute).
# It is searched for obs_df.RDS: directly in it, or in a sub-folder that has
# SCENARIO in its path.
SIM_DATA_ROOT <- "simulation/output/simulated datasets"

N_BOOT    <- 20     # bootstrap replicates   (production: 1000)
N_MC      <- 200    # Monte Carlo draws      (production: 10000)
N_WORKERS <- 2      # parallel workers for the bootstrap / Monte Carlo

METHODS   <- c("bootstrap", "mestimation", "montecarlo")   # drop any to skip it
FRESH     <- TRUE   # delete ./local_test_out first so nothing stale is reused
REL_TOL   <- 1e-4   # tolerance for the m-estimation comparison (see below)

# m-estimation: skip the sandwich variance (the slow, memory-hungry part --
# geex differentiates the estimating function for every unit). Point estimates
# (the roots) are unaffected; the m-estimation CIs come out NA, which is fine
# here because only `est` is compared. Set FALSE to time the full run.
MEST_SKIP_VCOV <- TRUE
# ------------------------------------------------------------------------------

ROOT    <- here::here()
OUT_DIR <- file.path(ROOT, "simulation", "output", "local_test_out")
if (FRESH && dir.exists(OUT_DIR)) unlink(OUT_DIR, recursive = TRUE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- find obs_df.RDS ----------------------------------------------------------
data_root <- if (grepl("^(/|[A-Za-z]:)", SIM_DATA_ROOT)) SIM_DATA_ROOT else file.path(ROOT, SIM_DATA_ROOT)
stopifnot("SIM_DATA_ROOT does not exist" = dir.exists(data_root))
found <- list.files(data_root, pattern = "^obs_df\\.rds$", ignore.case = TRUE,
                    recursive = TRUE, full.names = TRUE)
if (length(found) > 1) {
  hit <- found[grepl(SCENARIO, found, fixed = TRUE)]
  if (length(hit) >= 1) found <- hit
}
if (length(found) != 1) {
  stop("Could not pick a single obs_df.RDS under ", data_root, ". Found:\n  ",
       paste(found, collapse = "\n  "),
       "\nSet SIM_DATA_ROOT to the folder that contains the right one.")
}
SIM_DIR <- dirname(found)
message("Using ", found)

# the scripts also read the per-sim LASSO formulas from the repo
mf <- here::here("simulation/output/model_formulas_by_sim",
                 paste0("model_formulas_by_sim_", SCENARIO, ".rds"))
if (!file.exists(mf)) {
  stop("Missing ", mf, "\nRun run_model_selection.R locally for this scenario first ",
       "(it creates the per-sim LASSO formulas).")
}

# ---- patch + run each script -------------------------------------------------
# replace exactly one occurrence of `from` (fails loudly if the script changed)
patch1 <- function(txt, from, to) {
  n <- sum(gregexpr(from, txt, fixed = TRUE)[[1]] > 0)
  if (n != 1) stop("expected exactly one match for: ", from, " (found ", n, ")")
  sub(from, to, txt, fixed = TRUE)
}

Sys.setenv(LT_SCENARIO = SCENARIO, LT_SIM_INDEX = as.character(SIM_INDEX),
           LT_SIM_DIR = SIM_DIR, LT_OUT_DIR = OUT_DIR,
           LT_BOOT = as.character(N_BOOT), LT_MC = as.character(N_MC),
           LT_WORKERS = as.character(N_WORKERS))

run_patched <- function(method) {
  script <- paste0("run_", method, ".R")
  txt <- paste(readLines(here::here("simulation/4b-conf-ints", script), warn = FALSE), collapse = "\n")

  txt <- patch1(txt, "cargs <- commandArgs(trailingOnly = TRUE)",
                'cargs <- c(Sys.getenv("LT_SCENARIO"), Sys.getenv("LT_SIM_INDEX"))')
  txt <- patch1(txt, "my.path <- get_project_sim_path(this_scenario)",
                'my.path <- Sys.getenv("LT_SIM_DIR")')
  txt <- patch1(txt, sprintf('get_project_conf_int_dir("%s", scenario)', method),
                sprintf('file.path(Sys.getenv("LT_OUT_DIR"), "%s")', method))
  if (method == "bootstrap") {
    txt <- patch1(txt, "\nR <- 1000\n", '\nR <- as.integer(Sys.getenv("LT_BOOT"))\n')
  }
  if (method == "montecarlo") {
    txt <- patch1(txt, "my_mc_sims <- 10000", 'my_mc_sims <- as.integer(Sys.getenv("LT_MC"))')
  }
  if (method == "mestimation" && MEST_SKIP_VCOV) {
    txt <- patch1(txt, "root_control = setup_root_control(start = sim.root.vec))",
                  "root_control = setup_root_control(start = sim.root.vec),\n                                compute_vcov = FALSE)")
    txt <- patch1(txt, "se_geex <- sqrt(diag(vcov(mestr_tac)))",
                  "se_geex <- rep(NA_real_, length(beta_geex))")
  }
  if (method != "mestimation") {
    txt <- patch1(txt, "n_workers <- future::availableCores()",
                  'n_workers <- as.integer(Sys.getenv("LT_WORKERS"))')
  }

  patched <- file.path(tempdir(), paste0("patched_", script))
  writeLines(txt, patched)

  message("\n===== ", method, " (sim index ", SIM_INDEX, ") =====")
  old <- setwd(ROOT); on.exit(setwd(old))   # here::i_am() needs to run inside the repo
  t0 <- Sys.time()
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(patched))
  if (status != 0) stop(method, " failed (exit status ", status, "); see the output above.")
  message(method, " finished in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s")
}

for (m in METHODS) run_patched(m)

# ---- read the checkpoints ----------------------------------------------------
read_ckpt <- function(method, element) {
  f <- list.files(file.path(OUT_DIR, method), pattern = "\\.rds$", full.names = TRUE)
  if (length(f) != 1) stop("expected one checkpoint in ", file.path(OUT_DIR, method), ", found ", length(f))
  res <- readRDS(f)
  if (!is.null(res$error)) stop(method, " recorded an error: ", res$error)
  res[[element]]
}
res <- list(
  bootstrap   = if ("bootstrap"   %in% METHODS) read_ckpt("bootstrap",   "cis_result_all"),
  mestimation = if ("mestimation" %in% METHODS) read_ckpt("mestimation", "df_results"),
  montecarlo  = if ("montecarlo"  %in% METHODS) read_ckpt("montecarlo",  "mc_norm_cis")
)
res <- res[!sapply(res, is.null)]

# ---- compare point estimates -------------------------------------------------
# Row identity: result_type / inc_type / hc_adjustment / gems_msd. The crude,
# enroll, efgh and denominator rows carry no hc_adjustment and are repeated for
# every approach (identical), so keep one copy of each.
key <- c("result_type", "inc_type", "hc_adjustment", "gems_msd")
extra <- c("gamma_cv", "cutoff_cv")

slim <- function(x, nm) {
  miss <- setdiff(c(key, "est"), names(x))
  if (length(miss)) stop(nm, " output is missing column(s): ", paste(miss, collapse = ", "))
  x |>
    select(all_of(key), est, any_of(extra)) |>
    distinct(across(all_of(key)), .keep_all = TRUE) |>
    rename_with(~ paste0(.x, "_", nm), c(est, any_of(extra)))
}

cmp <- slim(res[[1]], names(res)[1])
for (i in seq_along(res)[-1]) {
  cmp <- full_join(cmp, slim(res[[i]], names(res)[i]), by = key)
}

cat("\n==================== COMPARISON (sim ", SIM_INDEX, ", ", SCENARIO, ") ====================\n", sep = "")
cat("rows per method in the saved output (should be identical across methods):\n")
print(sapply(res, nrow))

cat("\nmissing estimates after joining (should all be 0):\n")
print(cmp |> summarise(across(starts_with("est_"), ~ sum(is.na(.x)))))

ref <- if ("bootstrap" %in% names(res)) "bootstrap" else names(res)[1]
others <- setdiff(names(res), ref)
for (o in others) {
  rel <- abs(cmp[[paste0("est_", o)]] - cmp[[paste0("est_", ref)]]) /
    pmax(abs(cmp[[paste0("est_", ref)]]), 1e-12)
  cmp[[paste0("rel_", o)]] <- rel

  tol <- if (o == "mestimation") REL_TOL else 1e-8   # geex solves numerically
  bad <- which(is.na(rel) | rel > tol)
  cat("\n---- ", o, " vs ", ref, ": ", length(bad), " of ", nrow(cmp),
      " rows differ by more than ", format(tol), " (relative) ----\n", sep = "")
  if (length(bad)) {
    print(cmp[bad, ] |>
            arrange(desc(rel)) |>
            select(all_of(key), starts_with("est_"), rel = all_of(paste0("rel_", o))) |>
            head(30), n = 30, width = Inf)
  }
  cat("max relative difference: ", format(max(rel, na.rm = TRUE)), "\n", sep = "")

  # fixed truncation cutoffs should be exactly identical
  for (v in extra) {
    a <- cmp[[paste0(v, "_", o)]]; b <- cmp[[paste0(v, "_", ref)]]
    if (!is.null(a) && !is.null(b)) {
      cat(v, ": max abs diff = ", format(max(abs(a - b), na.rm = TRUE)),
          " (n NA in ", ref, "/", o, ": ", sum(is.na(b)), "/", sum(is.na(a)), ")\n", sep = "")
    }
  }
}

out_csv <- file.path(OUT_DIR, "comparison.csv")
write.csv(cmp, out_csv, row.names = FALSE)
cat("\nFull side-by-side table: ", out_csv, "\n", sep = "")
cat("Tip: if rows differ, compare in this order: denominator, crude, enroll, efgh, then\n",
    "each hc_adjustment -- the first one that breaks points at the model or truncation.\n", sep = "")

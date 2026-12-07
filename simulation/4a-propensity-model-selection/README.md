# Group-lasso model selection on the HPC

Adapted from the original local script so that **one job = one simulation**,
following the RSPH HPC workflow (plan parallelization → per-job script →
array-submission bash script → submit & monitor → collect/recompile output).

## Project structure

This assumes your git repo root (where `here` will anchor to — it looks for
`.git`, `.Rproj`, `.here`, etc.) is `M-estim-incidence`, at
`/home/mgarc48/M-estim-incidence/`, with these files living in
`simulation/4a-propensity-model-selection/`:

```
/home/mgarc48/M-estim-incidence/                        <- repo root, `here()` anchors here
├── simulation/
│   ├── scenario_config.R                                 # scenario -> data path / file prefix lookup --
│   │                                                      #   lives here (not in 4a-.../) since other
│   │                                                      #   simulation steps also source it
│   ├── output/
│   │   └── model_formulas_by_sim/
│   │       ├── model_formulas_by_sim_average.rds        <- COMBINED per scenario -- commit this
│   │       ├── model_formulas_by_sim_low_cases.rds
│   │       └── ... (one combined .rds per scenario)
│   └── 4a-propensity-model-selection/
│       ├── combine_functions.R                # combine_scenario_results(), shared by both scripts below
│       ├── run_model_selection.R              # per-job worker (was the local loop)
│       ├── combine_model_selection_results.R  # step 5: collect & recompile output
│       ├── submit_model_selection_jobs.sh     # step 3: submit one scenario's array job + auto-chained combine job
│       ├── submit_all_scenarios.sh            # convenience: submit all nine scenarios
│       ├── get_n_sims.R                       # helper: auto-detects N_SIMS for the submit scripts
│       └── test_model_selection_local.R       # smoke-test a few sims locally (writes no checkpoints)
```

The **simulated input data**, **per-sim checkpoint files**, and **SLURM
scratch logs** are all too large for the home-directory repo/git, so they
live instead under a separate cluster project directory
(`PROJECT_ROOT` in `scenario_config.R`):

```
/projects/dbenkes/maria/M-estim-incidence/               <- PROJECT_ROOT
├── simulated datasets/
│   ├── average/obs_df.RDS                                <- your existing input data, moved here by hand
│   ├── low cases/obs_df.RDS
│   └── ... (one subfolder per scenario, same names as before)
└── model_formulas_by_sim/
    ├── average/
    │   ├── avg_sim_1.rds                                  <- PER-SIM checkpoints
    │   └── ... (one file per sim)
    ├── ... (one subfolder per scenario)
    └── scratch/                                           <- SLURM stdout/stderr logs (created on the cluster)
```

`PROJECT_ROOT` is set in `scenario_config.R`, but `submit_model_selection_jobs.sh`
also hard-codes the scratch-log path (`PROJECT_SCRATCH_DIR`). **If the project
folder ever moves, update both** so the logs land next to the checkpoints.

Only the final **combined** `.rds` per scenario stays in the home-directory
repo (it's the small, trackable deliverable) — everything else large or
regenerable lives under `PROJECT_ROOT` instead.

`here::i_am()` in `run_model_selection.R`, `combine_model_selection_results.R`,
`get_n_sims.R`, and `test_model_selection_local.R` is hard-coded to
`"simulation/4a-propensity-model-selection/<script>.R"` — this is what lets
`here::here()` resolve correctly from the repo root no matter what directory
you `Rscript` from. The rest of the `.R` files (other than `scenario_config.R`,
which lives one level up in `simulation/` since other simulation steps also
source it) live directly in `simulation/4a-propensity-model-selection/`
(no `R/` subfolder), and the `source(here::here(...))` calls match that
layout. **If you move these files to a different folder, update
`here::i_am(...)` and every `source(here::here(...))` path to match** — each
string has to equal that file's actual path relative to your repo root, or
`here` can't find it and throws `"Could not find associated project..."`.

The `submit_*.sh` scripts `cd` into their own directory automatically (via
`$BASH_SOURCE`), so you can run them from anywhere, e.g.:
```bash
"simulation/4a-propensity-model-selection/submit_model_selection_jobs.sh" average empire
```

## The model

For each sim, `run_model_selection.R` fits a cross-validated **group lasso
with logistic loss** (`cv.gglasso(..., loss = "logit")`) for
`hus_careseek_mad` on all main effects and all two-way interactions of `age`,
`wealth_quintile`, `blood`, `stools`, `vomit_days`, `fever_days`, and
`country`.

- **Outcome coding**: gglasso's logistic loss needs `y` coded −1/1; the
  script converts a 0/1, logical, or 2-level factor outcome automatically and
  stops if a sim has only one outcome class.
- **Groups**: all main-effect columns form one group; each two-way
  interaction term (with all of its dummy columns, e.g. every
  `wealth_quintile` level × `stools`) forms its own group. Columns are mapped
  to their formula terms by position, via the `assign` attribute that
  `model.matrix()` records — not by parsing column names.
- **Penalties**: the main-effects group is **unpenalized** (`pf = 0`), since
  every main effect is forced into the final formula anyway; interaction
  groups use gglasso's default weight, √(group size). The lasso is therefore
  choosing only among interactions.
- **Standardization**: every column of the design matrix is centered and
  scaled to SD 1 before fitting (gglasso doesn't do this itself), so a
  group's penalty doesn't depend on its units. Saved coefficients are
  back-transformed to the original scale.
- **Cross-validation**: 5 folds, choosing
  `lambda.min` by CV logistic loss.
- **Output formula**: every main effect plus whichever interaction terms have
  non-zero coefficients at `lambda.min`.
- **Safety checks**: each sim stops with an informative error (saved to its
  checkpoint as `$error`) if predictors contain NAs, the coefficient rows
  don't line up with the design-matrix columns, or groups aren't contiguous.

## What changed from the local script

- **Multi-site denominator + `country` predictor**: `obs_df`'s HUS rows now
  come from all denominator sites (country == 1, the site matching cases,
  plus the additional denominator-only sites), not just country == 1.
  `run_model_selection.R` selects/models on all of them, and `country` is
  treated as a categorical predictor (dummy-coded, country == 1 as the
  reference level) whose main effect is always forced into the final
  formula, same as `age`/`wealth_quintile`/etc. Every scenario has 7
  countries by design.
- **Packages**: uses plain `library()` calls (`gglasso`, `dplyr`, `here`),
  added `here` since the original script relied on `here::here()` without
  ever loading/declaring it. Dropped `foreach`/`doParallel` — they
  parallelized *across sims inside one R
  session*; that job is now done by SLURM running many single-sim jobs at
  once, so each job stays single-threaded (as the original code's own
  comments intended for `cv.gglasso`).
- **Scenario selection**: the nine `my.path <- ...; my.name <- ...` chunks
  you used to hand-pick by commenting/uncommenting are now one lookup table
  (`scenario_config.R`) keyed by a `scenario` command-line argument.
- **One sim per job**: `run_model_selection.R` runs exactly one sim, chosen
  by an array index — either an explicit second command-line arg (for local
  testing) or `$SLURM_ARRAY_TASK_ID`, which `sbatch --array=1-N` sets per
  task automatically.
- **Checkpointing**: each job skips and exits early only if its result file
  already exists **and holds a successful result**. A sim whose checkpoint
  recorded an error (or whose file is unreadable, e.g. from a job killed
  mid-write) is rerun automatically, so resubmitting a scenario retries
  failures without redoing finished sims.
- **Combine step split out**: stitching the per-sim `.rds` files back into
  one named list now happens in a separate script
  (`combine_model_selection_results.R`), run once after the array finishes —
  matching the deck's "collect & recompile output" step, rather than being
  the last few lines of the same long-running job.

## One-time setup: personal R library

`gglasso` (and possibly others) isn't in this cluster's shared R library.
All the R scripts start with:
```r
.libPaths(c("~/Rlibs", .libPaths()))
```
so they check a personal library first, before falling back to the cluster's
shared one. Install your packages into `~/Rlibs` however you prefer — this
line is all that's needed for the scripts to find them there afterward, on
the login node, interactive-cpu nodes, or real array jobs alike. Zero
penalty weights with logistic loss need gglasso 1.4 or later
(`packageVersion("gglasso")`).

## Before re-running a scenario with changed model code

Checkpoints from an earlier version of the model count as finished sims, so
the array would skip every one of them. **Move or rename the scenario's
checkpoint folder** (e.g. `model_formulas_by_sim/average/` under
`PROJECT_ROOT`) before resubmitting.

## Usage on the cluster

```bash
# 1. Test one sim locally/interactively first (see "Testing locally" below)
Rscript run_model_selection.R average 1

# 2. Submit the full array for one scenario (one task per sim). N_SIMS is
#    auto-detected from the scenario's data if you don't pass it -- see
#    get_n_sims.R. This also auto-chains a combine job that runs once the
#    whole array finishes successfully (via `sbatch --dependency=afterok:...`)
#    -- no manual step 4 needed on the happy path.
./submit_model_selection_jobs.sh average empire

# ...or submit all nine scenarios at once (auto-detects N_SIMS once, since
# all scenarios have the same number of sims, and reuses it for all nine)
./submit_all_scenarios.sh empire

# 3. Monitor
squeue -u <your-username>

# 4. If some tasks failed/crashed (so the auto-chained combine job never
#    ran, or ran on an incomplete set), resubmit the scenario -- finished
#    sims are skipped and failed ones rerun -- and then combine by hand:
Rscript combine_model_selection_results.R average
```

`submit_model_selection_jobs.sh` requests 1 CPU / 12G RAM / 15 minutes per
task, tuned from a single-sim test on `empire` (~36 s wall time, ~8.3 GB peak
memory, almost all from loading the full `obs_df`). Each task's log in
`PROJECT_ROOT/model_formulas_by_sim/scratch/` ends with `/usr/bin/time -v`
output (Slurm accounting is disabled on this cluster, so `sacct`/`seff`
report nothing); check the "Maximum resident set size (kbytes)" and elapsed
wall-clock lines from your first array and adjust `--mem-per-cpu` and
`--time` to match.

## Testing locally

`test_model_selection_local.R` runs a few sims with the exact
`run_one_sim()` from `run_model_selection.R`, **without writing any
checkpoint files** (so it can't make the real array skip a sim). For each
sim it prints the runtime, any warnings (e.g. gglasso convergence), and the
selected formula, and leaves a `results` list in your session. Edit the
settings at the top — `scenario` and `sim_idx` — then run it in RStudio or
with (it reads `obs_df.RDS` from the repo's own
`simulation/output/simulated datasets/<scenario>/`, not from `PROJECT_ROOT`):

```bash
Rscript simulation/4a-propensity-model-selection/test_model_selection_local.R
# or choose the scenario and sim(s) on the command line:
Rscript simulation/4a-propensity-model-selection/test_model_selection_local.R average 1 2
```

### Timing a sim on the HPC

The same script runs on a compute node. When the repo has no local copy of
`obs_df.RDS` (as on the cluster), it reads the `PROJECT_ROOT` copy instead.
It still writes no checkpoints. Submit one sim with the same resources the
array uses:

```bash
cd ~/M-estim-incidence/simulation/4a-propensity-model-selection
sbatch --partition=empire --nodes=1 --ntasks-per-node=1 --cpus-per-task=1 \
  --mem-per-cpu=16G --time=02:00:00 --job-name=modsel_test \
  --output=/projects/dbenkes/maria/M-estim-incidence/model_formulas_by_sim/scratch/modsel_test_%j.out \
  --wrap="/usr/bin/time -v Rscript test_model_selection_local.R average 1"
```

When it finishes, the log shows the data-loading time, the per-sim time
(`sim ... -- N seconds`), and, from `/usr/bin/time`, the job's total
`Elapsed (wall clock) time` and peak memory (`Maximum resident set size`).

`run_model_selection.R` also has a **run-all mode**: if you give it a
scenario but no sim index, and it's not running under `sbatch --array`
(i.e. `SLURM_ARRAY_TASK_ID` isn't set), it runs every sim for that scenario
one after another and then automatically combines the results -- equivalent
to running `combine_model_selection_results.R` yourself afterward.

```bash
# Runs every sim for the 'average' scenario sequentially, then combines
Rscript run_model_selection.R average
```

This writes real checkpoints and is only practical for scenarios small
enough to run on a laptop; on the actual HPC you almost always want the
array-based path above so sims run in parallel across jobs.

## Syncing with GitHub

Push the **combined** `model_formulas_by_sim_<scenario>.rds` files — that's
the actual deliverable, and it's the only thing in this workflow that lives
under the home-directory repo. The simulated input data, per-sim checkpoint
files, and SLURM scratch logs all live under `PROJECT_ROOT`
(`/projects/dbenkes/maria/M-estim-incidence/`) instead, well outside the
repo, so there's nothing to `.gitignore` for them and no risk of noisy diffs
or accidentally committing large files.

After a scenario's array + auto-combine job finish on the HPC:

```bash
git add simulation/output/model_formulas_by_sim/model_formulas_by_sim_average.rds
git commit -m "Add combined model formulas for average scenario"
git push
```

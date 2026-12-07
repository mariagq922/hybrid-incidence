# Confidence intervals on the HPC

Adapted from `4-conf-ints.R` (orchestrator), `4a-sim-boot-all.R` (bootstrap),
`4b1-sim-m-estim-trimhc-95.R` (m-estimation), and `4c1-sim-mc-trimhc-95.R`
(Monte Carlo), following the same "one job = one simulation" design as the
LASSO model-selection pipeline (`simulation/4a-propensity-model-selection/`),
which this pipeline depends on for its per-sim LASSO formulas.

## Multi-site denominator + healthcare-seeking models

`obs_df`'s `hus == 1` rows span all denominator sites (`country == 1`, the
site matching cases, plus the additional denominator-only sites), so every
careseeking/propensity-score model in this pipeline (`m.hus`/`m.ps` and
their LASSO counterparts, `m.efgh1`, `m.efgh2`, the stratified `hc.prop`
tables in `run_bootstrap.R`) is fit on **all** sites' HUS data by design --
more data to estimate the same careseeking behavior with. Their predictions
are then only ever *used* for `case == 1` rows (case rows are always
`country == 1`, since cases are only ever simulated at that site), so this
falls out naturally from each script's existing `tac_pos`/`case`
multipliers -- no extra filtering was needed for that part.

The **population/denominator** side is different: `pop == 1` rows also now
span all 7 sites, but the denominator must stay restricted to `country ==
1`'s population, since that's the only site cases were ever drawn from.
Pooling all 7 sites' population counts into the denominator would silently
deflate every incidence estimate by roughly the number of sites. All three
methods' area/denominator model and weight (`m.area`/`p.area`/`w.area`,
`wt.d`/`w.d`, and the M-estimation `ef_area`/`ef_denom` estimating
equations) are restricted to `pop == 1 & country == 1` accordingly.
`run_ps_summary.R` has no population/denominator logic at all, so it needed
no change here.

## Project structure

```
/home/mgarc48/M-estim-incidence/                        <- repo root
├── simulation/
│   ├── scenario_config.R                # shared scenario -> path/name lookup (used by other steps too)
│   ├── output/
│   │   ├── model_formulas_by_sim/       # from the LASSO pipeline -- bootstrap reads this
│   │   │   └── model_formulas_by_sim_<scenario>.rds
│   │   └── analysis results/
│   │       └── <scenario>/              # final combined CI outputs land here (below)
│   └── 4b-conf-ints/
│       ├── run_bootstrap.R              # per-job worker: bootstrap CIs (multi-core)
│       ├── run_mestimation.R            # per-job worker: m-estimation CIs (single-core)
│       ├── run_montecarlo.R             # per-job worker: Monte Carlo CIs (multi-core)
│       ├── run_ps_summary.R             # per-job worker: PS summary stats (single-core, standalone)
│       ├── conf_int_shared.R            # code shared by the bootstrap / m-estimation / Monte Carlo workers
│       ├── combine_conf_int_functions.R # per-method combine logic
│       ├── combine_conf_int_results.R   # step 5: collect & recompile output
│       ├── submit_conf_int_jobs.sh      # submit any subset of the 4 methods, one scenario
│       └── submit_all_scenarios.sh      # convenience: submit any subset of the 4 methods, every scenario
```

The **simulated input data**, **per-sim checkpoint files**, and **SLURM
scratch logs** are all too large for the home-directory repo/git, so they
live instead on project storage (`PROJECT_ROOT` in `scenario_config.R`,
shared with the LASSO pipeline):

```
/projects/entericsepi/maria/M-estim-incidence/           <- PROJECT_ROOT
├── simulated datasets/                    <- same input data the LASSO pipeline reads
│   ├── average/obs_df.RDS
│   └── ... (one subfolder per scenario)
└── conf_ints_by_sim/
    ├── bootstrap/<scenario>/sim_*.rds     <- per-sim checkpoints
    ├── mestimation/<scenario>/sim_*.rds
    ├── montecarlo/<scenario>/sim_*.rds
    ├── ps_summary/<scenario>/sim_*.rds
    └── scratch/                           <- SLURM stdout/stderr logs (created on the cluster)
```

Final combined outputs land in the home-directory repo, in each scenario's
`simulation/output/analysis results/<scenario>/` folder (this is what
`this_scenario$analysis.path` in `scenario_config.R` resolves to), so
anything downstream (e.g. `4d-clean-join-results.R`) that expects to find
them there keeps working unchanged:

| Method | Files |
|---|---|
| Bootstrap | `boot_ci_all.RDS` |
| M-estimation | `geex_ci.RDS` |
| Monte Carlo | `mc_norm_ci.RDS` |
| PS summary | `ps_summary.RDS` |

## Shared code and matching output across methods

`conf_int_shared.R` holds what the three CI methods have in common, so they
can't drift apart: the "true" PS formula, `select_gamma_cv()`,
`compute_fixed_cutoffs()`, the 15 healthcare-seeking approaches
(`make_approach_specs()`) and their 4-approach subset (`make_approach_specs_core()`), and `build_cis_result()` (the labeling step). The
first three were moved verbatim out of `run_bootstrap.R`.

Bootstrap outputs all 15 approaches (`hc_adjustment`) x `gems_msd` (0 = all
diarrhea, 1 = MSD). M-estimation and Monte Carlo output only 4 of them, via
`make_approach_specs_core()`: `ps_weight` (main-terms PS), `ps_weight_trunc_cv`
(main-terms PS + CV truncation), `ps_weight_lasso` (LASSO PS) and
`ps_weight_trunc_cv_lasso` (LASSO PS + CV truncation). `gamma_cv` /
`cutoff_cv` are filled in for the CV-truncation approaches. Bootstrap's CIs are
`wald_cis_*` / `perc_cis_*`; m-estimation's are Wald intervals from the
sandwich variance and Monte Carlo's are 2.5% / 97.5% quantiles of the draws,
both in `ci_lower` / `ci_upper`. For m-estimation the CV truncation cutoffs
are fixed (computed once from the whole sim's data) rather than re-estimated
inside the sandwich variance. All three use the same `compute_fixed_cutoffs()`
call (same seed, same order), so `gamma_cv` / `cutoff_cv` are identical across
methods for a given sim. `run_ps_summary.R` keeps its own copy of
`select_gamma_cv()` by design.

Checkpoints from before the 4-approach change contain the extra approaches;
`is_core_format()` detects them, so resubmitting m-estimation / Monte Carlo
reruns those sims. Downstream joins of bootstrap against the other two
methods will have unmatched `hc_adjustment` levels for the 11 approaches
that m-estimation / Monte Carlo no longer produce.

## Propensity-score summary (`ps-summary`)

`run_ps_summary.R` is a **separate, standalone pipeline step** -- it is
*not* part of the bootstrap resampling workflow, even though it summarizes
the same propensity-score models bootstrap's `ps_weight`/`ps_weight_lasso`
approaches use. For each sim, it fits the main-terms and LASSO
healthcare-seeking propensity models once on the whole (unresampled) sim
data -- the same way the "observed" point estimate is computed before
bootstrapping -- and summarizes the resulting propensity scores among
`case == 1` rows (the same subset `run_bootstrap.R`'s
`compute_fixed_cutoffs()` uses for its CV-truncation cutoff):
`ps_mean`, `ps_median`, `ps_min`, `ps_max`, `ps_q1`, `ps_q3`, `ps_p95`, `ps_p99`, and
`ps_p_cv` (the PS value at the CV-selected `gamma_cv` quantile, i.e.
`quantile(ps, gamma_cv)`). It also saves `hc_prop`, the marginal %
care-seeking (mean `hus_careseek_mad` among `hus == 1` rows), computed the
same way as `run_bootstrap.R`'s `inc_fun()` "APPROACH 1". The combined
`ps_summary.RDS` has one row per sim per model (`main_terms`, `lasso`).

Because it's decoupled from the bootstrap array, `ps-summary` runs (and can
be resubmitted) independently -- it doesn't wait on or block the much
slower R=1000-replicate bootstrap jobs, and vice versa. It duplicates a
small amount of logic from `run_bootstrap.R` (`select_gamma_cv()`, the
main-terms formula) by design, so it has no dependency on
`run_bootstrap.R` finishing or even running at all.

## Parallelization: what runs where

- **Bootstrap & Monte Carlo**: multi-core per job. Each sim's R=1000
  bootstrap replicates (or 10,000 Monte Carlo draws) parallelize *within*
  that one job across `SLURM_CPUS_PER_TASK` workers, via
  `future::plan(multisession, workers = ...)`. Separate sims still run as
  separate SLURM array tasks -- parallelism happens at both levels
  simultaneously.
- **M-estimation**: single process per job, no internal parallelization at
  all. Each sim is one `geex::m_estimate()` fit -- there's no inner loop
  worth parallelizing, so all parallelism across sims comes from separate
  array tasks only.
- **PS summary**: also single process per job, same reasoning as
  m-estimation -- each sim is a couple of `glm()` fits plus a small CV loop,
  no inner loop worth parallelizing.

`submit_conf_int_jobs.sh` requests 8 CPUs/task for bootstrap and Monte
Carlo, 1 CPU/task for m-estimation and ps-summary. Like the LASSO
pipeline's resource settings, these (plus `--mem-per-cpu`/`--time`) are
untuned starting points -- test one sim locally/interactively first and
adjust based on real timing.

## Usage

```bash
# Test one sim locally/interactively first (module load R, cd into this folder)
Rscript run_bootstrap.R average 1
Rscript run_mestimation.R average 1
Rscript run_montecarlo.R average 1
Rscript run_ps_summary.R average 1

# Submit all four methods for one scenario (auto-detects N_SIMS)
./submit_conf_int_jobs.sh average empire all

# ...or just the ones you want -- e.g. ps-summary alone, independent of and
# much faster than the bootstrap array
./submit_conf_int_jobs.sh average empire ps-summary
./submit_conf_int_jobs.sh average empire bootstrap,monte-carlo
./submit_conf_int_jobs.sh average empire m-estimation

# Monitor
squeue -u <your-username>
```

Each method's array job auto-chains its own combine job (via `sbatch
--dependency=afterok`), so final files appear in each scenario's
`simulation/output/analysis results/<scenario>/` folder without a manual
step, same as the LASSO pipeline.

## Running all scenarios for one or more methods

`submit_all_scenarios.sh` wraps `submit_conf_int_jobs.sh` in a loop over
every scenario (`average`, `low_cases`, `high_cases`, `low_careseek`,
`high_careseek`, and the four combinations of case/careseek levels), for
whichever method(s) you choose. As with a single scenario, each
scenario+method array runs independently and simultaneously on the
cluster, and each auto-chains its own combine job.

```bash
# One method, every scenario
./submit_all_scenarios.sh empire bootstrap

# A subset of methods, every scenario
./submit_all_scenarios.sh empire bootstrap,monte-carlo

# All four methods, every scenario
./submit_all_scenarios.sh empire all

# Pin N_SIMS explicitly instead of auto-detecting
./submit_all_scenarios.sh empire ps-summary 1000

# Monitor
squeue -u <your-username>
```

`N_SIMS` is auto-detected once (from `average`) and reused for every
scenario, since all scenarios share the same sim count -- this avoids
re-reading each scenario's `obs_df.RDS` just to count rows.

**`high_pop_clusters` is intentionally excluded** from
`submit_all_scenarios.sh`'s scenario list -- it's a sensitivity-analysis
scenario, not one of the core nine, so submit it on its own when needed:

```bash
./submit_conf_int_jobs.sh high_pop_clusters empire all
```

## Running locally without SLURM

Each `run_*.R` script also has run-all mode: omit `sim_index` (and don't run
under `sbatch --array`) and it runs every sim for that scenario sequentially,
then auto-combines -- e.g. `Rscript run_bootstrap.R average`. Useful for
testing, but bootstrap/Monte Carlo in particular can be slow run this way on
a laptop, since you lose the array-level parallelism across sims (though
each sim still uses multiple cores for its own replicates/draws).

## One behavior change from the original scripts

A consequence of moving from "all sims processed together in one script
run" to "one sim per job" -- worth knowing about, not a bug:

- **Random seeding is now per-sim.** The originals set one global seed
  (`set.seed(2024)` for bootstrap, `set.seed(2025)` for Monte Carlo) covering
  the entire multi-sim run. With sims now in separate jobs,
  `run_bootstrap.R`/`run_montecarlo.R` seed each sim individually
  (`2024 + s` / `2025 + s`) so sims get independent random streams instead
  of accidentally identical ones.

Note: the original scripts also tracked per-replicate/per-sim runtimes and
(for m-estimation and Monte Carlo) logged them to `simulation/sim
data/runtimes.csv` and `geex_times.RDS`. That timing capture has been
removed entirely from this pipeline -- none of the `run_*.R` or combine
scripts track or save runtimes.

## A couple of things found and fixed while adapting

- **`run_mestimation.R`**: the original's result-labeling used a loop index
  as the "sim" column (`bind_rows(lapply(seq_along(m_results), function(sim)
  {... mutate(sim = sim) ...}))`), which only worked because sims happened
  to be numbered 1..max.sim with no gaps. In the per-job version that index
  would always be 1 regardless of which sim actually ran -- fixed to use the
  actual sim id directly.
- **`run_montecarlo.R`**: the original defined `f.sim.mc.normal()` twice;
  R silently keeps only the second definition when sourcing a script with a
  duplicate function name, so the first (lines 107-175 in the original) was
  dead code and isn't carried over here.
- **`run_montecarlo.R`** also sourced `scenario_config.R` from
  `"simulation/HPC propensity model selection/scenario_config.R"` --
  the LASSO pipeline's folder, not where `scenario_config.R` actually lives
  (`simulation/scenario_config.R`, shared across simulation steps). This
  would have failed outright with a "file not found" error; fixed to match
  the other `run_*.R`/combine scripts.
- **`run_bootstrap.R`** read the combined LASSO formulas from
  `"simulation/model_formulas_by_sim/model_formulas_by_sim_<scenario>.rds"`,
  but the LASSO pipeline's combine step actually saves them to
  `"simulation/output/model_formulas_by_sim/..."` (note `output/`) -- fixed
  to match.
- **`combine_conf_int_functions.R`**'s `read_checkpoints()` looked for
  per-sim files in `"simulation/conf_ints_by_sim/<method>/<scenario>"`,
  while all three `run_*.R` scripts wrote their checkpoints to
  `"simulation/output/conf_ints_by_sim/<method>/<scenario>"` (note
  `output/`) -- a mismatch that would have made the combine step fail with
  "No result files found" even after a fully successful array run. Now that
  checkpoints live on project storage, both read and write go through the
  same `get_project_conf_int_dir()` helper, so this can't drift apart again.

#!/bin/bash
# ==============================================================================
# submit_model_selection_jobs.sh
#
# Submits one SLURM job array for a single scenario's group-lasso model
# selection -- one array task per simulation. run_model_selection.R picks up
# its sim from $SLURM_ARRAY_TASK_ID, which SLURM sets automatically per task.
#
# Usage:
#   ./submit_model_selection_jobs.sh <scenario> <partition> [n_sims]
#
# Example:
#   ./submit_model_selection_jobs.sh average empire         # auto-detects n_sims
#   ./submit_model_selection_jobs.sh average empire 1000     # or set it explicitly
#
# Array-task resources are tuned from a single-sim test on empire (2026-10-01,
# logit group lasso, 5-fold CV): ~36 s wall time (7 s loading obs_df, 20 s
# fitting) and ~8.3 GB peak memory, almost all from loading the full obs_df.
# Requests below are ~1.5x that memory and ~25x that time. Re-check if the
# data size or model changes.
# ==============================================================================

SCENARIO=${1:?Error: must provide SCENARIO (average, low_cases, high_cases, low_careseek, high_careseek, low_cases_low_careseek, low_cases_high_careseek, high_cases_low_careseek, high_cases_high_careseek)}
PARTITION=${2:?Error: must provide PARTITION (e.g. empire)}
N_SIMS=${3:-}

# cd into this script's own directory so `Rscript run_model_selection.R` and
# the scratch/ output path resolve correctly no matter where you called
# submit_model_selection_jobs.sh from.
cd "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ -z "${N_SIMS}" ]; then
  echo "N_SIMS not provided -- auto-detecting from data for scenario '${SCENARIO}'..."
  N_SIMS=$(Rscript --vanilla get_n_sims.R "${SCENARIO}" | tail -n1 | tr -d '[:space:]')
  if ! [[ "${N_SIMS}" =~ ^[0-9]+$ ]]; then
    echo "Error: could not auto-detect N_SIMS (got '${N_SIMS}'). Pass it explicitly as a 3rd argument instead." >&2
    exit 1
  fi
  echo "Detected ${N_SIMS} simulations for scenario '${SCENARIO}'"
fi

# obs_df.RDS is too large for the home-repo git checkout, so it (and the
# per-sim checkpoint/scratch output) live on project storage instead --
# see scenario_config.R's PROJECT_ROOT / PROJECT_SCRATCH_DIR.
PROJECT_SCRATCH_DIR="/projects/dbenkes/maria/M-estim-incidence/model_formulas_by_sim/scratch"
mkdir -p "${PROJECT_SCRATCH_DIR}"

# --parsable prints just the job id, so we can chain the combine step after it.
# `/usr/bin/time -v` prints peak memory (and wall time) for the Rscript
# process into the scratch .out log when it exits -- including when it gets
# OOM-killed, since the kernel still reports resource usage for a process at
# the moment it's reaped, regardless of how it died. Needed because Slurm
# accounting storage is disabled on this cluster, so sacct/seff report
# nothing for any job, past or future -- this is the alternative that
# doesn't depend on it. Look for the "Maximum resident set size (kbytes)"
# line in the log after a run. If `/usr/bin/time` isn't installed on a given
# node (rare, but possible on minimal images), you'll see a
# "No such file or directory" error instead of R's own output -- ask if you
# hit that and we'll switch to a `ps`-polling wrapper instead.
ARRAY_JOB_ID=$(sbatch --parsable --array=1-${N_SIMS} \
  --partition=${PARTITION} \
  --nodes=1 \
  --ntasks-per-node=1 \
  --cpus-per-task=1 \
  --mem-per-cpu=12G \
  --time=00:15:00 \
  --job-name=modsel_${SCENARIO} \
  --output=${PROJECT_SCRATCH_DIR}/modsel_${SCENARIO}_%A_%a.out \
  --wrap="/usr/bin/time -v Rscript run_model_selection.R ${SCENARIO}")

echo "Submitted array job ${ARRAY_JOB_ID} (${N_SIMS} tasks) for scenario '${SCENARIO}'"

# afterok:<id> means this only runs if every array task exits 0. If some
# sims error out inside run_model_selection.R (caught by tryCatch, saved as
# {error=...}) the task itself still exits 0, so afterok still fires --
# check the combine step's own warning about failed sims, and scratch/ logs,
# to catch those. If a task instead crashes/gets OOM-killed (nonzero exit),
# this combine job is skipped; rerun submit_model_selection_jobs.sh for the
# missing sims, then run combine_model_selection_results.R by hand.
sbatch --dependency=afterok:${ARRAY_JOB_ID} \
  --partition=${PARTITION} \
  --nodes=1 \
  --ntasks-per-node=1 \
  --cpus-per-task=1 \
  --mem-per-cpu=4G \
  --time=00:30:00 \
  --job-name=combine_${SCENARIO} \
  --output=${PROJECT_SCRATCH_DIR}/combine_${SCENARIO}_%j.out \
  --wrap="Rscript combine_model_selection_results.R ${SCENARIO}"

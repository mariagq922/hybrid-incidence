#!/bin/bash
# ==============================================================================
# submit_conf_int_jobs.sh
#
# Submits SLURM array job(s) -- one array task per simulation -- for one or
# more confidence-interval methods on a single scenario. Each method gets
# its own array (all running independently/simultaneously) plus an
# auto-chained combine job (via `sbatch --dependency=afterok`).
#
# Usage:
#   ./submit_conf_int_jobs.sh <scenario> <partition> <methods> [n_sims]
#
#   <methods>  comma-separated subset of: bootstrap,m-estimation,monte-carlo,ps-summary
#              or "all" for all four
#   [n_sims]   optional; auto-detected from the scenario's data if omitted
#
# Examples:
#   ./submit_conf_int_jobs.sh average empire all
#   ./submit_conf_int_jobs.sh average empire bootstrap,monte-carlo
#   ./submit_conf_int_jobs.sh average empire m-estimation 1000
#   ./submit_conf_int_jobs.sh average empire ps-summary
#
# Resource profiles per method (bootstrap/monte-carlo get multiple CPUs
# since their R=1000 / mc_sim=10000 replicates parallelize within one sim's
# job via future::plan(multisession); m-estimation and ps-summary get
# exactly 1 CPU since each sim is a handful of glm()/geex fits with no
# internal loop worth parallelizing -- all parallelism across sims comes
# from separate array tasks in every case). ps-summary is NOT part of the
# bootstrap workflow -- it's a separate, much cheaper array (a few glm()
# fits per sim vs. R=1000 bootstrap replicates), so it can run and finish
# independently of -- and much faster than -- the bootstrap array.
# --cpus-per-task / --mem-per-cpu / --time below are untuned starting
# points -- test one sim locally/interactively first (see README) and
# adjust based on real timing, same as was done for the LASSO
# model-selection pipeline.
# ==============================================================================

SCENARIO=${1:?Error: must provide SCENARIO}
PARTITION=${2:?Error: must provide PARTITION (e.g. empire)}
METHODS_ARG=${3:?Error: must provide METHODS (comma-separated: bootstrap,m-estimation,monte-carlo,ps-summary, or "all")}
N_SIMS=${4:-}

# cd into this script's own directory so relative paths (Rscript calls,
# scratch/ output, the sibling get_n_sims.R) resolve correctly no matter
# where you called this script from.
cd "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ "${METHODS_ARG}" == "all" ]; then
  METHODS=("bootstrap" "m-estimation" "monte-carlo" "ps-summary")
else
  IFS=',' read -ra METHODS <<< "${METHODS_ARG}"
fi

for M in "${METHODS[@]}"; do
  if [[ "${M}" != "bootstrap" && "${M}" != "m-estimation" && "${M}" != "monte-carlo" && "${M}" != "ps-summary" ]]; then
    echo "Error: unrecognized method '${M}'. Must be one of: bootstrap, m-estimation, monte-carlo, ps-summary" >&2
    exit 1
  fi
done

if [ -z "${N_SIMS}" ]; then
  echo "N_SIMS not provided -- auto-detecting from data for scenario '${SCENARIO}'..."
  N_SIMS=$(Rscript --vanilla "../4a-propensity-model-selection/get_n_sims.R" "${SCENARIO}" | tail -n1 | tr -d '[:space:]')
  if ! [[ "${N_SIMS}" =~ ^[0-9]+$ ]]; then
    echo "Error: could not auto-detect N_SIMS (got '${N_SIMS}'). Pass it explicitly as a 4th argument instead." >&2
    exit 1
  fi
  echo "Detected ${N_SIMS} simulations for scenario '${SCENARIO}'"
fi

# obs_df.RDS is too large for the home-repo git checkout, so it (and the
# per-sim checkpoint/scratch output) live on project storage instead --
# see scenario_config.R's PROJECT_ROOT / PROJECT_CONF_INT_SCRATCH_DIR.
PROJECT_CONF_INT_SCRATCH_DIR="/projects/dbenkes/maria/M-estim-incidence/conf_ints_by_sim/scratch"
mkdir -p "${PROJECT_CONF_INT_SCRATCH_DIR}"

for M in "${METHODS[@]}"; do
  case "${M}" in
    bootstrap)
      SCRIPT="run_bootstrap.R"
      CPUS=8
      MEM_PER_CPU="4G"
      TIME="04:00:00"
      ;;
    m-estimation)
      SCRIPT="run_mestimation.R"
      CPUS=1
      MEM_PER_CPU="16G"
      TIME="02:00:00"
      ;;
    monte-carlo)
      SCRIPT="run_montecarlo.R"
      CPUS=8
      MEM_PER_CPU="4G"
      TIME="00:30:00"
      ;;
    ps-summary)
      SCRIPT="run_ps_summary.R"
      CPUS=1
      MEM_PER_CPU="4G"
      TIME="00:30:00"
      ;;
  esac

  echo "--- Submitting ${M} for scenario '${SCENARIO}' (${N_SIMS} tasks, ${CPUS} cpu/task) ---"

  ARRAY_JOB_ID=$(sbatch --parsable --array=1-${N_SIMS} \
    --partition=${PARTITION} \
    --nodes=1 \
    --ntasks-per-node=1 \
    --cpus-per-task=${CPUS} \
    --mem-per-cpu=${MEM_PER_CPU} \
    --time=${TIME} \
    --job-name=${M}_${SCENARIO} \
    --output=${PROJECT_CONF_INT_SCRATCH_DIR}/${M}_${SCENARIO}_%A_%a.out \
    --wrap="Rscript ${SCRIPT} ${SCENARIO}")

  echo "Submitted array job ${ARRAY_JOB_ID} (${N_SIMS} tasks) for ${M}/${SCENARIO}"

  # afterok:<id> only fires if every array task exits 0. A sim that errors
  # internally (caught by tryCatch, saved as {error=...}) still exits 0, so
  # the combine job still runs and reports which sims failed via its own
  # warning. A task that crashes/OOMs (nonzero exit) blocks this dependency
  # -- resubmit the missing sims, then run combine_conf_int_results.R by hand.
  sbatch --dependency=afterok:${ARRAY_JOB_ID} \
    --partition=${PARTITION} \
    --nodes=1 \
    --ntasks-per-node=1 \
    --cpus-per-task=1 \
    --mem-per-cpu=4G \
    --time=00:30:00 \
    --job-name=combine_${M}_${SCENARIO} \
    --output=${PROJECT_CONF_INT_SCRATCH_DIR}/combine_${M}_${SCENARIO}_%j.out \
    --wrap="Rscript combine_conf_int_results.R ${SCENARIO} ${M}"
done

#!/bin/bash
# ==============================================================================
# submit_all_scenarios.sh
#
# Convenience wrapper: submits submit_conf_int_jobs.sh for every scenario,
# for whichever confidence-interval method(s) you choose. All scenarios (and
# all methods within each) run independently and simultaneously on the
# cluster -- none of them depend on each other's output.
#
# Usage:
#   ./submit_all_scenarios.sh <partition> <methods> [n_sims]
#
#   <methods>  comma-separated subset of: bootstrap,m-estimation,monte-carlo,ps-summary
#              or "all" for all three
#   [n_sims]   optional; auto-detected once (all scenarios share the same
#              sim count) and reused for every scenario+method combination
#
# Examples:
#   ./submit_all_scenarios.sh empire bootstrap
#   ./submit_all_scenarios.sh empire all
#   ./submit_all_scenarios.sh empire bootstrap,monte-carlo 1000
# ==============================================================================

PARTITION=${1:?Error: must provide PARTITION (e.g. empire)}
METHODS_ARG=${2:?Error: must provide METHODS (comma-separated: bootstrap,m-estimation,monte-carlo,ps-summary, or "all")}
N_SIMS=${3:-}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# high_pop_clusters (the sensitivity analysis scenario) is intentionally
# excluded here -- it's still in scenario_config.R, so submit it on its own
# when needed: ./submit_conf_int_jobs.sh high_pop_clusters <partition> <methods>
SCENARIOS=(
  average
  low_cases
  high_cases
  low_careseek
  high_careseek
  low_cases_low_careseek
  low_cases_high_careseek
  high_cases_low_careseek
  high_cases_high_careseek
)

# All scenarios have the same number of sims, so detect it once (using the
# first scenario) rather than re-reading each scenario's obs_df.RDS just to
# count rows.
if [ -z "${N_SIMS}" ]; then
  echo "N_SIMS not provided -- auto-detecting from '${SCENARIOS[0]}' (assumed same for all scenarios)..."
  N_SIMS=$(cd "${SCRIPT_DIR}" && Rscript --vanilla "../4a-propensity-model-selection/get_n_sims.R" "${SCENARIOS[0]}" | tail -n1 | tr -d '[:space:]')
  if ! [[ "${N_SIMS}" =~ ^[0-9]+$ ]]; then
    echo "Error: could not auto-detect N_SIMS (got '${N_SIMS}'). Pass it explicitly as a 3rd argument instead." >&2
    exit 1
  fi
  echo "Detected ${N_SIMS} simulations -- submitting all scenarios with this count."
fi

for SCENARIO in "${SCENARIOS[@]}"; do
  "${SCRIPT_DIR}/submit_conf_int_jobs.sh" "${SCENARIO}" "${PARTITION}" "${METHODS_ARG}" "${N_SIMS}"
done

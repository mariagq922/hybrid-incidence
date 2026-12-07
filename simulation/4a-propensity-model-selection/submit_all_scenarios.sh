#!/bin/bash
# ==============================================================================
# submit_all_scenarios.sh
#
# Convenience wrapper: submits a separate array job (via
# submit_model_selection_jobs.sh) for each of the nine scenarios. All nine
# arrays run independently and simultaneously on the cluster -- none of them
# depend on each other's output.
#
# Usage:
#   ./submit_all_scenarios.sh <partition> [n_sims]
#
# Example:
#   ./submit_all_scenarios.sh empire         # auto-detects n_sims once, reuses for all 9
#   ./submit_all_scenarios.sh empire 1000     # or set it explicitly
# ==============================================================================

PARTITION=${1:?Error: must provide PARTITION (e.g. empire)}
N_SIMS=${2:-}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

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
  N_SIMS=$(cd "${SCRIPT_DIR}" && Rscript --vanilla get_n_sims.R "${SCENARIOS[0]}" | tail -n1 | tr -d '[:space:]')
  if ! [[ "${N_SIMS}" =~ ^[0-9]+$ ]]; then
    echo "Error: could not auto-detect N_SIMS (got '${N_SIMS}'). Pass it explicitly as a 2nd argument instead." >&2
    exit 1
  fi
  echo "Detected ${N_SIMS} simulations -- submitting all scenarios with this count."
fi

for SCENARIO in "${SCENARIOS[@]}"; do
  "${SCRIPT_DIR}/submit_model_selection_jobs.sh" "${SCENARIO}" "${PARTITION}" "${N_SIMS}"
done

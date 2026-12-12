#!/bin/bash
#SBATCH --partition=YOUR_PARTITION
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=build_integrator.%j.log
# Build EarthSciIntegrator's planner (plan_one) and runtime (run_plan) examples.
#
# usage: ESI_ROOT=<EarthSciIntegrator checkout> CARGO_TARGET_DIR=<target dir> sbatch build_integrator.sh
# The checkout must carry the integrator features the run configs use (README.md, "Dependencies"): for the
# WRF-Chem-rule configs EarthSciIntegrator #203, #204, #205, #210; for the tolerance configs also #211, #212 and
# (the located t_l75 configs) #214. Put CARGO_TARGET_DIR on a disk with room (several GB), not in memory.
# plan_one and run_plan are then $CARGO_TARGET_DIR/release/examples/{plan_one,run_plan}.
set -euo pipefail
cd "${ESI_ROOT:?set ESI_ROOT}/rust"
: "${CARGO_TARGET_DIR:?set CARGO_TARGET_DIR}"
cargo build --release -j "${SLURM_CPUS_PER_TASK:-8}" -p earthsci-integrator-planner --example plan_one \
  -p earthsci-integrator --example run_plan 2>&1 | grep -E "^error|Finished" -A5
echo "=== BUILD ${PIPESTATUS[0]}"

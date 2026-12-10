#!/bin/bash
#SBATCH --partition=YOUR_PARTITION
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=plan.%j.log
# Plan a case's run config (EarthSciIntegrator plan_one): writes <case>/<plan dir name>/plan.json and derived/.
#
# usage: PLAN_ONE=<plan_one> ESD_ROOT=<EarthSciDiscretizations checkout> sbatch plan.sh <case dir> <run config> <plan dir name> [run]
#   <run config>   a file name in <case>/couplings (e.g. mx_w_r8.run.json, t_l75_5.run.json)
#   run            if given, also run the plan once over the step from the case's defaults (run_plan, RUN_PLAN)
# ESD_ROOT is the EarthSciDiscretizations checkout the planner reads discretization rules from (the cases of
# 2026-12 used main at f233e91). Planning these configs takes about a minute and 2 GB.
set -euo pipefail
CASE=$(cd "$1" && pwd); RC=$2; OUT=$3; RUN=${4:-}
: "${PLAN_ONE:?set PLAN_ONE}" "${ESD_ROOT:?set ESD_ROOT}"
export ESD_ROOT
cd "$CASE/couplings"
echo "=== plan $CASE $RC -> $OUT"
rm -rf "../$OUT"
( ulimit -v 90000000; /usr/bin/time -f "plan wall %e s, maxrss %M kB" "$PLAN_ONE" "$RC" "../$OUT" 2>&1 | grep -v deprecated_ | tail -8 )
if [ -f "../$OUT/plan.json" ] && [ -n "$RUN" ]; then
  echo "=== run"
  ( ulimit -v 60000000; /usr/bin/time -f "run wall %e s, maxrss %M kB" "${RUN_PLAN:?set RUN_PLAN}" --json "../run_$OUT.json" "../$OUT" 2>&1 | grep -v "^Solve" | tail -5 )
fi
echo "=== END"

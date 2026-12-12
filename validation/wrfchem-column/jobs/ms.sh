#!/bin/bash
#SBATCH --partition=YOUR_PARTITION
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --output=ms.%j.log
# A multi-step run (multistep/msrun.py run) of a planned case.
#
# usage: RUN_PLAN=<run_plan> WRFCHEM_COLUMN_RUN=<wrf run> ESD_ROOT=<ESD checkout> \
#          sbatch ms.sh <case dir> <plan dir name> <K0> <N> <free|reset> <outdir name> [carry water 0|1] [carry hysw 0|1] [threads]
#   free   step K0 starts from WRF-Chem's chemistry start, each later step from our end state plus WRF-Chem's
#          between-step (dynamics) increment;  reset: every step starts from WRF-Chem's start of that step.
#   carry water / carry hysw: MSRUN_CARRY_WATER / MSRUN_CARRY_HYSW (1 for the WRF-Chem-rule mx_w_r8 config).
#   threads: run_plan --threads (the grouped ASTEM subcycle's levels on threads, EarthSciIntegrator #211; give the
#          job as many CPUs). A WRF-Chem-rule step takes about a minute on one thread; a tolerance step about 5 minutes
#          on 16 threads. 50 steps of a reset run are best split into two jobs (a run resumes
#          from the end_K.npz files already written).
set -euo pipefail
CASE=$(cd "$1" && pwd); PLAN=$2; K0=$3; N=$4; MODE=$5; OUT=$6
export MSRUN_CARRY_WATER=${7:-0}
export MSRUN_CARRY_HYSW=${8:-0}
TH=${9:-1}
H=$(cd "$(dirname "$0")/.." && pwd)   # sbatch copies the script: set WRFCHEM_COLUMN_HOME to validation/wrfchem-column
H=${WRFCHEM_COLUMN_HOME:-$H}
: "${RUN_PLAN:?set RUN_PLAN}" "${ESD_ROOT:?set ESD_ROOT}"
export ESD_ROOT
if [ "$TH" != 1 ]; then
  W=$CASE/run_plan_threads_${SLURM_JOB_ID:-$$}.sh
  printf '#!/bin/bash\nexec %s --threads %s "$@"\n' "$RUN_PLAN" "$TH" > "$W"; chmod +x "$W"
  export RUN_PLAN=$W
fi
cd "$CASE/couplings"
ulimit -v 60000000
echo "=== $CASE $PLAN $K0 $N $MODE $OUT carry water=$MSRUN_CARRY_WATER hysw=$MSRUN_CARRY_HYSW threads=$TH"
python3 -u "$H/multistep/msrun.py" run "$CASE" "$CASE/$PLAN" "$K0" "$N" "$MODE" "$CASE/$OUT"
echo "=== END $?"

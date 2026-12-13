#!/bin/bash
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
# usage: sbatch --job-name=X --mem=..G --output=... planrun_smoke.sbatch <binary> <case dir> <run config basename> <tag> [smoke_end_s=1800] [noplan]
# (noplan: reuse <tag>/plan if it exists. The smoke copy's states.json gets the patched plan.json's sha256, which esm run checks.)
# <case dir> is one tools/real_run_case.py built (plan from a case directory, never from a worktree: a worktree's
# relative data paths give a different plan, conus_c2.md). Use a fresh <tag> and a case with fresh output directories:
# esm run refuses to write into an existing zarr store. ESD_ROOT defaults to the pin the C2 runs used.
# Plans once, then SMOKE-RUNS a copy of the plan with time.end = smoke_end (10 steps of 180 s by default) and its sinks
# redirected to <tag>/smoke_out; only if that passes, runs the full plan. Exits with the failing (or final) run's status,
# so a dependent job (--dependency=afterok) starts only after a clean run. Each step under /usr/bin/time -v.
X=$1; CASE=$2; RC=$3; T=$4; SMOKE_END=${5:-1800}; NOPLAN=${6:-}
export ESD_ROOT=${ESD_ROOT:-/projects/illinois/eng/cee/ctessum/ctessum/code/EarthSciDiscretizations-main-078b85d} OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
PY="env LD_LIBRARY_PATH=/sw/apps/python/3.13.2/lib /projects/illinois/eng/cee/ctessum/ctessum/code/.build-cache/py313-storm/bin/python"
mkdir -p $T; cd $CASE
echo "host $(hostname) start $(date -u +%FT%TZ) load $(cat /proc/loadavg)"; lscpu | grep "Model name"; $X --version; ls -l --time-style=+%FT%T $X
( while true; do echo "$(date +%s) $(cut -d' ' -f1 /proc/loadavg)" >> $T/load.txt; sleep 30; done ) & S=$!
trap 'kill $S 2>/dev/null' EXIT
rm -rf $T/plan_smoke $T/smoke_out
if [ "$NOPLAN" = noplan ] && [ -f $T/plan/plan.json ]; then echo "reusing $T/plan"; else
rm -rf $T/plan
/usr/bin/time -v -o $T/time_plan.txt $X plan --out $T/plan couplings/$RC > $T/plan.log 2>&1; rc=$?
echo "plan exit $rc"; grep -E "Elapsed|Maximum resident|User time" $T/time_plan.txt; grep -v ^warning $T/plan.log | tail -3
[ $rc -eq 0 ] || exit $rc
fi
cp -r $T/plan $T/plan_smoke
$PY - $T/plan_smoke/plan.json $SMOKE_END $T/smoke_out <<'PYEOF'
import json, os, sys
p, end, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
d = json.load(open(p)); d['time']['end'] = end
for s in d['output']['sinks']:
    s['path'] = os.path.join(out, os.path.basename(s['path']))
def trim(o):  # drop event times past the smoke end (hourly outputs, radiation calls)
    if isinstance(o, dict):
        for k, v in o.items():
            if k == 'times' and isinstance(v, list) and all(isinstance(x, (int, float)) for x in v):
                o[k] = [x for x in v if x <= end] or [end]
            else:
                trim(v)
    elif isinstance(o, list):
        for x in o: trim(x)
trim(d)
json.dump(d, open(p, 'w'))
# esm run refuses a plan whose states.json records another plan.json's sha256 ("written for another plan.json")
import hashlib
st = os.path.join(os.path.dirname(p), 'states.json'); s = json.load(open(st))
s['plan_sha256'] = hashlib.sha256(open(p, 'rb').read()).hexdigest(); json.dump(s, open(st, 'w'), indent=2)
print('smoke plan: end', end, 'sinks ->', out)
PYEOF
runone() {  # <plan dir> <label>
  /usr/bin/time -v -o $T/time_$2.txt $X run $1 > $T/$2.log 2>&1 & P=$!
  sleep 5; R=$(pgrep -P $P | head -1)
  while kill -0 $P 2>/dev/null; do echo "$(date +%s) $(awk '/VmRSS/{print $2}' /proc/$R/status 2>/dev/null)" >> $T/rss_$2.txt; sleep 30; done
  wait $P; rc=$?; echo "$2 exit $rc"; grep -E "Elapsed|Maximum resident|User time" $T/time_$2.txt; tail -3 $T/$2.log | cut -c1-1500
  return $rc
}
runone $T/plan_smoke smoke || { echo "SMOKE FAILED: full run not started"; exit 1; }
runone $T/plan run; rc=$?
awk '{s+=$2;n++;if($2>m)m=$2}END{printf "load mean %.1f max %.1f\n",s/n,m}' $T/load.txt
echo "end $(date -u +%FT%TZ)"; exit $rc

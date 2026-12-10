#!/bin/bash
#SBATCH --partition=YOUR_PARTITION
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=wrf_span.%j.log
# The WRF-Chem run the multi-step comparison reads (inputs of multistep/stepdata.py): EqWeFiC's instrumented
# WRF-Chem (chem_opt 170: CBM-Z gas chemistry with KPP, 8-section MOSAIC; the em_scm_xy single column,
# Weisman-Klemp sounding, Kansas, 1997-06-20 12 UTC) run with its saved binary from EqWeFiC's data directory, the
# chemistry hooks dumping every call 358..422 and a one-minute history to minute 430.
#
# usage: EQWEFIC_DATA=<data dir> WRFCHEM_COLUMN_RUN=<new run dir> sbatch wrf_span.sh
#   EQWEFIC_DATA        default /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic (chem170_full/bin, run/,
#                       apptainer/wrf-chem-build.sif)
#   WRFCHEM_COLUMN_RUN  the directory to write (dumps/ and wrfout_d01_1997-06-20_12:00:00), ~2 GB
# Replace YOUR_PARTITION / YOUR_ACCOUNT (or pass --partition/--account/--qos to sbatch, which override them).
set -euo pipefail
D=${EQWEFIC_DATA:-/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic}
R=${WRFCHEM_COLUMN_RUN:?set WRFCHEM_COLUMN_RUN}
mkdir -p "$R"
apptainer exec --bind /projects:/projects --bind "$R":"$R" "$D/apptainer/wrf-chem-build.sif" env D="$D" R="$R" bash -c '
set -e
cd $R
cp $D/chem170_full/run/input_sounding $D/chem170_full/run/input_soil $D/chem170_full/run/force_ideal.nc $D/chem170_full/run/*.TBL $D/chem170_full/run/wrfchemi_*z_d01 .
cp -r $D/chem170_full/run/RRTM_DATA .
sed -e "s/^ run_hours *= *48,/ run_hours = 0,/" -e "s/^ run_minutes *= *0,/ run_minutes = 430,/" \
    -e "s/^ history_interval *= *60,/ history_interval = 1,/" $D/chem170_full/run/namelist.input > namelist.input
grep -q "run_minutes = 430" namelist.input && grep -q "history_interval = 1," namelist.input
export ESM_DUMP=cbmz_kpp,chem_vertmx,wesely,emissions,wetdep_ls,mosaic,mosaic_drydep
export ESM_DUMP_CALLS=$(seq -s, 358 422)
export ESM_DUMP_DIR=$R/dumps
unset ESM_ASTEM_TAPE
ln -sf $D/chem170_full/bin/ideal.exe .; ln -sf $D/chem170_full/bin/wrf.exe .
rm -f wrfinput_d01 wrfout_d01_* rsl.* ideal.log wrf.log
mkdir -p $ESM_DUMP_DIR
./ideal.exe > ideal.log 2>&1; tail -1 ideal.log
./wrf.exe > wrf.log 2>&1 || true
grep -c "SUCCESS COMPLETE WRF" wrf.log || true
ls $ESM_DUMP_DIR | wc -l'

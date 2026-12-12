#!/bin/bash
#SBATCH --partition=YOUR_PARTITION
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=build_case.%j.log
# Build both cases of a checkout (../build_case.sh) as a batch job.
# usage: WRFCHEM_COLUMN_HOME=<validation/wrfchem-column> WRFCHEM_COLUMN_RUN=<wrf run> sbatch build_case.sh <eqwefic checkout> <cases dir> [step]
set -euo pipefail
H=${WRFCHEM_COLUMN_HOME:?set WRFCHEM_COLUMN_HOME}
for m in wrf-chem tolerance; do
  bash "$H/build_case.sh" $m "$1" "$2/${m}_${3:-364}" ${3:-364}
done
echo "=== END"

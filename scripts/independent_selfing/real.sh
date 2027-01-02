#!/bin/bash
#SBATCH -p compute
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.log
set -euo pipefail
base=/share/maize/ntanduk/imputation
apps=/usr/local/usrapps/maize/ntanduk
export R_LIBS_USER=$base/independent30/Rlib:$base/independent30/lib
export PYTHONPATH=$PWD/legacy_major:$base/standalone353/vendor
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RSCRIPT=$apps/maize-dta/bin/Rscript
"$apps/corgi_env/bin/python" -u scripts/11_real.py "$SLURM_ARRAY_TASK_ID"
if [[ $SLURM_ARRAY_TASK_ID == 6 ]]; then
 export TMPDIR="$PWD/real_results/rice_GW5"
 cd ../transfer_compare
 # Point the original scan to this run's output directory.
 "$RSCRIPT" ../selfing_independent/scripts/12_rice_scan.R 110
fi

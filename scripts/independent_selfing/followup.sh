#!/bin/bash
#SBATCH -p compute
#SBATCH --time=12:00:00
#SBATCH --mem=20G
#SBATCH --output=logs/%x_%A_%a.log
set -euo pipefail
apps=/usr/local/usrapps/maize/ntanduk
base=/share/maize/ntanduk/imputation
export R_LIBS_USER=$base/independent30/Rlib:$base/independent30/lib
export PYTHONPATH=$PWD/frozen:$base/standalone353/vendor
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RSCRIPT=$apps/maize-dta/bin/Rscript TMPDIR=${SLURM_TMPDIR:-/tmp}
py=$apps/corgi_env/bin/python
if [[ $1 == generate ]]; then
  exec "$RSCRIPT" scripts/01_generate.R "$SLURM_ARRAY_TASK_ID"
fi
if [[ $1 == report ]]; then
  exec "$py" scripts/07_compare.py
fi
i=$SLURM_ARRAY_TASK_ID
pair=$(printf '%02d' "$((i/4))")
traits=(A10 A50)
trait=${traits[i/2%2]}
direction=$((i%2))
test -f "data/$pair/ready"
PYTHONPATH="$PWD/legacy_major:$base/standalone353/vendor" "$py" -u scripts/05_legacy_major.py "$pair" "$trait" "$direction"
"$RSCRIPT" scripts/06_rank.R "$pair" "$trait" "$direction"

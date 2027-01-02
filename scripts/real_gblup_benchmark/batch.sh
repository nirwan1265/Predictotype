#!/bin/bash
#SBATCH -p compute
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%A_%a.log
set -euo pipefail
base=/share/maize/ntanduk/imputation
export PYTHONPATH=$base/within16w/scripts
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export EFFECT_CACHE=$base/night13
python_bin=/usr/local/usrapps/maize/ntanduk/corgi_env/bin/python
if [[ $1 == report ]]; then
  exec "$python_bin" report.py
fi
start=$((SLURM_ARRAY_TASK_ID*15+${2:-0}))
end=$((start+14))
if ((end>$3)); then end=$3; fi
failed=0
for ((i=start;i<=end;i++)); do
  "$python_bin" -u run.py "$1" "$i" || failed=1
done
exit "$failed"

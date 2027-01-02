#!/bin/bash
#SBATCH -p compute
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%A_%a.log
set -euo pipefail
base=/share/maize/ntanduk/imputation
apps=/usr/local/usrapps/maize/ntanduk
export PYTHONPATH=$base/within16w/scripts
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export R_LIBS_USER=$base/transfer_compare/Rlib
if [[ ${1:-} == report ]]; then
  exec "$apps/corgi_env/bin/python" gwas_report.py
fi
id=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" gwas_tasks.txt)
export GWAS_TMP=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/pt-gwas.XXXXXX")
trap 'rm -rf -- "$GWAS_TMP"' EXIT
out="$PWD/gwas_results/$id"
mkdir -p "$out"
"$apps/corgi_env/bin/python" -u gwas_prepare.py "$id"
cd ../transfer_compare
"$apps/maize-dta/bin/Rscript" ../real_gblup_benchmark/gwas_scan.R "$id" "$out"

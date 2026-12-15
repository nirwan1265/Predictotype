#!/bin/bash
#SBATCH --job-name=sorghum-imputation-pilot
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/imputation-pilot-%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
task="${SLURM_ARRAY_TASK_ID:-1}"
case "$task" in
  1) chromosome=Chr01; length=80884392 ;;
  2) chromosome=Chr05; length=71854669 ;;
  3) chromosome=Chr10; length=61233695 ;;
  *) echo 'Pilot task must be 1, 2 or 3' >&2; exit 2 ;;
esac
stage="${1:-run}"
extra=()
case "$stage" in
  prepare) extra=(--prepare-only); output="sorghum-lipids-work/pilot-preparation-01/$chromosome" ;;
  run) output="sorghum-lipids-work/pilot-validation-01/$chromosome" ;;
  *) echo 'Specify prepare or run' >&2; exit 2 ;;
esac
/usr/local/usrapps/maize/ntanduk/maize-impute/bin/python scripts/sorghum_imputation_pilot.py \
  --target sorghum-lipids-work/lasky-hapmap-v3-01/lasky.ncbi_v3.bcf \
  --target-chromosome "$chromosome" \
  --liftover sorghum-lipids-work/lasky-hapmap-v3-01 \
  --chromosome "$chromosome" --length "$length" --output "$output" "${extra[@]}"

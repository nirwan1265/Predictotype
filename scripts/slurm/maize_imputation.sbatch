#!/bin/bash
#SBATCH --job-name=maize-impute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --array=1-426%10
#SBATCH --output=/share/maize/ntanduk/imputation/logs/maize-%A_%a.out
#SBATCH --error=/share/maize/ntanduk/imputation/logs/maize-%A_%a.err
set -euo pipefail
ROOT=/share/maize/ntanduk/imputation
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "/usr/local/usrapps/maize/ntanduk/maize-impute"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$ROOT/Predictotype"
python scripts/maize_hpc_tasks.py task --task-id "$SLURM_ARRAY_TASK_ID" \
  --threads "$SLURM_CPUS_PER_TASK" --memory-gb 8 --retry-partial "$@"

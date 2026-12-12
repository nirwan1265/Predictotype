#!/bin/bash
#SBATCH --job-name=maize-panel
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/panel-%A_%a.log
set -eo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-impute
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd /share/maize/ntanduk/imputation/Predictotype
python -B scripts/maize_panel.py ../Ames_Goodman/maize-genomewide-imputation "$1" "${SLURM_ARRAY_TASK_ID:-combine}"

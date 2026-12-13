#!/bin/bash
#SBATCH --job-name=maize-grain-P
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/grain-P-%A_%a.log
set -eo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
export RETICULATE_PYTHON=/usr/local/usrapps/maize/ntanduk/maize-dta-tf/bin/python
export KERAS_BACKEND=tensorflow TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
cd /share/maize/ntanduk/imputation/Predictotype
Rscript --vanilla scripts/maize_phosphorus_panel.R "$1" "${SLURM_ARRAY_TASK_ID:-combine}"

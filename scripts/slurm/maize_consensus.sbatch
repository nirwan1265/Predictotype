#!/bin/bash
#SBATCH --job-name=dta-stack
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/stack-%A_%a.log
set -eo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
export RETICULATE_PYTHON=/usr/local/usrapps/maize/ntanduk/maize-dta-tf/bin/python
export KERAS_BACKEND=tensorflow TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
cd "$SLURM_SUBMIT_DIR"
export STACK_TASK="${SLURM_ARRAY_TASK_ID:-combine}"
Rscript --vanilla -e 'source("scripts/transfer_consensus.R");transfer_consensus("maize",task=Sys.getenv("STACK_TASK"))'

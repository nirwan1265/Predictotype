#!/bin/bash
#SBATCH --job-name=maize-target-pilot
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=06:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/new-target-pilot-%A_%a.log
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-impute
cd "$SLURM_SUBMIT_DIR"
if [[ "$SLURM_ARRAY_TASK_ID" == 1 ]]; then target=nam; else target=landrace; fi
python scripts/maize_new_target_pilot.py "$target"

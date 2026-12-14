#!/bin/bash
#SBATCH --job-name=maize-target-audit
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/new-target-audit-%j.log
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-impute
cd "$SLURM_SUBMIT_DIR"
python scripts/audit_maize_new_targets.py

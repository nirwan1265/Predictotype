#!/bin/bash
#SBATCH --job-name=maize-blind-dta
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/new-targets-%A_%a.log
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
action="$1"
cd "$SLURM_SUBMIT_DIR"
if [[ "$action" == predict || "$action" == merge_predictions || "$action" == merge_nam || "$action" == merge_landrace ]]; then
  conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
  export RETICULATE_PYTHON=/usr/local/usrapps/maize/ntanduk/maize-dta-tf/bin/python
  export KERAS_BACKEND=tensorflow TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1
  export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
  if [[ "$action" == predict ]]; then
    Rscript --vanilla scripts/maize_new_target_dta.R "$SLURM_ARRAY_TASK_ID"
  else
    if [[ "$action" == merge_predictions ]]; then
      Rscript --vanilla scripts/maize_new_target_dta.R combine
    else
      Rscript --vanilla scripts/maize_new_target_dta.R "combine_${action#merge_}"
    fi
  fi
else
  conda activate /usr/local/usrapps/maize/ntanduk/maize-impute
  if [[ "$action" == combine_nam || "$action" == combine_landrace ]]; then
    python scripts/maize_new_targets_genomewide.py combine --target "${action#combine_}"
  elif [[ "$action" == combine ]]; then
    python scripts/maize_new_targets_genomewide.py combine
  else
    python scripts/maize_new_targets_genomewide.py "$action" "$SLURM_ARRAY_TASK_ID"
  fi
fi

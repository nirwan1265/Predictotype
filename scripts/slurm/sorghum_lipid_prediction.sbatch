#!/bin/bash
#SBATCH --job-name=sorghum-lipids
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=24:00:00
#SBATCH --output=logs/sorghum-lipids-%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
export RETICULATE_PYTHON=/usr/local/usrapps/maize/ntanduk/maize-dta-tf/bin/python
export KERAS_BACKEND=tensorflow TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1
py=/usr/local/usrapps/maize/ntanduk/maize-impute/bin/python
r=/usr/local/usrapps/maize/ntanduk/maize-dta/bin/Rscript
action="${1:?Specify action}";root="${2:?Specify root}"
case "$action" in
freeze) "$py" scripts/sorghum_lipid_prediction.py freeze --root "$root" ;;
panel) "$py" "$root/code/scripts/sorghum_lipid_prediction.py" panel --root "$root" --task "${SLURM_ARRAY_TASK_ID:?}" ;;
ready) "$py" "$root/code/scripts/sorghum_lipid_prediction.py" ready --root "$root" ;;
worker)
 "$py" -c 'import sys; from pathlib import Path; sys.path.insert(0,sys.argv[1]+"/code/scripts"); from sorghum_lipid_prediction import checked; checked(Path(sys.argv[1]))' "$root"
 mkdir -p "$root/resources"
 /usr/bin/time -v -o "$root/resources/model-${SLURM_ARRAY_TASK_ID:?}.txt" "$r" --vanilla "$root/code/scripts/sorghum_lipid_models.R" worker "$root" "$SLURM_ARRAY_TASK_ID" ;;
report) "$r" --vanilla "$root/code/scripts/sorghum_lipid_models.R" report "$root" ;;
*) exit 2 ;;
esac

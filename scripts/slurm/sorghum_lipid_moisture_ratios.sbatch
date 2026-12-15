#!/bin/bash
#SBATCH --job-name=lipid-moisture
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=logs/lipid-moisture-%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
py=/usr/local/usrapps/maize/ntanduk/maize-impute/bin/python
r=/usr/local/usrapps/maize/ntanduk/maize-dta/bin/Rscript
action="${1:?}";root="${2:?}"
case "$action" in
 test)
 "$r" --vanilla tests/check_sorghum_lipid_adaptation.R
 "$py" tests/check_sorghum_lipid_moisture_ratios.py --rscript "$r" ;;
 freeze) "$py" scripts/sorghum_lipid_moisture_ratios.py freeze --root "$root" ;;
 score)
 mkdir -p "$root/resources"
 /usr/bin/time -v -o "$root/resources/score-${SLURM_ARRAY_TASK_ID:?}.txt" "$r" --vanilla "$root/code/scripts/sorghum_lipid_adaptation.R" "$root" "$SLURM_ARRAY_TASK_ID" ;;
 report) "$py" "$root/code/scripts/sorghum_lipid_moisture_ratios.py" report --root "$root" ;;
 *) exit 2 ;;
esac

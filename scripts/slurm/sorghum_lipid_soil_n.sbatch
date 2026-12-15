#!/bin/bash
#SBATCH --job-name=lipid-soil-N
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/lipid-soil-N-%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
py=/usr/local/usrapps/maize/ntanduk/maize-impute/bin/python
action="${1:?}";root="${2:?}"
case "$action" in
 test)
 "$py" tests/check_sorghum_lipid_original_qx.py
 "$py" tests/check_sorghum_lipid_soil_n.py ;;
 freeze) "$py" scripts/sorghum_lipid_soil_n.py freeze --root "$root" --inputs "$SLURM_SUBMIT_DIR/soil-n-inputs-v1" ;;
 run)
 mkdir -p "$root/resources"
 /usr/bin/time -v -o "$root/resources/task-${SLURM_ARRAY_TASK_ID:?}.txt" "$py" "$root/code/sorghum_lipid_soil_n.py" run --root "$root" --task "$SLURM_ARRAY_TASK_ID" ;;
 report) "$py" "$root/code/sorghum_lipid_soil_n.py" report --root "$root" ;;
 *) exit 2 ;;
esac

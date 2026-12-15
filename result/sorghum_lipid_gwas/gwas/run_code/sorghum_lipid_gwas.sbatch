#!/bin/bash
#SBATCH --job-name=sorghum-lipid-gwas
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/lipid-gwas-%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
py=/usr/local/usrapps/maize/ntanduk/maize-impute/bin/python
r=/usr/local/usrapps/maize/ntanduk/maize-dta/bin/Rscript
action="${1:?action}";root="${2:?run root}"
case "$action" in
freeze) "$py" scripts/sorghum_lipid_gwas.py freeze --root "$root" ;;
prepare|rotate) "$py" "$root/code/sorghum_lipid_gwas.py" "$action" --root "$root" --chromosome "${SLURM_ARRAY_TASK_ID:?}" ;;
design|ready|report) "$py" "$root/code/sorghum_lipid_gwas.py" "$action" --root "$root" ;;
scan)
 "$py" "$root/code/sorghum_lipid_gwas.py" check-task --root "$root" --task "${SLURM_ARRAY_TASK_ID:?}"
 mkdir -p "$root/resources"
 /usr/bin/time -v -o "$root/resources/scan-${SLURM_ARRAY_TASK_ID}.txt" "$r" --vanilla "$root/code/sorghum_lipid_gwas.R" "$root" "$SLURM_ARRAY_TASK_ID" ;;
*) exit 2 ;;
esac

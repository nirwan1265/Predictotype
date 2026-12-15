#!/bin/bash
#SBATCH --job-name=sorghum-genomewide
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=logs/sorghum-genomewide-%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
py=/usr/local/usrapps/maize/ntanduk/maize-impute/bin/python
action="${1:?Specify freeze, prepare, task, merge or report}"
root="${2:?Specify an absolute run root}"
case "$action" in
 freeze)
   "$py" scripts/sorghum_genomewide_imputation.py freeze --root "$root" ;;
 prepare)
   "$py" "$root/code/sorghum_genomewide_imputation.py" task --root "$root" --task 1 --prepare-only ;;
 task)
   "$py" "$root/code/sorghum_genomewide_imputation.py" task --root "$root" --task "${SLURM_ARRAY_TASK_ID:?}" ;;
 merge)
   "$py" "$root/code/sorghum_genomewide_imputation.py" merge --root "$root" --chromosome "${SLURM_ARRAY_TASK_ID:?}" ;;
 report)
   "$py" "$root/code/sorghum_genomewide_imputation.py" report --root "$root" ;;
 *) echo "Unknown action: $action" >&2; exit 2 ;;
esac

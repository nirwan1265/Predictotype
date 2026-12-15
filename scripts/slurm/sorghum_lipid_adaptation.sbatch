#!/bin/bash
#SBATCH --job-name=lipid-adaptation
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=logs/lipid-adaptation-%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
py=/usr/local/usrapps/maize/ntanduk/maize-impute/bin/python
r=/usr/local/usrapps/maize/ntanduk/maize-dta/bin/Rscript
action="${1:?}";root="${2:?}"
if [[ "$action" == test ]]; then
 "$r" --vanilla tests/check_sorghum_lipid_adaptation.R
 "$py" tests/check_sorghum_lipid_adaptation.py --rscript "$r"
 exit
fi
if [[ "$action" == freeze ]]; then
 "$py" scripts/sorghum_lipid_adaptation.py freeze --root "$root"
 exit
fi
script="$root/code/scripts/sorghum_lipid_adaptation.py"
mkdir -p "$root/resources"
case "$action" in
 prepare) /usr/bin/time -v -o "$root/resources/prepare.txt" "$py" "$script" prepare --root "$root" ;;
 condition)
 if [[ "${SLURM_ARRAY_TASK_ID:?}" == 1 ]]; then condition=CTL; else condition=LIN; fi
 /usr/bin/time -v -o "$root/resources/design-$condition.txt" "$py" "$script" condition --root "$root" --condition "$condition" ;;
 score)
 /usr/bin/time -v -o "$root/resources/score-${SLURM_ARRAY_TASK_ID:?}.txt" "$r" --vanilla "$root/code/scripts/sorghum_lipid_adaptation.R" "$root" "$SLURM_ARRAY_TASK_ID" ;;
 report) /usr/bin/time -v -o "$root/resources/report.txt" "$py" "$script" report --root "$root" ;;
 *) exit 2 ;;
esac

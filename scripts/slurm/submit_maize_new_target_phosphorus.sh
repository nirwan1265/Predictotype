#!/bin/bash
set -euo pipefail
[[ ! -e phosphorus_jobs.tsv ]]
printf 'target\tstage\tjob\n' > phosphorus_jobs.tsv
for target in nam landrace; do
 prep=$(sbatch --parsable scripts/slurm/maize_new_target_phosphorus.sbatch prepare "$target")
 pred=$(sbatch --parsable --array=1-9%50 --dependency=afterok:"${prep%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_target_phosphorus.sbatch predict "$target")
 design=$(sbatch --parsable --dependency=afterok:"${pred%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_target_phosphorus.sbatch gwas_prepare "$target")
 scan=$(sbatch --parsable --array=1-9%50 --dependency=afterok:"${design%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_target_phosphorus.sbatch gwas_scan "$target")
 annotation=$(sbatch --parsable --dependency=afterok:"${scan%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_target_phosphorus.sbatch annotate "$target")
 printf '%s\tprepare\t%s\n%s\tpredict\t%s\n%s\tgwas_prepare\t%s\n%s\tscan\t%s\n%s\tannotation\t%s\n' "$target" "$prep" "$target" "$pred" "$target" "$design" "$target" "$scan" "$target" "$annotation" | tee -a phosphorus_jobs.tsv
done

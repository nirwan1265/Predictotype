#!/bin/bash
set -euo pipefail
[[ ! -e nam_gwas_v2_jobs.tsv ]]
prep=$(sbatch --parsable scripts/slurm/nam_dta_gwas.sbatch prepare)
scan=$(sbatch --parsable --array=1-10%50 --dependency=afterok:"${prep%%;*}" --kill-on-invalid-dep=yes scripts/slurm/nam_dta_gwas.sbatch scan)
annotation=$(sbatch --parsable --dependency=afterok:"${scan%%;*}" --kill-on-invalid-dep=yes scripts/slurm/nam_dta_gwas.sbatch combine)
printf 'stage\tjob\nprepare\t%s\nscan\t%s\nannotation\t%s\n' "$prep" "$scan" "$annotation" | tee nam_gwas_v2_jobs.tsv

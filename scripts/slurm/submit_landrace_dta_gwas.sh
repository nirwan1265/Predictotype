#!/bin/bash
set -euo pipefail
[[ ! -e landrace_gwas_jobs.tsv ]]
prep=$(sbatch --parsable scripts/slurm/landrace_dta_gwas.sbatch prepare)
scan=$(sbatch --parsable --array=1-9%50 --dependency=afterok:"${prep%%;*}" --kill-on-invalid-dep=yes scripts/slurm/landrace_dta_gwas.sbatch scan)
annotation=$(sbatch --parsable --dependency=afterok:"${scan%%;*}" --kill-on-invalid-dep=yes scripts/slurm/landrace_dta_gwas.sbatch combine)
printf 'stage\tjob\nprepare\t%s\nscan\t%s\nannotation_and_comparison\t%s\n' "$prep" "$scan" "$annotation" | tee landrace_gwas_jobs.tsv

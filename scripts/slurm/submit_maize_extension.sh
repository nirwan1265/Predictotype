#!/bin/bash
set -euo pipefail
[[ ! -e submission.tsv ]]
printf 'trait\tarray\tanalysis\n' > submission.tsv
for trait in Zn Fe Mg Mn PH; do
  out="runs/$trait"
  mkdir -p "$out"
  cp "inputs/$trait.csv" "$out/sample_matches.csv"
  array=$(sbatch --parsable --array=1-9%3 scripts/slurm/maize_extension.sbatch "$out" "$trait")
  analysis=$(sbatch --parsable --dependency=afterok:"${array%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_extension.sbatch "$out" "$trait")
  printf '%s\t%s\t%s\n' "$trait" "$array" "$analysis" | tee -a submission.tsv
done

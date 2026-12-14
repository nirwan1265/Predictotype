#!/bin/bash
set -euo pipefail
[[ -f audit/summary.json && ! -f genomewide_jobs.tsv ]]
parallel=${MAX_PARALLEL:-50}
[[ "$parallel" =~ ^[1-9][0-9]*$ ]]
printf 'target\tstage\tjob\n' > genomewide_jobs.tsv
for target in nam landrace; do
  if [[ "$target" == nam ]]; then prep_ids=1; imp_ids=1-10; model_ids=1-9
  else prep_ids=2-11; imp_ids=11-20; model_ids=10-18; fi
  prep=$(sbatch --parsable --array="$prep_ids%$parallel" scripts/slurm/maize_new_targets.sbatch prepare)
  imp=$(sbatch --parsable --array="$imp_ids%$parallel" --dependency=afterok:"${prep%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch impute)
  combine=$(sbatch --parsable --dependency=afterok:"${imp%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch "combine_$target")
  predict=$(sbatch --parsable --array="$model_ids%$parallel" --dependency=afterok:"${combine%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch predict)
  merge=$(sbatch --parsable --dependency=afterok:"${predict%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch "merge_$target")
  printf '%s\tprepare\t%s\n%s\timpute\t%s\n%s\tcombine\t%s\n%s\tpredict\t%s\n%s\tmerge\t%s\n' "$target" "$prep" "$target" "$imp" "$target" "$combine" "$target" "$predict" "$target" "$merge" | tee -a genomewide_jobs.tsv
done

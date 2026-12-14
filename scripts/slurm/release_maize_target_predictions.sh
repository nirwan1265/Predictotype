#!/bin/bash
# Replace only the original pending downstream jobs. Keep all imputation results.
set -euo pipefail
[[ ! -e independent_prediction_jobs.tsv ]]
for job in 2771939 2771940 2771941; do
  sacct -X -n -j "$job" -o State | awk 'NF && $1 !~ /^(PENDING|CANCELLED)/ {exit 1}'
done
for c in {1..10}; do [[ -f genomewide/nam/$c/done.json ]]; done
scancel 2771939 2771940 2771941
if ! scontrol update JobId=2771938 ArrayTaskThrottle=50; then
  scontrol show job 2771938 | grep 'ArrayTaskThrottle=50' > /dev/null
fi
printf 'target\tstage\tjob\n' > independent_prediction_jobs.tsv
namcombine=$(sbatch --parsable scripts/slurm/maize_new_targets.sbatch combine_nam)
nammodels=$(sbatch --parsable --array=1-9%50 --dependency=afterok:"${namcombine%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch predict)
nammerge=$(sbatch --parsable --dependency=afterok:"${nammodels%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch merge_nam)
landcombine=$(sbatch --parsable --dependency=afterok:2771938 --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch combine_landrace)
landmodels=$(sbatch --parsable --array=10-18%50 --dependency=afterok:"${landcombine%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch predict)
landmerge=$(sbatch --parsable --dependency=afterok:"${landmodels%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_new_targets.sbatch merge_landrace)
printf 'nam\tcombine\t%s\nnam\tpredict\t%s\nnam\tmerge\t%s\nlandrace\tcombine\t%s\nlandrace\tpredict\t%s\nlandrace\tmerge\t%s\n' "$namcombine" "$nammodels" "$nammerge" "$landcombine" "$landmodels" "$landmerge" | tee -a independent_prediction_jobs.tsv

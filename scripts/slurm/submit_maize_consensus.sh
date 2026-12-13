#!/bin/bash
set -euo pipefail
mkdir -p maize-consensus-v1
array=$(sbatch --parsable --array=1-45%5 scripts/slurm/maize_consensus.sbatch)
echo "$array" | tee maize-consensus-v1/array.id
sbatch --parsable --dependency=afterok:"${array%%;*}" --kill-on-invalid-dep=yes scripts/slurm/maize_consensus.sbatch | tee maize-consensus-v1/combine.id

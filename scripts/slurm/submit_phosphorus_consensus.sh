#!/bin/bash
set -euo pipefail
mkdir phosphorus-consensus-v1
array=$(sbatch --parsable --array=1-45%5 scripts/slurm/phosphorus_consensus.sbatch)
echo "$array" | tee phosphorus-consensus-v1/array.id
sbatch --parsable --dependency=afterok:"${array%%;*}" --kill-on-invalid-dep=yes scripts/slurm/phosphorus_consensus.sbatch | tee phosphorus-consensus-v1/combine.id

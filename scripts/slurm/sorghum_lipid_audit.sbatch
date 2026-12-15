#!/bin/bash
#SBATCH --job-name=sorghum-lipid-audit
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=02:00:00
#SBATCH --output=logs/sorghum-audit-%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
stage="${1:?Specify headers or assemblies}"
output="${2:?Specify a fresh audit output directory}"
case "$stage" in
  headers) python3 scripts/audit_sorghum_lipid_genotypes.py --output "$output" ;;
  assemblies) python3 scripts/sorghum_assembly_audit.py --offline --output "$output" ;;
  *) echo "Unknown stage: $stage" >&2; exit 2 ;;
esac

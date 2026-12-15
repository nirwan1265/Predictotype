#!/bin/bash
#SBATCH --job-name=sorghum-lasky-prepare
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=04:00:00
#SBATCH --output=logs/lasky-prepare-%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
python3 scripts/prepare_sorghum_lasky_hapmap.py --output sorghum-lipids-work/lasky-hapmap-v3-01

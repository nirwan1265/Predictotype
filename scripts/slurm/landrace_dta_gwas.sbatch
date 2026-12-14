#!/bin/bash
#SBATCH --job-name=landrace-dta-gwas
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=24:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/landrace-dta-gwas-%A_%a.log
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
cd "$SLURM_SUBMIT_DIR"
action="$1"
if [[ "$action" == scan ]]; then
  Rscript --vanilla scripts/landrace_dta_gwas.R "$SLURM_ARRAY_TASK_ID"
else
  Rscript --vanilla scripts/landrace_dta_gwas.R "$action"
  if [[ "$action" == combine ]]; then
    python scripts/annotate_maize_regional_gwas.py --gwas-dir landrace-dta-gwas-v1 --gff ../annotation/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz --window-bp 25000
    python scripts/add_maize_v5_gene_ids.py --annotation landrace-dta-gwas-v1/gene_annotation --mapping ../annotation/B73v4_to_B73v5.tsv --output landrace-dta-gwas-v1/v5
    python scripts/compare_romero_reference.py
  fi
fi

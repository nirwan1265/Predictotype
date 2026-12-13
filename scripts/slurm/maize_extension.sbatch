#!/bin/bash
#SBATCH --job-name=maize-extension
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/extension-%A_%a.log
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
export RETICULATE_PYTHON=/usr/local/usrapps/maize/ntanduk/maize-dta-tf/bin/python
export KERAS_BACKEND=tensorflow TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
cd "$SLURM_SUBMIT_DIR"
out="$1"
trait="$2"
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  mkdir -p "$out/resources"
  /usr/bin/time -v -o "$out/resources/model-$SLURM_ARRAY_TASK_ID.txt" Rscript --vanilla scripts/maize_extension_models.R "$out" "$SLURM_ARRAY_TASK_ID" "$trait"
else
  Rscript --vanilla scripts/maize_extension_models.R "$out" combine "$trait"
  /usr/bin/time -v -o "$out/resources/gwas.txt" Rscript --vanilla scripts/maize_extension_gwas.R "$out" "$trait"
  python scripts/annotate_maize_regional_gwas.py --gwas-dir "$out/gwas" --gff ../annotation/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz --window-bp 25000
  python scripts/add_maize_v5_gene_ids.py --annotation "$out/gwas/gene_annotation" --mapping ../annotation/B73v4_to_B73v5.tsv --output "$out/gwas/v5"
fi

#!/bin/bash
#SBATCH --job-name=grainP-stack
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/stack-%A_%a.log
set -eo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
export RETICULATE_PYTHON=/usr/local/usrapps/maize/ntanduk/maize-dta-tf/bin/python
export KERAS_BACKEND=tensorflow TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
cd "$SLURM_SUBMIT_DIR"
export STACK_TASK="${SLURM_ARRAY_TASK_ID:-combine}"
Rscript --vanilla -e 'source("scripts/transfer_consensus.R");transfer_consensus("phosphorus",task=Sys.getenv("STACK_TASK"))'
if [[ "$STACK_TASK" == combine ]]; then
  out=phosphorus-consensus-v1
  python scripts/annotate_maize_regional_gwas.py --gwas-dir "$out" --gff ../annotation/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz --window-bp 25000
  python scripts/add_maize_v5_gene_ids.py --annotation "$out/gene_annotation" --mapping ../annotation/B73v4_to_B73v5.tsv --output "$out/v5"
fi

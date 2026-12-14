#!/bin/bash
#SBATCH --job-name=target-phosphorus
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=24:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/target-phosphorus-%A_%a.log
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
export RETICULATE_PYTHON=/usr/local/usrapps/maize/ntanduk/maize-dta-tf/bin/python
export KERAS_BACKEND=tensorflow TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
cd "$SLURM_SUBMIT_DIR"
action="$1";target="$2"
case "$action" in
prepare|combine)
 Rscript --vanilla scripts/maize_new_target_phosphorus.R "$action" "$target" ;;
predict)
 Rscript --vanilla scripts/maize_new_target_phosphorus.R predict "$target" "$SLURM_ARRAY_TASK_ID" ;;
gwas_prepare)
 Rscript --vanilla scripts/maize_new_target_phosphorus.R combine "$target"
 Rscript --vanilla scripts/maize_new_target_phosphorus_gwas.R prepare "$target" ;;
gwas_scan)
 Rscript --vanilla scripts/maize_new_target_phosphorus_gwas.R "$SLURM_ARRAY_TASK_ID" "$target" ;;
annotate)
 Rscript --vanilla scripts/maize_new_target_phosphorus_gwas.R combine "$target"
 out="phosphorus/$target/gwas"
 python scripts/annotate_maize_regional_gwas.py --gwas-dir "$out" --gff ../annotation/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz --window-bp 25000
 python scripts/add_maize_v5_gene_ids.py --annotation "$out/gene_annotation" --mapping ../annotation/B73v4_to_B73v5.tsv --output "$out/v5" ;;
*) exit 1 ;;
esac

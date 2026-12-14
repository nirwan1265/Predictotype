#!/bin/bash
#SBATCH --job-name=maize-trait-batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=24:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/maize-trait-batch-%A_%a.log
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
export RETICULATE_PYTHON=/usr/local/usrapps/maize/ntanduk/maize-dta-tf/bin/python
export KERAS_BACKEND=tensorflow TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
cd "$SLURM_SUBMIT_DIR"
action="$1"
task="${2:-${SLURM_ARRAY_TASK_ID:-0}}"
case "$action" in
prepare|freeze)
 Rscript --vanilla scripts/maize_new_target_traits.R "$action" "$task" ;;
worker)
 mkdir -p trait_batch_v1/resources
 /usr/bin/time -v -o "trait_batch_v1/resources/worker-${task}.txt" Rscript --vanilla scripts/maize_new_target_traits.R worker "$task" ;;
finalize)
 Rscript --vanilla scripts/maize_new_target_traits.R combine "$task"
 location=$(python -c 'import csv,sys; r=list(csv.DictReader(open("trait_inputs/experiments.csv")))[int(sys.argv[1])-1]; print("trait_batch_v1/"+r["trait"]+"/"+r["target"]+"/gwas")' "$task")
 gff=../annotation/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz
 mapping=../annotation/B73v4_to_B73v5.tsv
 python scripts/annotate_maize_regional_gwas.py --gwas-dir "$location" --gff "$gff" --window-bp 25000
 python scripts/add_maize_v5_gene_ids.py --annotation "$location/gene_annotation" --mapping "$mapping" --output "$location/v5"
 python scripts/annotate_maize_regional_gwas.py --gwas-dir "$location" --gff "$gff" --window-bp 25000 --primary-column p_batch --output "$location/gene_annotation_batch"
 python scripts/add_maize_v5_gene_ids.py --annotation "$location/gene_annotation_batch" --mapping "$mapping" --output "$location/v5_batch"
 ;;
report)
 python scripts/report_maize_trait_batch.py ;;
*) exit 1 ;;
esac

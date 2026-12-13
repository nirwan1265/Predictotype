#!/bin/bash
#SBATCH --job-name=grainP-gwas
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/share/maize/ntanduk/imputation/logs/grainP-gwas-%j.log
set -eo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /usr/local/usrapps/maize/ntanduk/maize-dta
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
cd /share/maize/ntanduk/imputation/Predictotype
out=../maize-phosphorus-417/gwas-$SLURM_JOB_ID
Rscript --vanilla scripts/maize_phosphorus_gwas.R "$out"
python scripts/annotate_maize_regional_gwas.py --gwas-dir "$out" --gff ../annotation/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz --window-bp 25000
python scripts/add_maize_v5_gene_ids.py --annotation "$out/gene_annotation" --mapping ../annotation/B73v4_to_B73v5.tsv --output "$out/v5"

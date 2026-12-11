# Regional maize GWAS and 25-kb gene annotation

Run from the repository root, after the regional Ames → Goodman plant-height prediction completes. No prediction models are retrained. This example uses the completed `maize-regional-transfer-15498c727032` run; edit `model_dir` in the example to use another run.

## Install and run

In R, install missing dependencies once:

```r
install.packages(c("rrBLUP", "data.table", "jsonlite"))
```

The existing `predictotype` Python environment needs NumPy for reading the saved fingerprint caches:

```bash
conda activate predictotype
python -c "import numpy; print(numpy.__version__)"
# Only if missing:
python -m pip install numpy
```

Then in R:

```r
source("examples/maize_regional_gwas.R")
maize_regional_gwas$summary
maize_regional_gwas$output_dir
```

This runs observed Goodman plant height and all nine predicted-score scans, then automatically annotates significant SNPs. The Python executable, fingerprint cache, GFF3, and annotation window can also be supplied directly to `run_maize_regional_gwas()`.

## Association design

- Same Goodman samples and regional SNP panel for every outcome; model-retained markers undergo target MAF ≥0.01, missingness ≤0.05, and nonconstant-marker QC. The final number can be below the 2,187 prediction markers. This is not a scan of all variants in the 5-Mb region.
- Target observed genotype means fill missing association calls. This does not change prediction preprocessing or refit predictions.
- rrBLUP estimates a null mixed model once per outcome (P3D); generalized least-squares F tests scan markers. Relatedness and three PCs use the existing chromosome 2–10 fingerprint markers, excluding chromosome 1. These are sparse, unpruned fingerprints, so structure adjustment is approximate.
- The observed scan has within-scan Bonferroni correction. The primary predicted-score threshold corrects over nine models × retained SNPs, including failed/untestable entries in the denominator. Within-scan Bonferroni and BH values are also saved.
- Constant or degenerate outcomes are recorded as failed/skipped without aborting subsequent scans. The constant source-mean baseline is excluded.

Predicted-score GWAS maps genotype-derived outputs and is exploratory, not independent evidence of plant-height loci. The transfer experiment is transductive because Goodman genotypes supplied the Ames imputation reference. Sample/build verification and imputation limitations remain. The observed scan is separate; agreement with predictions is not independent replication in another cohort.

## Gene tables

Annotation uses `~/Documents/Research/data/Maize/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz`. Coordinates are AGPv4, 1-based inclusive. `Chr1` and `1` are matched explicitly.

Within `OUTPUT_DIR/gene_annotation/`, each threshold set contains:

- `*_snps.csv`: significant model–SNP rows.
- `*_snp_genes.csv`: every overlapping gene or gene whose nearest boundary is at most **25,000 bp** away; overlap, nearby and no-gene statuses are explicit.
- `*_candidate_genes.csv`: unique genes with contributing models/SNPs and minimum distance/p-value.

The primary sets are `observed_primary` and `predicted_primary`. `within_scan_bonferroni` and `within_scan_fdr` are broader supplementary sets. No nearest genes outside 25 kb are silently included. Empty tables are valid when no SNP passes a threshold. GFF descriptions are preserved, without assigning biological functions.

Association CSVs, scan status, null-model variance components, common kinship/covariates, marker QC, input hashes, design and session information are saved in the GWAS directory. To rerun only annotation:

```bash
python scripts/annotate_maize_regional_gwas.py \
  --gwas-dir "/path/printed/by/the/R/run" --window-bp 25000
```

Optional lightweight code checks (synthetic fixtures only):

```bash
python tests/check_maize_gwas_annotation.py
```

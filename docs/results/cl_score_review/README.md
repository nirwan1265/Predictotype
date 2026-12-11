# Cauline leaf number: completed target GWAS review

Reviewed 2026-12-10. Existing results were read and checked; no models or GWAS
were rerun. The [literature note](LITERATURE.md) explains five relevant candidates
and separates measured-trait evidence from genotype-derived score associations.

## Two different analyses

| Analysis | Targets | Tested SNPs | Bonferroni-significant SNPs |
|---|---:|---:|---:|
| Measured CL, paired subset | 86 | 125,997 | 8 |
| rrBLUP-predicted CL, same paired subset | 86 | 125,997 | 0 |
| Nine predicted-score scans, full target panel | 194 | 131,873 per model | 49 distinct SNPs across models |

The first two rows use within-scan Bonferroni correction. The last row uses
Bonferroni across nine models × 131,873 SNPs. These thresholds are different;
counts should not be interpreted as a controlled comparison of discovery power.
The full-panel and paired scans also differ in sample size and target marker QC.

On the same 86 targets, no significant SNPs are shared between measured and
rrBLUP-predicted CL. The Spearman correlation between their SNP p-values is
0.1244. Effect signs agree at seven of the eight measured hits, but this does
not make the predicted associations significant. These are target results,
distinct from the earlier measured-source GWAS on 818 accessions.

## Full-panel predicted-score scans

| Model | Within-model significant SNPs | Across-nine-model significant SNPs |
|---|---:|---:|
| rrBLUP | 21 | 15 |
| LASSO | 24 | 18 |
| Elastic net | 22 | 15 |
| Random forest | 35 | 30 |
| XGBoost | 59 | 46 |
| SVM | 33 | 14 |
| DNN | 0 | 0 |
| CNN | 1 | 1 |
| RNN | 1 | 0 |

All nine scans completed successfully. The strict union has 49 distinct SNPs,
26 directly overlapped genes and 341 genes within ±10 kb of a hit. Counts are
SNPs and positional candidates, not independent loci or validated causal genes.

## Files and checks

- [Full score-scan summary](scores_summary.csv) and [design](scores_design.json).
- [Original score annotations](score_annotation/README.md), including strict and
  broader tables, model support and original provenance.
- [Eight measured-target hits](measured_target_significant_snps.csv) and
  [their positional annotations](measured_target_snp_genes.csv), generated with
  the same TAIR10.62 GFF3 and ±10 kb rule. Nearest genes outside the window, if
  present, retain explicit labels.
- [Paired-scan summary](paired_comparison_summary.csv) and
  [paired outcomes](paired_outcomes.csv).
- [Five reviewed genes: exact support](literature_candidate_support.csv).
- [Both paired-scan p-values at reviewed markers](reviewed_markers_paired_results.csv).
- [Input paths and SHA256 checksums](review_provenance.json).
- [All nine score scans for plotting](score_associations.csv.gz): 1,186,857
  model–SNP rows, with no thinning.
- [Both paired scans for plotting](paired_associations.csv.gz): 251,994
  outcome–SNP rows, with no thinning.
- [Chromosome bounds](chromosomes.csv) from the same TAIR10 GFF3.

The review verifies all nine association-table row counts, p-value corrections,
significant-hit counts, annotation-input hashes and paired-scan hit counts and
corrections. Measured-target annotation is positional only: a nearby gene is
not necessarily the gene affected by the associated variant.

Rebuild tables from the recorded completed runs, without running GWAS:

```bash
python3 scripts/review_cl_gwas_results.py
Rscript --vanilla scripts/plot_cl_gwas.R
```

Plotting works from the archived tables alone, without local raw genotypes or
model-run directories. It uses ggplot2, data.table and ragg, the supplied
24-point plot theme and 22-point facet strips, with captions in the README.
Outputs are PNG and PDF: one nine-model score figure and one two-panel paired
figure. Each figure shares x/y scales across its panels. Model colors match
the stomatal figures; measured CL is dark grey. Significance lines use the
respective correction families described above. If a raw p-value is zero,
only its plotted value is floored at R's smallest positive normalized double.

Use `--scores`, `--paired`, `--gff` or `--output` to relocate inputs/output.
The literature shortlist is manually reviewed and illustrative, not exhaustive.
No background-matched enrichment, LD fine-mapping or variant consequence
analysis has been performed.

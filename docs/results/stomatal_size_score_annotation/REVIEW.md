# Completed stomatal-size score scan review

All nine scans completed successfully. Each tested 82,189 SNPs in 194 targets;
3,626 of the 85,815 prediction markers were excluded by target MAF/variance QC.
The association outcome is the saved model prediction for every target, including
the 44 accessions with measured phenotypes. Measurements were not substituted.

## Verified results

| Model | Within-model Bonferroni hits | Across-nine-model Bonferroni hits |
|---|---:|---:|
| rrblup | 11 | 3 |
| lasso | 1 | 1 |
| elastic_net | 1 | 1 |
| random_forest | 28 | 15 |
| xgboost | 1 | 1 |
| svm | 48 | 39 |
| dnn | 157 | 112 |
| cnn | 1 | 0 |
| rnn | 2 | 1 |

Across-model correction covers 739,701 tests. There are 173 strict model–SNP
associations at 153 distinct SNPs, with 51 directly overlapped genes and 912
candidate genes within ±10 kb. Eleven strict SNPs have no gene within that
window. These are SNP counts, not independent loci or causal-gene counts.

All association row counts, marker uniqueness, finite p-values, Bonferroni
values and summary hit counts were checked. Source MD5s and annotation SHA256s
match the saved inputs. All nine score columns align exactly (within numeric
serialization tolerance) with the 194 saved target predictions. No scans or
prediction models were rerun during this review.

## Initial positional findings

- LASSO, elastic net and XGBoost share 5:122,152, overlapping AT5G01300.
- rrBLUP hits overlap AT1G33790 and DPBF2/AT3G44460; its third hit is 19 bp
  from CAX3/AT3G51860.
- RNN has one strict hit, 5:26,816,939, whose nearest gene is AT5G67200 (178 bp).
- DNN hits include the same SNPs previously noted near MYB16 (5,404 bp),
  HDA6 (9,552 bp), CMT3 (7,529 bp), and MIR824 (1,076 bp) in the related-trait
  reviews. They do not directly overlap these four genes.

These are positional observations. The earlier literature concerns stomatal
biology and does not by itself establish natural-variant effects on stomatal
size. No new comprehensive size-specific literature or enrichment review has
been performed. Repeated candidates across models/traits using related data
are not independent replication.

## Why the label says predicted-score GWAS

The procedure is a mixed-model SNP association scan: kinship and three PCs,
with a null covariance fit per outcome and P3D-style GLS tests. What differs
from measured-trait GWAS is the response: a phenotype prediction computed from
genotypes. If a model's output depends on a SNP, scanning that output can
recover the SNP even without a new observation of the biological phenotype.
Thus the scan characterizes genetic associations with model outputs; standard
p-value correction does not turn them into independently validated trait loci.

DNN produced the most strict hits (112) but had the poorest measured-target
prediction (r = 0.122; RMSE = 8.383 µm² versus source-mean 6.706 µm²). Hit count
cannot be used to rank prediction accuracy or biological validity. The complete
prediction metrics are [saved separately](../stomatal_size_transfer/prediction_summary.csv).

The [annotation tables](README.md) and [provenance](provenance.json) preserve
all candidates, including genes without an established relevant function.

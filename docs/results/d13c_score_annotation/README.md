# Genes near predicted δ¹³C score associations

Positional annotation of the completed nine-model AtPoly predicted-score scans:
194 targets and 79,646 target-QC markers. No GWAS or models were rerun.

The primary set uses **Bonferroni across all nine models × 79,646 markers**:
32 model–SNP hits representing **23 distinct SNPs**. Eight SNPs overlap nine
genes. A ±10 kb gene-body window identifies 133 positional candidate genes;
three SNPs have no annotated gene within that window. Multiple SNPs or genes
in a window are not independent loci.

See [the GWAS model, runtime explanation and literature evidence tables](LITERATURE.md)
for the biological assessment of NOGC1, the MIR824 region and other candidates.

## Direct gene overlaps

| SNP (TAIR10 coordinates) | Overlapping gene(s) | Model(s) | Annotated region |
|---|---|---|---|
| 1:2,745,383 | AT1G08630 — THA1 | XGBoost | CDS/exon |
| 1:12,599,920 | AT1G34460 — CYCB1;5 | DNN | 3′ UTR/exon |
| 1:23,176,754 | AT1G62580 — NOGC1 | RNN | CDS/exon |
| 2:18,120,736 | AT2G43710 — SSI2 | SVM, random forest | Gene body, no exon overlap |
| 4:12,624,018 | AT4G24410 | RNN | CDS/exon |
| 4:14,143,967 | AT4G28640 — IAA11; AT4G28650 | LASSO, elastic net | 3′ UTR/exon in both genes |
| 4:15,550,499 | AT4G32200 — ASY2 | SVM, random forest | CDS/exon |
| 5:23,690,804 | AT5G58610 | SVM | Gene body, no exon overlap |

The shared rrBLUP/random-forest SNP at **2:15,007,587** is intergenic; its nearest
gene is **ERF38 (AT2G35700), 1,553 bp away**. This is proximity, not a direct overlap.
LASSO and elastic net share their hit; XGBoost's hit is different.

The strongest SVM SNP, **3:13,834,095** (also significant for random forest), has
no annotated gene within ±10 kb. Its nearest annotated gene is the ncRNA
**AT3G06315**, **64,156 bp** away. It must not be described as an intragenic hit
or assigned to that distant gene without additional evidence.

## Files

- [Distinct significant SNPs](all_models_significant_snps.csv): 23 rows,
  model overlap, direct-overlap genes, nearest genes and distances.
- [Directly overlapping genes](all_models_overlapping_genes.csv): nine gene IDs
  with names, GFF descriptions and model/SNP support.
- [All strict SNP–gene annotations](all_models_significant_snp_genes.csv): one
  row per model–SNP–gene, including every gene within 10 kb and nearest-gene ties.
  `nearest_outside_window` explicitly marks distant genes.
- [Candidates within 10 kb](all_models_candidate_genes.csv): 133 genes, including
  noncoding genes; these are positional candidates, not 133 discovered trait genes.
- [Per-model Bonferroni annotations](per_model_significant_snp_genes.csv): the
  broader set of 75 model–SNP hits; `passes_all_models` identifies the stricter subset.
- [Shared SNPs between models](model_shared_snps.csv).
- [Provenance and SHA-256 checksums](provenance.json).

## Annotation method and limitations

The GFF3 was located using Landadapt's
`scripts/gwas_v2/01_snp_gene_orthogroup.R`. It points to
`~/Documents/Research/data/GFF3/Arabidopsis_thaliana.TAIR10.62.gff3` and uses a
±10 kb gene-body overlap window for Arabidopsis. This export follows that window,
also retains `ncRNA_gene` features, distinguishes direct overlaps, and reports
nearest genes even outside the window. Landadapt files were not changed.

GFF headers identify **TAIR10**, with Araport11 gene records in Ensembl Plants
release 62. Coordinates are **1-based inclusive**; chromosome bounds were checked.
The local PLINK-generated VCF header does not explicitly identify its assembly.
Published descriptions of the [1001 Genomes v3.1 data](https://pmc.ncbi.nlm.nih.gov/articles/PMC10007842/)
identify TAIR10 coordinates, but this export does not independently establish
the local files' complete provenance or validate genomic REF alleles. No liftover
was performed: treat the mappings as conditional on the source TAIR10 coordinates.

Names and descriptions come directly from the local GFF3 (URL escapes decoded).
Feature overlaps are unions across annotated transcripts. `gene_body_no_exon_overlap`
does not assert a splice effect; `CDS` does not establish a nonsynonymous effect.
Allele-aware consequence prediction would additionally need verified REF/ALT and
a matching reference sequence. Nearby genes are not necessarily regulatory targets.

These associations come from genetically predicted scores, not independently
measured δ¹³C in all 194 targets. Neither positional annotation nor agreement
between models establishes causal genes or validates the unmeasured predictions.

## Reproduce

From the Predictotype repository root (Python standard library only):

```bash
python3 scripts/annotate_d13c_gwas.py
python3 tests/check_d13c_annotation.py
```

The defaults pin the completed run used here. Use `--gwas-dir`, `--gff`,
`--window-bp` and `--output` to annotate another compatible run. The annotation
script reads existing association tables and writes CSVs; it never fits models
or runs GWAS. The test uses a tiny synthetic GFF3 to check boundaries, transcript
parents, overlapping genes, nearest-gene ties and strand orientation.

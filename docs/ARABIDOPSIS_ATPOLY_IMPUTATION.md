# Actual AtPoly regional imputation

Run from the repository root in Terminal:

```bash
conda activate predictotype
python scripts/arabidopsis_atpoly_impute.py
```

Uses the existing Python/NumPy environment, Java and Beagle JAR. No new software
is required. Default inputs are the filtered pilot
`imputation-filtered-anchors-20261209-213910` and the source paths recorded in its
audit. Override `--filtered`, `--jar`, `--java`, `--output` if necessary. Outputs are
written to a new external `atpoly-regional-imputation-*` folder. The script never
fits phenotype prediction models and never changes original files.

## What this run does

1. Use the previous pilot's chromosome 1 region (1–3,000,000), MAF/missingness
   thresholds, genetic map and population-size settings.
2. Exclude every target FT10 accession ID from the reference. For current inputs,
   135 IDs overlap, leaving 1,000 reference accessions and 194 targets. All targets
   are retained, including previously flagged accessions; no automatic relabeling.
3. Apply QC on the 1,000-reference genotypes only. Variant counts can differ from
   the 900-reference masked pilot. No LD pruning is used.
4. Select anchors from the saved unambiguous >=99% concordance set. Check reference
   allele labels and MAP positions; incompatible target alleles stop preparation.
5. Read **actual nucleotide calls from AtPoly PED**, converting them to dosage of
   the identical named A1 allele used in the reference. Missing calls stay missing.
   A2 is provisional VCF REF, not claimed to be FASTA-verified REF.
6. Phase the new reference, then impute the 194 targets. The earlier 900-sample
   phased reference is not reused because this reference includes 100 additional
   eligible accessions. No target appears in either reference phasing or QC.
7. Export dosages and estimated-quality metadata. Phenotype values are not used.

## Outputs

- `reference.unphased.vcf`, `reference.phased.vcf.gz`, `target.observed.vcf`,
  `imputed.vcf.gz`: genotype intermediates and Beagle output.
- `imputed_dosages.npz`: NumPy `dosage` matrix (samples x markers, float32), plus
  aligned `samples` and `markers` arrays. Dosage counts the `alt` allele in
  `variants.csv` (PLINK A1); do not reinterpret it as an independently verified
  genomic alternative allele.
- `variants.csv`, `anchors_used.csv`, `target_call_qc.csv`, `samples.csv`: explicit
  variant/sample alignment, actual anchor list and target missingness/heterozygosity.
- `variant_quality.csv`, `imputation_summary.json`: Beagle-estimated DR2, including
  median DR2 and the number of untyped sites with estimated DR2 >=0.8. This is a
  reporting threshold, not automatic variant filtering.
- `settings.json`, `input_files.json`, `commands.json`, script copies and logs:
  provenance, exact commands and Beagle JAR checksum.

All expected reference variants and target samples must appear in the output;
missing or unexpected records stop summary generation rather than silently dropping
sites. Dosages are validated as finite and within [0,2].

**DR2 is model-estimated quality, not observed accuracy.** Unlike the masked pilot,
there is no hidden true genotype for untyped AtPoly sites. This regional run does
not establish whole-genome accuracy or cross-study phenotype prediction. Uniform
1 cM/Mb map and ne=10000 remain provisional settings. Local genotypes may already
have been imputed upstream, and exact-ID exclusion does not resolve aliases or
near-duplicates. Broader regional validation and a suitable genetic map remain
necessary before genome-wide deployment.

`--prepare-only` writes inputs without running Beagle. To regenerate exports from
a completed run:

```bash
python scripts/arabidopsis_atpoly_impute.py --summarize-only \
  --output /absolute/path/to/atpoly-regional-imputation-RUN
```

Synthetic checks (no Beagle, real genotypes or phenotype models):

```bash
python tests/check_atpoly_imputation.py
```

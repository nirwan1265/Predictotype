# Regional Ames/Goodman imputation validation

The conflicting libraries were **held out, not repaired**. The provisional PH cohort contains 1,942 Ames accessions. Coordinate/allele checks previously covered 12,081 shared fingerprint SNPs, not the whole genome. This script checks every candidate anchor in the requested region. It does not independently certify AGPv4 against a reference FASTA.

The local dense panel is Goodman; Ames is sparse GBS. Using Goodman to impute Ames uses evaluation genotypes during preparation of the training data. That is a **transductive design**, not strictly independent external validation. No phenotype values are passed to Beagle. An independent dense reference would be needed for the latter design; these files alone do not supply one.

## Software

Use the existing `predictotype` environment, which supplies Python and NumPy. Also required: `zstd`, Java 8 or later and the Beagle JAR already downloaded at:

```text
~/Documents/software/beagle/beagle.27Feb25.75f.jar
```

[Official Beagle downloads and documentation](https://faculty.washington.edu/browning/beagle/beagle.html) describe the Java requirement, `gt`, `ref`, and `map` arguments. Reference genotypes are phased first. The script defaults to `/opt/homebrew/opt/openjdk/bin/java`; override with `--java /path/to/java` if necessary. If system tools are missing on this Mac, install with `brew install zstd openjdk`. No new R package is required.

From the repository root:

```bash
conda activate predictotype
python scripts/maize_imputation.py check-tools
```

`check-tools` only discovers paths; it does not execute Java, Beagle or an analysis.

## 1. Run the pilot first

```bash
python scripts/maize_imputation.py pilot
```

Defaults:

- Chromosome 1, positions 1–3,000,000; score the central region after 1-Mb buffers.
- Start with Goodman samples with unambiguous phenotype-name matches and a direct GBS control concordance of at least 95%. This is an operational screen, not proof of biological identity.
- Hold out 40 Goodman samples using seed 123. Exclude reference samples with at least 98% fingerprint concordance to a held-out sample on at least 500 sites. Require at least 50 references remaining.
- Apply reference-only MAF ≥0.01 and missingness ≤0.05. Keep biallelic, non-strand-ambiguous SNPs. Remove duplicate positions and incompatible anchors; allow explicit REF/ALT reversal with genotype recoding, but no strand flips.
- Reduce held-out Goodman genotypes to actual Ames-compatible GBS positions. Assign each held-out sample a real provisional Ames library's missingness pattern. The assigned Ames genotypes are **not** used as the held-out sample's alleles.
- Score hidden, untyped sites against the original held-out dense genotypes. These calls are pseudo-truth; their upstream calling/imputation history is not established here.
- Default `ne=100000`, four threads and 8-GB Java heap. These are starting settings, not maize-calibrated optimal parameters.
- Use an explicitly labeled uniform 1 cM/Mb approximation for feasibility. Supply an empirical **AGPv4-coordinate** PLINK-format map with `--map /path/to/map` when available. Maps must cover the region and have increasing physical positions and nondecreasing cM with a positive span.

The script creates a new `maize-pilot-imputation-*` directory under the local maize data folder. It never overwrites an existing output directory or deletes an input. It reads regional data directly from gzip/zstd files, assuming coordinate-sorted numeric maize chromosomes; it does not decompress whole chromosomes onto disk. Regions larger than 10 Mb are rejected: this is deliberately a regional validation script, not a whole-genome production workflow.

Inspect:

- `accuracy_summary.json`: dosage RMSE, hard-call concordance, minor-allele-carrier concordance, mean per-site dosage r², and reference-only major-genotype/mean-dosage baselines.
- `accuracy_by_reference_maf.csv` and `per_variant_accuracy.csv`: accuracy by reference MAF and site.
- `settings.json`: cohort, marker and anchor counts, QC exclusions, assumptions and limitations.
- `anchor_alignment.csv`, `reference_exclusions.csv`, `samples.csv`: allele and sample decisions.
- `commands.json` and `*.console.log`: exact commands, JAR hash and execution logs.

Do not judge success only by overall hard-call concordance. Compare dosage accuracy and minor-allele recovery against the baselines. A successful single region does not establish genome-wide accuracy or accuracy at untyped Ames sites.

## 2. Optional actual Ames regional imputation

After reviewing the pilot, if proceeding with the explicitly transductive design:

```bash
python scripts/maize_imputation.py ames --allow-target-reference
```

This is a separate run with all eligible Goodman references and the provisional 1,942 Ames PH source libraries. It first masks about 10% of compatible central anchor sites (minimum five, retaining at least 20 central anchors), imputes them and reports recovery against observed Ames GBS calls. It then runs again with all observed anchors to produce:

```text
ames.imputed.vcf.gz
```

If fewer than 20 sites are masked, the script prints a warning and records `small_validation_holdout=true`; these accuracy estimates are a small regional diagnostic. A region needs at least 25 compatible central anchors, 50 compatible anchors overall, and 20 observed input anchors per sample after masking. If the default region is too sparse, use `--end 5000000`, or `--end 10000000` if necessary. These checks still stop rather than silently dropping samples.

The intermediate `imputed.vcf.gz` is the **masked validation run**; do not confuse it with the final all-anchor `ames.imputed.vcf.gz`. The sparse observed inputs contain only GT fields, derived from intact original VCFs. No missing genotype is converted to the reference genotype. The final VCF covers retained reference variants; source-only and reference-QC-failed variants are not added to it.

The actual Ames accuracy report concerns masked **observed anchors**. It is not empirical accuracy for the many sites never typed in Ames. Beagle DR2 remains an estimate; the script does not apply a downstream DR2 filter or launch phenotype models.

The `--allow-target-reference` flag is mandatory because Goodman evaluation genotypes serve as the reference. It does not remove or disguise that dependence. No phenotype labels or uncertain aliases are changed, and no excluded conflicting library is silently restored.

## Preparation, execution and rescoring separately

```bash
# Prepare small regional input files, without launching Beagle:
python scripts/maize_imputation.py pilot --prepare-only

# Substitute the exact printed directory:
python scripts/maize_imputation.py run --output /path/to/prepared/pilot

# Recompute metrics from a completed validation VCF, without rerunning Beagle:
python scripts/maize_imputation.py score --output /path/to/completed/run
```

For a prepared Ames run, the `run` action also requires `--allow-target-reference`. Existing console logs block a repeated run; use a fresh output directory after investigating failures. `score` does not launch Beagle.

Parameters such as `--chromosome`, `--start`, `--end`, `--buffer`, `--holdout`, `--seed`, `--maf`, `--max-missing`, `--min-anchor-call-rate`, `--mask-fraction`, `--ne`, `--map`, `--threads` and `--memory-gb` are exposed in `--help`. Insufficient reference samples or anchors cause an explicit stop, not silent sample dropping.

## Validation of the code

Only syntax and synthetic tests were run when preparing this script. No real maize preparation, Beagle process or imputation was run by the assistant. Synthetic tests cover REF/ALT reversal with missing calls preserved, sample holdout separation, source missingness masking, actual-Ames masked-anchor preparation, invalid maps, and perfect-prediction scoring. The scorer is shared with the existing Arabidopsis pilot; its numerical operations do not depend on organism.

```bash
python tests/check_maize_imputation.py
```

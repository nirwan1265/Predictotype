# Arabidopsis cross-platform genotype concordance

Run from the repository root in Terminal:

```bash
conda activate predictotype
python scripts/arabidopsis_cross_platform_concordance.py
```

Uses the existing `imputation-audit-20261209-160253` metadata, the original AtPoly
archive in Downloads, and dense 1001 Genomes BED/BIM/FAM. Requires only NumPy,
already in the prediction Conda environment. No Java, Beagle, TensorFlow or R is
used. It reads real genotypes but performs no imputation or phenotype training.

The script compares the 135 FT10 accessions with matching IDs across datasets.
At each audited candidate site, it counts the SAME named allele (PLINK A1) in
both datasets. It validates marker position and allele metadata against the audit.
Missing or incompatible calls are excluded from paired-call denominators and
counted separately. Unsupported nucleotide symbols stop the run.

Unambiguous direct candidates and A/T or C/G strand-ambiguous sites are summarized
separately. The latter are diagnostic only and are not automatically admitted to
the imputation anchor list. No marker is removed, flipped or automatically approved.

Outputs go into a new external `cross-platform-concordance-*` directory:

- `summary.json`: group concordance, genotype-pair counts, flags and limitations.
- `per_marker.csv`: paired calls, exact matches, missing/incompatible calls,
  concordance and hypothetical reversed-dosage concordance (2 - dosage).
- `per_accession.csv`: concordance for each shared accession, by marker group.
- `identity_diagnostics.csv`: own-ID match versus best matching shared reference ID;
  tied best matches are retained. Another ID scoring higher is a review flag,
  not proof of misidentification.
- `identity_pairwise.csv`, `identity_markers.csv`: all pairwise scores and the
  marker subset used for identity diagnostics. Up to 5,000 evenly spaced direct
  sites with MAF >= 0.05 and >=95% call rate among shared reference accessions are
  used. At least 90% of selected sites (minimum 20) must be jointly called for an
  identity pair to receive a score. These are diagnostic filters only.
- `input_files.json`: source paths, sizes and modification timestamps, plus a copy
  of the script for reproducibility.

Default flag threshold is 99% per-marker concordance. This is a diagnostic
starting point, not a validated selection threshold. With 135 accessions, a small
number of disagreements can change a marker's flag. Inspect whether errors are
concentrated in particular accessions before deciding which markers to exclude.
A hypothetical dosage reversal can reflect orientation or labeling problems; it
does not establish the cause. Aggregate agreement can be dominated by common
homozygotes. The genotype-pair counts and variable-site identity checks add context.

This check compares supplied genotype calls, whose upstream imputation histories
are unknown. It does not establish independent sequence truth, rule out aliases
outside the 135 shared IDs, or measure cross-study phenotype performance. Shared
accessions are used for technical genotype QC here; all target accessions must
remain excluded from subsequent prediction-reference training. Any decisions made
from their genotypes must be documented as genotype-only harmonization.

Optional arguments: `--audit /path/to/audit`, `--output /new/output/directory`,
`--threshold 0.99`, `--identity-sites 5000`.

Synthetic tests, using no real datasets:

```bash
python tests/check_cross_platform_concordance.py
```

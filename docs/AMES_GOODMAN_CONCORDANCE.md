# Ames → Goodman genotype concordance audit

Completed 2026-12-11. This identity screen follows [the name/metadata audit](AMES_GOODMAN_SAMPLE_MATCHING.md). Original genotype and phenotype files were not changed. No model fitting, GWAS, imputation, library merging or full-genome LD pruning was performed.

## Scope and fingerprint selection

- Screened **3,302 public GBS libraries** against **277 dense Goodman samples**. Included Ames libraries, metadata-linked Goodman controls, and direct GBS names for unresolved target aliases.
- Scanned 943,455 records in the downloaded raw public GBS VCF and selected **15,105 fingerprint SNPs**: at most one eligible marker per 100-kb bin, diploid biallelic A/C/G/T calls, no A/T or C/G strand-ambiguous SNPs, at least 15% observed calls and MAF at least 0.10 across the Ames audit libraries. These are phenotype-blind identity markers, not the eventual prediction SNP set or an LD-pruned set.
- **12,081 sites** matched the dense target coordinates and alleles: 12,080 identical REF/ALT pairs and one REF/ALT reversal. The reversal was recoded to the source allele count. Excluded 1,758 absent positions and 1,266 allele mismatches. No strand flips were attempted.
- All ten dense chromosome archives were scanned. Missing, partial, non-diploid and unsupported calls were excluded from each comparison; no missing calls were imputed.
- Repeated libraries were compared on the source fingerprint; cross-panel comparisons used the compatible shared sites.

Operational flags require at least 500 jointly called SNPs across at least five chromosomes. Overall genotype concordance ≥98% flags a high-concordance candidate; ≥95%, or homozygous concordance ≥99% on at least 500 joint homozygous sites, flags a possible match for review. These are conservative screening rules, not calibrated proof of identity. Related lines and sublines may also trigger them.

## Plant-height source review

| Decision | Ames accessions with PH |
|---|---:|
| Provisional source pass | **1,942** |
| Excluded by prior metadata overlap | 287 |
| Hold: possible Goodman genotype match | 68 |
| Exclude from provisional list: high-concordance Goodman candidate | 1 |
| Hold: repeated-library conflict or insufficient overlap | 70 |
| Total PH accessions with a genotype match | 2,368 |

The preceding name audit had 2,081 PH candidates after metadata exclusions. This screen holds/excludes a further 139. The unmatched PH accession `Ames30840` is not included in this table.

Across all traits, the corresponding provisional source count is 1,950. For groups whose repeated libraries all meet the concordance rule, the provisional representative is the library with the most called fingerprint SNPs, with deterministic ID tie-breaking. Conflicting or insufficiently supported groups are held out. No consensus genotypes were generated, and fingerprint call rate is not a substitute for whole-genome QC.

Across all 2,379 matched Ames groups, including already excluded metadata overlaps, there were 2,026 single-library groups, 233 concordant repeated-library groups, 116 groups needing conflict review, and four with insufficient replicate overlap. The PH decision table uses a priority order, so its hold categories are mutually exclusive rather than a count of every issue per accession.

## Potential hidden source–target overlap

`PI601026:250032197` versus `282set_B73`:

| Measure | Value |
|---|---:|
| Jointly observed SNPs | 7,209 |
| Chromosomes represented | 10 |
| Overall concordance | **98.17%** |
| Homozygous concordance | **99.75%** across 7,095 sites |

This accession is excluded from the provisional source list to reduce leakage risk. It is a strong identity/close-sublines candidate, not proof that the samples are biologically identical. It also resembles B73Htrhm; the audit does not rename it to B73.

## Cross-platform controls and target warnings

Among 465 sufficiently covered library–target comparisons whose `DNASample` names match, median overall concordance was **96.46%**. Thus a universal 98% exact-genotype identity cutoff would miss many expected matches; differences in heterozygous calls, seed stocks or other platform/sample issues require review. Homozygous concordance is reported separately, not substituted silently for the overall metric.

For each of 273 dense targets with direct name-matched GBS controls, the best overall control comparison gave:

| Best direct-control concordance | Targets |
|---|---:|
| At least 95% | 208 |
| 90% to below 95% | 44 |
| Below 90% | **21** |

Four dense targets have no direct normalized-name control. These counts are distinct from phenotype matching: the name audit still has 273 unambiguous phenotype matches, but that does not establish that all 273 are ready for evaluation.

Particularly discordant same-name controls include `CI187-2` (59.30%), `CM37` (60.14%), and `VA102` (59.55%). These must not be declared validated identities. Differences could involve stocks, labeling or genotype processing; this audit does not identify the cause. The VA102 GBS library's nearest dense target is A679 (95.41%), which is a review lead, not permission to relabel it.

## Unresolved aliases

| Dense target ↔ proposed GBS/phenotype name | Joint SNPs | Overall concordance | Homozygous concordance | Interpretation |
|---|---:|---:|---:|---|
| `i1677a` ↔ `Il677a` | 5,715 | 96.33% | 99.58% | Strongest alias support; retain as a review candidate until provenance is confirmed. |
| `ILLHy` ↔ `Hy` | 5,550 | 90.54% | 93.87% | Weaker evidence; no automatic match. |
| `Yu796` ↔ `Yu796_NS` | 4,537 | 84.70% | 89.19% | Insufficient evidence to treat the sublines as interchangeable. |

All three comparisons span ten chromosomes. These pairs are the nearest dense targets for the corresponding GBS libraries, but nearest does not mean identical. B73's two phenotype rows remain unresolved and were not averaged.

## Saved outputs and reproduction

Local directory:

```text
~/Documents/Research/data/Maize/Ames_Goodman/concordance-20261211-094936/
```

Key tables:

- `provisional_plant_height_sources.csv`: 1,942 candidate accessions, representative library IDs and PH values; not a final training manifest.
- `plant_height_identity_decisions.csv` and `source_identity_decisions.csv`: all source decisions and their reasons.
- `repeated_library_pairs.csv` and `library_qc.csv`: replicate comparisons, observed call counts and heterozygosity.
- `cross_panel_candidate_matches.csv` and `nearest_goodman_matches.csv`: target matches and nearest-match diagnostics.
- `metadata_bridge_concordance.csv` and `goodman_identity_review.csv`: control evidence and target-side review flags.
- `unresolved_alias_concordance.csv`: evidence for the three proposed aliases.
- `fingerprint_markers.csv`, `summary.json`, and `cohort_review_summary.json`: marker selection, thresholds and counts.
- `source_fingerprint.npz` and `target_fingerprint.npz`: cached observed genotypes for reproducibility without rescanning the large VCFs.

Python requires NumPy; `zstd` must be on PATH. Re-run the full audit into a new output directory:

```bash
python scripts/check_ames_goodman_concordance.py \
  --audit "$HOME/Documents/Research/data/Maize/Ames_Goodman/sample-matching-20261211-094453"
```

Create the phenotype-specific summary from this completed audit without rescanning genotypes:

```bash
python scripts/summarize_ames_goodman_concordance.py \
  --audit "$HOME/Documents/Research/data/Maize/Ames_Goodman/sample-matching-20261211-094453" \
  --concordance "$HOME/Documents/Research/data/Maize/Ames_Goodman/concordance-20261211-094936"
```

Verification included GT parsing/missing-call boundary checks, agreement between vectorized counts and direct counting on synthetic examples, and independent recalculation of 109 reported pairs from cached real genotypes. All checked values agreed.

The next stage is review of the held sources and discordant targets, followed by whole-genome call-rate/heterozygosity QC and source-based SNP filtering. Do not treat a pass here as proof that all aliases, close relatives or environmental dependencies have been removed.

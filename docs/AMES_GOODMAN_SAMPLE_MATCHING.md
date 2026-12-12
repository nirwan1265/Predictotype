# Ames → Goodman: sample identity audit

Audit completed on 2026-12-11. This is a name/metadata audit, not genotype identity validation or a model result.

## Genotype archives

The replacement chromosome 7 passed the system gzip integrity test and a complete SHA-256 comparison of original versus archived VCF text. Its original gzip copy was removed only after verification. All ten dense Goodman chromosomes are now stored as lossless `.vcf.zst` archives. They contain **277 samples in identical order across all chromosomes**. The previous chromosome 7 corruption report is retained as historical evidence and marked resolved.

The Ames-containing public GBS VCF has **17,280 library/sample columns**. Every column matches exactly one metadata row by `LibraryPrepID`, with a concordant normalized `DNASample` name. These columns are not 17,280 independent Ames accessions.

## Plant-height candidate cohorts

| Step | Accessions / rows |
|---|---:|
| Ames phenotype rows in the workbook | 2,380 |
| Ames rows with numeric PH | 2,369 |
| PH rows matched to public GBS libraries | 2,368 |
| Potential Goodman overlaps excluded from these PH rows | 287 |
| Remaining Ames PH candidate accessions | **2,081** |
| Goodman dense genotype samples | 277 |
| Goodman samples with an unambiguous PH row | **273** |

Across all traits, 2,091 Ames accessions are source candidates, 288 have potential Goodman overlap, and one (`Ames30840`) has no genotype match. The PH-specific counts differ because some accessions lack PH. Of the 2,081 PH source candidates, **215 have multiple GBS libraries**. No repeated libraries were merged or arbitrarily selected.

## Matching and exclusions

- Goodman matching removes the `282set_` prefix and terminal `Goodman-Buckler` label, then compares case-insensitive alphanumeric names. Thus `CI.7` matches `Ci7`, and `DE_2` matches `DE-2`. Original labels and worksheet row numbers are retained in the tables.
- Source phenotype names match metadata `DNASample`, and the metadata library identifier links to the VCF column. Name normalization recovers matches missed by a case-sensitive join.
- A source accession is conservatively excluded if any of its matched libraries has a whole-field `DNASample` or `Pedigree` name matching any Goodman phenotype name or any dense target name. Pedigree strings are not split into parents or interpreted as proof of identity.
- This catches PI/Ames aliases such as `PI550473` → B73 and `PI558532` → Mo17. `Ames26808` → `Ill.Hy` matches the dense target `ILLHy`, even though the corresponding phenotype alias is unresolved.
- All Goodman names are reserved from training, including currently unscored targets. Name matching cannot establish that every biological duplicate or alias has been excluded; genotype concordance is still required.

## Unresolved target records

| Dense target | Candidate phenotype | Action |
|---|---|---|
| `282set_B73` | Two B73 rows, `Z027E0040` and `Z027E0281` | Keep both source records; exclude from the scored candidate cohort until resolved. Do not silently average BLUPs. |
| `282set_ILLHy` | `Hy` | Unverified alias; do not automatically join. |
| `282set_i1677a` | `Il677a` | Possible spelling error; requires evidence. |
| `282set_Yu796` | `Yu796_NS` | Possible subline alias; requires evidence. |

Goodman phenotype names without a normalized dense-genotype match are `A272`, `B115`, `DE_3`, `Hy`, `Il677a`, `W22 R-rstd`, and `Yu796_NS`. The last three unresolved targets above are not automatically assigned to these rows. `W22` and `W22 R-rstd`, `B73` and `B73Htrhm`, and `NC296` and `NC296A` remain distinct.

## Saved results and reproduction

Local audit directory:

```text
~/Documents/Research/data/Maize/Ames_Goodman/sample-matching-20261211-094453/
```

Tables include `ames_phenotype_matches.csv`, `ames_library_matches.csv`, `goodman_phenotype_matches.csv`, `source_overlap_exclusions.csv`, `goodman_public_gbs_bridge.csv`, `duplicate_goodman_phenotypes.csv`, `unverified_alias_candidates.csv`, `goodman_unmatched_phenotypes.csv`, `trait_sample_counts.csv`, and `chromosome_sample_order.csv`. `summary.json` records counts, input paths and limitations. These are candidate matching tables, not final training manifests.

Reproduce with Python containing `openpyxl`, and `zstd` on PATH:

```bash
python scripts/audit_ames_goodman_samples.py
```

The script reads VCF headers and the following unmodified workbooks under `Ames_Goodman`:

- `AllZeaGBSv2.7_publicSamples_metadata20140411.xlsx`, sheet `curated metadata`: `LibraryPrepID`, `DNASample`, `Pedigree`, and library provenance.
- `Peiffer2014Genetics_blupPhenos20150325.xlsx`, sheet `Sheet1`: AMES and ASSO records. All 11 numeric phenotype columns are retained; trait-specific completeness counts are saved.

No SNP QC, LD pruning, imputation, model training or GWAS was run. Before modeling, check genotype concordance for repeated libraries and cross-panel aliases, choose or merge concordant libraries using genotype QC, harmonize coordinates/alleles, and review the BLUP construction and shared trial/environment effects before claiming independent external validation.

## Subsequent genotype audit

The [genotype concordance audit](AMES_GOODMAN_CONCORDANCE.md) reduces the provisional PH source list to **1,942 accessions**, flags additional possible source–target overlaps and repeated-library problems, and identifies target-side discrepancies. The 2,081/273 counts above describe the earlier name audit, not a finalized model cohort.

# Candidate gene tables by trait and target population

All tables use the strict full-batch Bonferroni threshold over 13,295,475
requested tests. One row represents one AGPv4 candidate gene; v5 mappings
retain ambiguity. Coordinates remain AGPv4. Raw p-values and distances
come from the archived association tables. PANTHER annotations are labeled
with their matched v5 IDs. Blank annotations are retained.

| Trait | NAM | Landraces | Shared v4 genes |
|---|---|---|---:|
| Grain yield | [183 genes](GY_nam_candidates.csv) | [93 genes](GY_landrace_candidates.csv) | 43 |
| Stover yield | [168 genes](SY_nam_candidates.csv) | [85 genes](SY_landrace_candidates.csv) | 32 |
| Saccharification | [313 genes](SACC_nam_candidates.csv) | [33 genes](SACC_landrace_candidates.csv) | 9 |
| Grain zinc | [241 genes](Zn_nam_candidates.csv) | [138 genes](Zn_landrace_candidates.csv) | 41 |
| Grain iron | [232 genes](Fe_nam_candidates.csv) | [102 genes](Fe_landrace_candidates.csv) | 26 |

These are candidates near genotype-derived score associations, not validated
causal genes. There are no measured target labels for these five traits.
Shared genes need not have the same significant SNP or model in both populations.
See the repository literature review for the focused biological interpretation.

Regenerate with `python scripts/export_maize_candidate_tables.py`.

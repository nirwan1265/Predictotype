# Landrace transfer: full analysis records

The homepage shows a focused selection of maize and sorghum candidates. This page preserves the broader trait tables, population comparisons, references and archive information.

[Homepage highlights](../EARLIER_EXPERIMENTS.md#transfer-learning-to-landraces) · [Sorghum data archive](../result/sorghum_lipid_gwas/)

## Maize transfer: yield, saccharification and grain minerals

Nine Ames-trained models predicted **3,847 NAM lines** and **3,539 Romero
landrace accessions** for these traits. Training cohorts contained 172 lines
for grain yield, 179 for stover yield, 178 for saccharification, 1,454 for Zn and
1,453 for Fe. Yield and saccharification measurements came from
[Gesteiro et al. (2023)](https://doi.org/10.3390/agronomy13051352); grain elements
came from [Wu et al. (2021)](https://doi.org/10.1093/g3journal/jkab059).
No measured target outcomes were available for these five traits, so prediction
accuracy is unknown. We examined associations of each model's predicted scores
with target genotypes, using kinship and three PCs, plus family intercepts in NAM.

The tables below use the stricter correction across **13,295,475 requested
marker tests** in the full 17-trait, two-population, nine-model batch. Candidates
are genes within 25 kb of significant SNPs; counts do not represent independent
loci. Each CSV contains the complete list for that trait and population,
including population-specific genes and ambiguous v5 mappings.

| Trait | NAM candidate table | Landrace candidate table | Shared v4 genes |
|---|---:|---:|---:|
| Grain yield | [183 genes](../manuscript/tables/maize_candidates/GY_nam_candidates.csv) | [93 genes](../manuscript/tables/maize_candidates/GY_landrace_candidates.csv) | 43 |
| Stover yield | [168 genes](../manuscript/tables/maize_candidates/SY_nam_candidates.csv) | [85 genes](../manuscript/tables/maize_candidates/SY_landrace_candidates.csv) | 32 |
| Saccharification | [313 genes](../manuscript/tables/maize_candidates/SACC_nam_candidates.csv) | [33 genes](../manuscript/tables/maize_candidates/SACC_landrace_candidates.csv) | 9 |
| Grain Zn | [241 genes](../manuscript/tables/maize_candidates/Zn_nam_candidates.csv) | [138 genes](../manuscript/tables/maize_candidates/Zn_landrace_candidates.csv) | 41 |
| Grain Fe | [232 genes](../manuscript/tables/maize_candidates/Fe_nam_candidates.csv) | [102 genes](../manuscript/tables/maize_candidates/Fe_landrace_candidates.csv) | 26 |

The focused literature review highlights the following **shared candidates**:

| Predicted trait | Candidate | Published evidence and its limits |
|---|---|---|
| Stover yield | **Zm00001d027877 — BIG GRAIN1 homolog 1** | Exact maize overexpression increased grain yield and modestly increased height. This supports a productivity/architecture connection, not a demonstrated natural-allele stover-yield effect. [Simmons et al.](https://doi.org/10.1111/pbi.13392) |
| Grain Zn | **Zm00001eb294920 — ZmBTS/BRUTUS** | Exact maize gene has iron-efficiency QTL and Fe-responsive expression evidence; grain-Zn effects remain unverified. [Xu et al.](https://doi.org/10.3389/fpls.2022.855572) |
| Saccharification | **Zm00001d026023 — predicted XXT2a** | Exact v4 gene is listed in a maize xyloglucan-synthesis study. PANTHER annotates v5 candidate **Zm00001eb428150** as xyloglucan xylosyltransferase; alternative eb428140 is uncharacterized. This is a cell-wall hypothesis, not a validated saccharification allele. [Kozlova et al.](https://www.nature.com/articles/s41598-020-67782-0) |
| Grain Zn and Fe | **Zm00001eb331430 — PME11** | Pectin methylesterification affects root Fe retention in tomato, providing pathway-level support rather than validation of maize PME11. [Zhu et al.](https://doi.org/10.1093/plphys/kiae167) |
| Grain Fe | **Zm00001eb148660 — putative pectate lyase** | Pectin-catabolism annotation suggests another cell-wall follow-up; no direct grain-Fe functional evidence was identified. [Gene record](https://www.ncbi.nlm.nih.gov/gene/103652411) |
| Grain yield | **Zm00001eb291460 — CYP98-family candidate** | Phenylpropanoid/growth functions have experimental support in Arabidopsis; a maize grain-yield effect remains unverified. [Functional study](https://pubmed.ncbi.nlm.nih.gov/16377748/) |

The supplied PANTHER export covered 1,327 of 1,333 requested v5 IDs, with six
absent and some returned genes uncharacterized. Complete tables retain missing
annotations and mapping ambiguity. **Shared predicted-score associations are
cross-population consistency, not independent phenotype replication**: both
populations receive models trained on Ames labels, and scores derive from the
same genotypes used for association testing. No GO enrichment test was performed.

See the [literature review](../docs/results/maize_new_target_traits/shared_candidate_review/README.md),
[PANTHER follow-up](../docs/results/maize_new_target_traits/shared_candidate_review/PANTHER_review.md),
[table index](../manuscript/tables/maize_candidates/README.md), and
[manuscript Methods and Results](../manuscript/predictotype.pdf).
Regenerate joins and tables with the scripts documented in those links; no model
fitting is needed.

## Sorghum transfer: SAP lipid profiles to Lasky landraces

Nine models trained on SAP lipid class sums produce CTL-like and LIN-like
predictions for **1,435 Lasky landraces**. The target lipid values are unmeasured;
these outputs are genotype-derived scores, not a measured-target accuracy test.
The GWAS screen uses **217,316 SNPs**, kinship and three genotype PCs, covering
17 sums and 136 unique log-ratios for each trial/model combination: **2,754
planned scans**, with 2,560 successful and 194 constant-score skips.

The [sorghum results folder](../result/sorghum_lipid_gwas/) contains the actual data
tables, score inputs, significant-SNP archives, candidate genes and provenance.
Start with [all scan results](../result/sorghum_lipid_gwas/gwas/gwas_summary.csv),
[full gene tables by phenotype](../result/sorghum_lipid_gwas/phenotypes/README.md),
or the [class-sum and pathway-ratio review](../result/sorghum_lipid_gwas/README.md).
The focused review retains all 17 sums and 12 biologically selected ratios and
flags constant-component ratios that can inherit their numerator's association.
The significant-SNP archive covers **all 136 ratios**, preserving the original
multiple-testing correction. Gene tables use overlap or distance ≤25 kb on the
matching sorghum NCBIv3 annotation; they contain positional candidates.

The full all-SNP association files total **23.4 GiB** and remain on the HPC
server, indexed by file path and checksum with a retrieval script. Their public
permanent data deposit remains outstanding; they are not represented as already
available in GitHub. The [archive instructions](../result/sorghum_lipid_gwas/gwas/README.md)
distinguish these files from the summaries and significant-hit data committed
here. Genotype-derived-score GWAS and projected annotations provide exploratory
follow-up candidates, not independent validation of lipid biology.


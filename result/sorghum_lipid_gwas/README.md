# Sorghum lipid GWAS: class sums and pathway-related ratios

**Research data are stored in this results directory.** The
[complete GWAS archive](gwas/README.md) covers **all 2,754 scans**, including all
17 sums and 136 ratios. It contains scan-level CSVs, every primary and within-scan
FDR significant SNP, the exact predicted-score matrices, run metadata and
checksums. The [phenotype index](phenotypes/README.md) opens complete candidate
tables as Markdown or CSV. The 12-ratio discussion below is a focused biological
review, not the limit of the archived GWAS data.

The completed SAP-to-Lasky prediction screen contains **1,435 landraces** and
**217,316 shared QC markers**. All 162 GWAS batches were verified complete:
2,560 successful scans and 194 skipped constant-score scans out of 2,754 planned.
GWAS used kinship plus three genotype PCs and a REML/P3D mixed model.

This review covers all **17 class sums** and **12 biologically selected ratios**,
separately for CTL-like/LIN-like predictions and nine models: 522 scan records.
No prediction model or GWAS was rerun. The ratio shortlist was selected for
pathway relevance after the full screen; it is not a preregistered validation set.
The original 2,754-scan correction remains unchanged: primary raw p <
**8.3543827 × 10^-11**, equivalent to Bonferroni <0.05 over all planned scans and
markers. Within-scan Bonferroni and BH-FDR counts remain separately labeled in
the scan summaries and were not used for these candidate tables.

## Class sums first

There were 274 successful sum scans and 32 constant-score skips; 180 sum scans
had at least one primary hit. All 17 sums had primary hits from at least one
model in both conditions. There are **22,949 marker–scan associations**, counting
repeated markers across different model/trait/condition scans. This is not a
count of independent loci or validated genes. Hit counts do not rank prediction
accuracy, and repeated models are not independent biological replication.

| Class | CTL models with primary hits | LIN models with primary hits |
|---|---:|---:|
| AEG | 5 | 7 |
| Cer | 4 | 7 |
| DG | 3 | 7 |
| DGDG | 7 | 6 |
| FA | 5 | 8 |
| GalCer | 3 | 7 |
| LPC | 3 | 5 |
| LPE | 3 | 5 |
| MG | 6 | 6 |
| MGDG | 4 | 6 |
| PA | 7 | 4 |
| PC | 4 | 5 |
| PE | 4 | 6 |
| PG | 4 | 7 |
| PS | 2 | 6 |
| SQDG | 3 | 7 |
| TG | 7 | 7 |

## Pathway ratios

The numbers below count primary-hit models **only when both component sum
predictions pass the original variation checks**. Thirty-two of the 216 selected
ratio scans had a constant component. Their results remain in the full tables,
but are flagged: a varying numerator divided by a constant denominator can
reproduce its original sum association, without supplying new ratio-specific
evidence. For example, LIN LASSO and elastic-net PC/LPC inherit the PC signal
because their LPC predictions are constant. Across this subset, 99 ratio scans
with two variable components had primary hits.

| Ratio | Relationship | CTL models, both components variable | LIN models, both components variable |
|---|---|---:|---:|
| DG/TG | DG acylation to storage TG | 5 | 5 |
| DGDG/PC | Galactolipid versus phospholipid balance during P remodeling | 4 | 5 |
| DGDG/PE | Galactolipid versus phospholipid balance during P remodeling | 4 | 5 |
| MGDG/DGDG | Addition of a second galactose to MGDG | 4 | 5 |
| PA/DG | PA dephosphorylation and DG phosphorylation | 5 | 4 |
| PC/DG | DG/PC synthesis and exchange | 4 | 5 |
| PC/LPC | PC acyl editing / LPC reacylation | 3 | 5 |
| PC/PA | PC hydrolysis to PA | 5 | 3 |
| PC/PE | Major membrane phospholipid balance; not assumed direct PC-to-PE conversion | 4 | 3 |
| PE/LPE | LPE reacylation to PE | 2 | 4 |
| PS/PE | PS decarboxylation to PE | 1 | 5 |
| SQDG/PG | Sulfolipid versus phospholipid balance in plastid membranes | 3 | 6 |

PC/LPC is supported by the established [LPCAT acyl-editing pathway](https://pmc.ncbi.nlm.nih.gov/articles/PMC3873549/).
PE/LPE has an analogous [LPEAT reacylation reaction](https://pmc.ncbi.nlm.nih.gov/articles/PMC2690597/).
PA/DG, DG/TG and PC/DG connect glycerolipid synthesis and turnover; see the
[plant TAG synthesis review](https://pmc.ncbi.nlm.nih.gov/articles/PMC10135979/).
MGDG/DGDG and PS/PE are linked by galactosylation and PS decarboxylation,
respectively; [pathway review](https://pmc.ncbi.nlm.nih.gov/articles/PMC3563272/)
and [plant PSD study](https://pubmed.ncbi.nlm.nih.gov/12857846/).

PC/PE is a membrane phospholipid balance, not proof of direct PC-to-PE conversion.
DGDG/PC, DGDG/PE and SQDG/PG address broader membrane remodeling, including
phosphate responses, rather than a single substrate-to-product reaction;
[remodeling review](https://onlinelibrary.wiley.com/doi/full/10.1111/tpj.15273).

Each ratio is a log10 ratio of back-transformed predicted intensities, not an
unlogged ratio or a quotient of log values. One direction is reviewed per pair.
Where the existing scan used the inverse direction, p-values are unchanged and
`beta_as_requested` in the private verified hit export reverses the effect sign.
The public biological-ratio catalog records the direction explicitly.

## Gene tables and interpretation

Primary hits were mapped by gene overlap or distance ≤25 kb using the matching
NCBIv3 GFF3. These are positional candidate assignments, not established targets.
The sum table has 8,054 gene–trait–condition rows representing 3,760 unique genes;
the ratio table has 4,824 rows representing 2,037 unique genes. Large candidate
lists reflect many nearby genes, correlated markers, conditions and prediction
models. Most GFF descriptions are hypothetical; these counts are not evidence
of functional recovery. The ratio gene table separately lists supporting models
with both components variable.

Four existing projected annotations merit initial follow-up:

| Sorghum gene | Projected annotation | Where it appears |
|---|---|---|
| SORBI_3007G194800 | TGL2/LIP2; triacylglycerol lipase | LIN PC, PS and AEG sums; several ratios. LIN PC/LPC and PC/PA support has constant denominator predictions and is flagged. |
| SORBI_3006G214500 | LCAT-like 4 / phospholipase A | LIN FA and TG sums, LASSO and elastic net. |
| SORBI_3003G113300 | TGD4; chloroplast lipid trafficking | LIN FA sum, LASSO; approximately 20.6 kb from a primary marker. |
| SORBI_3008G077600 | DGK2; DG-to-PA phosphorylation | LIN TG sum, CNN; approximately 20.7 kb from a primary marker. |

The supporting functional evidence concerns Arabidopsis projections:
[TGL2 annotation](https://pubchem.ncbi.nlm.nih.gov/protein/Q67ZU1),
[At4g19860 phospholipase study](https://doi.org/10.1016/j.febslet.2011.12.034),
[TGD4 lipid-import study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3576081/), and
[DGK2 curated reaction](https://www.uniprot.org/uniprotkb/Q9FFN7/entry).
These support biological plausibility at the pathway level, not the causal role
of these sorghum genes in the predicted traits. The full shortlist preserves
model names, trait context, distance, component flags and references. Protein
S-acyltransferases or generic galactose annotations were not automatically
promoted as enzymes converting these bulk lipid classes.

## Files

- [Sum overview](sum_overview.csv) and [all sum scans](sum_scan_summary.csv).
- [Ratio overview](ratio_overview.csv), [all selected ratio scans](ratio_scan_summary.csv)
  and [biological rationale/reference catalog](biological_ratios.csv).
- [Sum candidate genes](sum_candidate_genes.csv), [ratio candidate genes](ratio_candidate_genes.csv)
  and [primary lead-marker genes](primary_lead_marker_genes.csv).
- [Annotated lipid shortlist](annotated_lipid_shortlist.csv).
- [Sum gene IDs](sum_gene_ids.txt) and [ratio gene IDs](ratio_gene_ids.txt) for downstream annotation.
- [Completion and provenance](review_complete.json).

The reproducible review code is `scripts/review_sorghum_lipid_gwas.py`.
Original scans and verified primary-hit exports remain on HPC. No model or
association scan was rerun to create this review.

## Limits specific to these data

These are GWAS of genotype-derived predicted scores, not measured landrace
lipids or independent confirmation of the source models. A ratio of point
predictions does not propagate prediction uncertainty and is not an estimate
of biochemical flux, enzyme activity or molar stoichiometry. Ion-intensity sums
have class-specific assay responses. PA, PS, FA, Cer and LPE each contain only
one shared measured lipid species; the names do not represent complete class
concentrations. CTL and LIN also differ in year, management, temperature and
sampling age, so their differences do not isolate an N or P treatment effect.

Seventeen reviewed scans have minimum p-values recorded as zero through
floating-point underflow; zeros are not infinitely precise probabilities.
Three hundred eighty reviewed scans place the null residual/genetic variance
ratio at its lower search boundary. These diagnostics are retained in the scan
summaries, consistent with the near-deterministic genotype origin of some
scores; strong p-values alone cannot establish biological validity.

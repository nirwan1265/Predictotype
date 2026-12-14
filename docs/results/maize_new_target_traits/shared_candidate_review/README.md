# Shared maize candidates: focused biological review

Reviewed 14 December 2026. This first pass covers grain yield (GY), stover yield
(SY), saccharification (SACC), grain zinc (Zn), and grain iron (Fe).

The review starts with exact AGPv4 gene-ID intersections between NAM and Romero
landrace associations passing the stricter batch-wide correction:
raw p < 0.05 / 13,295,475 requested marker tests across 17 traits, nine models,
and two target populations. Candidate annotation uses gene bodies ±25 kb.
There are 151 trait–gene rows, representing 138 distinct v4 genes: GY 43, SY 32,
SACC 9, Zn 41, and Fe 26. These counts are genes near associations, not counts
of independent loci or confirmed causal genes.

## Candidates worth following up

| Our predicted trait | Candidate | Evidence and interpretation |
| --- | --- | --- |
| Stover yield | **Zm00001d027877**, ZM-BG1H1; NCBI suggests **Zm00001eb005730** | Strongest exact-gene functional lead in this review. [Simmons et al. (2020)](https://doi.org/10.1111/pbi.13392) identify the legacy ID GRMZM2G178852 and test maize overexpression: grain yield increased across field trials, with modest plant/ear-height increases. That makes it relevant to productivity and architecture, but does not establish natural-allele effects on stover yield. Our shared marker is 15,476 bp from the v4 gene. NAM models: LASSO/elastic net; landrace: LASSO/elastic net/XGBoost. |
| Grain Zn | **Zm00001eb294920**, ZmBTS/BRUTUS (v4 **Zm00001d038916**) | [Xu et al. (2022)](https://doi.org/10.3389/fpls.2022.855572) place the exact legacy gene GRMZM2G320399 in maize Fe-efficiency QTL intervals and measure Fe-deficiency-responsive expression. This supports a metal-homeostasis hypothesis. Their phenotype is Fe-deficiency response, not grain Zn; this is not a validated grain-Zn gene. Shared marker 9,075 bp away; LASSO/elastic net in both populations. |
| Saccharification | **Zm00001d026023**, predicted XXT2a; v5 mapping **Zm00001eb428140;Zm00001eb428150** | [Kozlova et al. (2020), Table 3](https://www.nature.com/articles/s41598-020-67782-0) explicitly list this v4 gene in the GT34/xyloglucan xylosyltransferase group, with maize-root transcript data. Xyloglucan is a cell-wall component, and [poplar experiments](https://pubmed.ncbi.nlm.nih.gov/19825667/) connect its modification with cellulose saccharification. This is a plausible cell-wall candidate, without demonstrated maize saccharification effects. Nearest associated marker 4,358 bp away in both populations. NAM: LASSO/elastic net/XGBoost; landrace: XGBoost. The two v5 mappings require model/sequence review. |
| Grain Zn and Fe | **Zm00001eb331430**, pme11 (v4 **Zm00001d022567**) | [NCBI](https://www.ncbi.nlm.nih.gov/gene/100284955) supports pectinesterase annotation. Experiments on [tomato PME53 and Fe retention](https://doi.org/10.1093/plphys/kiae167) and [Arabidopsis cell-wall methylesterification and Zn tolerance](https://doi.org/10.1038/s41467-024-50106-5) give pathway-level support. Neither tests maize PME11 or grain minerals. Eight neighboring genes in the chromosome-7 shared interval remain alternatives; PME11 is 19,497 bp from the nearest associated marker. |
| Grain yield | **Zm00001eb406450**, pyk2 (v4 **Zm00001d023379**) | Cytosolic pyruvate kinase has a carbon-metabolism rationale. The exact legacy ID GRMZM2G004534 appears in a [maize primary-metabolism genetics study](https://academic.oup.com/plcell/article/27/7/1839/6096634) associated with alanine. This does not establish a grain-yield role. XGBoost nominates the gene in both populations, through different markers; one landrace marker overlaps the gene. |
| Stover yield | **Zm00001eb001590**, atg1a (v4 **Zm00001d027415**) | An autophagy-related follow-up with exact maize gene identity in the [ZmNBR1 drought study](https://www.biodragons.com/files/uploads/wenxian/2024/EN0530_B1051_Autophagy%20receptor%20ZmNBR1%20promotes%20the%20autophagic%20degradation%20of%20ZmBRI1a%20and%20enhances%20drought%20tolerance%20in%20maize.pdf). This does not demonstrate an ATG1a stover-yield effect. |

The BIG GRAIN1 candidate also appears in the shared grain-Fe set. Its published
yield evidence must not be presented as grain-Fe validation. It does **not**
appear in the shared GY set under this strict threshold.

## Annotation cautions found during the review

The frozen v4→v5 cross-reference leaves Zm00001d027877 unmapped. A current
[NCBI gene record](https://www.ncbi.nlm.nih.gov/gene/100277616) connects the same
v4/legacy IDs to Zm00001eb005730. This is recorded as an external suggestion;
the archived association tables have not been silently changed.

The SACC interval containing Zm00001d045053 and Zm00001d045054 illustrates why
ID conversion needs care. Both map to v5 eb374200 and eb374210 in the frozen
cross-reference, and historical symbol tables can label both as stc1.
[NCBI eb374200](https://www.ncbi.nlm.nih.gov/gene/100281989) describes ribosomal
L35a, whereas [eb374210](https://www.ncbi.nlm.nih.gov/gene/732795) describes
sesquiterpene cyclase1. Neither annotation supplies direct saccharification
evidence. These should not be promoted as two independent cell-wall hits.

## What this review establishes

The best initial leads are BIG GRAIN1 homolog 1, BRUTUS, and XXT2a, with
different strengths and trait specificity. This is a focused literature screen,
not a systematic review or statistical enrichment test. Absence of a paper
match in this pass is not evidence that a gene lacks function.

These scans associate genotypes with genotype-derived prediction scores.
Both target populations receive models trained on the same Ames labels.
Shared associations therefore show consistency of model-score signals across
populations, not independent validation of trait associations. There are no
measured target labels for these five traits in this batch, so this review
cannot establish predictive accuracy or causal recovery for them.

## Saved files and reproduction

- [All shared candidates](shared_batch_candidates.csv): models, raw minimum
  p-values, marker lists, distances and mapping status for both populations.
- [Literature shortlist with association details](literature_shortlist_with_associations.csv).
- [Curated evidence and references](literature_evidence.csv).
- [Selected historical symbols](selected_symbol_snapshot.csv) and
  [provenance](provenance.json). Symbol matching used exact v4 IDs to avoid
  spreading a name across ambiguous v5 matches.

Regenerate the joined tables from the repository root with:

```bash
python scripts/review_maize_shared_candidates.py
```

This only joins archived results and annotations; it does not fit models or
run GWAS. GO annotations would help extend the review to the many remaining
unnamed entries. Retain gene ID, GO ID, term name, evidence code and annotation
source when exporting them. GO annotations alone do not establish a trait
effect, and a formal enrichment test would need a background reflecting the
genes accessible to the tested marker panel.

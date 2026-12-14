# PANTHER follow-up: five traits in NAM and landraces

The user supplied `pantherGeneList (5).txt` on 14 December 2026. The export
contains 1,326 rows. One row explicitly groups eb366930 and eb366990, providing
1,327 of the 1,333 requested v5 IDs. Six IDs are absent; see the provenance
JSON. A returned gene can still have no functional annotation. The 145 v4 IDs
without frozen v5 cross-references were outside this lookup.

All original candidates were joined, including population-specific candidates.
The following highlights concern genes shared by NAM and landraces unless
otherwise stated. Selection remains the strict batch-wide threshold and ±25 kb
gene windows from the earlier review.

| Trait | Gene | Export annotation | Assessment |
| --- | --- | --- | --- |
| Saccharification | **Zm00001eb428150**, from v4 d026023 | Xyloglucan 6-xylosyltransferase 2; glycosyltransferase activity; Golgi membrane | Best cell-wall follow-up here. The alternative v5 mapping eb428140 is uncharacterized in this export. The annotation favors eb428150 for follow-up, without proving the split-gene mapping or catalytic activity. The exact v4 gene is called XXT2a in [Kozlova et al., Table 3](https://www.nature.com/articles/s41598-020-67782-0). No demonstrated maize saccharification-allele effect was found. |
| Grain Zn | **Zm00001eb294920**, from d038916 | Zinc-finger-related protein with iron-transport-related GO annotation | Consistent with the previous ZmBTS/BRUTUS lead. The exact legacy gene has maize Fe-efficiency QTL and expression evidence in [Xu et al.](https://doi.org/10.3389/fpls.2022.855572). This does not demonstrate a grain-Zn effect. |
| Grain Zn and Fe | **Zm00001eb331430**, from d022567 | Pectinesterase | Supports the existing PME11/cell-wall hypothesis. Metal retention and availability can depend on pectin methylesterification, but the supporting experiments cited in the earlier review concern other genes/species. |
| Grain Fe | **Zm00001eb148660**, from d042946 | Pectate lyase; pectin catabolic process | Additional cell-wall/metal-availability hypothesis. [NCBI](https://www.ncbi.nlm.nih.gov/gene/103652411) independently supports the exact gene's putative pectate-lyase identity. No exact-gene grain-Fe functional validation was identified. |
| Grain yield | **Zm00001eb291460**, from d038555 | Cytochrome P450 98A3 | A phenylpropanoid/cell-wall follow-up, not evidence of grain-Fe homeostasis. [MaizeGDB](https://maizegdb.org/gene_center/gene/Zm00001eb291460) lists cyp46 and Arabidopsis AT2G40890 as an ortholog. [Arabidopsis CYP98A3 experiments](https://pubmed.ncbi.nlm.nih.gov/16377748/) support phenylpropanoid and growth functions, but do not establish grain-yield effects for this maize gene. |
| Grain yield | **Zm00001eb406440**, from d023378 | Trichome birefringence-like 10/11 | A secondary cell-wall-family candidate. Protein and family labels differ in numbering; neither establishes the exact biochemical activity or yield effect. It lies in the same candidate neighborhood as pyk2, so these are alternative genes rather than independently recovered mechanisms. |
| Grain Zn, NAM only | **Zm00001eb330340** | Heavy metal-associated isoprenylated plant protein 36 | Worth retaining despite absence from the strict shared set. A metal-associated domain/family name is a hypothesis, not proof of Zn transport or grain accumulation. |

The older BIG GRAIN1 result remains important for stover yield, but its frozen
mapping lacked a v5 ID, so it was not part of the submitted v5 lookup. Its
absence here does not overturn the published exact-gene evidence recorded in
the original review.

“Iron ion binding” and “zinc ion binding” alone are not evidence of control of
grain mineral content. In particular, iron/heme-binding GO terms for P450s
describe enzyme chemistry. The screening script therefore does not use those
generic binding terms to flag metal homeostasis. PANTHER family labels and GO
assignments may be inferred; this export does not supply per-term evidence
codes. No formal enrichment or biological-recovery significance test has been
performed.

The saved joins retain all returned annotations and indicate whether a match
used the query ID or an explicitly grouped display ID. The six missing IDs
are not silently assigned another gene's annotation.

- [Complete candidate-to-annotation table](panther_all_candidates.csv)
- [Keyword-flagged candidates for manual review](panther_flagged_candidates.csv)
- [Normalized supplied annotations](panther_annotations.csv)
- [Coverage, grouped IDs and source checksum](panther_join_provenance.json)

Reproduce with `python scripts/join_maize_panther_annotations.py '/path/to/pantherGeneList (5).txt'`.
These are annotations of predicted-score association candidates, not independent
phenotype validation or confirmation of causal genes.

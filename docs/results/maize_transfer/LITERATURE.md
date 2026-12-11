# Maize regional transfer: candidate-gene literature review

Reviewed 11 December 2026. Trait predicted: plant height (PH), trained on 1,942 Ames accessions and evaluated on 207 Goodman accessions. This is a regional, transductive experiment: Goodman genotypes supplied the Ames imputation reference, while Goodman phenotype labels were withheld from fitting. It is not independent external validation.

## Evidence and candidate table

The table refers to the strict predicted-score GWAS set (Bonferroni over nine models × 2,187 SNPs). Distances are minimum distances from qualifying SNPs to **AGPv4** gene bodies. Zero denotes overlap; minimum distance and strongest p-value need not come from the same SNP. Gene-ID cross-references do not lift over coordinates.

| v4 gene | v5 gene | Candidate | Models; minimum distance | Evidence and interpretation |
|---|---|---|---|---|
| Zm00001d027298 | Zm00001eb000510 | Bestrophin | XGBoost; 7,062 bp | Named alongside polm1 near the measured seedling-shoot-height signal Chr1:2,157,220 in Wang & Du (2026), Table 1. Regional/gene overlap, not demonstrated identity of causal variants. |
| Zm00001d027299 | Zm00001eb000520 | polm1 / MED12a | XGBoost; overlap | Same published height signal; the published SNP lies 10 bp before this gene. Our qualifying SNP overlaps the gene. Association-based prioritization, not functional validation. |
| Zm00001d027412 | Zm00001eb001570 | DCL1 / fuzzy tassel | rrBLUP, SVM; overlap | Thompson et al. (2014) demonstrated reduced stature and vegetative/inflorescence defects in the maize dcl1/fzt mutant. Strong developmental evidence for the gene, not proof that our associated variants alter its function. |
| Zm00001d027395 | Zm00001eb001460 | NAC78 | CNN, elastic net, LASSO, RNN, rrBLUP, SVM, XGBoost; overlap | Prioritized in Wang et al. (2026), a flowering-time GWAS/Fst study. Related developmental-trait evidence, not a replicated height effect. |
| Zm00001d027394 | No counterpart listed in supplied mapping | Histone annotation | CNN, elastic net, LASSO, RNN, rrBLUP, SVM, XGBoost; 5 bp | Also named by Wang et al. (2026). Retain the v4 identifier rather than assigning a neighboring v5 gene. |
| Zm00001d027403 | Zm00001eb001510 | Remorin-family protein | SVM; 561 bp | Exact v4 gene appears among the flowering-time candidates in Wang et al. (2026). A reported candidate, not an established causal flowering regulator. |
| Zm00001d027392 | Zm00001eb001430 | Callose synthase 9 | rrBLUP, SVM; overlap | Functional annotation supports a cell-wall/callose hypothesis. Guo et al. (2022) discuss a different callose-synthase identifier, GRMZM2G180951; our gene is associated with GRMZM2G453794. Do not cite that paper as confirmation of this exact gene. |

## Height-related evidence

Wang & Du measured **21-day seedling shoot height** in 363 inbred lines. Their Table 1 nominates both Zm00001d027298 and Zm00001d027299 near Chr1:2,157,220 (p = 3.165 × 10^-7), using a GEC-derived suggestive threshold. This is relevant measured-height evidence, but seedling shoot height differs from our PH endpoint. The study's strongest signal and principal follow-up candidate were on chromosome 8, not this chromosome-1 pair. Our result supports a regional literature overlap, not independent replication or causal-gene identification.

DCL1/fuzzy tassel provides a complementary type of evidence: a maize mutant study establishes a role in growth and development. The v5 Fzt identifier is also listed in the 2024 shoot-apical-meristem regulome study. A severe mutant phenotype does not establish that natural variation in our region drives PH differences.

## Regional clustering and limits

NAC78, remorin and several additional candidates cluster near the chromosome-1 end, but their proximity does not establish a single LD block. The interval spanning callose synthase through the 001630–001650 neighborhood is roughly 4.22–4.91 Mb in v4. Several genes may tag the same correlated signal; neighboring genes are not independent discoveries. TFIIIC/THO-complex and other neighboring annotations should not be called flowering-time genes solely because they are nearby. We have not performed a regional LD/conditional analysis or enrichment test.

All ten scans completed; the observed-height scan had **zero** Bonferroni-significant SNPs. The nine predicted-score scans yield 39 strict positional candidate genes, versus 55 with within-scan Bonferroni and 123 with within-scan BH FDR. These overlapping sets must not be added together. Predicted-score GWAS maps functions of genotypes back onto genotypes: familiar genes provide biological context, not independent validation. More hits do not establish that a model predicts better. No Manhattan figure is included in this update.

The supplied MaizeGDB mapping gives 31 single matches, two multiple matches, five entries without a v5 counterpart and one absent entry among the 39 strict candidates. All matches/statuses are retained in the CSVs; original coordinates and distances remain v4.

## References

1. Wang J, Du B. (2026). **Genome-Wide Association and Selective Sweep Analyses Reveal Candidate Genes Associated with Shoot Height in Maize Across Breeding Eras.** *Genes* 17(5):570. [Paper and Table 1](https://doi.org/10.3390/genes17050570).
2. Thompson BE et al. (2014). **The dicer-like1 Homolog fuzzy tassel Is Required for the Regulation of Meristem Determinacy in the Inflorescence and Vegetative Growth in Maize.** *The Plant Cell* 26:4702–4717. [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4311206/), [DOI](https://doi.org/10.1105/tpc.114.132670).
3. **A dynamic regulome of shoot-apical-meristem-related homeobox transcription factors modulates plant architecture in maize.** (2024). *Genome Biology*. Used to corroborate the Zm00001eb001570/Fzt identifier. [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11411777/), [DOI](https://doi.org/10.1186/s13059-024-03391-8).
4. Wang D et al. (2026). **Integrated GWAS and Fst analysis identify flowering-time regulatory genes in maize.** *The Plant Genome* 19:e70185. [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12825026/), [DOI](https://doi.org/10.1002/tpg2.70185). Candidate nomination used association and differentiation evidence; not experimental validation of every candidate.
5. Guo S et al. (2022). **High-Throughput Phenotyping Accelerates the Dissection of the Phenotypic Variation and Genetic Architecture of Shank Vascular Bundles in Maize (Zea mays L.).** *Plants* 11:1339. [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9145235/), [DOI](https://doi.org/10.3390/plants11101339). Family-level context only for our callose candidate.
6. NCBI Gene: [callose synthase 9, LOC103644387](https://www.ncbi.nlm.nih.gov/gene/103644387), including v4/v5/legacy identifiers; [remorin, LOC100501751](https://www.ncbi.nlm.nih.gov/gene/100501751).
7. MaizeGDB [B73 v4-to-v5 gene cross-reference](https://download.maizegdb.org/Pan-genes/B73_gene_xref/B73v4_to_B73v5.tsv). Local supplied file checksum recorded in `gene_annotation/v5_mapping_provenance.json`.

# Cauline leaf number and flowering: candidate literature review

Reviewed 2026-12-10 against the completed AtPoly target scans. Several positional
candidates have relevant published functions. Gene-level biological evidence
does not establish that the particular associated SNP affects that gene or trait.
The five entries below are an illustrative shortlist, not an enrichment result
or an exhaustive review of all 341 score-window candidates.

## Candidate evidence

| Candidate | Scan and support | SNP and distance to gene body | Published evidence |
|---|---|---|---|
| **HUA2**, AT5G23150 | Predicted scores: rrBLUP, LASSO, elastic net, random forest, XGBoost | Chr5:7,790,403; overlaps CDS/exon | Natural HUA2 variation affects flowering and shoot morphology; FLC and AG regulation connect floral transition and maintenance of floral fate. [Wang et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17764945/) |
| **SPL5**, AT3G15270 | Predicted scores: random forest, XGBoost, SVM | Chr3:5,146,770; 4,447 bp | The spl3 spl4 spl5 triple mutant forms approximately one extra cauline leaf. Evidence concerns redundant gene function, not this SNP or SPL5 alone. [Xu et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4991793/) |
| **SPL15**, AT3G57920 | Predicted scores: XGBoost | Chr3:21,437,489; 6,754 bp | SPL genes, including SPL15, regulate cauline leaf identity; SOC1/FUL directly activate SPL9/SPL15. This provides a cauline-development connection, with redundancy and growth-condition dependence. [Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12177290/) |
| **AGL19**, AT4G22950 | Predicted scores: random forest, XGBoost, SVM | Chr4:12,022,668; 1,156 bp | Floral activator in an FLC-independent vernalization pathway. Overexpression accelerates flowering; loss of function reduces the vernalization response. Evidence supports flowering regulation, not a demonstrated effect of our SNP on CL count. [Schönrock et al., 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC1482485/) |
| **FLK**, AT3G04610 | **Measured CL in 86 targets** | Chr3:1,244,041; 6,512 bp | FLK promotes flowering through repression of FLC; flk mutants flower late. This is a measured-trait positional candidate, separate from the score scans. [Mockler et al., 2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC515126/) |

HUA2 is particularly notable because the SNP directly intersects its annotated
coding sequence, and natural-variation experiments connect the gene to shoot
development and flowering. The annotation does not establish an amino-acid change,
functional consequence or causal allele. Its strongest score association is
XGBoost: raw p = 7.90 × 10⁻¹³; across-nine-model Bonferroni p = 9.38 × 10⁻⁷.

For SPL15, an additional study reports a cauline-leaf-number effect of spl15
under short days and interactions with FT/TSF. The effect depends on genotype
and photoperiod; it should not be presented as universal across environments.
[MIR157–SPL15 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12404414/)

SPL5, SPL15 and AGL19 are nearby candidates, not directly overlapped genes.
For example, the SPL5-region SNP overlaps AT3G15290, and the AGL19-region SNP
overlaps AT4G22940. The FLK-region SNP overlaps AT3G04600. Those genes and other
neighbors remain alternatives; literature familiarity is not fine-mapping.
Exact per-model p-values, distances and annotation contexts are preserved in the
[candidate-support CSV](literature_candidate_support.csv).

## Measured-target evidence and limits

The measured CL scan has eight Bonferroni-significant SNPs among 125,997 tests
in 86 targets. The SNP near FLK has raw p = 8.09 × 10⁻⁸ and within-scan adjusted
p = 0.0102. It is a credible flowering-related positional candidate, not a
confirmed FLK association at gene or causal-variant resolution.

The paired rrBLUP-score scan on those same 86 targets has no significant SNPs,
so no significant-marker replication was demonstrated. The SNPs highlighted
near HUA2, SPL5, SPL15 and AGL19 in the 194-target score scans are not significant
in the 86-target measured scan; their measured raw p-values are approximately
0.716, 0.458, 0.481 and 0.927, respectively. The smaller measured subset limits
power, but lack of support must remain visible. See the
[paired p-value table](reviewed_markers_paired_results.csv).

All four highlighted score candidates are supported by statistical/ML models.
DNN has no significant score SNPs, RNN has none after across-model correction,
and CNN's sole strict SNP is a different locus near ATPC1. This experiment does
not support a claim that neural networks recover the strongest known biology.
Nor do the counts establish that any model is a superior gene-discovery method.

Scores are functions of the same target genotypes being scanned. Multiple-testing
correction does not remove that dependence or propagate prediction/imputation
uncertainty. Multiple models also share training data and marker panels, so their
agreement is not independent replication. The 341 positional candidates provide
many opportunities to find plausible biology; no matched-background enrichment
test was performed. These findings justify targeted follow-up, while measured
phenotypes and independent genetic/functional evidence remain the validation standard.

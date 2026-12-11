# Raffinose 32°C: candidate-gene evidence

This is a targeted literature check, not an enrichment test or exhaustive review.
Candidates were identified using the same TAIR10 GFF3, ±10 kb gene-body windows,
and Bonferroni correction across six models × 79,919 retained markers.
The full set contains 101 distinct SNPs, 30 directly overlapped genes and 538
window candidates. The three highlighted candidates below are **nearby**, not
hit-overlapped genes. Proximity does not establish a regulatory target.

| Gene | Score model | Minimum distance | Evidence level |
|---|---|---:|---|
| HSFB1 / HSF4 / TBF1 (AT4G36990) | rrBLUP | 1,422 bp | Published galactinol-related translational regulation; plausible pathway connection |
| HSP1 (AT4G14830) | rrBLUP | 132 bp | Small heat-shock protein annotation; broad stress context |
| ERD2 (AT1G56410) | XGBoost | 470 bp | HSP70-family annotation in the GFF3; broad stress context only |

## HSFB1: strongest specific connection in this short review

The study *Galactinol is involved in sequence-conserved upstream open reading
frame-mediated repression of Arabidopsis HsfB1 translation* reports involvement
of galactinol in repression of HsfB1 translation. Galactinol participates in
raffinose-family oligosaccharide metabolism. This supports a biological link,
not evidence that the nearby prediction-score SNP alters raffinose concentration.
[Original study](https://www.sciencedirect.com/science/article/abs/pii/S0098847218306944).
The publisher abstract/search extract was accessible; full-text inspection was
not available during this review.

A separate study found roles for HsfB1 and HsfB2b in regulation of heat-inducible
transcription and acquired thermotolerance. This establishes broader temperature
response biology, not a causal association for our marker.
[Plant Physiology study](https://academic.oup.com/plphys/article/157/3/1243/6109031).

## HSP1 and ERD2: weaker, general stress connections

NCBI identifies AT4G14830 as HSP1, a 17.6-kDa class II heat-shock protein.
Its GeneRIF describes interaction with CPK10 in a drought/stomatal-regulation
study; that is not a direct raffinose experiment. Do not confuse this locus
with HSP17.6II at AT5G12020.
[NCBI HSP1](https://www.ncbi.nlm.nih.gov/gene/827140).

ERD2 (AT1G56410) is labelled an HSP70-family protein in the supplied GFF3.
No specific causal raffinose evidence was established for it in this short
review. Its inclusion is an annotation-based stress hypothesis.

## Interpretation

RNN predicted best by correlation and RMSE but had zero strict across-model
GWAS hits (two under within-model correction). DNN had 31 strict hits despite
worse-than-baseline RMSE. Thus hit counts and plausible gene names cannot rank
prediction quality. These scans map genotype-derived scores, creating circularity
for discovery claims; correction of p-values does not remove it. Model selection
followed inspection of target performance. With 538 window genes, plausible
stress annotations may occur by chance. Independent measured-trait association,
replication and functional evidence are needed before causal claims.

Exact SNP-level support is in [literature_candidate_support.csv](literature_candidate_support.csv).
All candidates, including those without a known relevant function, remain in
[the complete table](gene_annotation/all_models_candidate_genes.csv).

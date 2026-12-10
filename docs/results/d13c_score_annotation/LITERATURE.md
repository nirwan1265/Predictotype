# Predicted δ¹³C score GWAS: method and biological interpretation

Literature assessment recorded 10 December 2026. These are exploratory
associations with genotype-derived prediction scores, not independent
associations with measured δ¹³C. The [annotation tables](README.md) document
the SNP coordinates, gene overlaps and positional candidates.

## What model was used for GWAS?

Every prediction method's output was scanned using the **same single-marker
linear mixed-model procedure**. The labels `svm`, `rnn`, etc. identify the model
that generated the outcome, not a different association-testing algorithm.

| Component | Completed run |
|---|---|
| Outcomes | Nine vectors of predicted δ¹³C, one per prediction model |
| Samples | All 194 AtPoly targets, including the 40 with measured values; their measurements were not substituted into the scans |
| Starting panel | 83,032 source-LD prediction markers |
| Tested panel | 79,646 markers after target MAF ≥0.01 and nonzero-variance checks |
| Fixed effects | Intercept, three target genotype PCs and the SNP being tested |
| Random effect | Polygenic effect with target genomic relationship matrix K |
| Covariance estimation | `rrBLUP::mixed.solve`, default REML, once per predicted outcome under the null model |
| SNP tests | Custom blockwise generalized least-squares (GLS) F tests, holding the null covariance shape fixed; 2,048 SNPs per block |
| Multiple testing | Within-model Bonferroni/BH and Bonferroni across nine models × 79,646 markers |
| Strict annotated hits | 32 model–SNP hits, representing 23 distinct SNPs |

The marker model is `predicted_score = intercept + PC effects + SNP effect + u + e`,
with `u ~ N(0, K σg²)` and `e ~ N(0, I σe²)`. K is calculated from centered
target dosages, scaled by the sum of `2p(1−p)`; its leading eigenvectors supply
the three PCs. K and PCs are shared across scans, while variance components are
estimated separately for each outcome. The full-model GLS residual scale is
used for each marker's F statistic, with 1 and 189 degrees of freedom.

This is a **P3D-style approximation**: population variance parameters are
estimated before scanning markers, avoiding iterative covariance estimation
for every SNP. It follows the computational principle described by
[Zhang et al. (2010)](https://www.nature.com/articles/ng.546), but is a custom
implementation using rrBLUP for null estimation, not a direct call to
`rrBLUP::GWAS`, GEMMA, or a compressed/grouped MLM.

The short runtime is plausible because there are only 194 targets, the matrix
K is 194 × 194, the panel is already reduced, the null is fitted only nine times,
and marker tests use batched matrix operations. Prediction fitting and imputation
had already finished. The saved run does not contain a dedicated elapsed-time
measurement, so an exact runtime is not asserted here.

Both current scripts were verified byte-for-byte against the copies saved in
`d13c-predicted-score-gwas-154986703d842`:
[scan orchestration](../../../scripts/arabidopsis_d13c_gwas.R) and
[null-model/GLS implementation](../../../scripts/arabidopsis_rrblup_gwas.R).
The saved `design.json` and `summary.csv` confirm the design and tested counts.

## Genes with relevant published evidence

| Gene or region | Our positional evidence | Published findings | Interpretation |
|---|---|---|---|
| **NOGC1 — AT1G62580** | RNN SNP 1:23,176,754 overlaps CDS/exon | Knockout plants had impaired ABA- and nitric-oxide-induced stomatal closure. [Joudoi et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3608778/) | Strongest direct stomatal mechanism among the overlapping genes. No demonstrated effect of our particular SNP on δ¹³C or whole-plant WUE. |
| **MIR824 — AT4G24415** | 1,076 bp from RNN SNP 4:12,624,018; the SNP itself overlaps **AT4G24410** | miR824 regulates AGL16 and stomatal development. AGL16 disruption affects stomatal density, ABA-induced closure and drought resistance. [Kutter et al., 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2002609/); [Zhao et al., 2020](https://academic.oup.com/jxb/article/71/19/6092/5864204) | Plausible nearby regulatory candidate. Neither MIR824 nor its downstream target AGL16 is directly hit by this SNP; proximity does not establish regulation. |
| **SSI2/FAB2 — AT2G43710** | Random-forest/SVM SNP 2:18,120,736 overlaps gene body, without exon overlap | Fatty-acid metabolism through SSI2 affects nitric-oxide-mediated defense signaling. [Mandal et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3398570/) | Indirect lipid/NO/stress connection. Defense signaling is not direct evidence for WUE or δ¹³C. |
| **IAA11 — AT4G28640** | LASSO/elastic-net SNP 4:14,143,967 overlaps both IAA11 and AT4G28650 | IAA11 experiments connect auxin signaling to UV tolerance and sensitivity to photosynthetic electron-transport inhibition. [2022 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9655273/) | Indirect photosynthesis/stress connection; the affected gene cannot be assigned from overlap alone. |

For MIR824, evidence is condition-dependent: a separate study found no
significant changes or consistent genotype trends in stomatal conductance,
assimilation or transpiration under its tested temperature treatments.
Developmental effects do not guarantee improved WUE.
[Szaker et al. (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6886564/).

| Other overlapping genes | Assessment of the literature reviewed |
|---|---|
| THA1 — AT1G08630 | Established threonine metabolism; no convincing direct δ¹³C/WUE evidence identified. [Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC1785404/) |
| AT4G28650 — PXL2/MIK1 | Protein detected in guard-cell proteomics, which does not establish a functional WUE effect. [Guard-cell study](https://academic.oup.com/plcell/article/20/12/3210/6092670) |
| CYCB1;5, ASY2, AT4G24410 and AT5G58610 | No convincing direct experimental δ¹³C/WUE evidence identified in the reviewed sources; retain as unresolved positional candidates. This is not an exhaustive claim that no relevant publications exist. |

## Comparison with the original phenotype study

[Dittberner et al. (2018)](https://greymonroe.github.io/assets/pubs/mec.14838.pdf)
reported a δ¹³C lead SNP at **2:15,094,310**. Our shared rrBLUP/random-forest
hit at **2:15,007,587** is **86,723 bp away**. This merits an LD comparison,
but it is neither an exact replication nor evidence of the same causal locus.
LD between these positions has not been established here. The original study
also supplied our training phenotypes, so agreement would not constitute
independent phenotype-study replication.

## Interpretation and follow-up priorities

Prioritize **NOGC1 and the MIR824 region** as biologically motivated candidates.
Exact variant effects, regulatory targets and causal genes remain unverified;
annotation is conditional on the TAIR10 coordinate assumption described in the
[annotation methods](README.md#annotation-method-and-limitations).

Kinship and PCs address relatedness/structure within the association model,
but they do not remove circularity from scanning genotype-derived outcomes.
Bonferroni correction also does not make these independent trait discoveries
or propagate prediction/imputation uncertainty. K includes the scanned markers
(no leave-one-chromosome-out analysis), which may absorb local association signal.
Interesting genes in the RNN scan do not establish superior RNN prediction.
Independent measured-phenotype associations and functional evidence are needed
before describing these candidates as validated δ¹³C or WUE loci.

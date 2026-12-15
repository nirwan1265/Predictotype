# Sorghum association panel lipids and geographic differentiation

We estimated additive SNP effects from sorghum association panel (SAP) lipid
phenotypes and applied them to genotypes from the landrace collection described
by [Lasky et al. (2015), *Genome-environment associations in sorghum landraces
predict adaptive traits*](https://doi.org/10.1126/sciadv.1400218).
The analyzed subset contains 1,435 scored landraces; geographic tests use
1,271 accessions in 18 country groups, with equal weighting of collection sites.
These counts describe our retained subset, not the entire published collection.

**What is a genetic score?** It is the sum of the estimated contributions of
selected SNPs to a particular lipid phenotype. In SAP, we estimate whether an
allele is associated with a higher or lower lipid value and by how much.
For a landrace, we multiply each SNP effect by its allele dosage and add the
contributions. For a geographic group, we use twice the group's allele
frequency in place of individual dosage. In symbols, a group score is
`sum(2 × allele frequency × estimated SNP effect)`.

For an illustrative example, two alleles with effects +0.2 and −0.1 and dosages
2 and 1 contribute `2 × 0.2 + 1 × (−0.1) = 0.3` to an individual's score.
This example is not an observed result. Scores describe an estimated genetic
component on the source phenotype's scale; they are not measured lipid
concentrations in Lasky plants. For a ratio, a higher score means an estimated
shift toward the numerator relative to the denominator, rather than a known
increase in either component alone.

The SAP source sums used here are **log10(sum of shared measured lipid-species
SpATS-fitted intensities + 1)**. Ratios use log10 intensity balances with the
pseudocount removed before division. CTL and LIN identify the two separately
modeled SAP source trials; they are not treatments imposed on Lasky landraces.
We tested 17 sums and five selected ratios per source trial: 44 planned
outcomes. CTL DGDG/MGDG had only three qualifying source loci and was skipped
under the fixed five-locus minimum. The ordinary Qx and climate analyses use
9,999 MAF-matched SNP resamples and a 264-test BH correction family.

## 1. Qx: geographic differentiation

**Question: do lipid genetic scores differ among geographic groups more than
expected from genetic drift and shared ancestry?** Qx measures how large the
between-group score differences are after accounting for the drift covariance
estimated from background markers. We compare the observed Qx with Qx values
from matched random SNP sets carrying the same estimated effects.

**Qx ranges from zero upward, with no fixed upper limit.** It is a squared,
standardized differentiation statistic: it has no positive/negative direction
and is not a correlation. A larger Qx means more differentiation relative to
its fitted drift expectation. Its empirical P and FDR q tell us whether it is
unusual for that outcome; there is no universal Qx threshold, and a larger Qx
alone does not make one lipid more biologically important than another.

For a class sum, significant Qx means the estimated genetic contribution to
that class differs unusually among the geographic groups. For LPC/PC,
significant Qx means an unusually differentiated **relative LPC-to-PC balance**.
It does not tell us which group has the higher balance, whether LPC rose or
PC fell, or which SNP/gene caused the pattern. Those require the group scores,
component measurements and separate locus analyses. The comparison concerns
geographic differentiation of genetic scores, not experimentally measured
lipid differences in these landraces.

### Lipid-sum Qx differentiation: FDR < 0.05

Twenty source-trial/class combinations pass FDR. Cer, LPC, LPE, MG, PC, PG
and PS appear in both trials. FA, PA, SQDG and TG pass in CTL only; AEG and
DGDG pass in LIN only. These are overlapping class-level signals rather than
20 different lipid classes. A class sum combines the measured species assigned
to that class; it does not show that every molecular species in the class
is differentiated. The FA sum here contains the shared FA(22:1) species,
not the whole fatty-acid pool.

DG in CTL and PE in LIN have nominal Qx results only. PC/PE in CTL and
DGDG/MGDG in LIN are also nominal-only Qx outcomes. For example, PC/PE's
nominal result concerns geographic differences in the relative contributions
to PC and PE; it does not demonstrate direct conversion of PC to PE, and it
does not meet the FDR threshold. The table below keeps these outcomes separate
from the FDR-significant findings.

| Source trial | Lipid outcome | Qx | Empirical P | FDR q |
|---|---|---:|---:|---:|
| CTL | Cer | 37.31 | 0.0053 | 0.02744 |
| CTL | FA | 96.32 | 0.0001 | 0.00078 |
| CTL | LPC | 52.30 | 0.0002 | 0.00135 |
| CTL | LPE | 42.60 | 0.0014 | 0.00803 |
| CTL | MG | 64.51 | 0.0001 | 0.00078 |
| CTL | PA | 64.08 | 0.0001 | 0.00078 |
| CTL | PC | 49.20 | 0.0001 | 0.00078 |
| CTL | PG | 35.97 | 0.0081 | 0.03960 |
| CTL | PS | 76.38 | 0.0001 | 0.00078 |
| CTL | SQDG | 52.50 | 0.0001 | 0.00078 |
| CTL | TG | 97.06 | 0.0001 | 0.00078 |
| LIN | AEG | 460.30 | 0.0001 | 0.00078 |
| LIN | Cer | 127.45 | 0.0001 | 0.00078 |
| LIN | DGDG | 105.35 | 0.0001 | 0.00078 |
| LIN | LPC | 480.17 | 0.0001 | 0.00078 |
| LIN | LPE | 34.31 | 0.0099 | 0.04752 |
| LIN | MG | 47.47 | 0.0003 | 0.00193 |
| LIN | PC | 182.42 | 0.0001 | 0.00078 |
| LIN | PG | 152.32 | 0.0001 | 0.00078 |
| LIN | PS | 67.83 | 0.0001 | 0.00078 |

### Lipid-ratio Qx differentiation: FDR < 0.05

| Source trial | Lipid outcome | Qx | Empirical P | FDR q |
|---|---|---:|---:|---:|
| CTL | LPC/PC | 65.91 | 0.0001 | 0.00078 |
| CTL | PA/PC | 45.88 | 0.0007 | 0.00430 |
| CTL | DG/PC | 42.69 | 0.0008 | 0.00480 |
| LIN | LPC/PC | 36.99 | 0.0046 | 0.02478 |
| LIN | PA/PC | 40.76 | 0.0019 | 0.01067 |

LPC/PC and PA/PC show Qx differentiation with effects estimated from both
source trials; DG/PC does so with CTL effects. The overlapping trial findings
make these balances reasonable follow-up traits, but CTL and LIN share many
SAP accessions, so this is not independent biological replication.
LPC/PC describes lysophospholipid relative to parent phospholipid; PA/PC and
DG/PC describe relative phosphatidic-acid or diacylglycerol abundance versus PC.
These ratios can change through several synthesis and turnover routes. Qx
cannot choose among those routes or identify an enzyme.

We tested each ratio in one direction. For example, high LPC/PC means low
PC/LPC. Their log values have opposite signs. Reversing all score effects also
reverses group-score differences, but **squaring those differences gives the
same Qx**. The environmental correlation would reverse sign; its two-sided
association statistic and P value would remain the same. Thus the directions
are biologically opposite descriptions of the same balance, not two independent
tests. This statement concerns reversing the same modeled log-ratio, not
rebuilding a ratio from separately fitted component predictions.

### Nominal-only Qx differentiation: empirical P < 0.05, FDR q ≥ 0.05

| Source trial | Lipid outcome | Qx | Empirical P | FDR q |
|---|---|---:|---:|---:|
| CTL | DG | 32.66 | 0.0169 | 0.07562 |
| LIN | PE | 33.70 | 0.0173 | 0.07612 |
| CTL | PC/PE | 34.50 | 0.0200 | 0.08250 |
| LIN | DGDG/MGDG | 30.42 | 0.0309 | 0.11654 |

## 2. Environmental associations: do lipid scores track climate?

**Question: are geographic lipid-score differences associated with a particular
climate variable more strongly than expected under the matched-SNP null?**
This is a separate environmental association test accompanying Qx, rather
than a new version of Qx with climate added. Qx asks whether groups differ
unusually; the climate test asks whether the score differences track annual
temperature, cold-month temperature or moisture.

**GLS means generalized least squares.** It uses the fitted covariance of
the geographic groups so genetically related groups are not treated as fully
independent observations. **GLS r is the signed, covariance-adjusted correlation
between the lipid-score contrasts and climate contrasts. It ranges from
−1 to +1**, not from minus infinity to plus infinity.

- **r > 0:** higher climate values tend to align with higher lipid genetic scores.
- **r < 0:** higher climate values tend to align with lower scores.
- **r near 0:** little linear alignment in this adjusted comparison.
- **r near −1 or +1:** strong negative or positive linear alignment. This does
  not establish cause or imply accurate prediction of an individual's lipids.

An r of +0.509 does **not** mean 50.9% more lipid, a 50.9% increase per degree,
or 50.9% prediction accuracy. To estimate a concentration change per degree
we would need an appropriate slope on a validated phenotype scale. The sign
says which direction the genetic-score association goes, not whether an allele
is beneficial. The P value tests extremeness relative to the matched null;
r's size alone does not determine significance.

### Climate associations: FDR < 0.05

| Source trial | Lipid outcome | Test / climate variable | GLS r | Empirical P | FDR q |
|---|---|---|---:|---:|---:|
| CTL | FA | Annual mean temperature | -0.360 | 0.0007 | 0.00430 |
| CTL | FA | Aridity index (P/ET0) | +0.426 | 0.0001 | 0.00078 |
| CTL | FA | Driest-quarter precipitation | +0.489 | 0.0001 | 0.00078 |
| CTL | FA | Annual precipitation | +0.408 | 0.0001 | 0.00078 |
| CTL | LPC | Driest-quarter precipitation | -0.383 | 0.0052 | 0.02744 |
| CTL | TG | Annual mean temperature | +0.509 | 0.0001 | 0.00078 |
| CTL | TG | Driest-quarter precipitation | -0.452 | 0.0001 | 0.00078 |
| LIN | AEG | Annual mean temperature | -0.293 | 0.0001 | 0.00078 |
| LIN | AEG | Aridity index (P/ET0) | +0.322 | 0.0001 | 0.00078 |
| LIN | AEG | Driest-quarter precipitation | +0.406 | 0.0001 | 0.00078 |
| LIN | AEG | Annual precipitation | +0.299 | 0.0001 | 0.00078 |
| LIN | Cer | Aridity index (P/ET0) | +0.246 | 0.0081 | 0.03960 |
| LIN | Cer | Driest-quarter precipitation | +0.369 | 0.0001 | 0.00078 |
| LIN | Cer | Annual precipitation | +0.279 | 0.0028 | 0.01540 |
| LIN | DGDG | Annual mean temperature | -0.362 | 0.0002 | 0.00135 |
| LIN | DGDG | Aridity index (P/ET0) | +0.387 | 0.0001 | 0.00078 |
| LIN | DGDG | Driest-quarter precipitation | +0.366 | 0.0003 | 0.00193 |
| LIN | DGDG | Annual precipitation | +0.372 | 0.0001 | 0.00078 |
| LIN | LPC | Annual mean temperature | -0.285 | 0.0001 | 0.00078 |
| LIN | LPC | Aridity index (P/ET0) | +0.329 | 0.0001 | 0.00078 |
| LIN | LPC | Driest-quarter precipitation | +0.356 | 0.0001 | 0.00078 |
| LIN | LPC | Annual precipitation | +0.301 | 0.0001 | 0.00078 |
| LIN | PC | Annual mean temperature | -0.319 | 0.0002 | 0.00135 |
| LIN | PC | Aridity index (P/ET0) | +0.254 | 0.0009 | 0.00528 |
| LIN | PC | Driest-quarter precipitation | +0.427 | 0.0001 | 0.00078 |
| LIN | PC | Annual precipitation | +0.206 | 0.0064 | 0.03249 |
| LIN | PG | Annual mean temperature | -0.348 | 0.0002 | 0.00135 |
| LIN | PG | Aridity index (P/ET0) | +0.342 | 0.0001 | 0.00078 |
| LIN | PG | Driest-quarter precipitation | +0.395 | 0.0001 | 0.00078 |
| LIN | PG | Annual precipitation | +0.318 | 0.0002 | 0.00135 |

**What the TG examples actually mean.** CTL TG has annual-temperature
r = +0.509 (P = 0.0001, q = 0.00078). Across the ancestry-adjusted geographic
comparison, landraces from warmer origins tend to carry more of the alleles
estimated in CTL SAP to increase TG, relative to alleles estimated to reduce
it. TG also has driest-quarter-rainfall r = −0.452 (P = 0.0001, q = 0.00078):
origins with less rain during their driest quarter tend to have higher CTL-derived
TG scores; wetter dry quarters tend to have lower scores. These are distinct
univariate associations. They do not show that warming or withholding water
caused TG to increase in a plant, or that heat and rainfall have independent
effects. Aridity and annual rainfall also covary strongly in this collection.

The direction makes TG a useful physiological follow-up: plant heat-stress
experiments link TG formation to redistribution of fatty acids during membrane
remodeling and thermotolerance. That external evidence motivates a hypothesis;
it does not validate our sorghum scores or show that this mechanism caused
the observed geographic association.
[Mueller et al. (2017)](https://pubmed.ncbi.nlm.nih.gov/28733391/).

**Membrane-lipid sums.** LIN PC, PG, DGDG and LPC show positive moisture
associations and negative annual-temperature associations in the FDR table.
For example, LIN PC's annual-temperature r = −0.319 means higher PC genetic
scores tend to occur toward cooler origins in the adjusted comparison; its
annual-rainfall r = +0.206 means scores tend to be higher toward wetter origins.
These patterns nominate membrane-lipid composition for follow-up, but are
not measurements of membrane fluidity, desaturation or drought tolerance.
Class totals also do not reveal which acyl chains or molecular species changed.
Direct sorghum experiments show that drought-related lipid remodeling depends
on cultivar, which argues against assuming one universal response.
[Sorghum water-deficit study](https://doi.org/10.1016/j.plaphy.2022.02.015).

### Nominal-only climate associations: empirical P < 0.05, FDR q ≥ 0.05

**However, none of the ratio–climate tests passes FDR.** Four ratio–climate
associations are nominally significant (empirical P < 0.05): CTL LPC/PC versus
dry-quarter rainfall, LIN DGDG/MGDG versus annual temperature, and LIN LPC/PC
versus aridity index and annual rainfall. They are candidates to discuss,
not corrected discoveries. Their exact P and q values appear below.

**LIN DGDG/MGDG versus annual temperature:** r = +0.419, P = 0.0204 and
q = 0.08286. The LIN-derived genetic score for DGDG relative to MGDG tends
to be higher in landraces from warmer origins. DGDG favors bilayers whereas
MGDG favors non-bilayer phases, making their balance relevant to membrane
organization. This supports a membrane-organization hypothesis, not a claim
that the LIN plants replaced phospholipids because of nutrient deficiency.
[Galactolipid membrane study](https://doi.org/10.1093/pcp/pcz041).

Phosphate-starved plants can replace some phospholipids with phosphorus-free
lipids such as DGDG. But **both DGDG and MGDG lack phosphorus**, so their ratio
alone does not quantify phospholipid replacement; a contrast such as DGDG/PC,
plus physiological evidence, would address that hypothesis more directly.
We do not have a significant DGDG/PC climate result in this five-ratio Qx pilot.
Furthermore, LIN combines year, management and developmental differences,
and source fertilizer treatment is not the collection-site climate variable.
[Phosphate-remodeling review](https://pmc.ncbi.nlm.nih.gov/articles/PMC9460063/).

**LPC/PC and moisture:** CTL LPC/PC has a nominal negative association with
rainfall in the driest quarter (r = −0.304, P = 0.0131, q = 0.06176), pointing
toward higher relative LPC scores at drier origins. LIN LPC/PC instead has
nominal positive associations with aridity index (r = +0.415) and annual
rainfall (r = +0.370), pointing toward higher relative LPC scores at wetter
origins. These opposite nominal directions do not support a single consistent
moisture response across the source trials. Different source effects and
trial confounding require investigation before a mechanistic interpretation.

| Source trial | Lipid outcome | Test / climate variable | GLS r | Empirical P | FDR q |
|---|---|---|---:|---:|---:|
| CTL | DG | Coldest-month minimum temperature | -0.350 | 0.0472 | 0.16839 |
| CTL | LPE | Annual mean temperature | +0.337 | 0.0230 | 0.09063 |
| CTL | MG | Aridity index (P/ET0) | +0.264 | 0.0320 | 0.11899 |
| CTL | MG | Annual precipitation | +0.257 | 0.0374 | 0.13525 |
| CTL | PE | Driest-quarter precipitation | +0.447 | 0.0305 | 0.11654 |
| CTL | TG | Coldest-month minimum temperature | +0.268 | 0.0179 | 0.07747 |
| CTL | TG | Aridity index (P/ET0) | -0.270 | 0.0229 | 0.09063 |
| LIN | LPC | Coldest-month minimum temperature | +0.115 | 0.0333 | 0.12210 |
| LIN | LPE | Driest-quarter precipitation | +0.384 | 0.0200 | 0.08250 |
| LIN | PE | Aridity index (P/ET0) | -0.406 | 0.0194 | 0.08250 |
| LIN | PE | Annual precipitation | -0.426 | 0.0149 | 0.06782 |
| CTL | LPC/PC | Driest-quarter precipitation | -0.304 | 0.0131 | 0.06176 |
| LIN | DGDG/MGDG | Annual mean temperature | +0.419 | 0.0204 | 0.08286 |
| LIN | LPC/PC | Aridity index (P/ET0) | +0.415 | 0.0142 | 0.06577 |
| LIN | LPC/PC | Annual precipitation | +0.370 | 0.0302 | 0.11654 |

## Separate ratio-GWAS context

**Separate evidence from the existing predicted-score GWAS.** The archived
candidate table includes **SORBI_3009G014600, annotated phospholipase A1**, for
CTL LPC/PC with XGBoost (closest marker 7,496 bp away), and
**SORBI_3001G008600, NPC4-related phospholipase C family**, for LIN DG/PC with
LASSO and elastic net (overlapping markers). Both component predictions varied
in these entries. These are positional/family-annotation candidates from the
earlier predicted-score GWAS, not genes identified by Qx or demonstrated
causal regulators. The flagged LIN LPC/PC NPC4-related entries involved a
constant component and are not used as ratio-specific support here.
The records are retained as a separate follow-up link; they do not validate
the climate associations or local adaptation.

[Exact previously annotated records](separate_ratio_gwas_context.csv).

## Evidence, limitations and final output

**Empirical P** asks how unusual a statistic is against the matched random
SNP sets. **FDR q** additionally accounts for the 264 planned tests. The
smallest possible empirical P is 0.0001 with these 9,999 resamples; that value
is a finite resolution floor, not P = 0. Nominal-only means P < 0.05 but
q ≥ 0.05. A nominal result can motivate follow-up without being called a
corrected discovery. Berg and Coop reported unadjusted empirical P values
in their exploratory application and explicitly noted that larger screens
may require correction; we present both.
[Original Qx paper](https://doi.org/10.1371/journal.pgen.1004412).

The null matches source MAF but lacks verified imputation-status and
background-selection matching. Source score loci were selected at exploratory
p < 0.005. Country groups are provisional geographic units. Source structure,
imputation and effect-estimation error remain limitations. The earlier
source-conditioned pipeline analysis found no corrected signal; both its
conditioning and null comparison differ from this ordinary analysis. These
results are therefore sensitive to method assumptions.

**The final output is a set of candidate lipid traits and balances for
validation.** There are 25 FDR-significant geographic-differentiation tests
(20 sums and five ratios), 30 FDR-significant climate associations, and 19
additional nominal-only tests. They prioritize which lipid phenotypes to
measure in landraces or controlled experiments and which group-score patterns
to inspect. They do not establish selected genes, causal nutrient responses,
fitness benefits or confirmed local adaptation.

The separate measured-SAP Qpc pilot found no nominal or FDR-significant sums
or ratios, including its log10 sensitivity. It is a different population and
test, so it neither validates nor automatically disproves the Lasky score
patterns. The disagreement and sensitivity to null assumptions must remain
visible when these results are discussed in a manuscript.

## Saved files and verification

- [All 258 evaluated tests](all_tests.csv)
- [FDR-significant Qx tests](fdr05_qx.csv) and [climate tests](fdr05_climate.csv)
- [All 19 nominal-only tests](nominal_only_tests.csv)
- [Verification](verification.json) and [HPC completion](complete.json)
- [Methods and phenotype provenance](../../../SORGHUM_LIPID_ORIGINAL_QX.md)
- [Archived source-conditioned sensitivity analysis](../../sorghum_lipid_moisture_ratios/review/README.md)

All 44 outcome checkpoints completed. Independent review checked 129 outcome
file hashes, empirical P values against stored null statistics and BH correction.
It did not independently rebuild statistics from individual genotypes. Private
genotypes, phenotypes and location records remain outside this public archive.

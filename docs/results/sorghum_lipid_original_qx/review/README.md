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
9,999 MAF-matched SNP resamples. Adding the 44 declared soil-N tests expands
the correction family from 264 to **308 planned tests** (301 evaluated).
The combined tables below consistently use this expanded correction:
**25 Qx differentiation tests and 39 environmental associations pass FDR**;
another 23 tests are nominal-only. Original 264-test results remain archived.

Soil N is SoilGrids modeled **total nitrogen at 0–5 cm depth, 1 km resolution**,
converted from cg/kg to g/kg. After excluding missing soil values and applying
the existing country sample/site thresholds, this test uses **1,121 accessions
in 16 groups**, rather than the 1,271 accessions in 18 groups used for climate.
Group weights and genetic covariance were rebuilt for that complete-case subset.
The environmental tables show each row's cohort explicitly.
[SoilGrids property and units documentation](https://docs.isric.org/globaldata/soilgrids/SoilGrids_faqs_01.html).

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

| Source trial | Lipid outcome | Qx | Empirical P | Expanded FDR q (308 tests) |
|---|---|---:|---:|---:|
| CTL | Cer | 37.31 | 0.0053 | 0.02814 |
| CTL | FA | 96.32 | 0.0001 | 0.00077 |
| CTL | LPC | 52.30 | 0.0002 | 0.00137 |
| CTL | LPE | 42.60 | 0.0014 | 0.00829 |
| CTL | MG | 64.51 | 0.0001 | 0.00077 |
| CTL | PA | 64.08 | 0.0001 | 0.00077 |
| CTL | PC | 49.20 | 0.0001 | 0.00077 |
| CTL | PG | 35.97 | 0.0081 | 0.04024 |
| CTL | PS | 76.38 | 0.0001 | 0.00077 |
| CTL | SQDG | 52.50 | 0.0001 | 0.00077 |
| CTL | TG | 97.06 | 0.0001 | 0.00077 |
| LIN | AEG | 460.30 | 0.0001 | 0.00077 |
| LIN | Cer | 127.45 | 0.0001 | 0.00077 |
| LIN | DGDG | 105.35 | 0.0001 | 0.00077 |
| LIN | LPC | 480.17 | 0.0001 | 0.00077 |
| LIN | LPE | 34.31 | 0.0099 | 0.04764 |
| LIN | MG | 47.47 | 0.0003 | 0.00197 |
| LIN | PC | 182.42 | 0.0001 | 0.00077 |
| LIN | PG | 152.32 | 0.0001 | 0.00077 |
| LIN | PS | 67.83 | 0.0001 | 0.00077 |

### Lipid-ratio Qx differentiation: FDR < 0.05

| Source trial | Lipid outcome | Qx | Empirical P | Expanded FDR q (308 tests) |
|---|---|---:|---:|---:|
| CTL | LPC/PC | 65.91 | 0.0001 | 0.00077 |
| CTL | PA/PC | 45.88 | 0.0007 | 0.00440 |
| CTL | DG/PC | 42.69 | 0.0008 | 0.00493 |
| LIN | LPC/PC | 36.99 | 0.0046 | 0.02576 |
| LIN | PA/PC | 40.76 | 0.0019 | 0.01104 |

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

| Source trial | Lipid outcome | Qx | Empirical P | Expanded FDR q (308 tests) |
|---|---|---:|---:|---:|
| CTL | DG | 32.66 | 0.0169 | 0.07544 |
| LIN | PE | 33.70 | 0.0173 | 0.07612 |
| CTL | PC/PE | 34.50 | 0.0200 | 0.08324 |
| LIN | DGDG/MGDG | 30.42 | 0.0309 | 0.11606 |

## 2. Environmental associations: do lipid scores track climate and soil N?

**Question: are geographic lipid-score differences associated with a particular
climate variable more strongly than expected under the matched-SNP null?**
This is a separate environmental association test accompanying Qx, rather
than a new version of Qx with climate added. Qx asks whether groups differ
unusually; the climate test asks whether the score differences track annual
temperature, cold-month temperature, moisture or topsoil total N.

**GLS means generalized least squares.** It uses the fitted covariance of
the geographic groups so genetically related groups are not treated as fully
independent observations. **GLS r is the signed, covariance-adjusted correlation
between the lipid-score contrasts and environmental contrasts. It ranges from
−1 to +1**, not from minus infinity to plus infinity.

- **r > 0:** higher environmental values tend to align with higher lipid genetic scores.
- **r < 0:** higher environmental values tend to align with lower scores.
- **r near 0:** little linear alignment in this adjusted comparison.
- **r near −1 or +1:** strong negative or positive linear alignment. This does
  not establish cause or imply accurate prediction of an individual's lipids.

An r of +0.509 does **not** mean 50.9% more lipid, a 50.9% increase per degree,
or 50.9% prediction accuracy. To estimate a concentration change per degree
we would need an appropriate slope on a validated phenotype scale. The sign
says which direction the genetic-score association goes, not whether an allele
is beneficial. The P value tests extremeness relative to the matched null;
r's size alone does not determine significance.

### Climate and soil-N associations: FDR < 0.05

| Source trial | Lipid outcome | Test / environmental variable | Accessions / groups | GLS r | Empirical P | Expanded FDR q (308 tests) |
|---|---|---|---|---:|---:|---:|
| CTL | FA | Annual mean temperature | 1,271 / 18 | -0.360 | 0.0007 | 0.00440 |
| CTL | FA | Aridity index (P/ET0) | 1,271 / 18 | +0.426 | 0.0001 | 0.00077 |
| CTL | FA | Driest-quarter precipitation | 1,271 / 18 | +0.489 | 0.0001 | 0.00077 |
| CTL | FA | Annual precipitation | 1,271 / 18 | +0.408 | 0.0001 | 0.00077 |
| CTL | FA | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.508 | 0.0001 | 0.00077 |
| CTL | LPC | Driest-quarter precipitation | 1,271 / 18 | -0.383 | 0.0052 | 0.02810 |
| CTL | LPC/PC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | -0.368 | 0.0055 | 0.02871 |
| CTL | TG | Annual mean temperature | 1,271 / 18 | +0.509 | 0.0001 | 0.00077 |
| CTL | TG | Driest-quarter precipitation | 1,271 / 18 | -0.452 | 0.0001 | 0.00077 |
| CTL | TG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | -0.326 | 0.0048 | 0.02640 |
| LIN | AEG | Annual mean temperature | 1,271 / 18 | -0.293 | 0.0001 | 0.00077 |
| LIN | AEG | Aridity index (P/ET0) | 1,271 / 18 | +0.322 | 0.0001 | 0.00077 |
| LIN | AEG | Driest-quarter precipitation | 1,271 / 18 | +0.406 | 0.0001 | 0.00077 |
| LIN | AEG | Annual precipitation | 1,271 / 18 | +0.299 | 0.0001 | 0.00077 |
| LIN | AEG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.508 | 0.0001 | 0.00077 |
| LIN | Cer | Aridity index (P/ET0) | 1,271 / 18 | +0.246 | 0.0081 | 0.04024 |
| LIN | Cer | Driest-quarter precipitation | 1,271 / 18 | +0.369 | 0.0001 | 0.00077 |
| LIN | Cer | Annual precipitation | 1,271 / 18 | +0.279 | 0.0028 | 0.01597 |
| LIN | DGDG | Annual mean temperature | 1,271 / 18 | -0.362 | 0.0002 | 0.00137 |
| LIN | DGDG | Aridity index (P/ET0) | 1,271 / 18 | +0.387 | 0.0001 | 0.00077 |
| LIN | DGDG | Driest-quarter precipitation | 1,271 / 18 | +0.366 | 0.0003 | 0.00197 |
| LIN | DGDG | Annual precipitation | 1,271 / 18 | +0.372 | 0.0001 | 0.00077 |
| LIN | DGDG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.509 | 0.0001 | 0.00077 |
| LIN | LPC | Annual mean temperature | 1,271 / 18 | -0.285 | 0.0001 | 0.00077 |
| LIN | LPC | Aridity index (P/ET0) | 1,271 / 18 | +0.329 | 0.0001 | 0.00077 |
| LIN | LPC | Driest-quarter precipitation | 1,271 / 18 | +0.356 | 0.0001 | 0.00077 |
| LIN | LPC | Annual precipitation | 1,271 / 18 | +0.301 | 0.0001 | 0.00077 |
| LIN | LPC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.492 | 0.0001 | 0.00077 |
| LIN | MG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.388 | 0.0097 | 0.04742 |
| LIN | PC | Annual mean temperature | 1,271 / 18 | -0.319 | 0.0002 | 0.00137 |
| LIN | PC | Aridity index (P/ET0) | 1,271 / 18 | +0.254 | 0.0009 | 0.00544 |
| LIN | PC | Driest-quarter precipitation | 1,271 / 18 | +0.427 | 0.0001 | 0.00077 |
| LIN | PC | Annual precipitation | 1,271 / 18 | +0.206 | 0.0064 | 0.03285 |
| LIN | PC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.507 | 0.0001 | 0.00077 |
| LIN | PG | Annual mean temperature | 1,271 / 18 | -0.348 | 0.0002 | 0.00137 |
| LIN | PG | Aridity index (P/ET0) | 1,271 / 18 | +0.342 | 0.0001 | 0.00077 |
| LIN | PG | Driest-quarter precipitation | 1,271 / 18 | +0.395 | 0.0001 | 0.00077 |
| LIN | PG | Annual precipitation | 1,271 / 18 | +0.318 | 0.0002 | 0.00137 |
| LIN | PG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.515 | 0.0001 | 0.00077 |

**What the TG examples actually mean.** CTL TG has annual-temperature
r = +0.509 (P = 0.0001, q = 0.00077). Across the ancestry-adjusted geographic
comparison, landraces from warmer origins tend to carry more of the alleles
estimated in CTL SAP to increase TG, relative to alleles estimated to reduce
it. TG also has driest-quarter-rainfall r = −0.452 (P = 0.0001, q = 0.00077):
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

**Topsoil nitrogen: nine associations pass both corrections.** Eight are class
sums and one is **CTL LPC/PC**. The table uses the expanded 308-test q values;
the separate soil-N report also retains the 44-test soil-only correction,
which identifies the same nine associations.

CTL LPC/PC has r = −0.368, P = 0.0055 and expanded q = 0.02871. This means
lower-total-N origins tend to carry higher CTL-derived genetic scores for
LPC relative to PC. It does not establish whether LPC rose, PC fell or a
particular enzyme changed. CTL TG also tends toward higher scores at
lower-N origins (r = −0.326, q = 0.02640). Conversely, LIN PC, LPC, PG and
DGDG scores associate positively with soil N (r approximately +0.49 to +0.52).
LIN labels the source trial used to estimate effects; this does not mean
LIN plants were experimentally grown in these collection-site soils.

LIN LPC/PC points in the opposite direction from CTL (r = +0.406), but is
nominal-only (P = 0.0211, expanded q = 0.08551). CTL LPC and PS and LIN Cer
are also nominal-only for soil N. These four rows are included in the same
nominal-only environmental table as the weaker climate results.

Soil N closely covaries with aridity index (r = 0.838), dry-quarter rainfall
(r = 0.839) and annual rainfall (r = 0.763) across the 16 retained groups.
Thus the associations may overlap the existing moisture gradient: the test
does not isolate an independent nitrogen effect. Total soil N also differs
from plant-available N or fertilizer supply. These results nominate lipid
balances for nutrient-environment follow-up, not a demonstrated response to
withholding nitrogen, phospholipid replacement or nitrogen-mediated adaptation.
The smaller soil cohort also means its correlations cannot be ranked against
the climate correlations as if they came from identical observations.

### Nominal-only environmental associations: empirical P < 0.05, FDR q ≥ 0.05

**No ratio–temperature/moisture association passes FDR; CTL LPC/PC–soil N
does.** Four ratio–climate
associations are nominally significant (empirical P < 0.05): CTL LPC/PC versus
dry-quarter rainfall, LIN DGDG/MGDG versus annual temperature, and LIN LPC/PC
versus aridity index and annual rainfall. They are candidates to discuss,
not corrected discoveries. Their exact P and q values appear below.

**LIN DGDG/MGDG versus annual temperature:** r = +0.419, P = 0.0204 and
q = 0.08378. The LIN-derived genetic score for DGDG relative to MGDG tends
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
rainfall in the driest quarter (r = −0.304, P = 0.0131, q = 0.06113), pointing
toward higher relative LPC scores at drier origins. LIN LPC/PC instead has
nominal positive associations with aridity index (r = +0.415) and annual
rainfall (r = +0.370), pointing toward higher relative LPC scores at wetter
origins. These opposite nominal directions do not support a single consistent
moisture response across the source trials. Different source effects and
trial confounding require investigation before a mechanistic interpretation.

| Source trial | Lipid outcome | Test / environmental variable | Accessions / groups | GLS r | Empirical P | Expanded FDR q (308 tests) |
|---|---|---|---|---:|---:|---:|
| CTL | DG | Coldest-month minimum temperature | 1,271 / 18 | -0.350 | 0.0472 | 0.16710 |
| CTL | LPC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | -0.368 | 0.0123 | 0.05828 |
| CTL | LPC/PC | Driest-quarter precipitation | 1,271 / 18 | -0.304 | 0.0131 | 0.06113 |
| CTL | LPE | Annual mean temperature | 1,271 / 18 | +0.337 | 0.0230 | 0.08967 |
| CTL | MG | Aridity index (P/ET0) | 1,271 / 18 | +0.264 | 0.0320 | 0.11733 |
| CTL | MG | Annual precipitation | 1,271 / 18 | +0.257 | 0.0374 | 0.13394 |
| CTL | PE | Driest-quarter precipitation | 1,271 / 18 | +0.447 | 0.0305 | 0.11598 |
| CTL | PS | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | -0.262 | 0.0224 | 0.08960 |
| CTL | TG | Coldest-month minimum temperature | 1,271 / 18 | +0.268 | 0.0179 | 0.07765 |
| CTL | TG | Aridity index (P/ET0) | 1,271 / 18 | -0.270 | 0.0229 | 0.08967 |
| LIN | Cer | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.200 | 0.0316 | 0.11726 |
| LIN | DGDG/MGDG | Annual mean temperature | 1,271 / 18 | +0.419 | 0.0204 | 0.08378 |
| LIN | LPC | Coldest-month minimum temperature | 1,271 / 18 | +0.115 | 0.0333 | 0.12066 |
| LIN | LPC/PC | Aridity index (P/ET0) | 1,271 / 18 | +0.415 | 0.0142 | 0.06528 |
| LIN | LPC/PC | Annual precipitation | 1,271 / 18 | +0.370 | 0.0302 | 0.11598 |
| LIN | LPC/PC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.406 | 0.0211 | 0.08551 |
| LIN | LPE | Driest-quarter precipitation | 1,271 / 18 | +0.384 | 0.0200 | 0.08324 |
| LIN | PE | Aridity index (P/ET0) | 1,271 / 18 | -0.406 | 0.0194 | 0.08299 |
| LIN | PE | Annual precipitation | 1,271 / 18 | -0.426 | 0.0149 | 0.06749 |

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
SNP sets. **FDR q** additionally accounts for the 308 planned tests. The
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
(20 sums and five ratios), 39 FDR-significant environmental associations, and 23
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

- [Combined climate and soil-N results, 301 evaluated tests](../../sorghum_lipid_soil_n/review/expanded_all_tests.csv)
- [Original 258-test archive with the original 264-test correction](all_tests.csv)
- [Combined FDR-significant tests](../../sorghum_lipid_soil_n/review/combined_fdr05.csv)
- [Combined 23 nominal-only tests](../../sorghum_lipid_soil_n/review/combined_nominal_only.csv)
- [Soil-N result details and verification](../../sorghum_lipid_soil_n/review/README.md)
- [Verification](verification.json) and [HPC completion](complete.json)
- [Methods and phenotype provenance](../../../SORGHUM_LIPID_ORIGINAL_QX.md)
- [Archived source-conditioned sensitivity analysis](../../sorghum_lipid_moisture_ratios/review/README.md)

The original and soil-N runs each completed 44 outcome checkpoints. Independent
review checked 129 eligible-outcome file hashes per run, empirical P values
against stored null statistics and BH correction.
It did not independently rebuild statistics from individual genotypes. Private
genotypes, phenotypes and location records remain outside this public archive.

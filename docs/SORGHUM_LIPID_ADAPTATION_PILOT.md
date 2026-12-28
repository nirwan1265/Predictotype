# SAP lipid scores, Lasky geographic differentiation and temperature

Status: all 34 outcomes completed and independently reviewed on 15 December
2026 after three targeted matched-diagnostic repairs. **No primary test
survives FDR correction; minimum q=0.306.** See the
[completed findings and tables](results/sorghum_lipid_adaptation/review/README.md).
This remains a method-calibration pilot. Multispecies prediction is paused and unchanged.

## Question and scope

Estimate signed additive effects from measured SAP lipid sums, calculate the
corresponding genetic scores in Lasky landraces, and ask whether score
differentiation or temperature associations exceed a genome-wide drift
reference. This implements the direction proposed by the professor rather
than launching more nine-algorithm prediction benchmarks.

There are 17 sums in CTL (389 accessions) and LIN (357), giving 34 outcomes.
All are retained in this exploratory pilot; the weakly passing LIN FA(22:1)
trait from the SAP validation is flagged as a prior priority, not selected by
its temperature result. These scores are sums of signed marginal SNP effects,
not new calibrated lipid concentration predictions or measured Lasky lipids.
The original neural/RF/XGBoost outputs do not enter Qx.

## Frozen workflow

1. Reuse audited, allele-matched SAP and imputed Lasky genotypes. Exact marker
   chromosome/position/REF/ALT keys must agree. Source counts and target dosages
   both count VCF ALT alleles. Source missing calls use source means. The
   starting intersection/availability reflects the completed target imputation
   and earlier genotype QC, which is documented ascertainment rather than a
   claim of an unselected genome-wide SNP panel.
2. Prune common SAP markers without phenotypes at MAF >=0.05, missingness <=0.05
   and PLINK `200kb 20 0.2`. Split retained markers approximately equally into
   **disjoint discovery and drift-reference sets**, stratified by chromosome
   and source ALT-frequency bin using a fixed marker-ID hash. Disjoint is not
   the same as completely independent: residual LD can remain after pruning.
3. Screen for additional near-identical source/target genotype pairs using
   correlation >=0.98 and dosage RMS difference <=0.15 over retained markers.
   Exclude flagged targets from inference conservatively and retain their
   IDs/metrics in `near_matches.csv`. Such a match is not proof of an alias;
   imputation itself can increase similarity. Scores are still saved for all
   original targets, with an exclusion flag.
4. Define **provisional country strata**, fixed without looking at lipid scores
   or temperature association strengths: at least 20 non-near-match accessions
   and ten distinct collection coordinates per group. At the initial metadata
   audit, 18 countries qualify before the new genotype screen; final numbers
   are written by preparation. Country boundaries do not establish panmixia.
   Allele frequencies and temperatures weight collection sites equally and
   accessions within each site equally. This prevents a heavily sampled site
   from receiving more group weight solely because it has more accessions.
5. For each trial, apply source MAF >=0.01/missingness <=0.05, estimate source
   kinship from the drift-reference set, and fit a mixed model with an intercept
   and three source genomic PCs. REML/P3D GLS estimates signed discovery-marker
   effects and standard errors. Select loci at the **fixed source p <0.005**
   threshold. This estimates additive-score effects; it is not a GWAS of
   predicted target phenotypes or an attempt to claim those loci significant
   after genome-wide correction. Require at least five score loci; do not
   relax the threshold if a trait has insufficient information.
6. Calculate source/target additive scores and the site-weighted geographic
   group scores. Marker effects are marginal rather than a jointly fitted
   rrBLUP coefficient vector. Their predictive correlation is not assumed to
   equal that of the earlier rrBLUP model.

CTL and LIN remain separate. Their differences include year, management,
planting date and sampling age; this is not a causal temperature/fertilizer
treatment comparison. FA contains only the measured FA(22:1) species.

## Statistics and what their names mean

Let `P_S` be SAP allele frequencies (dosage/2 for each inbred), `P_T` the
site-weighted Lasky group allele frequencies, and `p0` the combined SAP and
non-near-match Lasky grand allele frequencies. Both covariance and genetic
scores use this **same centering**, avoiding the inconsistent centering warned
about in Josephs et al.

Estimate genome-wide drift covariance from the disjoint reference markers,
using frequency deviations divided by `sqrt(p0*(1-p0))`. Its source, target and
cross-panel blocks are `F_SS`, `F_TT`, and `F_TS`. Let `C` be an orthonormal
contrast matrix removing the geographic-group intercept.

- **Ordinary Qx**, diagnostic: with score `Z = 2*(P_T-p0)*beta`, use
  `(C*Z)' inv(C*F_TT*C') (C*Z) / V`, where
  `V = 4*sum(beta^2*p0*(1-p0)) = 2*V_A` for the score loci.
- **Source-conditioned Qx extension**, primary pilot statistic: set
  `A = F_TS*pinv(F_SS)`, `F_cond = F_TT-A*F_ST`, and replace the target score
  contrasts with `C*(Z_T-A*Z_S)`. Use `C*F_cond*C'` in the quadratic form.
  This adapts conditional-covariance reasoning to group-level Qx. **It is not
  the original published Qpc statistic**, which tests early PC projections
  against a later-PC variance reference. Its validity here must be assessed
  by the pilot's neutral simulations, not asserted from the name.
- **Temperature**, separate directional tests: GLS regression of the same
  source-conditioned score contrasts on group BIO01 and BIO06 contrasts using
  `F_cond`. Record signed slopes per degree C, whitened correlations, and a
  squared association statistic normalized by `V`. The primary exposure is
  annual mean temperature (BIO01); coldest-month minimum (BIO06) is secondary.

Both papers motivate covariance/ascertainment controls. Neither guarantees
that this particular sorghum implementation, country grouping, or imputed
panel is automatically calibrated. Inverses use a fixed relative eigenvalue
cutoff of 1e-6; preparation stops if geographic contrasts lose rank. No
phenotype- or temperature-dependent adjustment of that tolerance is allowed.

## Neutral calibration, controls and multiplicity

Each outcome has **999 calibration and 200 independent validation simulations**.
Generate source phenotypes from its fitted additive mixed-model covariance,
retaining estimated fixed source PC effects. Refit REML and repeat source
association testing, p-threshold locus selection, effect estimation and score
construction for every simulation. Genotypes, groups and temperature stay
fixed, preserving the observed ancestry, LD and geographic sampling pattern.
This is not an ordinary permutation of environmental labels.

Empirical upper-tail P values use `(1 + null statistics >= observed)/(1000)`.
This includes uncertainty introduced by fitting effects and selecting score
loci under the simulated null model. It does not encompass every possible
genetic architecture, phenotype-processing error, or effect heterogeneity.
Independent validation draws estimate the nominal 5% rejection rate; rates
above 10% or usable-score fractions below 80% flag the statistic as failing
pilot calibration. Binomial intervals are saved. A passing flag means no
large inflation detected in this finite simulated scenario, not universal
proof of validity. Traits with inadequate observed locus counts are recorded
as insufficient rather than assigned interpretable selection P values.

A separate **999 matched-locus resamples** preserve each observed score's
effect sizes while assigning them to other discovery loci matched on chromosome
and source ALT-frequency bin. This is a diagnostic, not a replacement for
source conditioning or full-pipeline calibration. It does not match every
annotation, recombination or imputation-quality feature of a locus.

For the conditional Qx extension, BIO01 and BIO06, the planned primary family
contains **34 x 3 = 102 tests**, including skipped outcomes. The report saves
BH and Bonferroni adjustments using that denominator. Ordinary Qx and matched
resampling are diagnostics and must not be searched as alternative paths to
significance. **Adjusted P values do not establish inference when the
corresponding calibration check fails.** The minimum pilot empirical P is
0.001; it cannot resolve a Bonferroni threshold of 0.05/102. A signal warranting
more precise tail estimation would require a separately documented follow-up,
not an invented smaller P value.

No positive result alone proves direct lipid-mediated selection or fitness
adaptation. Pleiotropy, passport imprecision, residual ancestry, imputation
uncertainty and source-effect ascertainment remain alternative explanations.
Source–target scores are not independent measured biological validation.

## Submitted jobs and files

Private HPC root:
`/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1/lipid-adaptation-v1`.

| Stage | Slurm job |
|---|---:|
| Synthetic algebra and end-to-end integration checks | 2811648 |
| Freeze source code and exact-ID environment inputs | 2811649 |
| Matched genotypes, LD, near matches and geographic groups | 2811650 |
| Two trial-specific association/covariance caches | 2811651 |
| 34 score/discovery/calibration tasks, maximum 34 concurrent | 2811652 |
| Verified combined report | 2811653 |

All stages depend on successful parents. Four CPUs are requested per task;
genotype preparation requests 48 GB, trial caches and outcome tasks 32 GB,
and test/freeze/report stages 8 GB. Actual time and peak RAM are captured with
`/usr/bin/time -v`; no GPU is required. These are resource requests, not runtime
or cost measurements.

Code: `scripts/sorghum_lipid_adaptation.py`,
`scripts/sorghum_lipid_adaptation.R`,
`scripts/slurm/sorghum_lipid_adaptation.sbatch`, and
`scripts/slurm/submit_sorghum_lipid_adaptation.py`.

Expected outputs include genotype/group audits, separate source and target
IDs, all source association estimates, selected score-locus tables with counted
alleles, source and target additive scores, geographic scores, neutral
statistics, matched-null statistics, calibration diagnostics, session info,
resource logs and SHA256 completion inventories. `all_tests.csv`,
`score_summary.csv` and `complete.json` are written only after all 34 outcome
checkpoints verify. Check files rather than inferring success from an empty
scheduler queue. Individual lipid measurements remain private.

Local synthetic tests passed: PSD conditioning, BED allele counts/missingness,
BH correction, score-scale and allele-flip invariance, empirical tail handling,
and a small complete source-effect/score/neutral-calibration run with verified
output hashes. Synthetic settings deliberately use fewer markers/simulations
and a more permissive locus threshold; they do not enter the real manifest.

## References

- [Berg and Coop (2014), A Population Genetic Signal of Polygenic Adaptation](https://doi.org/10.1371/journal.pgen.1004412).
- [Josephs et al. (2019), Detecting Adaptive Differentiation in Structured Populations with Genomic Data and Common Gardens](https://doi.org/10.1534/genetics.118.301786), especially the conditional-score test and consistent-centering discussion.
- [SAP reliability results and earlier plan](SAP_LIPID_VALIDATION_AND_ADAPTATION.md).

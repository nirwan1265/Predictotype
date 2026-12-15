# SAP lipid class sums to Lasky sorghum landraces

## Scope and current status

Prepare genotype-based predictions for 17 lipid class sums in two separately
measured SAP trials: CTL (2019) and LIN (2022). Nine models per trial and class
give 306 proposed final prediction fits. Every retained landrace will receive
two trial-conditioned scores per class and model. No environmental covariates
are used. These predictions do not estimate effects of N, P or temperature.
There are no measured landrace lipids in the supplied inputs.

Phenotypes are prepared locally and have been uploaded to the private HPC work
directory `/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1`.
Header and full-target coordinate audits completed on 14 December 2026.
Reconstruction of a reference-checked target panel and all three regional
prepare-only checks completed successfully. All three Beagle validation tasks
also completed successfully. Genome-wide imputation completed for all ten
chromosomes: 5,182,034 variants, with 2,462,964 passing estimated DR2 >=0.8,
for 1,435 retained target accessions. Source LD preparation and all 306 phenotype
model fits have now completed, with zero failed or missing tasks. Direct checks
of every prediction table confirmed the expected target IDs and finite scores.
Compact results are in [the audit summary](../result/sorghum_lipid_gwas/audit/summary.json).

### Completed lipid predictions

Direct output-file checks establish completion; no scheduler inference is used.
The final `prediction_status.json` records 306 successful fits, zero failed or
missing fits, and `complete: true`. All 20 source-LD panel tasks completed.

| Source condition | Genotype-matched training accessions | Source-LD SNPs | Completed fits |
|---|---:|---:|---:|
| CTL | 389 | 198,284 | 153 |
| LIN | 357 | 199,881 | 153 |

Each condition includes 17 matched lipid class sums and all nine requested
models. Every fit has exactly the same 1,435 retained Lasky target IDs and finite
predictions, giving **439,110 prediction records** in total. Observed target
fields remain missing. These checks establish computational completion, not
biological accuracy; measured landrace lipids are unavailable.

Private aggregate outputs in the existing HPC `lipid-prediction-v1` root:
`all_landrace_predictions.csv` (33,777,867 bytes), `prediction_summary.csv`,
`prediction_status.json`, `panel_summary.csv` and `panels_ready.json`. Individual
model directories contain saved fits and predictions. Scores remain on the
documented log10 matched-class-sum scale and describe CTL-like/LIN-like trial
predictions, not measured local-environment lipid concentrations. No lipid GWAS
has been run by this pipeline. Raw scores/measurements remain private.

The user subsequently authorized GWAS of sums and unique pairwise ratios.
See the [lipid sum/ratio GWAS design](SORGHUM_LIPID_GWAS.md) for the separate
submitted batch, one-direction-only ratio catalog, multiplicity correction,
job IDs and interpretation. Submission is not evidence that those scans have
completed.

## Lipid prediction submission (14 December 2026)

Private HPC run root:
`/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1/lipid-prediction-v1`.
This preserves the completed `genomewide-v1` imputation and snapshots prediction
code and phenotype inputs separately. Raw lipid measurements and target
predictions remain outside the public repository.

| Stage | Slurm job | Submitted work |
|---|---:|---|
| Freeze | 2794787 | Verify inputs and snapshot source code, phenotype tables and task manifests |
| Source QC and LD | 2794788 | 20 tasks: two source conditions times ten chromosomes |
| Integrity gate | 2794789 | Verify all panel checksums and write marker-count report |
| Lipid models | 2794790 | 306 tasks, at most 50 concurrent, dependent on successful preparation |
| Report | 2794791 | Combine predictions and explicitly record failed/missing tasks |

Submission is not evidence of completed fitting. Check `squeue`, per-task logs
and final `prediction_status.json` before interpreting results.

### Marker selection and model definitions

- Target availability is defined by completed DR2 >=0.8 chromosome outputs.
  This uses target genotype/imputation information, never target lipid outcomes.
- Source QC is recalculated separately among the genotype-matched CTL or LIN
  phenotype accessions: MAF >=0.01, missing calls <=0.05, nonconstant markers.
- PLINK 1.9.2 prunes these SAP source genotypes using
  `--indep-pairwise 50kb 5 0.8`. No GWAS selection or arbitrary SNP cap is used.
  Final marker counts are unknown until preparation finishes.
- Source calls count VCF ALT copies (0/1/2); target inputs are Beagle ALT dosages.
  Exact chromosome, position, REF, ALT and marker order must match. Arrays are
  exported as marker-major little-endian float32 with explicit sample manifests.
- Missing genotypes use source means. Scaling parameters are learned from SAP,
  not the Lasky target distribution. All 17 traits within a condition share its
  complete source cohort and pruned marker panel.
- Models: rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and
  RNN. Existing adapters are reused. LASSO/elastic net select lambda by five-fold
  source CV; elastic-net alpha is 0.5. Neural models use at most 100 epochs,
  patience 15, batch size 32, learning rate 0.001 and internal 20% source
  validation for early stopping. These networks are not subsequently refitted
  on all source observations. The RNN retains the existing one-timestep LSTM;
  it does not model a genomic-window sequence. No broad tuning search is added.
- Estimated DR2 is not measured target imputation accuracy. The upstream source
  panel was MAF-filtered on the original cohort and all SAP reference genotypes
  informed imputation; a later strict source-holdout validation must account for
  those preprocessing choices rather than treating these exports as fold-specific.

There are **no observed target lipids**, so no landrace correlation, RMSE, MAE or
bias can be calculated. Outputs are CTL-like and LIN-like trial-conditioned
scores on `log10(sum of shared lipid species intensities + 1)`, not evidence of
causal fertilizer/temperature responses. No GWAS is included in this submission.

### Outputs and reproducibility

`panel_summary.csv` records each chromosome's quality candidates, source-QC
count and LD-retained count. `panels_ready.json` records the total per condition.
Each model writes `predictions.csv`, `summary.csv`, `fit.rds`, `details.json`,
and a completion checkpoint; neural backends additionally write `model.keras`.
`resources/model-<task>.txt` records `/usr/bin/time -v` elapsed time and peak RSS.
The final report writes `all_landrace_predictions.csv`, `prediction_summary.csv`,
`prediction_status.json` and, when necessary, `failed_or_missing_tasks.csv`.
Source means are recorded in model summaries as a reference, without inventing
target performance. Failed fits are not silently replaced.

Code: `scripts/sorghum_lipid_prediction.py`, `scripts/sorghum_lipid_models.R`,
`scripts/slurm/sorghum_lipid_prediction.sbatch` and
`scripts/slurm/submit_sorghum_lipid_prediction.py`. Synthetic checks in
`tests/check_sorghum_lipid_prediction.py` passed with real bcftools and PLINK
on both Mac and Linux: source-only marker filtering, perfectly linked marker
pruning, missing-call preservation, allele/dosage alignment, binary layout and
corrupt-checkpoint rejection. R and shell syntax checks also passed. No real
lipid models were fitted locally.

## Completed genotype findings and coordinate problem

- SAP has 400 genotype samples. Exact phenotype matching retains **389 CTL**
  and **357 LIN** accessions. Five CTL and six LIN phenotype IDs have no exact
  genotype match; they have not been relabeled or assigned to another accession.
- The SAP header declares `GCF_000003195.3`, NCBIv3. Its 4,386 checked biallelic
  prefix SNP REF alleles all match the official reference. The index reports
  millions of variants genome-wide; final QC/LD marker counts are not yet known.
- Each Lasky VCF has **1,483 samples**, **404,484 records**, and **389,602
  biallelic A/C/G/T SNPs**. The two variant bodies have identical SHA256 hashes,
  while their headers differ. The older file's CSI is older than the VCF.
- Forty-eight target sample IDs have accession prefixes matching SAP IDs.
  These are conservatively excluded from target validation; regional genotype
  concordance is recorded separately. The remaining 1,435 library IDs have
  distinct accession prefixes. This does not establish absence of other aliases
  or relatives.
- The supplied VCFs cannot be treated as verified v5 genotypes: neither declares
  an assembly, and the header's `Version=5` belongs to **TASSEL**, not a genome
  reference. Its command history includes a local `v3/vcf` directory, which is
  provenance rather than proof of correct conversion.
- At current VCF positions, REF matches NCBIv3 at **24.84%** of evaluated
  biallelic SNPs; either REF or ALT matches at **49.94%**. Testing offsets -3 to
  +3 does not resolve this. Reapplying the original-to-v3 chain also fails
  (50.21% either-allele agreement). Those trial conversions are excluded from
  imputation inputs.
- All 1,483 target sample IDs occur in the original Dryad HapMaps on the server.
  For chromosome 1, converting **original** HapMap coordinates using official
  reciprocal chains gives **95.18%** pre-exclusion allele agreement with NCBIv3.
  The rebuild therefore uses these original records, never a guessed global
  coordinate shift. The exact cause of the existing VCF disagreement remains
  unresolved; it is not assigned to an unverified software error.

The original study documents Sorghum v1.4 coordinates:
[Lasky et al., Methods](https://oar.icrisat.org/8845/1/e1400218.full.pdf).
Conversion uses the official [Ensembl assembly chains](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/assembly_chain/sorghum_bicolor/)
and an [NCBIv3 FASTA](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/003/195/GCF_000003195.3_Sorghum_bicolor_NCBIv3/)
verified against NCBI's published MD5. Checksums are saved with each audit.

`prepare_sorghum_lasky_hapmap.py` checks all ten original HapMaps, preserves the
selected sample IDs, requires unique reciprocal same-chromosome mappings,
excludes coordinate collisions and strand-ambiguous A/T or C/G SNPs, and
requires an allele to match the destination reference at **every retained site**.
For initial build evidence it requires at least 90% allele agreement before
excluding mismatches in each of ten chromosomes and at least 100,000 retained
SNPs. The known original-data provenance is part of this evidence; the gate is
not used to rescue the failed supplied-VCF mapping. A sorted GT-only BCF is
written in the project directory and indexed only after these checks pass.
Original VCFs, indices and HapMaps remain intact.

The all-chromosome original-HapMap checks passed and retained **304,122 SNPs**
before intersecting with SAP reference sites, source-reference QC or LD pruning.
Pre-exclusion reference-allele agreement ranged from 95.18% to 99.86% across
chromosomes. Every retained SNP satisfies the strict per-site mapping and
reference checks. These are typed target candidates, not a count of imputed
variants or final prediction markers.

### Submitted jobs

| Stage | Slurm job | Latest checked state |
|---|---:|---|
| Bounded headers/sample audit | 2791101 | Completed |
| First assembly audit with compute-node download | 2791174 | Canceled after network stall; intermediate scan preserved |
| Offline reference audit | 2791226 | Completed |
| Reinterpret supplied VCF as Sorbi1 | 2791272 | Completed; coordinate evidence gate failed |
| Offset/original-HapMap diagnosis | 2791329 | Completed |
| Original-HapMap reconstruction | 2791376 | Completed |
| Three regional prepare-only checks | 2791402 | Completed |
| Three regional Beagle validations | 2791403 | Completed, all three tasks exit 0:0 |

Live state and completion are separate from this submission record. The private
HPC pilot manifest is `sorghum-lipids-work/pilot_jobs.json`. Those submissions
performed regional validation only. The separate genome-wide submissions below
perform actual target imputation; none fit lipid models.

## Phenotype definitions

The source is the user's SAP-Lipidomics-Database `data/prediction_pheno` folder.
Its builder documents species as log10(SpATS fitted intensity + 1), and original
class sums as log10(sum of class species intensities + 1). CTL contains 394
unique accessions and LIN 363; 355 IDs occur in both. Genotype matching may
reduce these cohorts. Existing spatial fits and instrument/batch comparability
remain part of phenotype provenance, not independent raw observations.

The primary outcomes use the same measured constituent species in both trials.
Each species is converted back using `10**value - 1`, then summed and transformed
using `log10(sum + 1)`. This is not a sum of logged species values. Reconstructing
the supplied original sums agreed within 1.78e-15, validating the transformation.
Original class sums are retained separately and are not silently overwritten.

| Class | CTL original species | LIN original species | Shared constituents used |
|---|---:|---:|---:|
| AEG | 7 | 7 | 7 |
| Cer | 2 | 1 | 1 |
| DG | 16 | 15 | 12 |
| DGDG | 7 | 7 | 7 |
| FA | 1 | 1 | 1 |
| GalCer | 3 | 2 | 2 |
| LPC | 4 | 3 | 3 |
| LPE | 1 | 1 | 1 |
| MG | 8 | 5 | 5 |
| MGDG | 5 | 5 | 5 |
| PA | 1 | 2 | 1 |
| PC | 36 | 38 | 31 |
| PE | 14 | 15 | 12 |
| PG | 3 | 3 | 2 |
| PS | 2 | 1 | 1 |
| SQDG | 11 | 10 | 10 |
| TG | 67 | 66 | 44 |

The matched class sums therefore use 145 species in total. Sum_FA, Sum_PA,
Sum_PS, Sum_Cer and Sum_LPE each contain only one shared measured species; their
names must not be interpreted as complete chemical-class abundance.

## Commands prepared

From the Predictotype repository root on the Mac:

```bash
python scripts/prepare_sorghum_lipid_sums.py
```

This writes private, Git-ignored `sorghum-lipids-inputs/`, with matched and
original class sums, membership audit, checksums, 34 outcomes and a 306-row
proposed prediction manifest. It refuses to overwrite an existing directory.
The user's raw phenotype values have not been added to public version control.

After uploading those inputs and the audit script to the HPC working directory:

```bash
python scripts/audit_sorghum_lipid_genotypes.py --output sorghum-lipids-work/audit-01
```

The audit uses the supplied SAP base VCF and both Lasky compressed VCF candidates.
It reads headers, sample IDs and at most 5,000 variant records per file. It does
not run analyses, modify inputs, create VCF indices or choose aliases. The SAP
`*_2` through `*_32` files are inventoried but are not assumed to be chromosomes,
independent populations or interchangeable exports.

Additional audit/reconstruction scripts are:

- `sorghum_assembly_audit.py`: full target scan and reference-base comparisons;
  `--offline` uses references pre-staged from the login node.
- `sorghum_coordinate_diagnosis.py`: diagnoses small offsets and compares
  original HapMap coordinates without rewriting data.
- `sorghum_liftover_audit.py`: records the rejected attempt to reinterpret the
  supplied VCF as original Sorbi1 coordinates.
- `prepare_sorghum_lasky_hapmap.py`: reconstructs from original HapMaps.
- `sorghum_imputation_pilot.py`: two complementary validation experiments.

## Regional imputation validation setup

Three initial regions span the first 6 Mb of chromosomes 1, 5 and 10. Each
has a 1 Mb buffer at either end and scores its central 4 Mb. Use source-reference
MAF >=0.01, missingness <=0.05, nonconstant markers, seed 123, a uniform
1 cM/Mb map, Beagle `ne=100000`, four threads and 8 GB Java heap. These are
feasibility settings, not optimized or measured recombination parameters.

Each region performs:

1. **Held-out SAP reconstruction:** 80 SAP accessions are excluded from the
   phasing reference. Their observed calls are masked to the compatible Lasky
   anchor positions and actual Lasky missingness patterns. Previously untyped
   central sites are scored against their observed SAP calls.
2. **Masked Lasky anchors:** use the full SAP reference and at most 300 targets,
   excluding the 48 known prefix matches. Mask 10% of central observed anchors
   and score their reconstruction. This does not establish accuracy at untyped
   Lasky sites.

Each reference applies its own QC before phasing. The upstream SAP VCF was
already MAF-filtered on its original full cohort, which cannot be undone.
The original target HapMaps were previously imputed; empirical scores are
therefore agreement with existing calls, not independent sequencing truth.
Metrics include dosage RMSE, mean per-site dosage r2, hard-call coverage and
concordance, minor-allele-carrier concordance, reference-major-allele and
mean-dosage baselines, and MAF-stratified r2. Alias concordance is retained.
No missing genotype is assigned the reference homozygote.

Preparation retained 27,451, 49,445 and 42,949 reference SNPs in the held-out
SAP designs for chromosomes 1, 5 and 10, respectively. The masked-Lasky designs
retained 27,400, 49,278 and 43,011 reference SNPs. These are regional QC counts,
not LD-pruned genome-wide panel sizes. Across the 48 prefix-matched pairs,
median cross-platform called-genotype concordance was 95.24%, 94.20% and
96.16%, respectively; every pair had at least 200 called comparisons. These
discrepancies require consideration when selecting final anchors. They do not
measure imputation accuracy or prove sample identity.

### Completed pilot accuracy

| Region | Validation | Hidden sites | Mean site dosage r2 | Carrier concordance | Dosage RMSE |
|---|---|---:|---:|---:|---:|
| Chr01 | Held-out SAP | 17,556 | 0.7811 | 0.7842 | 0.2658 |
| Chr05 | Held-out SAP | 33,908 | 0.7649 | 0.7650 | 0.3032 |
| Chr10 | Held-out SAP | 27,122 | 0.7759 | 0.7507 | 0.2823 |
| Chr01 | Masked Lasky anchors | 94 | 0.6644 | 0.8408 | 0.4453 |
| Chr05 | Masked Lasky anchors | 149 | 0.7018 | 0.8367 | 0.4391 |
| Chr10 | Masked Lasky anchors | 126 | 0.6843 | 0.8650 | 0.4074 |

All six comparisons improved hard-call concordance over the reference-major
genotype baseline and dosage RMSE over reference-mean dosage. Full metrics and
denominators are saved in [pilot_accuracy.csv](../result/sorghum_lipid_gwas/audit/pilot_accuracy.csv).
Mean per-site r2 is an unweighted mean over sites with defined correlations,
not a pooled estimate or an accuracy guarantee across the genome. These are
pseudo-truth reconstruction results, not measured untyped-Lasky accuracy or
lipid prediction accuracy.

The masked-Lasky runs supplied DR2 for every typed and imputed variant. Their
median estimated DR2 values were 0.89, 0.85 and 0.87 for chromosomes 1, 5 and 10.
DR2 >=0.8 retained 18,154 of 27,400, 29,770 of 49,278 and 27,648 of 43,011
regional variants, respectively. These quality estimates are separate from the
empirical masked-call measurements above.

Slurm templates are in `scripts/slurm/sorghum_lasky_prepare.sbatch` and
`scripts/slurm/sorghum_imputation_pilot.sbatch`. Prepare-only regional checks
precede the three Beagle validation jobs. Their dependency must be `afterok`
on reconstruction/preparation, with invalid dependencies killed. Genome-wide
imputation and phenotype fitting wait for review of these results.

## Genome-wide run submitted after pilot review

Private HPC root: `/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1/genomewide-v1`.

The final reference uses all 400 SAP genotype samples. All 1,435 target IDs
remaining after conservative prefix-overlap exclusion are imputed together.
The ten chromosomes are tiled into **74 disjoint 10 Mb cores**, each supplied
with **2 Mb flanks** where available. Four CPUs, 24 GB RAM and a 16 GB Java
heap are requested per window, capped at 50 concurrent windows.

Reference QC requires biallelic non-palindromic SNPs, an allele orientation
matching the official NCBIv3 FASTA, source MAF >=0.01, missingness <=0.05 and
nonzero observed genotype variance. Duplicate coordinates are excluded.
Target anchors require exact reference/alternate matches and call rate >=0.1
among retained targets. Source phasing and target imputation use seed 123,
`ne=100000`, the uniform 1 cM/Mb map and four Beagle threads, as in the pilots.
All compatible observed anchors are supplied; validation masking is not applied
to these final target inputs. Genotype probabilities are omitted to reduce file
size; genotype calls and dosages are retained.

| Stage | Slurm job |
|---|---:|
| Freeze inputs, sample lists, reference FASTA and code snapshot | 2792281 |
| First-window preparation check | 2792282 |
| 74 imputation windows, at most 50 running | 2792283 |
| Ten chromosome merges | 2792284 |
| Final chromosome/variant report | 2792285 |

The freeze and first-window preparation jobs passed with exit 0:0. The first
imputation windows are running; additional tasks await scheduler resources.
The 50-job setting is a concurrency ceiling, not a guarantee that the scheduler
will allocate 50 tasks immediately. Frozen core coverage was checked to span
all ten chromosome lengths without gaps or overlaps.

Each stage uses `afterok` dependencies. Files are written into new attempt
directories, and completed checkpoints verify input signatures, output
checksums, sample order, variant identities and counts before reuse. Window
outputs are trimmed to their disjoint cores, avoiding duplicate flanking SNPs.
Every target dosage in the retained core is checked for finiteness and range
0--2. Original inputs and incomplete attempts remain intact.

Both full and **DR2 >=0.8** core VCFs are retained and merged by chromosome.
The quality criterion applies to typed and imputed variants; missing/invalid
DR2 is excluded from the quality version. Estimated-quality histograms and
counts are saved per window. The final report will be `chromosome_summary.csv`
and `complete.json` under the run root. No SNP-count cap or GWAS selection is
applied. Source-based LD pruning and lipid phenotype fitting follow separately.

The submitted jobs are recorded in the private
`sorghum-lipids-work/genomewide_jobs.json` manifest. Reproducible scripts are
`sorghum_genomewide_imputation.py`, `slurm/sorghum_genomewide.sbatch` and
`slurm/submit_sorghum_genomewide.py`. The freeze stage copies the worker and its
helper modules into the run's own `code/` directory and records their hashes.

## Required genotype decisions before fitting

1. Confirm coordinate/reference compatibility using metadata and an appropriate
   reference resource; the user's Lasky v5 designation alone does not establish
   the SAP build. Determine whether the two Lasky files differ in content.
2. Match SAP phenotype IDs to unique genotyped accessions. Review multiple
   libraries, aliases and source/target overlap; screen genomic duplicates before
   making external-prediction claims.
3. Measure whole-genome SNP overlap, allele compatibility, missingness and
   marker density. Select a genuinely suitable reference and imputation direction.
   A SAP file previously filtered at MAF 0.05 has already lost rarer source sites.
4. Validate imputation by masking observed genotypes and excluding validation
   individuals from the reference. Report dosage r2/RMSE, carrier concordance,
   MAF-stratified accuracy and coverage, plus model-estimated quality separately.
   Do not use poor imputation as though it were measured genotype truth.
5. Apply source-based QC and LD pruning, record matched allele orientation and
   use source-derived means for remaining missing dosages. Final thresholds and
   marker counts must follow the actual input audit rather than fabricated counts.
6. Fit the nine fixed-setting models separately for each CTL/LIN class. Save
   source sample IDs, marker lists, model controls and both log-scale predictions.
   Do not report target correlation/RMSE without measured landrace lipids.

CTL-like and LIN-like scores describe two different trial outcomes. Their
difference includes year, management, sampling age and possible analytical effects;
it is not an isolated nutrient-treatment effect. Predicted-score GWAS, if requested
later, will remain genotype-derived association analysis rather than independent
phenotype validation. No GWAS has been launched for this experiment.

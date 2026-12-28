# NAM and Romero Navarro target preparation

This extends the frozen Ames/Goodman genotype harmonization to new target panels.
The initial work is a build/allele/sample audit followed by regional feasibility
pilots, not full-genome imputation or phenotype model training.

## NAM

The existing Peiffer workbook contains 4,892 NAM phenotype rows.
Matching Z_Num to the GBS metadata DNASample field gives 4,684 line IDs and
5,559 library records. Exactly 3,848 of those line IDs have one metadata library.
The audit retains only unambiguous single-library lines actually present in the
raw AGPv4 VCF, excluding exact reference/source sample IDs. Multi-library
lines are set aside pending genome-wide genotype-concordance resolution.
Their phenotypes are not used for sample or SNP selection in the pilot.

Metadata names contain flowcell information that the VCF names omit.
The matching key is DNA sample plus terminal library-preparation ID.
The metadata name is retained in audit output.

## Romero Navarro material

Files inspected at
/rsstu/users/r/rrellan/sara/ZeaGEA/RomeroNavarro2017/v5_hapmap/chr1.txt through chr10.txt
contain the same 3,539 sample headers. Chromosome 1 reaches 308,382,285 and
chromosome 10 reaches 152,301,331, exceeding AGPv4 chromosome lengths.
The coordinates cannot be treated as AGPv4 as stored. These boundaries and
the directory label are consistent with the supplied v5 designation, but do
not independently establish genome provenance.

Original archives are present under the sibling dataverse_files directory.
The chromosome 1 archive contains 4,845 sample columns and original GBS IDs
such as S1_6370. Those IDs are retained in the validated AGPv4 GBS source
where S1_6370 has position 52,399. The audit joins unique original marker IDs
to that source, checks chromosome and nucleotide alleles, and excludes
strand-ambiguous sites. It writes an explicit original-to-v4 correspondence.
This applies only to these verified marker IDs, not general coordinate liftover.
No original or converted landrace files are modified.

The converted 3,539-sample subset defines the target identities; genotype calls
for remapped sites come from the original archives. Those archives were already
imputed with Beagle4. Their calls are pseudo-truth for mask validation.
The original study used F1 association mapping. A measured flowering-time
target table and its tester/environment interpretation still need auditing.
Inspected traits and Phenotype subfolders contain geographic/environmental
data; these are not established measured flowering-time evaluation outcomes.

## Current Slurm jobs

Corrected audit 2771321. Dependent two-task pilot array 2771322.
The initial audit 2771269 failed on unnormalized sample IDs. Its output is
preserved as audit-failed-2771269 and its dependent pilot was cancelled.
HPC working directory
/share/maize/ntanduk/imputation/Predictotype-new-targets-v1

Each pilot randomly chooses up to 300 targets with seed 123. It reuses the
phased Goodman reference from chromosome 1, positions 1--6 Mb, and masks 10%
of compatible target anchors in positions 1,000,001--5,000,000.
Target anchor call rate must be at least 0.1. At least 20 central anchors are
required. Missing calls stay missing. The target is imputed onto the same dense
reference using Beagle, ne=100000 and the previous uniform-map approximation.
Observed-anchor concordance, dosage RMSE and per-site dosage r2 are compared
with reference-only baselines. Estimated DR2 for previously untyped variants
is reported separately from empirical masked-anchor accuracy.

NAM and landrace genotype duplicates, aliases, relatedness and representative
MAF/coverage accuracy still require assessment before a final transfer claim.
The Ames panel does not need to be rebuilt for this feasibility test.
Only successful audits release the pilot jobs. Failed pilots do not trigger
whole-genome jobs automatically.

Sources
https://www.panzea.org/phenotypes
https://www.panzea.org/genotypes
https://pubmed.ncbi.nlm.nih.gov/28166212/

## Genome-wide blind DTA prediction

The corrected audit and both regional pilots completed. NAM masked-anchor
concordance was 0.9707 and mean site dosage r2 was 0.8267. Landrace concordance
was 0.7749 against a major-genotype baseline of 0.7624, and mean site dosage r2
was 0.2476. The landrace pilot therefore provides weak evidence for imputation
accuracy. Both are regional pseudo-truth measurements, not genome-wide validation.

At the user's request, the genome-wide workflow proceeds despite this limitation.
It keeps target DR2>=0.8 and target missingness<=0.05 on the frozen 85,891
source-LD candidate markers. This creates a separate target-compatible marker
subset for each cohort. The nine Ames DTA models are refitted on that subset
using the previous fixed settings. Consequently, these are not applications of
the exact original 85,891-feature fitted objects.

Pipeline submitted on HPC as
- sparse target preparation, array 2771937 (11 tasks)
- chromosome imputation, array 2771938 (20 tasks)
- genotype panel combination, job 2771939
- nine blind predictors for each target, array 2771940 (18 tasks)
- prediction combination, job 2771941

Each stage depends on successful completion of the preceding stage.
The source genotype panel is reused. Reference phasing is reused from the
417 successful Ames core regions. Original input files are unchanged.
Temporary dense imputation outputs are discarded only after their selected
dosages are extracted within each core. Logs and per-marker quality decisions
remain in genomewide/TARGET/CHROMOSOME.

Source training uses 1,942 Ames DTA values. No target phenotype file is read by
scripts/maize_new_target_dta.R, including the NAM phenotype fields used previously
to audit IDs. Target outcomes in prediction outputs remain NA. The final output
files are predictions/nam/dta_predictions.csv and
predictions/landrace/dta_predictions.csv under the HPC working directory.
They also have a wide-format version with one model column per sample.

Landrace FT evaluation remains pending phenotype mapping, trait definitions,
tester and environmental interpretation. Predicted DTA in days cannot
automatically be evaluated against thermal-time or testcross traits.

Reproduction entry point, after audit:
bash scripts/slurm/submit_maize_new_targets.sh
This submission script refuses to create a second pipeline manifest in the same
directory. A new directory is required for a changed experiment configuration.

## Concurrency and independent target scheduling

At the user's request, concurrency was raised to 50 rather than the original
imputation limit of four and model-fit limit of three.
The current imputation array 2771938 has ArrayTaskThrottle=50; previously
queued chromosomes 9 and 10 of the landrace panel have started.

All NAM chromosome jobs are complete. It was unnecessarily waiting for the
landrace panel in the original combined dependency. Pending jobs 2771939,
2771940 and 2771941 were cancelled and replaced with independent target chains.

Current replacement jobs
- NAM panel combination 2775308, nine-model prediction array 2775309, merge 2775310
- Landrace panel combination 2775311, nine-model prediction array 2775312, merge 2775313

Both prediction arrays allow 50 concurrent tasks, so all nine algorithms in
each panel can be scheduled together. Landrace combination still correctly
depends on completion of the active imputation array. NAM has no such dependency.
Existing running imputation and completed chromosome outputs are preserved.

Future submission now defaults MAX_PARALLEL=50 and separates the NAM and
landrace preparation, imputation and prediction dependencies from the outset.
There are only nine fits per panel; the concurrency cap does not create
additional models or allocate 50 CPUs to one model. Each fit still requests four
CPUs and 32 GB of RAM. Several backends are intentionally single-threaded.

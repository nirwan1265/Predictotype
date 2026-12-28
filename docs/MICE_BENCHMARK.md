# Heterogeneous-stock mice benchmark

The BGLR mice resource contains 1,814 mice and 10,346 markers from the
Valdar heterogeneous-stock resource. This is one cohort, not two independent
populations. The current runs evaluate within-cohort prediction.

BMI has 1,814 measured mice, glucose 1,640 and HDL 1,594. The benchmark uses
10,074 autosomal markers (chromosomes 1--19) before training QC. X markers are
excluded because diploid genotype assumptions require separate consideration
for male X genotypes. The supplied map is used for chromosome grouping and marker
ordering only. Its genome build and physical coordinate units have not been
independently verified. No GWAS or physical gene annotation has been submitted.

One master 80/20 partition of all 1,814 mice is drawn for each seed 123--127.
For a trait, mice missing its outcome are excluded without reassigning the
remaining mice. All nine methods share exactly the same individuals for a given
trait and split. Training QC uses MAF >=0.01, missingness <=0.05 and variance
filtering, followed by training-mean imputation. There is no GWAS SNP selection.
The packaged genotypes contain no missing values, but provenance of any upstream
processing remains part of the source data. All model inputs are SNPs. Packaged
phenotypes are used as provided without additional sex or age adjustment.

Nine methods are rrBLUP, LASSO, elastic net, random forest, XGBoost, SVR, DNN,
CNN and single-timestep LSTM. Neural models use maximum 100 epochs, learning rate
0.001, batch size 32 and early-stopping patience 15. The run uses the same
classical adapter defaults as the maize genome-wide transfer experiments.
Metrics include correlation, RMSE, MAE, bias and a source-training-mean baseline.
This is a random-split benchmark and may benefit from family relationships and
shared cage effects. Litter is a small repeated index, not a verified global
family ID, so it is not used as a group identifier.

## Submission

135 tasks, six simultaneous, four requested CPUs and 24 GB RAM per task.
Array 2771116. Dependent summary job 2771117.

HPC directory
/share/maize/ntanduk/imputation/Predictotype-mice-v1

The summary job waits for successful completion of all tasks and writes
results/summary.csv, per_split_metrics.csv, test_predictions.csv and runtime.csv.
Each task saves sample partitions, QC, controls and a signature-checked completion
record. GNU time records whole-process time and peak memory. Do not delete or
modify inputs during the run.

From the repository root, prepare inputs with
Rscript --vanilla scripts/prepare_mice_benchmark.R.
On HPC, place the exported input directory at inputs/ before submitting
bash scripts/slurm/submit_mice_benchmark.sh from an isolated project root.

## Population transfer

Our earlier maize pair is Ames to Goodman/282, not NAM to Goodman.
Arabidopsis is 1001 Genomes to AtPolyDB, after removing identified target overlap.
A mouse transfer experiment needs a separate target cohort.

The Hybrid Mouse Diversity Panel (HMDP) is a candidate, approximately 100
inbred strains with metabolic and cardiovascular phenotyping. It has not yet
been accepted as a matched target for these three outcomes. Diet, sex, age,
assay definitions, genotype build, allele orientation and independent sample
availability must be checked. In particular, BMI cannot be substituted by body
weight or fat mass under the same phenotype name.

Sources
- https://cloud.r-project.org/web/packages/BGLR/refman/BGLR.html
- https://pubmed.ncbi.nlm.nih.gov/16832355/
- https://pmc.ncbi.nlm.nih.gov/articles/PMC4878195/

# Genome-wide AtPoly imputation and external prediction

There is **no 100k cap on imputation**. The default workflow imputes all five
nuclear chromosomes, retains the complete chromosome VCFs and reports counts.
It does not select a prediction subset or fit phenotype models by default.

## First: impute and report counts

From the repository root in Terminal:

```bash
conda activate predictotype
python scripts/arabidopsis_genomewide_impute.py
```

Uses the existing NumPy, Java and Beagle installation. Excludes all target IDs,
phases the 1,000-accession reference separately on each chromosome, and imputes
all 194 targets using the accepted unambiguous anchors. Reference MAF/missingness
filters are unchanged. The uniform-map approximation and ne=10000 remain
provisional; only one region has been empirically evaluated in the earlier pilot.

This is substantially larger than a 3 Mb pilot: budget for long runtime and tens
of GB of output/intermediates. Default Java heap is 12 GB, with two threads;
chromosomes run sequentially in separate processes. `--memory-gb` and `--threads`
are configurable. No genome-wide job has been run by the assistant.

Default external directory: `1001_Genomes_Data/atpoly-genomewide-imputation`.
Rerunning the same command skips completed chromosomes. A failure during a
chromosome's imputation may require rephasing that chromosome, but earlier
completed chromosomes are retained. Incomplete preparation/export directories
are archived under an `-incomplete-TIMESTAMP` name rather than overwritten.
Settings, genotype file metadata, anchor checksum and code checksums must match
on restart; otherwise choose a new `--output` path.

Inspect `genomewide_counts.json` and `chromosome_summary.csv`. They distinguish:

- All output SNPs after reference QC and imputation.
- SNPs eligible for prediction: observed anchors plus untyped sites with estimated
  Beagle DR2 >=0.8. This threshold concerns estimated quality, not observed accuracy.

All imputation VCFs remain available regardless of prediction eligibility. This
makes source and target representable at the same retained sites; genotyping
panels need not have measured those same sites originally.

## Later: explicitly choose the prediction panel size

After reviewing counts, rerun with one of these options. Completed chromosome
jobs are reused:

```bash
# Example computational subset; not the default and not an imputation limit:
python scripts/arabidopsis_genomewide_impute.py --markers 100000

# Alternatively, export ALL quality-passing SNPs (potentially very large):
python scripts/arabidopsis_genomewide_impute.py --markers -1
```

Positive caps select evenly spaced indices from sorted quality-passing markers
across all chromosomes, independently of phenotype values. This is not LD pruning
or GWAS. `--markers -1` exports the entire eligible set. Both preserve source/target
allele and marker alignment. The exported panel is stored in `prediction_panel/`.
Existing completed prediction panels are not silently replaced with other sizes.

Millions of markers can exceed available memory in the current dense model
wrappers, particularly neural networks. Exporting all SNPs does not guarantee the
nine-model script will fit within RAM. A smaller panel, different model
implementation or larger machine may be required. Do not interpret the optional
100k setting as the number of available SNPs.

## Train source models, then predict the external target

Once a suitably sized prediction panel has been explicitly exported, in a fresh
R session from the repository root:

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_atpoly_genomewide_models.R")
atpoly_genomewide_models$summary
atpoly_genomewide_models$output_dir
```

This reuses the nine-model implementation documented in
[the external prediction guide](ARABIDOPSIS_EXTERNAL_PREDICTION.md): 868
phenotyped source accessions, 194 external targets, source-training preprocessing,
no target-label tuning, and a source-mean baseline. It is direct external
prediction, not target fine-tuning. This is one external test panel, not five
random splits. The R script stops if no prediction panel has been exported.

For a nondefault root, set `ATPOLY_GENOMEWIDE_PANEL` to its `prediction_panel`
directory before sourcing the R script. Regional results are not overwritten.

The observed 17–20 day regional prediction bias is not corrected using target
labels. Genome-wide coverage may improve prediction, but cannot guarantee removal
of phenotype endpoint or environmental differences. Comparing further models on
the same external panel remains exploratory.

Synthetic checks: `python tests/check_genomewide_imputation.py`.

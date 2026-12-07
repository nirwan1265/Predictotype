## Run the examples

Open this repository as the R working directory. The functions are sourceable R
files, not an installed R package.

```r
packages <- c("BGLR", "rrBLUP", "glmnet", "ranger", "xgboost", "e1071")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
source("tests/check_preprocessing.R")
source("tests/check_rrblup.R")  # fits two tiny models for an adapter check
```

**Maize:** obtain `mdp_genotype.hmp.txt` and `mdp_traits.txt` from TASSEL, then:

```r
Sys.setenv(MAIZE_DATA_DIR = "/path/to/maize_tassel")
source("examples/maize_five_splits.R")
# Use the output directory printed by that run:
Sys.setenv(MAIZE_BASELINE_DIR = "/path/to/maize-five-splits-YOUR-RUN")
source("examples/maize_ml_five_splits.R")
```

**Wheat:** the data are included in BGLR:

```r
source("examples/wheat_ml_five_splits.R")
Sys.setenv(WHEAT_BASELINE_DIR = "/path/to/wheat-ml-five-splits-YOUR-RUN")
```

**Rice plant height (C7AIR):** place the published S4 workbook in
`data/Rice_diversity/Rice_diversity_S4 Table.  SNP Genotype Data Matrix .xlsx`.
Alternatively set `RICE_C7AIR_FILE` to its full path. Completed results are shown in the README.

```r
packages <- c("readxl", "rrBLUP", "glmnet", "ranger", "xgboost", "e1071")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
source("tests/check_rice_preprocessing.R")  # no model fitting
source("examples/rice_ml_five_splits.R")    # 25 fits; run when ready
rice_ml_five_splits$summary
```

The importer extracts 189 observed heights (cm) from 544 accessions and 7,098
SNPs. It converts `--` to missing and reconciles calls explained by complementary
alleles, recording the decision per marker. Palindromic A/T and C/G markers use
the listed-allele convention and are flagged as strand ambiguous; do not merge
these dosages with external panels without further harmonization. Unexplained
calls fail explicitly. All-missing markers remain visible in the training QC.
The source is [Morales et al. (2020), S4 Table](https://doi.org/10.1371/journal.pone.0232479).

Seeds 123–127 each give 151 training and 38 test samples. Training-only QC keeps
variable markers with missingness ≤20% and MAF ≥0.05, then imputes using training
means. There is no GWAS selection. The script compares rrBLUP, elastic net,
random forest, XGBoost and radial SVR using the wheat comparison settings.
All methods share the same prepared split; elastic-net inner CV uses those
outer-training-preprocessed inputs. Random holdouts assess prediction within
this diverse panel, not transfer to unseen populations or environments.
The S1/S5 metadata and separate chromosome-6 `.Rbin` are not required.
Each run saves import/QC reports, split IDs, fitted models, predictions, summary
metrics and paired differences in a new `rice-ml-five-splits-*` directory.

For rice neural comparisons, reuse the working `keras3` backend from maize/wheat
and point to the completed rice ML run. Each script fits only five new neural
models and reuses the saved rrBLUP predictions and prepared matrices:

```r
Sys.setenv(RICE_BASELINE_DIR = "rice-ml-five-splits-YOUR-RUN")
source("examples/rice_dnn_five_splits.R")
source("examples/rice_cnn_five_splits.R")
source("examples/rice_rnn_five_splits.R")
rice_dnn_five_splits$summary
rice_cnn_five_splits$summary
rice_rnn_five_splits$summary
```

These retain the earlier neural architectures and fixed training settings:
100 maximum epochs, batch size 32, learning rate 0.001, early-stopping patience
15 and a 20% internal validation split. Each outer split has 121 fitting,
30 validation and 38 test accessions; there is no full-training refit after
early stopping. CNN uses chromosome-specific branches and position-ordered
SNPs from the rice map. The RNN remains a single-timestep LSTM, not recurrence
along SNP positions. Internal validation uses outer-training preprocessing;
only the outer test scores assess held-out prediction. Results go into separate
`rice-{dnn,cnn,rnn}-five-splits-*` directories, including native `.keras` models,
training histories, predictions and paired differences against rrBLUP.

Neural scripts require `keras3` plus a configured Python backend. See the
[full run guide](docs/RUN_GUIDE.md) for installation, each CNN/DNN/RNN command,
outputs and settings. Baseline-path defaults point to the original local runs;
**set the environment variables above for a fresh checkout**. Full fitted models
and raw run directories are kept locally rather than committed; compact benchmark
summaries and all per-split scores are included in `docs/results/`.

Regenerate only the figure (no model fitting):

```sh
Rscript scripts/plot_benchmarks.R
```

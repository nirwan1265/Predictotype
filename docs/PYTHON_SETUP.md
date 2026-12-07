# Python backend: Conda and reticulate

Only DNN/CNN/RNN/hybrid models need Python. rrBLUP, glmnet, ranger, e1071,
XGBoost and BGLR use their R packages without reticulate.

R/RStudio runs the predictotype package. The R package keras3 calls Python Keras
through reticulate. The Conda environment supplies Python, Keras and TensorFlow.
R itself does not need to be installed in Conda.

## Create the environment once (Terminal)

From a clone of this repository, with Conda already installed:

```sh
conda env create -f environments/predictotype.yml
```

The environment is named `predictotype`. The recipe uses Python 3.11,
TensorFlow 2.20.0, Keras 3.10.0 and NumPy 1.26.4. These top-level Python package
versions match the original working virtual environment; the Conda setup uses
a newer Python interpreter. It is a CPU setup, not a GPU configuration.
Transitive dependencies are resolved at installation; this is not a full
cross-platform lockfile. The tested macOS ARM64 pip versions are archived in
`environments/predictotype-macos-arm64-pip-freeze.txt`; this snapshot is
platform-specific, not a universal requirements file.

If the environment already exists, do not recreate or delete it automatically.
Inspect it with `conda env list` and use it, or choose a different name via
`conda env create -n predictotype-new -f environments/predictotype.yml`.

## Select it in R (every fresh session)

Install R packages once:

```r
install.packages(c("reticulate", "keras3"))
```

Restart R/RStudio, then run this before any call that initializes Python:

```r
reticulate::use_condaenv("predictotype", required = TRUE)
library(keras3)
use_backend("tensorflow", gpu = FALSE)
reticulate::py_config()
keras3::config_backend()
library(predictotype)
```

From the repository you can instead run:

```r
source("scripts/use_conda_backend.R")
library(predictotype)
```

There is no need to activate Conda in Terminal before this R selection. If
Conda is not found, pass its executable explicitly, for example on the author's
Mac: `reticulate::use_condaenv("predictotype", conda = "/opt/anaconda3/bin/conda",
required = TRUE)`. Other computers will have different paths.

Do not call `keras3::install_keras()` to populate this Conda environment: that
function manages a separate Python virtual environment. The YAML installation
above supplies the backend here.

## Run models after selecting the backend

```r
# This DOES train models. Run when ready:
# result <- gp_rice("/path/to/S4.xlsx", models = c("rrblup", "dnn"),
#   controls = list(dnn = list(learning_rate = 0.001)),
#   output_dir = "rice-conda-run")
```

Changing Python environments requires a fresh R session. `RETICULATE_PYTHON`,
if set in the shell or an .Renviron file, overrides `use_condaenv()`. Inspect
`Sys.getenv("RETICULATE_PYTHON")`; remove or adjust that setting deliberately
before selecting a different interpreter. The helper script refuses conflicting
settings rather than silently changing them.

## Existing virtual environment alternative

The author's earlier models used `r-phenotype-keras`. That environment remains
valid and is not modified by this setup. In a fresh R session, select it instead:

```r
reticulate::use_virtualenv("r-phenotype-keras", required = TRUE)
library(keras3)
use_backend("tensorflow", gpu = FALSE)
```

Choose one environment per R session. Keep the environment identity, package
versions and sessionInfo with model results; changing environments can change
numerical results even with the same random seed.

References: [reticulate Python selection](https://rstudio.github.io/reticulate/reference/use_python.html),
[Keras installation](https://keras3.posit.co/reference/install_keras.html),
[Keras backend selection](https://keras3.posit.co/reference/use_backend.html).

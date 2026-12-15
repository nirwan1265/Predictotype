# Figure data, scripts and outputs

The README now presents black-and-white prediction rankings and combined
Manhattan plots. This directory keeps the inputs, scripts and outputs needed
to regenerate that presentation without fitting prediction models or GWAS.

| Location | Contents |
|---|---|
| `scripts/prepare_figure_data.py` | Standardizes saved correlation results and freezes source hashes and original GWAS correction families. |
| `scripts/prepare_landrace_plot_data.py` | Extracts plotting columns from the saved complete maize flowering and sorghum LIN-PC association files; keeps every SNP and records original file hashes. |
| `scripts/figure_theme.R` | Shared 24-point theme, facet styling and no embedded figure titles. |
| `scripts/plot_results.R` | Produces monochrome ranked correlations and combined model-colored Manhattan plots. |
| `scripts/plot_measured_traits.R` | Produces the measured stomatal-trait relationships in monochrome, with separate source/target facets. |
| `data/figures/` | Correlation CSVs, complete plotting-column data for the two landrace examples, model colors, significance counts and source manifests. |
| `results/figures/` | PNG and PDF figures used by the repository README. |

Run from the **repository root**, using Python 3 and R with `ggplot2`, `jsonlite`,
`ragg`, `png` and `patchwork` installed:

```bash
python3 manuscript/scripts/prepare_figure_data.py
Rscript manuscript/scripts/plot_results.R
Rscript manuscript/scripts/plot_measured_traits.R
```

The canonical full association tables already in `docs/results/` are referenced
by path and SHA256 in `data/figures/manifest.json`; they are not duplicated.
The two landrace plotting-column tables are committed under `data/figures/`,
so rendering those examples does not require access to the private HPC account.
Their original full files are identified in `landrace_sources.json`. The source
marker/effect/SE archives and retrieval instructions remain in the linked
research-result folders. Re-extracting the landrace plotting data requires the
original files at the paths recorded by `prepare_landrace_plot_data.py`.

## Presentation and thresholds

- Correlation charts use black markers and retain the original numerical values.
  Five repeated holdouts have descriptive ±1 SD; fixed external evaluations
  have no invented error bars. Undefined constant-prediction correlations are
  explicitly labeled. There is no ML/DL color grouping.
- Each predicted-score Manhattan overlays all algorithms on one physical
  chromosome axis. Every saved association point is plotted, without thinning.
  Background points are grey; primary significant points are larger and use
  the same algorithm colors across all figures. Overlapping points can obscure
  each other; per-model significant counts are saved as CSV.
- Each Bonferroni line uses the original experiment's testing family. Maize
  Goodman predictions use nine × 85,798 tests; its measured-DTA scan is a
  separate figure with 85,798 tests. Paired measured/predicted CL retains the
  original within-scan correction. Sorghum LIN PC retains all **598,488,264**
  planned tests, including outcomes not selected for that example.
- In the sorghum example, −log10(p) values above 50 are shown as triangles at
  50 to keep the other models readable. Original p-values, including numerical
  underflow zeros, are retained in the plotting data. No correction is changed.
- All other Manhattan plots show the full saved p-value range, with zero p
  clamped to the machine's smallest positive normal double only for plotting.
- Correlation PDFs retain vector elements. Dense Manhattan PDFs embed the
  complete 200-dpi PNG to avoid millions of vector point objects. PNGs and
  scripts are supplied so a higher resolution can be regenerated when required
  by a journal. The measured-trait comparison retains its original 180-dpi
  rendering settings.

These formatting changes do not alter source phenotypes, predictions, SNP
selection, model fitting, p-values, candidate-gene criteria or significance
thresholds. Gene tables and study-specific limitations remain linked in the
README. Genotype-derived-score GWAS is not independent prediction validation.

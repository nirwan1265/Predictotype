# Sorghum lipid GWAS research-data archive

The repository archive is **`result/sorghum_lipid_gwas/`**. It stores numeric
research data as CSV, compressed TSV and compressed binary matrices, alongside
the readable gene tables and literature review. The focused biological review
uses 12 ratios; the GWAS data archive covers **all 136 tested ratios**.

## Scope and completed run

- SAP-trained predictions for 1,435 Lasky sorghum landraces.
- CTL-like and LIN-like predictions, each from nine models.
- 17 class sums and 136 unique log-ratios: 2,754 planned association scans.
- 217,316 markers; kinship plus intercept and three genotype PCs.
- REML/P3D mixed-model tests; 2,560 successful scans, 194 constant-score skips.
- Original primary correction: all 598,488,264 planned marker–scan tests.
- Per-scan BH-FDR results are secondary and retain their original labels.

The archive preserves every primary and within-scan FDR significant marker row,
including repeated markers from separate traits or models. These rows are not
independent loci or phenotype replication.

## Numeric files in GitHub

Under `result/sorghum_lipid_gwas/gwas/`:

| File or directory | Contents |
|---|---|
| `gwas_summary.csv` | All 2,754 scan records, statuses, thresholds, hit counts, lead markers, score SD and null variance parameters. |
| `outcomes.csv` | Exact 153-column outcome order, sum/ratio designation, numerator, denominator and scale. |
| `primary_hits/` | Eighteen compressed TSV files, one per condition/model, containing every original batch-wide Bonferroni significant SNP across all outcomes. |
| `within_scan_fdr_hits/` | Eighteen compressed TSV files containing every original within-scan BH-FDR <0.05 SNP across all outcomes. These are not substituted for primary hits. |
| `hit_file_index.csv` | File paths, row counts, byte sizes and SHA256 checksums for the 36 significant-hit files. |
| `predicted_scores/` | Exact GWAS outcome matrices, one for each of the 18 condition/model combinations; no measured SAP lipid phenotypes are included. |
| `predicted_score_index.csv` | Matrix encoding, shape, ordering and compressed/uncompressed checksums. |
| `sample_ids.json` | Common 1,435-sample order for all score matrices. |
| `markers.csv.gz` | Common QC marker panel and coordinates. |
| `design.json`, `manifest.json`, `tasks.csv` | Original analysis design, controls, frozen provenance and batch map. |
| `prediction_sources.csv` | Paths and signatures identifying the prediction inputs to the frozen run. |
| `batch_metadata/` | All 162 original scan summaries, null-model/session metadata, file inventories and completion checkpoints. |
| `run_code/` | Exact analysis-code snapshot frozen for the completed run. |
| `resources/` | Recorded GNU time CPU, wall-time and peak-RAM logs from the GWAS batches. |
| `archive_complete.json` | Export verification and SHA256 checksums for all generated archive files. |

The parent result directory contains the complete primary candidate-gene lists
for the 17 sums and 12 selected ratios, their per-phenotype CSV/Markdown tables,
the literature note, biological ratio catalog and constant-component flags.

## Reading the significant-hit tables

Each significant-hit TSV includes condition, model, outcome and its original
numerator/denominator, followed by SNP coordinates/alleles, marker effect, SE,
raw p, within-scan Bonferroni, within-scan BH-FDR and batch-wide Bonferroni.
The ratio direction here is the **original lexical direction** in `outcomes.csv`.
The focused biological catalog may display the inverse. Inverting a log-ratio
changes the marker-effect sign but leaves its association p-value unchanged.

Example in R:

```r
hits <- read.delim(gzfile(
  "result/sorghum_lipid_gwas/gwas/primary_hits/LIN_rrblup.tsv.gz"
))
subset(hits, outcome == "sum_PC")
```

## Reading the exact predicted-score matrices

Each `.f64.gz` file decompresses to **little-endian float64** values, in
**outcome-major, sample-minor** order. There are 153 × 1,435 values per matrix.
The first 1,435 values correspond to the first outcome; the next 1,435 to the
second, and so forth. Column and sample identities come from `outcomes.csv` and
`sample_ids.json`. Class sums use predicted `log10(intensity + 1)`; ratios use
`log10(intensity_A / intensity_B)` after exact inverse-pseudocount conversion.

```python
import csv, gzip, json
from pathlib import Path
import numpy as np

root = Path("result/sorghum_lipid_gwas/gwas")
samples = json.loads((root / "sample_ids.json").read_text())
with (root / "outcomes.csv").open() as f:
    outcomes = list(csv.DictReader(f))
with gzip.open(root / "predicted_scores/LIN_rrblup.f64.gz", "rb") as f:
    scores = np.frombuffer(f.read(), dtype="<f8").reshape(
        len(outcomes), len(samples)
    ).T  # samples x outcomes
```

These are the exact numeric inputs supplied to GWAS, including constant scores
whose scans were skipped. They are not source measurements or evidence that
target lipid prediction accuracy has been established.

## Full all-SNP association outputs

The **2,754 full association files total 25,078,866,323 bytes (23.4 GiB)** and
remain under:

```
/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1/lipid-gwas-v1/
```

`full_association_files.csv` indexes every file by scan, relative path, byte
count and its original MD5 integrity checksum. `remote_archive.json` records
the source run and source-manifest SHA256. These full files are **not** in Git,
and an HPC path is not a publicly accessible permanent data repository.
An external permanent deposit for the full all-SNP tables is still required
before claiming complete public data availability for the paper.

For the owner or another authorized HPC user, the retrieval script downloads
and verifies full tables. Choose a destination with sufficient free space:

```bash
python scripts/archive_sorghum_lipid_gwas.py fetch-full \
  --root result/sorghum_lipid_gwas/gwas \
  --output /path/to/large-disk/sorghum-full-gwas \
  --host ntanduk@login.hpc.ncsu.edu
```

Add `--kind sums` to retrieve the 306 sum-scan files only. An existing SSH
master can be selected using `--control-path /path/to/control.sock`.
The script checks free space and verifies retrieved file sizes and MD5s.
It never reruns predictions or GWAS.

## Rebuilding the archive

`scripts/archive_sorghum_lipid_gwas.py prepare-transfer` validates completed
batch metadata and writes an explicit file list that excludes full all-SNP
tables. Transfer only that list, together with the small transfer-design files;
then use its `pack` action locally. Packing verifies copied original output
MD5s and frozen run inputs, retains all hit rows, checks each scan's row count,
verifies all 18 score matrices and writes deterministic gzip files with
SHA256 checksums. Files are partitioned by model/condition to stay below the
regular Git individual-file limit.

`scripts/review_sorghum_lipid_gwas.py` creates the focused biological-ratio and
primary positional gene tables. `scripts/split_sorghum_lipid_gene_tables.py`
creates one complete CSV and readable table per reviewed phenotype. The
original source data and completed run remain unmodified.

The exact verified inputs to the focused gene review are also committed in
`result/sorghum_lipid_gwas/review_inputs/`. With the matching GFF3, the gene
tables can be regenerated without HPC access or refitting anything:

```bash
python scripts/review_sorghum_lipid_gwas.py review \
  --root result/sorghum_lipid_gwas/review_inputs \
  --output /path/to/new-review \
  --gff /path/to/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.62.gff3.gz

python scripts/split_sorghum_lipid_gene_tables.py \
  --root /path/to/new-review
```

The review refuses to overwrite an existing result directory.

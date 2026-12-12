# Moving from the regional maize pilot to all ten chromosomes

The previous PH/DTA experiments used only chromosome 1, bases 1–5,000,000.
They were regional transductive feasibility experiments. A whole-genome benchmark
must be a new experiment, not a relabeling of these results.

## Phosphorus audit

Wu et al. (2021), *G3*, [jkab059](https://doi.org/10.1093/g3journal/jkab059),
provide grain phosphorus measurements in [Table S1](https://doi.org/10.25387/g3.13644098).
The downloaded supplement contains 2,166 rows with phosphorus BLUPs, on an
untransformed concentration scale (micrograms per gram according to the paper).
It includes lines that were not in the paper's GWAS subset; that flag is not a
phenotype-quality exclusion in this audit.

Joining to the current identity-screened imputation cohort gives **1,455 Ames
source candidates and 168 Goodman target candidates**. Source matching uses
accession IDs; targets use inbred names with case/punctuation normalized. No fuzzy
alias matching is accepted. Duplicate joins and cross-panel shared phenotype
accessions/names are checked. Matching remains provisional and inherits the
previous sample-identity limitations.

| Panel | P vs height: Pearson r (n) | P vs DTA: Pearson r (n) |
|---|---|---|
| Ames | −0.064 (1,455) | −0.085 (1,455) |
| Goodman | −0.022 (168) | −0.003 (167) |

This is a less correlated endpoint than PH/DTA. It does not guarantee prediction
accuracy. Both cohorts' phosphorus outcomes come from the same study and BLUP
analysis, so this is not independent-environment validation. Target genotypes
also supply the imputation reference. Shared BLUP estimation and phenotype
processing must be disclosed in any report.

[Audit summary](results/maize_phosphorus_audit/summary.json) ·
[Sample joins](results/maize_phosphorus_audit/sample_matches.csv) ·
[Original supplement](results/maize_phosphorus_audit/Wu2021_TableS1.xlsx)

Reproduce only the phenotype audit (no fitting):
`python scripts/audit_maize_phosphorus.py` (requires openpyxl and scipy).

## Whole-genome input preparation and imputation

The new wrapper uses all ten AGPv4 chromosomes with nonoverlapping 5-Mb output
cores and 1-Mb flanks for imputation. Short terminal chunks get expanded flanks.
Chromosome lengths are B73 AGPv4, not v5. It does not select regions around known
genes. It retains the same 1,942 Ames/207 Goodman identity cohort, allowing PH,
DTA and phosphorus subsets to use the same genotype resource.

Run from the repository root yourself; these commands can be expensive:

```bash
conda activate predictotype
# If absent:
conda install -c conda-forge -c bioconda bcftools zstd

# Plan only: no VCF conversion or imputation
python scripts/maize_genomewide_imputation.py plan

# One-time sample-subset BCF conversion/indexing across all chromosomes
python scripts/maize_genomewide_imputation.py index

# Run buffered chunks sequentially, 4 threads and 8 GB Java heap per job
python scripts/maize_genomewide_imputation.py run --allow-target-reference
```

Java/Beagle defaults match the regional run. Original archives are never deleted.
Indexing writes additional BCFs; chunk outputs also consume substantial disk.
This is hundreds of Beagle jobs, not a five-minute scan. Run on a suitable machine;
paths and resources can be overridden with `--help`. No server work is initiated
by these scripts unless you explicitly execute them there with adjusted paths.

The index step reads each original file once and selects the identity-screened
samples. Indexed regional reads avoid repeatedly decompressing full chromosomes.
No phasing/imputation is launched by `plan` or `index`.

### Legacy VCF header compatibility and retry

The public TASSEL Ames VCF contains malformed `##SAMPLE` metadata, nonstandard
PL declarations and missing contig declarations. The indexer now streams a
canonical **GT-only** VCF into bcftools with AGPv4 chromosome lengths. Positions,
REF/ALT, IDs, sample names and GT calls are retained; unused QUAL/FILTER/INFO,
likelihoods and library metadata are omitted from the derived index. Originals
are untouched. Non-nuclear records, if any, are skipped and counted in
`*.header_adapter.json`. Output sample order is checked before completion.

Retry `index` normally after a failure. Unmarked partial BCF/index files are
renamed with `.incomplete-<timestamp>` and preserved; successfully completed
matching indexes are reused. New BCFs are built under a partial name and marked
complete only after conversion, sample checking and indexing succeed. Logs are
saved as `indexed/*.index.log`.

In interactive zsh, pasted `#` comment lines can cause `command not found: #`.
Use these commands without comment lines; `&&` prevents imputation after a
failed indexing step:

```bash
conda activate predictotype
python scripts/maize_genomewide_imputation.py index && python scripts/maize_genomewide_imputation.py run --allow-target-reference
```

The adapter was checked on synthetic legacy headers and 100 real sites from
each input panel; full indexing/imputation was not executed by the assistant.

Successful chunks can be resumed. Existing partial chunks are reported as failed
and must be inspected/moved aside before retrying; nothing is silently overwritten.
`chunk_status.csv` reports errors, including insufficient compatible anchors. No
whole-genome completion is claimed if any chunk fails. `core_vcfs.txt` is produced
only after all chunks complete; it lists nonoverlapping imputed cores in genomic
order. Buffered reference/validation files remain available for QC and export.

## Quality and downstream scope

This reuses the regional pilot settings, including the approximate uniform map.
It does not fix the weak minor-allele accuracy observed in the earlier pilot.
Every chunk performs masked-observed-anchor validation; this is not truth at
previously untyped Ames sites. Sparse chunks can fail. Review accuracy and DR2
across chromosomes before modeling; high DR2 alone is not empirical validation.

The wrapper prepares imputation outputs only. **Genome-wide prediction matrices,
training-only LD pruning, the proposed roughly 50,000-SNP panel and genome-wide
GWAS are not yet run or produced.** Their final marker counts depend on actual
quality/coverage. Do not use the existing chromosome-1-only GWAS wrapper on a
whole-genome panel; it has a regional kinship design. Whole-genome scans need
appropriate chromosome-specific relatedness handling.

Known genes such as ZCN8 are possible follow-up checks, not selection targets or
promised hits. A 50k prediction panel is not equivalent to a dense fine-mapping scan.

# Predictotype manuscript draft

The [figure workspace](FIGURES.md) contains `scripts/`, `data/figures/` and
`results/figures/` for the updated monochrome prediction plots and combined
Manhattan figures. These are rendered from archived numerical results only.

Open predictotype.tex in Overleaf with this entire manuscript directory.
It uses the supplied sn-jnl class and sn-nature bibliography style.
The original sn-article.tex remains the untouched example template.
Only Methods and Results are drafted. No abstract, introduction or discussion
has been written. The title and sole author are provisional.

The narrative uses checked completed results. It excludes stacking and superseded regional maize experiments.
The five additional maize traits have completed, and their checked results and
resource measurements are included.
Completed Ames-to-NAM flowering prediction and NAM/landrace predicted-score
associations are included with reproducible numerical tables. NAM evaluation
excludes one IBM-labelled line, leaving 3,847 NAM lines. Landrace published-gene
overlap is descriptive and does not substitute for unavailable measured target DTA.
The weak regional landrace imputation results are reported explicitly.
The NAM and landrace phosphorus pipelines have completed and are archived
separately, pending incorporation into the manuscript. A further 17-trait
NAM/landrace batch has completed. The Methods and Results now incorporate the
focused GY/SY/SACC/Zn/Fe candidate review and its PANTHER follow-up, with paper
references, candidate-count and evidence tables. Ten complete per-population
candidate CSV tables are indexed in `tables/maize_candidates/README.md`.
The other traits in the batch remain archived for subsequent biological review.
The original four-species benchmark is still one trait per species.
A four-species, three-trait comparison has not yet been completed.

Regenerate the numerical source tables from the repository root with
python3 scripts/export_manuscript_tables.py.
Regenerate the candidate supplement with
`python3 scripts/export_maize_candidate_tables.py`.
The full within-panel CSV records variability and missing initial LASSO runs.
Tables are rounded for presentation. New trait results must be reviewed before
adding them to the manuscript.

Compile from this directory with
latexmk -pdf -interaction=nonstopmode predictotype.tex

## Items to resolve before submission

- Final author list, affiliations, title and journal style.
- Expand dataset and software citations and version records.
- Resource measurements for all 45 new model fits are archived and summarized.
- No formal known-locus enrichment or complete retraining permutation test has run.
- No population-separated prediction sensitivity analysis has run.
- Three PCs and genomic kinship are already used in the score GWAS.
- NAM scans additionally use recorded family intercepts.
- Landrace gene cross-references retain one-to-many mappings. No enrichment test has run.
- Candidate hits are retrospective and include within-scan-only significance.
- The GWAS of genotype-derived scores is exploratory and dependent on model fitting.
- Source and target may retain relatives or aliases after ID exclusion.
- Goodman genotypes are used to impute Ames, making maize harmonization transductive.
- Previously estimated phenotype BLUPs may share estimation across panels.
- No missing plot placeholders are inserted. Figures will be added once finalized.

# Completed maize genome-wide extension

All 45 individual prediction tasks and five dependent GWAS/annotation jobs
completed successfully. Runs cover Zn, Fe, Mg, Mn and plant height (PH).
The phenotype joins and submitted job IDs are archived under
../maize_extension_inputs. Each trait folder contains prediction metrics,
target predictions, per-model fit runtime, GNU time measurements and a
resource summary. Slurm accounting is retained as a pipe-delimited file.

The gwas folders contain scan summaries, design, positional annotations and v5
gene cross-references. Complete genome-wide association tables remain on HPC at
/share/maize/ntanduk/imputation/Predictotype-maize-extension-v1/runs/TRAIT/gwas.
Nine predicted scores plus the observed phenotype were scanned. Primary
predicted-score correction covers nine models times retained markers within
each trait, not all traits together. Within-scan BH/FDR sets are also archived.
Associated SNP counts are not counts of independent loci or validated genes.

All elements use micrograms per gram. PH uses centimetres.
Maize coordinates remain AGPv4 after gene-ID cross-referencing.
Marker prediction panels differ slightly with source sample availability.
The harmonization uses Goodman genotypes to impute Ames, so it is transductive.
No target phenotypes were used to train prediction models.

Regenerate the manuscript numerical source tables using
python3 scripts/export_manuscript_tables.py from the repository root.

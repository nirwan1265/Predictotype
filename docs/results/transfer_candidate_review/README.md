# Prediction accuracy and biological candidates are separate outcomes

Recorded 10 December 2026. Models were fitted on 1001 Genomes accessions and
used to predict AtPoly accessions after genotype harmonization/imputation.
The subsequent GWAS maps these genotype-derived scores. It does not substitute
for GWAS of independently measured target phenotypes.

## Observed pattern

Some neural-network score scans nominate genes with relevant published biology,
even when those networks have modest held-out prediction accuracy. This is an
interesting hypothesis-generating observation. **It does not yet demonstrate
that neural networks discover true trait loci better than statistical or
machine-learning models.**

| Trait | Held-out prediction evidence | Neural-network candidates | What remains unproven |
|---|---|---|---|
| Leaf carbon isotope composition, δ¹³C | 40 measured targets: SVM r = 0.477, RMSE = 1.130; RNN r = 0.292, RMSE = 1.292; source-mean RMSE = 1.263 | RNN SNP overlaps NOGC1; another lies 1,076 bp from MIR824. The papers concern stomatal closure/development. | Effects of these variants on δ¹³C, causal gene assignment and independent replication |
| Stomatal density | 44 measured targets: XGBoost r = 0.399, RMSE = 18.357; RNN r = 0.288, RMSE = 21.860; DNN r = 0.173, RMSE = 29.610; source-mean RMSE = 20.050 | DNN/RNN SNPs lie near MYB16 and HDA6; a DNN SNP lies near CMT3. These genes have developmental/density evidence. | Whether nearby SNPs affect those genes, and whether their measured-trait associations replicate |

Full results for **all** algorithms, including unsuccessful biological leads,
are preserved in [δ¹³C prediction metrics](d13c_prediction_summary.csv),
[density prediction metrics](stomatal_density_prediction_summary.csv), and the
complete annotation tables linked below. These are one fixed external evaluation
per trait, not repeated-split estimates. Metric units differ across traits.
Input paths and hashes are in [provenance.json](provenance.json).

The relevant gene-level evidence is documented in the
[δ¹³C literature review](../d13c_score_annotation/LITERATURE.md) and
[stomatal-density literature review](../stomatal_density_score_annotation/LITERATURE.md):
NOGC1 affects stomatal closure ([Joudoi et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3608778/));
miR824 regulates a stomatal developmental pathway
([Kutter et al., 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2002609/));
MYB16 misexpression alters density and patterning
([Yang et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8774054/));
HDA6 mutants have altered density
([Ali et al., 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13594222/));
CMT3 mutants change stomatal and epidermal cell density
([Tricker et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3733579/)).
These experiments did not test our associated SNPs.

## Why this can happen

A predictor can retain a trait-relevant genetic component while predicting total
phenotypic variation poorly. But it can also encode population structure,
correlated markers or fitting noise. Mapping the resulting score back to the
same genotypes can produce strong associations in either case. Relevant gene
annotations alone do not distinguish these explanations.

The density strict set contains 573 genes within ±10 kb. Looking through this
many genes can reveal familiar biology by chance. We have not tested enrichment
against a matched genomic background. Repeated hits across related traits or
models using the same samples are not independent replication. Neither smaller
p-values nor more hits is an accuracy metric.

The non-neural models also nominate relevant regions: for density, rrBLUP,
random forest and SVM share the SNP 19 bp from CAX3 and 7,041 bp from CPK13.
The literature links these genes to guard-cell physiology, not necessarily
stomatal development. Selectively counting only interesting neural hits would
give an unfair comparison.

## What would establish a stronger result?

1. Fix trait definitions, model controls, annotation windows and evaluation rules
   before examining the next trait's hits. Report all models and negative results.
2. Evaluate predictions on held-out measured outcomes using correlation and
   errors relative to the source-mean baseline. Do not use these labels to tune
   models and then present the same evaluation as untouched validation.
3. Test candidate variants with independently measured phenotypes in a sufficiently
   powered cohort. The original phenotype study supplied our training labels,
   so agreement with its GWAS is not independent replication.
4. Compare candidate recovery using a predefined literature/reference set and
   matched genomic backgrounds. A source-label permutation control would need
   to repeat fitting and score mapping, while respecting relatedness/structure;
   simply shuffling finished predictions does not validate the pipeline.

These are proposed checks, not completed analyses. No causal discovery or
neural-network superiority is claimed in the current results.

## Next experiment

[Stomatal size (AraPheno 750)](../../ARABIDOPSIS_STOMATAL_SIZE.md) is prepared
with source-only QC/LD and the same nine models. It is absent from the downloaded
AtPoly phenotype file, but separate measurements exist for 44 targets in AraPheno.
Those provide evaluation; the remaining 150 receive estimates only. Size and
density come from the same study, so this extends the phenotype comparison rather
than providing an independent cohort replication. Prediction fitting has since
completed: [all size metrics](../stomatal_size_transfer/prediction_summary.csv)
are saved. [Score GWAS and annotation are also complete](../stomatal_size_score_annotation/REVIEW.md).
The [three-trait comparison](../stomatal_transfer/README.md) includes measured
phenotype correlations, prediction figures and all-model Manhattan plots.

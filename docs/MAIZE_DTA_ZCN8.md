# Cross-panel prediction of maize flowering time recovers a signal near *ZCN8*

*Manuscript draft · Ames to Goodman · Days to anthesis*

## Abstract

We asked whether genomic models trained in one maize diversity panel retained associations with established flowering-time loci when applied to a second panel. We trained nine models on 1,942 Ames lines using 85,891 markers and predicted days to anthesis (DTA) for 207 Goodman lines. Among 206 lines with recorded DTA, ridge-regression best linear unbiased prediction (rrBLUP) achieved the highest correlation with observed values (*r* = 0.898) and the lowest root mean squared error (4.70 days). In contrast, the strongest shared marker association across predicted outcomes occurred in LASSO, elastic net and XGBoost. All three ranked the same chromosome 8 SNP, 3,104 bp upstream of *ZCN8*, first genome-wide. The C allele was associated with earlier anthesis in all nine prediction models and in the recorded phenotype. The observed association was nominal (*P* = 0.00226) and did not survive genome-wide correction. These results distinguish two properties of a genomic predictor: how accurately it ranks individuals and how strongly its predictions reflect variation at a particular locus.

## Results

### Prediction accuracy across maize diversity panels

All nine models improved upon the Ames mean as a predictor of Goodman flowering time (Table 1). Relative to that baseline, rrBLUP reduced RMSE from 9.79 to 4.70 days, a 52% reduction. The deep neural network ranked second by correlation but had a larger RMSE than six other fitted models. The recurrent neural network had the smallest absolute mean bias and an MAE within 0.02 days of rrBLUP. All models predicted earlier anthesis on average than was recorded in Goodman. Thus, strong agreement in the ranking of lines coexisted with a systematic shift in predicted flowering dates.

**Table 1.** Prediction of Goodman DTA from Ames genotypes and phenotypes. Each model was evaluated on the same 206 lines. Errors and bias are in days. Bias is predicted minus observed DTA. The constant baseline has no defined correlation.

| Model | Pearson *r* | RMSE | MAE | Bias |
|---|---:|---:|---:|---:|
| rrBLUP | 0.898 | 4.70 | 4.10 | −2.90 |
| DNN | 0.869 | 5.95 | 5.02 | −4.29 |
| Elastic net | 0.866 | 5.29 | 4.58 | −2.92 |
| LASSO | 0.865 | 5.32 | 4.60 | −2.96 |
| RNN | 0.847 | 5.01 | 4.11 | −1.28 |
| Random forest | 0.844 | 6.08 | 5.29 | −4.53 |
| XGBoost | 0.840 | 5.37 | 4.43 | −3.67 |
| CNN | 0.819 | 5.83 | 4.92 | −3.37 |
| SVM | 0.815 | 6.64 | 5.77 | −4.67 |
| Ames mean | — | 9.79 | 8.20 | −6.65 |

### Three predictors shared a lead association upstream of *ZCN8*

The scan of recorded Goodman DTA identified one genome-wide significant marker, chromosome 2 position 149,353,663 (*P* = 1.15 × 10⁻⁷), within *Zm00001d004931*. Across the nine predicted outcomes, nine model–marker associations passed the joint Bonferroni threshold. Random forest accounted for six. Each of LASSO, elastic net and XGBoost contributed one, and in all three cases the lead marker was **8:126885347:A:C** (B73 AGPv4). These three associations therefore represent one genomic position.

The chromosome 8 marker was an observed genotyping-by-sequencing anchor in the Ames panel, with a minor allele frequency of 0.466 and Beagle DR² of 1.00. It lay 3,104 bp beyond the higher-coordinate boundary of the minus-strand *ZCN8* gene (AGPv4 positions 126,880,729–126,882,243). This places the SNP on the upstream side of the annotated gene. The distance is measured from the gene boundary, without assigning a particular transcription start site or regulatory element.

**Table 2.** Association of the chromosome 8 marker with recorded and predicted DTA in Goodman. Estimates are days per additional copy of C relative to A under an additive mixed model. For predicted outcomes, the coefficient describes the model score. Adjusted probabilities account for 85,798 tests for recorded DTA and 772,182 tests across the nine predicted outcomes.

| Outcome | Estimate | SE | Raw *P* | Adjusted *P* |
|---|---:|---:|---:|---:|
| Recorded DTA | −1.154 | 0.373 | 0.00226 | 1.000 |
| XGBoost | −1.428 | 0.189 | 1.35 × 10⁻¹² | 1.04 × 10⁻⁶ |
| LASSO | −2.010 | 0.285 | 2.68 × 10⁻¹¹ | 2.07 × 10⁻⁵ |
| Elastic net | −1.981 | 0.284 | 4.09 × 10⁻¹¹ | 3.16 × 10⁻⁵ |
| rrBLUP | −1.502 | 0.276 | 1.48 × 10⁻⁷ | 0.114 |
| Random forest | −0.503 | 0.116 | 2.21 × 10⁻⁵ | 1.000 |
| DNN | −1.150 | 0.278 | 5.36 × 10⁻⁵ | 1.000 |
| CNN | −1.232 | 0.342 | 4.01 × 10⁻⁴ | 1.000 |
| SVM | −0.228 | 0.105 | 0.0301 | 1.000 |
| RNN | −0.751 | 0.360 | 0.0381 | 1.000 |

The estimated direction was consistent across all ten outcomes. The estimated difference in recorded DTA was −1.15 days per C allele, with an approximate 95% confidence interval of −1.89 to −0.42 days before accounting for marker selection or multiple testing. LASSO and elastic net yielded larger absolute coefficients, close to two days per allele. XGBoost yielded a smaller coefficient than either penalized regression but a smaller standard error, producing the lowest nominal *P* value. The rrBLUP association passed Bonferroni correction within its own scan (adjusted *P* = 0.0127) but fell short after correction across all prediction models.

**Table 3.** Positional candidates within 25 kb of the shared lead SNP. The v5 column gives gene cross-references. All coordinates and distances use AGPv4.

| AGPv4 gene | B73 v5 counterpart(s) | Distance | Interpretation |
|---|---|---:|---|
| Zm00001d010753 | Zm00001eb353260, Zm00001eb353270 | 1,174 bp | Closest annotated gene |
| Zm00001d010752 | Zm00001eb353250 | 3,104 bp | *ZCN8*, established floral activator |
| Zm00001d010754 | Zm00001eb353260, Zm00001eb353270 | 3,129 bp | Additional positional candidate |

## Discussion

### Published evidence places the signal in a known flowering-time region

The strongest reason to prioritize *ZCN8* is its experimental and genetic history. Meng et al. (2011) established its role as a floral activator and linked its expression to photoperiod sensitivity. Guo et al. (2018) subsequently showed that cis-regulatory variation at *ZCN8* contributed to flowering-time adaptation in maize. These findings make an upstream association biologically plausible. The present analysis does not establish that the focal SNP alters *ZCN8* expression, and a different annotated gene lies closer to the marker.

The Ames panel provides a particularly informative published comparison. Li et al. (2016) analyzed 1,745 Ames inbreds alongside two nested association mapping populations. They reported a flowering-time association approximately **3.2 kb downstream of *ZCN8*** in Ames, with a bootstrap posterior probability of 0.97. Our Goodman prediction signal lies **3.104 kb upstream** under AGPv4 annotation. The similar distances alone cannot identify a shared variant. Establishing marker equivalence or linkage would require harmonized coordinates, alleles and local haplotypes. The published result supports the region, and possible overlap with our Ames training material limits its independence. We used this published comparison without conducting a new Ames GWAS.

### Predictive accuracy and locus recovery address different questions

The model with the lowest prediction error, rrBLUP, did not generate the strongest association at *ZCN8*. Conversely, XGBoost ranked seventh by correlation yet produced the smallest marker-level *P* value at this locus. One possible explanation is that models distribute predictive weight differently across linked markers and the rest of the genome. A marker correlated with a model score may also tag ancestry or a nearby haplotype. These analyses cannot distinguish direct use of the marker from indirect association through correlated predictors.

The distinction matters because each predicted phenotype was constructed from the same Goodman genotypes subsequently used in its association scan. A strong association can arise from the fitted prediction function itself. The three models also share training data, and LASSO and elastic net are closely related estimators. Agreement among their results does not constitute three independent replications. Multiplicity correction controls the reporting threshold but cannot remove this dependence or propagate model-fitting uncertainty. The direction of association in recorded Goodman DTA adds biological context, although the marker was examined after inspecting prediction results. The defensible conclusion is that cross-panel predictions retained a recognizable flowering-time signal near *ZCN8*. Increased discovery power, causal action of the SNP and independent replication remain unestablished.

## Materials and methods

### Cohorts and genotype harmonization

We used days-to-anthesis estimates from the Ames and association-panel records in the Peiffer et al. (2014) BLUP workbook. The cohort was inherited from the plant-height sample identity audit. Accession and library matching, overlap screening and genotype concordance checks yielded 1,942 Ames and 207 Goodman lines. Models received only Ames DTA during fitting. Predictions were generated for all Goodman lines, of which 206 had usable DTA. Recorded outcomes here refer to published phenotype estimates, rather than raw plot measurements.

Sparse Ames genotypes were imputed with Beagle using Goodman genotypes as the dense reference. This is a transductive design because target genotypes informed source imputation. Goodman phenotype values were withheld. We combined nonoverlapping cores from 417 of 426 planned intervals across ten chromosomes, covering 97.86% of the reference span. Nine intervals lacked adequate anchors. Across 9,647 masked anchor sites, hard-call concordance was 93.09% and mean site-level dosage R² was 0.589 among 9,502 evaluable sites. Median estimated DR² at previously untyped sites was 0.45. Masked-anchor concordance does not measure accuracy at previously untyped sites.

Of 4,959,405 sites, 963,797 passed DR² ≥ 0.80. We retained 942,205 variable markers with Ames minor allele frequency ≥ 0.01 and missingness ≤ 0.05. Within each chromosome, we traversed markers in coordinate order and removed a marker if its squared dosage correlation with any retained Ames marker in the preceding 50 kb exceeded 0.20. This yielded 85,891 predictors. Missing Goodman calls were filled with Ames marker means for prediction. Association scans instead used observed Goodman genotypes with target-specific QC and mean imputation.

### Prediction and association analysis

All models used the same marker panel and seed 123. LASSO and elastic net used five-fold cross-validation within Ames to select the penalty, with elastic-net mixing parameter 0.5. Random forest and XGBoost used 500 trees or boosting rounds, respectively. XGBoost used depth 3 and learning rate 0.01. Support vector regression used a radial kernel. Neural networks used a 20% Ames validation subset, a maximum of 100 epochs, batch size 32, initial learning rate 0.001 and early stopping after 15 epochs without improvement. The CNN processed chromosomes separately. The RNN used a single LSTM time step. Performance was assessed on one fixed cross-panel split.

For direct comparability, all association scans used the 206 Goodman lines with recorded DTA. We removed monomorphic markers and those with minor allele frequency below 1% or more than 5% missing calls, leaving 85,798 markers. We fitted a mixed model with an intercept, three genomic principal components and a random effect with covariance proportional to genomic kinship. Kinship and principal components were calculated from the same genome-wide Goodman marker panel, including the chromosome being tested. Variance components were estimated once per outcome with rrBLUP, followed by marker-wise generalized least-squares F tests. The Bonferroni thresholds were 5.83 × 10⁻⁷ for recorded DTA and 6.48 × 10⁻⁸ across predicted scores. We annotated genes within 25 kb of significant markers using the B73 AGPv4 Zm00001d.1 GFF3 and retained all MaizeGDB v4-to-v5 gene mappings.

## References

- Peiffer JA et al. (2014). [The genetic architecture of maize height](https://doi.org/10.1534/genetics.113.159152). *Genetics* 196, 1337–1356.
- Meng X, Muszynski MG, Danilevskaya ON (2011). [The FT-like ZCN8 gene functions as a floral activator and is involved in photoperiod sensitivity in maize](https://doi.org/10.1105/tpc.110.081406). *The Plant Cell* 23, 942–960.
- Li YX et al. (2016). [Identification of genetic variants associated with maize flowering time using an extremely large multi-genetic background population](https://doi.org/10.1111/tpj.13174). *The Plant Journal*.
- Guo L et al. (2018). [Stepwise cis-regulatory changes in ZCN8 contribute to maize flowering time adaptation](https://pmc.ncbi.nlm.nih.gov/articles/PMC6537595/). *Current Biology*.
- [NCBI Gene 100127519, ZCN8](https://www.ncbi.nlm.nih.gov/gene/100127519) and [MaizeGDB B73 v4-to-v5 cross-reference](https://download.maizegdb.org/Pan-genes/B73_gene_xref/B73v4_to_B73v5.tsv).

## Supporting records

[Sample matching](AMES_GOODMAN_SAMPLE_MATCHING.md) · [Concordance](AMES_GOODMAN_CONCORDANCE.md) · [Panel QC](results/maize_panel_417/summary.json) · [Prediction metrics](results/maize_dta_gwas/metrics.csv) · [All ten focal-marker estimates](results/maize_dta_gwas/zcn8_associations.csv) · [Scan summary](results/maize_dta_gwas/summary.csv) · [Candidate mappings](results/maize_dta_gwas/v5/predicted_primary_candidate_genes_with_v5.csv) · [Prediction code](../scripts/maize_dta_panel.R) · [Association code](../scripts/maize_dta_gwas.R)

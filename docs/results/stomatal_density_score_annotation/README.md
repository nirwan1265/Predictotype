# Stomatal-density predicted-score GWAS: gene annotation

Annotated 10 December 2026 from the completed **1001 Genomes → AtPoly** experiment.
Models were trained on 286 measured source accessions and predicted 194 AtPoly
accessions. These scans map the nine predicted scores, not the 44 held-out
measured target phenotypes. No prediction fitting or GWAS was rerun for annotation.

## Results

Each model tested 82,189 SNPs. The primary set uses Bonferroni-adjusted p < 0.05
across **9 × 82,189 = 739,701 tests** (raw p < approximately 6.75949e-8).
There are **120 model–SNP associations at 111 distinct SNPs**; 37 SNPs overlap
37 genes. The ±10 kb gene-body windows contain **573 distinct candidate genes**.
Twelve SNPs have no gene within that window; their nearest genes are retained
with an explicit outside-window label. These counts are not independent loci.

| Model | Within-model Bonferroni SNPs | Across-nine-model Bonferroni SNPs |
|---|---:|---:|
| rrblup | 5 | 1 |
| lasso | 4 | 1 |
| elastic_net | 0 | 0 |
| random_forest | 18 | 10 |
| xgboost | 2 | 0 |
| svm | 93 | 66 |
| dnn | 74 | 33 |
| cnn | 0 | 0 |
| rnn | 18 | 9 |

The [literature note](LITERATURE.md) distinguishes stomatal development/density
from guard-cell opening and closure. MYB16, HDA6 and CMT3 have relevant experimental
evidence, but all three are nearby candidates, not genes directly overlapped by
our SNPs. This is a curated review, not a systematic review of all 573 genes or
a pathway-enrichment analysis.

## Saved tables

| File | Contents |
|---|---|
| [all_models_significant_snps.csv](all_models_significant_snps.csv) | 111 distinct strict SNPs, model support, minimum raw p-value and positional summaries |
| [all_models_significant_snp_genes.csv](all_models_significant_snp_genes.csv) | 120 strict model–SNP hits expanded to genes; model-specific effects and raw/adjusted p-values retained |
| [all_models_overlapping_genes.csv](all_models_overlapping_genes.csv) | 37 genes directly overlapped by at least one strict hit |
| [all_models_candidate_genes.csv](all_models_candidate_genes.csv) | 573 genes within ±10 kb, with model and SNP support |
| [per_model_significant_snp_genes.csv](per_model_significant_snp_genes.csv) | Broader annotations for 214 within-model significant associations |
| [model_shared_snps.csv](model_shared_snps.csv) | Pairwise counts and lists of shared strict SNPs across models |
| [gwas_summary.csv](gwas_summary.csv) | Completed scan counts and status |
| [literature_evidence.csv](literature_evidence.csv) | 13 curated candidates, evidence categories, caveats and paper URLs |
| [provenance.json](provenance.json) | Exact input paths, SHA256 hashes, coordinate assumptions and counts |

Gene-summary `snps` fields include nearby hits as well as overlapping hits.
For exact direct overlaps use `gene_relation == "overlap"` in the expanded
SNP–gene table, or the table below. `minimum_distance_bp == 0` means overlap.
Distances are to the gene body, not the transcription start site. Feature labels
combine annotated transcripts and are not amino-acid consequence predictions.

## Same GFF3 and reproducible annotation

The GFF is `Arabidopsis_thaliana.TAIR10.62.gff3`, the same local annotation used
for δ¹³C. SHA256: `dd1e304a0b3fccb95f5f95ac990b4746ca751ab95e90960f4b40d1d029c96440`.
Coordinates are 1-based inclusive; ncRNA genes are retained. This follows the
Landadapt ±10 kb gene-body convention. TAIR10 compatibility of genotype positions
is assumed; this step performs no liftover or genomic REF verification.

From the repository root (Python standard library only):

```bash
python scripts/annotate_stomatal_density_gwas.py
```

Use `--gwas-dir`, `--gff`, `--window-bp` or `--output` for alternate inputs.
The script regenerates positional tables and provenance. Literature curation
and these Markdown notes are manually reviewed snapshots and must be revisited
if the scan or annotation changes.

## Direct overlaps

These are positional annotations, not confirmed stomatal-development genes.

| Gene ID | GFF name | Directly overlapping SNP | Models |
|---|---|---|---|
| AT1G02610 | AT1G02610 | 1:555448 | svm |
| AT1G04900 | AT1G04900 | 1:1386444 | svm |
| AT1G12790 | AT1G12790 | 1:4358903 | dnn |
| AT1G24330 | AT1G24330 | 1:8631765 | svm |
| AT1G29350 | AT1G29350 | 1:10268678 | dnn |
| AT1G31650 | ROPGEF14 | 1:11327077 | svm |
| AT1G34460 | CYCB1;5 | 1:12599920 | dnn |
| AT1G40390 | AT1G40390 | 1:15434387 | svm |
| AT1G44820 | AT1G44820 | 1:16928878 | svm |
| AT1G52615 | AT1G52615 | 1:19601707 | svm |
| AT1G69760 | AT1G69760 | 1:26240589 | dnn |
| AT2G03360 | AT2G03360 | 2:1022373 | svm |
| AT2G03830 | RGF8 | 2:1171698 | svm |
| AT2G21340 | AT2G21340 | 2:9135171 | svm |
| AT2G28380 | DRB2 | 2:12135648 | svm |
| AT2G30470 | HSI2 | 2:12985223 | dnn |
| AT2G31150 | AT2G31150 | 2:13273062 | svm |
| AT2G40090 | ATH9 | 2:16740184 | dnn |
| AT2G43710 | SSI2 | 2:18121086 | svm |
| AT3G14570 | GSL04 | 3:4895514 | svm |
| AT3G30320 | AT3G30320 | 3:11932156 | dnn |
| AT3G44660 | hda10 | 3:16215378 | svm |
| AT3G48850 | PHT3;2 | 3:18116116 | random_forest |
| AT4G11060 | MTSSB | 4:6755328 | svm |
| AT4G12440 | APT4 | 4:7378546 | svm |
| AT4G15010 | AT4G15010 | 4:8574112 | svm |
| AT4G15610 | AT4G15610 | 4:8910099 | dnn |
| AT4G27060 | TOR1 | 4:13584171 | svm |
| AT4G32350 | AT4G32350 | 4:15617834 | dnn; rnn |
| AT4G39955 | AT4G39955 | 4:18531061 | svm |
| AT5G09890 | AT5G09890 | 5:3087974 | rnn |
| AT5G15300 | AT5G15300 | 5:4969267 | dnn; rnn |
| AT5G16330 | AT5G16330 | 5:5346549 | random_forest |
| AT5G34871 | AT5G34871 | 5:13085538 | random_forest |
| AT5G42280 | AT5G42280 | 5:16907283 | random_forest |
| AT5G42890 | SCP2 | 5:17194644 | dnn |
| AT5G52420 | AT5G52420 | 5:21282254 | dnn |

## Interpretation

The score scans use target kinship and three genotype PCs with a separate null
fit per outcome and P3D-style GLS tests. However, outcomes were predicted from
genotypes, so mapping them back to genotypes is circular. P-values do not
incorporate prediction or imputation uncertainty. Shared hits across models
are not independent replication. No causal gene, molecular effect, or
independent measured-trait association is established by these annotations.

More hits do not mean a better prediction model: XGBoost had the highest held-out
correlation but zero strict hits, while DNN had 33 strict hits and weak held-out
prediction. Proximity and published gene function prioritize follow-up; they do
not validate the predicted-score association.

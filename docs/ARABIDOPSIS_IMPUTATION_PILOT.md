# Arabidopsis masked-panel imputation pilot

This is a technical feasibility experiment, not a phenotype prediction benchmark
or a completed cross-study validation. It uses the existing compatibility audit
and the local, dense 1001 Genomes BED/BIM/FAM. No LD pruning is performed.

## Run

From the repository root, in Terminal:

```bash
conda activate predictotype
mkdir -p "$HOME/Documents/software/beagle"
curl --fail --location --output "$HOME/Documents/software/beagle/beagle.27Feb25.75f.jar" \
  https://faculty.washington.edu/browning/beagle/beagle.27Feb25.75f.jar
python scripts/arabidopsis_imputation_pilot.py \
  --jar "$HOME/Documents/software/beagle/beagle.27Feb25.75f.jar"
```

Requires Python with NumPy (already in `predictotype`), Java 8 or newer, and the
specified Beagle 5.5 JAR. Java was found at
`/opt/homebrew/opt/openjdk/bin/java`; if it is not on your Terminal PATH, append
`--java /opt/homebrew/opt/openjdk/bin/java`. This workflow does not need TensorFlow,
reticulate, bcftools or a new Conda environment. If NumPy is missing from the chosen
Python environment, install it with `python -m pip install numpy`.

The default audit is `imputation-audit-20261209-160253` under the external
`1001_Genomes_Data` directory. Override with `--audit /absolute/audit/path`.
Results go in a new external `imputation-pilot-*` directory. Existing output
folders are never overwritten by preparation. `--prepare-only` creates inputs
without running Java. `--help` lists adjustable controls.

## Experiment design

- Exclude all 194 target FT10 IDs from the reference pool: 135 match the local
  FAM, leaving 1,000 eligible accessions. This does not resolve aliases or close
  genetic duplicates.
- Randomly hold out 100 eligible accessions with seed 123, leaving 900 reference
  accessions. No held-out genotype enters reference phasing or reference QC.
- Read chromosome 1, positions 1–3,000,000 directly from BED. Filter duplicate
  positions/non-biallelic nucleotide sites, then require reference MAF >= 0.01
  and reference missingness <= 0.05. No held-out MAF filter is applied.
- Retain only audit `direct_candidate` AtPoly marker positions in held-out input.
  These are observed **1001 genotypes at array sites**, not actual AtPoly calls.
  The experiment therefore tests the candidate array's coverage, not platform
  concordance or actual transfer between studies.
- Phase/impute missing reference calls using Beagle with the reference alone;
  then use that phased reference to impute the masked held-out samples.
- Score only non-anchor variants at positions 1,000,001–2,000,000. The surrounding
  sequence provides context. Hidden truth is saved separately and never passed
  to Beagle. This is an explicit holdout of untyped loci, not random missing cells.

The default controls are two threads, an 8 GB Java heap, `ne=10000`, and a uniform
1 cM/Mb map. The latter two are provisional settings, not estimated Arabidopsis
parameters. A biologically appropriate genetic map and broader validation are
needed before interpreting the pilot as production imputation quality. This
pilot does not tune controls against its held-out truth.

The input BED has no missing calls according to its earlier PLINK log. Its
upstream imputation history is unknown: masked values are **pseudo-truth**, not
independently validated sequence calls. Results can be optimistic if preprocessing
of the original file already used these accessions together.

## Alleles and assembly

Generated VCF files use PLINK A2 as provisional REF and A1 as ALT, identically for
reference, held-out anchors and hidden truth. The PR flag records that REF is not
verified against a FASTA. Missing genotypes remain missing; heterozygotes are
phased by Beagle rather than arbitrarily converted to homozygotes.

The [AtPoly source](https://easygwas.biochem.mpg.de/data/public/dataset/view/1/)
labels the dataset TAIR9. The
[Bioconductor TAIR9 reference description](https://www.bioconductor.org/packages/release/data/annotation/html/BSgenome.Athaliana.TAIR.TAIR9.html)
states TAIR10 is an annotation release on the same assembly. This supports
coordinate comparability but does not verify the provenance of the local BED.
Actual AtPoly imputation still requires allele/build confirmation and genotype
concordance checks; this internally aligned pilot does not establish them.

## Outputs and interpretation

- `settings.json`, `input_files.json`, `samples.csv`: controls, input file metadata,
  and sample membership.
- `commands.json`: exact commands and Beagle JAR SHA256; console and Beagle logs
  retain backend run information.
- `reference.unphased.vcf`, `reference.phased.vcf.gz`, `target.masked.vcf`,
  `imputed.vcf.gz`: intermediate and imputed genotypes.
- `hidden_truth.npz`, `hidden_sites.csv`: separate evaluation data.
- `accuracy_summary.json`: hard-call coverage/concordance, minor-allele-carrier
  concordance, dosage RMSE, mean per-site dosage r-squared and baseline scores.
- `per_variant_accuracy.csv`, `accuracy_by_reference_maf.csv`: site-level results
  and accuracy stratified by reference MAF. Constant truth or predicted dosages
  have undefined r-squared and are excluded from its mean; the denominator is
  reported. Minor-carrier concordance considers true carriers of the
  reference-defined minor allele, not just VCF ALT carriers.

High overall concordance alone is insufficient: common homozygotes can dominate
it. Compare dosage recovery and minority-genotype accuracy with the baselines.
A single region and split cannot establish genome-wide or cross-study performance.

To recompute accuracy after a completed run without rerunning Beagle:

```bash
python scripts/arabidopsis_imputation_pilot.py --score-only \
  --output /absolute/path/to/imputation-pilot-RUN
```

Synthetic verification (no real genotypes, imputation or model training):

```bash
python tests/check_imputation_pilot.py
```

## Methods references

- [Beagle 5.5 download and documentation](https://faculty.washington.edu/browning/beagle/beagle.html).
- [Arouisse et al.: imputation of 3 million SNPs in Arabidopsis RegMap](https://pubmed.ncbi.nlm.nih.gov/31856318/).

## Repeat with concordance-filtered anchors

After the cross-platform audit, run:

```bash
conda activate predictotype
python scripts/arabidopsis_filtered_anchor_pilot.py
```

Defaults point to the original `imputation-pilot-20261209-162832` and the
`cross-platform-concordance-20261209-205555` report. Existing Java and Beagle paths
are built in; override with `--java` or `--jar` if necessary. The JAR checksum must
match the original run. Other controls are copied from its recorded imputation
command. No new software installation is required.

The script selects `direct_candidate` SNPs with matches/paired calls >=0.99,
requiring all shared accessions to have paired calls. It does not flip alleles or
admit strand-ambiguous SNPs. Current data retain 76,066 anchors genome-wide, and
2,210 of the previous pilot's 3,455 anchors after its reference QC.

It copies and reuses the original phased reference and sample membership, then
filters the original masked input VCF. The exact original hidden truth and scoring
sites are reused: removed anchors are NOT added to the scoring denominator. The
135 concordance-calibration accessions must be disjoint from all pilot samples.
No phenotype values inform this filter.

Outputs are saved in a new external `imputation-filtered-anchors-*` directory:

- `accepted_anchors_genomewide.csv` and `accepted_anchor_ids.txt`: the selected
  anchor set, before the pilot's reference QC.
- `accepted_anchor_windows.csv`: retained counts for occupied 50 kb windows;
  unlisted windows contain no retained anchors.
- Original pilot accuracy files, new accuracy files, and `comparison.csv`.
- `matched_defined_r2.json`: an additional comparison restricted to sites with
  defined dosage r-squared in BOTH runs, avoiding different r-squared denominators.
- Settings, input checksums and exact commands for reproducibility.

The lower-density pilot may lose reconstruction accuracy even if the remaining
anchors are more reliable across platforms. This same-panel experiment tests
coverage reduction, not the effects of erroneous observed AtPoly genotypes. A
higher score is not guaranteed, and this remains a single-region feasibility test.

`--prepare-only` writes files without invoking Beagle. To rescore a completed run:

```bash
python scripts/arabidopsis_filtered_anchor_pilot.py --score-only \
  --output /absolute/path/to/imputation-filtered-anchors-RUN
```

Synthetic checks: `python tests/check_filtered_anchor_pilot.py`.

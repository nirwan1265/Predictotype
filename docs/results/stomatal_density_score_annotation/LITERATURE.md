# Stomatal-density score hits: biological evidence

Reviewed **10 December 2026**. This note concerns the strict across-nine-model
Bonferroni set: 111 distinct SNPs, 37 directly overlapped genes and 573 genes
within ±10 kb. See the [annotation methods and tables](README.md) and the
machine-readable [literature evidence table](literature_evidence.csv).

**Several nearby genes have experimentally demonstrated roles in stomatal
development or density.** Other candidates affect opening and closure of mature
stomata, which is a different phenotype. The distinction matters when interpreting
a prediction model trained on stomata per mm².

## Development and density candidates

Distances below are from SNP to the nearest boundary of the annotated gene body;
upstream/downstream follows gene strand. None of these three genes contains the
associated SNP.

| Candidate | Strict score hit; models | Position relative to candidate | Published experimental evidence |
|---|---|---|---|
| **MYB16 — AT5G15310** | 5:4,969,267; DNN, RNN | 5,404 bp upstream | Misexpression increases stomatal density and clustering, linking cuticle properties and asymmetric-division polarity. SPCH directly represses MYB16 in the early lineage. [Yang et al., Plant Cell, 2022 issue](https://pmc.ncbi.nlm.nih.gov/articles/PMC8774054/) |
| **HDA6 — AT5G63110** | 5:25,305,954; DNN, RNN | 9,552 bp downstream | hda6 mutants show reduced stomatal density. Genetic interactions with HDL support a role for chromatin regulation in epidermal development; effects may be broad rather than lineage-specific. [Ali et al., Nature Communications, 2026, Fig. 4f](https://pmc.ncbi.nlm.nih.gov/articles/PMC13594222/) |
| **CMT3 — AT1G69770** | 1:26,240,589; DNN | 7,529 bp downstream | cmt3 mutants have higher stomatal and epidermal cell densities under control conditions, but no significant increase in stomatal index. Thus density may change with general epidermal growth rather than a higher fraction of cells entering the lineage. [Tricker et al., J Exp Bot, 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3733579/) |

These are gene-level functional connections, not demonstrations that our SNPs
regulate those genes. The MYB16-region SNP actually overlaps **AT5G15300**, and
the CMT3-region SNP overlaps **AT1G69760**. The HDA6-region SNP is intergenic;
**LOB/AT5G63090** is nearer, at 2,562 bp. Other genes in each window remain
possible explanations. No LD-based fine mapping or regulatory-link test was
performed.

## Guard-cell physiology: relevant, but different from development

| Candidate | SNP; models | Distance | What the papers establish |
|---|---|---:|---|
| **CAX3 — AT3G51860** | 3:19,242,932; rrBLUP, random forest, SVM | **19 bp downstream** | Calcium/proton exchange affects guard-cell pH, ion balance and opening responses. [Cho et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3490596/); [Hocking et al., 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5853972/) |
| **CPK13 — AT3G51850** | Same SNP and models as CAX3 | 7,041 bp downstream | Inhibits KAT1/KAT2 potassium channels and reduces stomatal opening. [Ronzier et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4149717/) |
| **AHA1/HA1/OST2 — AT2G18960** | 2:8,219,870; SVM | 1,644 bp upstream | Proton-pump activity promotes blue-light opening; constitutive activation impairs ABA-mediated closure. [Merlot et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17557075/); [Yamauchi et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4972258/) |
| **NRT1.1/CHL1 — AT1G12110** | 1:4,113,013; DNN | 3,412 bp downstream | Nitrate transport contributes to opening. The study explicitly found no difference in stomatal density or distribution between mutant and wild type. [Guo et al., 2003](https://pmc.ncbi.nlm.nih.gov/articles/PMC143464/) |
| **DOR — AT2G31470** | 2:13,411,491; DNN | 2,771 bp upstream | Negatively regulates ABA-induced closure under drought. [Zhang et al., 2008](https://pubmed.ncbi.nlm.nih.gov/18835996/) |
| **DTX35 — AT4G25640** | 4:13,071,727; SVM | 4,717 bp downstream | Tonoplast chloride transport contributes to turgor and stomatal opening. [Two tonoplast MATE proteins…, 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5347570/) |

The CAX3 proximity is particularly interesting for follow-up, but the SNP's
19 bp distance does not establish a regulatory effect. CAX3 and CPK13 are
alternative candidates around **one shared SNP**, not two independent hits.
None of the papers above establishes that our associated variant changes
stomatal density.

## Direct overlaps and identity checks

The strongest developmental literature matches above are nearby genes. Two
directly overlapped genes have relevant general cellular functions, but the
papers checked do not establish a stomatal-density mechanism:

| Gene | Direct hit | Assessment |
|---|---|---|
| **ROPGEF14 — AT1G31650** | 1:11,327,077; SVM; CDS/exon overlap | GEF14 activates ROP6 in osmotic signaling, supported by root epidermal experiments. This is an indirect connection rather than a demonstrated stomatal-development phenotype. A second SNP at 1:11,318,267 is 7,984 bp away, not intragenic. [GEF14 osmotic-signaling study, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12019552/) |
| **TOR1/SPR2 — AT4G27060** | 4:13,584,171; SVM; gene-body overlap | This is the microtubule-associated SPIRAL2 protein involved in anisotropic growth, **not the TOR kinase**. General cell-shape function does not prove control of stomatal density. [SPIRAL2 study, 2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC535826/) |

Two further name distinctions prevent misleading literature assignments:

- **HDA10/AT3G44660**, directly overlapped by 3:16,215,378, is a different gene
  from **HDA6/AT5G63110**. The HDA6 experimental evidence cannot be transferred
  to HDA10 merely because both are histone deacetylases.
- **HAG1/GCN5/AT3G54610**, 4,095 bp from 3:20,209,311, must not be confused
  with **HAG1/MYB28** mentioned in a stomatal-lineage single-cell study. That
  mention concerns a different gene and is not evidence for our GCN5 candidate.
  [Single-cell study, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8054824/)

The [complete direct-overlap table](README.md#direct-overlaps) retains all 37
genes, including unnamed and noncoding genes. Absence from this curated note
means no specific claim was made here, not that a gene has been proven unrelated
to stomatal biology. This was a targeted literature review, not an exhaustive
review of every candidate.

## Relationship to the original phenotype study

Our SVM SNP **4:8,574,112** overlaps **AT4G15010** and lies 4,241 bp from
**AT4G14990**. Dittberner et al. reported **stomatal-size**, not density,
associations at 4:8,567,936 and 4:8,568,437 in AT4G14990. Their study did not
identify Bonferroni-significant stomatal-density associations. Our SNP differs
from those reported SNPs by 6,176 and 5,675 bp, respectively. Without an LD test,
this is only regional proximity to a different-trait result. The source labels
also come from that study, so this is not independent replication.
[Dittberner et al., Molecular Ecology, 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611081/)

## What these results support

The annotations provide biologically plausible candidates for follow-up,
especially MYB16, HDA6 and CMT3 for density/development, and the CAX3/CPK13
region for guard-cell physiology. They do **not** establish causal variants,
causal genes, pathway enrichment, or independent measured-trait associations.

All GWAS outcomes were genotype-derived predictions. Kinship adjustment and
Bonferroni correction do not remove that circularity or account for model and
imputation uncertainty. DNN's many score hits do not override its weak held-out
prediction performance. Agreement between DNN and RNN is not independent
replication because both use the same samples, genotypes and source labels.

With 573 positional candidates, finding some known stomatal genes may occur
without enrichment; no matched-background enrichment test was done. Useful
follow-up would test the nominated regions against independently measured
stomatal density and examine local LD, regulatory evidence and allele effects.

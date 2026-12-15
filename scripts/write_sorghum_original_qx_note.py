"""Build ordinary-Qx discussion tables from verified aggregate CSVs; no analysis."""
import csv
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'docs/results/sorghum_lipid_original_qx/review'
rows=list(csv.DictReader((P/'all_tests.csv').open()))
labels={'ordinary_qx':'Qx differentiation','BIO01':'Annual mean temperature','BIO06':'Coldest-month minimum temperature','aridity_index':'Aridity index (P/ET0)','BIO17':'Driest-quarter precipitation','BIO12':'Annual precipitation'}
def outcome(x):return x['trait'].removeprefix('Sum_').removeprefix('Ratio_').replace('__','/')
def qx_table(data):
 t='| Source trial | Lipid outcome | Qx | Empirical P | FDR q |\n|---|---|---:|---:|---:|\n'
 for x in data:t+=f"| {x['condition']} | {outcome(x)} | {float(x['statistic']):.2f} | {float(x['matched_snp_empirical_p']):.4f} | {float(x['q_bh_planned_264']):.5f} |\n"
 return t

def association_table(data):
 t='| Source trial | Lipid outcome | Test / climate variable | Ordinary GLS r | Empirical P | FDR q |\n|---|---|---|---:|---:|---:|\n'
 for x in data:
  r=f"{float(x['ordinary_gls_r']):+.3f}" if x['ordinary_gls_r'] else '—'
  t+=f"| {x['condition']} | {outcome(x)} | {labels[x['test']]} | {r} | {float(x['matched_snp_empirical_p']):.4f} | {float(x['q_bh_planned_264']):.5f} |\n"
 return t

sig=[x for x in rows if float(x['q_bh_planned_264'])<.05]
nom=[x for x in rows if float(x['matched_snp_empirical_p'])<.05 and float(x['q_bh_planned_264'])>=.05]
sums=[x for x in sig if x['test']=='ordinary_qx' and x['trait'].startswith('Sum_')]
ratios=[x for x in sig if x['test']=='ordinary_qx' and x['trait'].startswith('Ratio_')]
climate=[x for x in sig if x['test']!='ordinary_qx']
assert (len(sums),len(ratios),len(climate),len(nom))==(20,5,30,19)
intro='''We estimated additive SNP effects from SAP lipid phenotypes and combined them
with allele frequencies in Lasky sorghum landraces. The source sums are
**log10(sum of matched lipid-species SpATS-fitted intensities + 1)**, not a
separate genotype-BLUP table. CTL and LIN are modeled separately; these labels
identify the source trials, not treatments applied to the landraces. Ratios
use log10 intensity balances with the pseudocount removed before division.

The ordinary Berg–Coop Qx framework asks whether genetic scores differ among
geographic groups more than expected under drift and shared ancestry. Climate
association tests separately ask whether those scores align unusually strongly
with collection-site temperature or moisture. Qx itself does not identify a
climatic driver, a gene, or which population has the highest score.

We retained scores for 1,435 landraces and analyzed 1,271 accessions in 18
country strata with equal-site weighting. Of 44 planned outcomes, 43 were
eligible: CTL DGDG/MGDG had only three qualifying source loci, below the fixed
minimum of five. With 9,999 MAF-matched SNP resamples and BH correction across
264 planned tests, **55 tests pass FDR < 0.05: 20 lipid-sum Qx tests, five
ratio Qx tests and 30 climate associations**. A further **19 tests have
empirical P < 0.05 but do not pass FDR**. These are test counts, not independent
traits or biological replications.
'''
biology='''The LPC/PC result is biologically interesting in light of **Barnes et al.
(2022), including Rellán-Álvarez**, who identified maize **HPC1**, a
phospholipase A1, through linkage mapping and genome scans. That study linked
PC/LPC variation to highland adaptation and supported HPC1's metabolic role
with genome editing. [HPC1 paper](https://doi.org/10.1073/pnas.2100036119).

Our LPC/PC trait measures the reciprocal balance of PC/LPC. On a log scale,
`log10(LPC/PC) = -log10(PC/LPC)`, so reversing the ratio changes its sign but
not a Qx test based on squared differentiation when effects are correspondingly
negated. We therefore retain one ratio orientation rather than duplicate tests.
The two CTL/LIN LPC/PC results nominate this **lipid balance** for follow-up;
they do **not identify HPC1 or a sorghum HPC1 ortholog**, measure enzyme activity,
or demonstrate the maize mechanism in sorghum. CTL and LIN also share many
accessions, so these are not independent population replications.

PA/PC and DG/PC concern phospholipid/precursor balance and are reasonable
remodeling hypotheses, but their ratios cannot distinguish competing synthesis,
hydrolysis and turnover pathways. None of the ratio–climate tests passes FDR.
Thus the ratio findings concern geographic genetic differentiation, not proven
temperature- or moisture-driven changes in those balances.
'''
reading='''**Reading r:** ordinary GLS r is a covariance-adjusted association between
climate and lipid-score contrasts across geographic groups. Positive means
higher environmental values align with higher scores; negative means they
align with lower scores. It is not prediction accuracy against measured
Lasky lipids or an effect in concentration units. Smaller aridity index means
drier climate; a higher coldest-month minimum temperature means milder cold
months. No coldest-month temperature association passes FDR in this run.

For example, CTL TG scores align positively with annual temperature
(r = +0.509) and negatively with driest-quarter rainfall (r = −0.452).
Several LIN lipid scores align positively with moisture and negatively with
annual temperature. These are directions of genetic-score associations,
not causal responses to changing temperature or rainfall. Aridity and annual
rainfall are strongly correlated, so their tests are not independent evidence.
The FA sum contains the shared measured FA(22:1) species, not total fatty acids.
'''
limits='''**What the P and q values mean:** empirical P compares a statistic with matched
random SNP sets. The smallest possible value here is 0.0001; it is a simulation
resolution limit, not P = 0. FDR q additionally accounts for the 264 planned
tests, including skipped tests. The separate nominal-only table deliberately
excludes all FDR-significant rows. Berg and Coop reported unadjusted empirical
P values in their exploratory application, while explicitly noting that larger
screens may need multiplicity correction. We report both.
[Original Qx paper](https://doi.org/10.1371/journal.pgen.1004412).

This uses the ordinary Qx statistic, but is a **MAF-matched sorghum adaptation**,
not an exact replication of every matching factor in the original human study.
Imputation-status and background-selection B-value matching were unavailable;
source score loci use exploratory p<0.005 associations. Country strata,
imputation ascertainment, population structure and weak source predictability
remain limitations. CTL/LIN comparisons confound year, management, planting
date and sampling age. No measured Lasky lipids were used.

The earlier source-conditioned, end-to-end simulation analysis found no
FDR-significant primary tests. Both source conditioning and the neutral
comparison differ between analyses; the new findings are therefore
**sensitive to the method and null assumptions**, not confirmed adaptation.
The earlier summary has been replaced in the README, while its numerical
records remain available as an archived sensitivity analysis.
'''
sections=[('Lipid-sum Qx differentiation: FDR < 0.05',qx_table(sums)),('Lipid-ratio Qx differentiation: FDR < 0.05',qx_table(ratios)),('Climate associations: FDR < 0.05',association_table(climate)),('Nominal-only tests: empirical P < 0.05, FDR q ≥ 0.05',association_table(nom))]
text='# Sorghum lipid sums, ratios and geographic differentiation\n\n'+intro+'\n'
for title,tab in sections:text+='## '+title+'\n\n'+tab+'\n'
text+='## Biological context: LPC/PC and HPC1\n\n'+biology+'\n## Interpreting the climate associations\n\n'+reading+'\n## Evidence, corrections and limitations\n\n'+limits
text+='''
## Tables, methods and verification

- [All evaluated tests](all_tests.csv)
- [FDR-significant Qx tests](fdr05_qx.csv) and [climate tests](fdr05_climate.csv)
- [Nominal-only tests](nominal_only_tests.csv)
- [All nominal tests, including FDR-significant rows](nominal_tests.csv)
- [Verification](verification.json) and [HPC completion](complete.json)
- [Methods and phenotype provenance](../../../SORGHUM_LIPID_ORIGINAL_QX.md)
- [Archived source-conditioned sensitivity analysis](../../sorghum_lipid_moisture_ratios/review/README.md)

All 44 outcome checkpoints completed. Independent review checked 129 outcome
file hashes, empirical P values against stored null statistics and BH correction.
It did not independently rebuild the statistics from individual genotypes.
Private genotype, phenotype and location records remain outside this archive.
'''
(P/'README.md').write_text(text)
# Replace the previous presentation, retaining historic result files.
main=ROOT/'README.md';old=main.read_text();start=old.index('### D.3 Sorghum lipid ');end=old.index('<a id="section-e"></a>',start)
new='### D.3 Sorghum lipid sums, ratios and geographic differentiation\n\n'+intro+'\n'
new+='#### Lipid-ratio Qx results\n\n'+qx_table(ratios)+'\n'+biology+'\n'
for title,tab in (sections[0],sections[2],sections[3]):
 new+='<details>\n<summary><strong>'+title+'</strong></summary>\n\n'+tab+'\n</details>\n\n'
new+=reading+'\n'+limits+'\n[Full results, biological context and tables](docs/results/sorghum_lipid_original_qx/review/README.md) ·\n[All tests CSV](docs/results/sorghum_lipid_original_qx/review/all_tests.csv) ·\n[Nominal-only CSV](docs/results/sorghum_lipid_original_qx/review/nominal_only_tests.csv) ·\n[Methods and phenotype provenance](docs/SORGHUM_LIPID_ORIGINAL_QX.md)\n\n'
main.write_text(old[:start]+new+old[end:])
print('Built tables: 20 sums, 5 ratios, 30 climate associations, 19 nominal-only tests.')

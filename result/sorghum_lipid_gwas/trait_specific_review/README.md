# Trait-specific phospholipid candidate review

These are candidates near primary batch-wide Bonferroni hits from GWAS of **predicted Lasky landrace scores**, not measured landrace lipids. Functions come from the supplied annotation file; they do not establish biochemical activity in sorghum. Current outcomes are class sums and ratios, not individual molecular lipid species. Candidate distance is to the gene body; zero indicates overlap. Multiple model/ratio associations are dependent evidence.

| Gene | Supplied annotation | Specific supporting scan | Models | Nearest distance | Minimum scan p |
|---|---|---|---|---:|---:|
| SORBI_3009G014600 | Phospholipase A1 | CTL PC | XGBoost | 5,202 bp | 1.22e-22 |
| SORBI_3009G014600 | Phospholipase A1 | CTL LPC/PC | XGBoost | 7,496 bp | 7.46e-12 |
| SORBI_3001G008600 | NPC4-related family; gene name uncharacterized | LIN PC | LASSO, elastic net | overlap | 3.50e-28 |
| SORBI_3001G008600 | NPC4-related family | LIN DG/PC | LASSO, elastic net | overlap | 8.69e-16 |
| SORBI_3003G269800 | CRAL-TRIO domain-containing protein | LIN PC; PE | LASSO, elastic net | 1,997 bp; overlap | 2.00e-23; 9.77e-26 |
| SORBI_3003G269800 | CRAL-TRIO domain-containing protein | LIN PC/PE | elastic net | 7,706 bp | 9.60e-13 |
| SORBI_3006G214500 | LCAT-like 4 | LIN FA/PC | LASSO | 14,133 bp | 6.08e-16 |

Both components vary in all ratios shown above. Read `candidate_trait_model_support.csv` for all supporting contexts of the nine reviewed genes, including weaker pathway matches; `constant_component_ratio_support.csv` keeps excluded constant-component ratio contexts separate. Rebuild with `python3 scripts/review_sorghum_phospholipid_candidates.py`.

## Biological interpretation and references

- **PLA1 / PC–LPC:** Phospholipase A activity releases a fatty acid and a lysophospholipid. The matching PC and LPC/PC associations make SORBI_3009G014600 a particularly useful hypothesis. Its sorghum substrate preference and catalytic activity remain untested. See [plant phospholipases review](https://pmc.ncbi.nlm.nih.gov/articles/PMC3121997/) and [membrane lipid remodeling review](https://onlinelibrary.wiley.com/doi/full/10.1111/tpj.15273).
- **NPC4-related / PC–DG:** Plant nonspecific PLCs hydrolyze phospholipids to DG and a phosphorylated headgroup. This matches the LIN PC and DG/PC context of SORBI_3001G008600. The supplied family label is not proof of one-to-one orthology or equivalent activity. See [NPC4 biochemical and structural study](https://www.nature.com/articles/s41467-023-35915-4).
- **PC/PE / CRAL-TRIO:** SORBI_3003G269800 merits lipid-binding/trafficking follow-up because it associates with both sums and their ratio. CRAL-TRIO domains occur in lipid-binding proteins, but the domain does not establish PC/PE specificity, transfer activity or direct interconversion. See [an experimentally studied plant Sec14-domain protein](https://pmc.ncbi.nlm.nih.gov/articles/PMC7183190/), as family-level context only.
- **LCAT-like 4:** Arabidopsis At4g19860 was experimentally characterized as a calcium-independent PLA with preference for sn-2. Therefore SORBI_3006G214500 should not be called PLA1 merely because it has an LCAT-like annotation. Its FA/PC context is compatible with lipid hydrolysis, not validation of that mechanism. See [LCAT4 primary paper](https://febs.onlinelibrary.wiley.com/doi/10.1016/j.febslet.2011.12.034).
- **Avoid selecting by name alone:** The LPCAT-family candidate SORBI_3010G261500 has DG/MG/galactolipid ratio associations, not LPC/PC. The PE-synthesis annotation SORBI_3005G017200 has DG/galactolipid associations, not PE or PC/PE. They remain broader candidates. PC/LPC acyl editing itself is supported by [Arabidopsis LPCAT experiments](https://academic.oup.com/plphys/article/160/3/1530/6109585).

Class-intensity ratios describe relative predicted pools; they do not measure enzyme flux or demonstrate a direct PC-to-PE reaction. These are exploratory pathway-consistent candidates requiring independent measurements or functional validation.

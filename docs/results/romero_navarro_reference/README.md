# Published Romero Navarro flowering-associated gene reference

Supplied Supplementary Table 2 has 883 rows and 810 unique gene IDs.
Supplementary Table 3 has 881 rows and 806 unique gene IDs.
There are 611 shared IDs and 1,005 unique IDs in their union.
Multiple rows for a gene are retained in the source-table CSVs.
These are annotation interval tables with legacy GRMZM/other IDs,
not individual-accession flowering-time values. No per-gene p-values
are included in the two supplied workbooks.

The paper reports flowering-associated genes in these supplementary tables.
Its field phenotype analysis involved F1 testcross evaluations. The exact
female/male label of each workbook has not been independently established
from the workbook headers, so exports retain their supplied table numbers.

Official MaizeGDB cross-references yield v4 matches for 782 legacy IDs and
direct v5 matches for 753 IDs. These include one-to-many mappings.
Unmapped IDs remain in the table, with empty target fields.
The old start/end intervals are not converted or compared to our v4 SNP
positions. Source IDs are matched to official legacy/v3 cross-references.
This does not establish equivalence of all older annotation models.

Use published_genes_with_v4_v5.csv as the frozen reference list for subsequent
comparisons. Report mapping availability and marker coverage, collapse
associations into loci, and distinguish direct gene overlap from proximity.
A matching candidate gene or published locus is supporting biological
concordance, not an independent validation of a genotype-derived phenotype
or a substitute for prediction correlation/RMSE on measured targets.
Matched-null enrichment and training-process permutation analyses have not run.
Unmapped or untested genes must not automatically be called recovery failures.

Reproduce from the repository root with
Rscript --vanilla scripts/prepare_romero_reference.R
python3 scripts/map_romero_reference.py
The first script reads the two user-supplied Downloads workbooks. Their MD5s
and original paths are recorded in source_workbooks.csv. Official cross-reference
tables are archived under crossrefs and hashed in mapping_summary.json.

Sources
https://doi.org/10.1038/ng.3784
https://download.maizegdb.org/Pan-genes/B73_gene_xref/
https://hdl.handle.net/11529/10906

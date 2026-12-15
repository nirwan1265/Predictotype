# Complete sorghum lipid GWAS data archive

This directory contains numeric results for **all 2,754 planned scans**: 17
lipid sums and 136 unique log-ratios × two source trials × nine prediction
models, using 1,435 landraces and 217,316 QC markers. There are 2,560 successful
scans and 194 constant-score skips. The 12-ratio biological review in the parent
directory is a selected interpretation of this larger data archive.

| Data | File or directory |
|---|---|
| Every scan's result, status and hit counts | [gwas_summary.csv](gwas_summary.csv) |
| All **215,772 primary marker–scan associations** | [primary_hits/](primary_hits/) |
| All **2,409,393 within-scan FDR associations**, labeled secondary | [within_scan_fdr_hits/](within_scan_fdr_hits/) |
| Hit-file row counts, sizes and SHA256 | [hit_file_index.csv](hit_file_index.csv) |
| Exact 18 predicted-score matrices used in GWAS | [predicted_scores/](predicted_scores/) |
| Matrix dimensions, encoding and checksums | [predicted_score_index.csv](predicted_score_index.csv) |
| Outcome definitions and matrix column order | [outcomes.csv](outcomes.csv) |
| Target sample order | [sample_ids.json](sample_ids.json) |
| Shared marker coordinates/alleles | [markers.csv.gz](markers.csv.gz) |
| Original design and controls | [design.json](design.json), [manifest.json](manifest.json), [tasks.csv](tasks.csv) |
| Every batch's metadata and original file inventories | [batch_metadata/](batch_metadata/) |
| Exact code frozen for the completed run | [run_code/](run_code/) |
| Recorded batch time and peak-RAM logs | [resources/](resources/) |
| Export checks and checksums | [archive_complete.json](archive_complete.json) |

Hit counts include repeated markers from different models, outcomes and trials;
they are not counts of independent loci. Primary significance retains the
original correction over all 598,488,264 planned tests. Within-scan FDR results
are broader exploratory results and are not substituted for primary hits.

The **2,754 full all-SNP association files (23.4 GiB) are not in GitHub**.
They remain on the owner's HPC storage, indexed in
[full_association_files.csv](full_association_files.csv), with paths, sizes and
original MD5 checksums. [remote_archive.json](remote_archive.json) identifies
the source run. A permanent public data deposit for these full files is still
outstanding; a server path is not public data availability.

See [file formats, reading examples and the verified retrieval command](../../../docs/SORGHUM_LIPID_ARCHIVE.md).
These outcomes are genotype-derived predicted lipid scores, not measured
landrace lipid phenotypes. Source SAP lipid measurements and genotype matrices
are not included in this result archive.

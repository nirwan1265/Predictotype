# Predictotype manuscript

[Read the PDF](predictotype.pdf) · [Edit the main text](predictotype.tex) · [Edit the supplement](predictotype-supplement.tex) · [Figure guide](FIGURES.md)

The draft retains the supplied Springer Nature template and bibliography style. It contains the abstract, introduction, methods, results, discussion, key points, supplementary results and references. The previous draft and its figure instructions are preserved under `archive/initial/`. The figures under `results/benchmark/` belong to the current manuscript. Older plots under `results/figures/` belong to the earlier experiments.

## Rebuild

From the manuscript directory run `bash scripts/10_build.sh`. This uses R, ggplot2 (3.5 or newer), patchwork, scales, pdftools, Cairo, latexmk, BibTeX and pdfLaTeX. The tested R session is recorded in `results/benchmark/session.txt`. To update just the tables and figures, run `LC_ALL=en_US.UTF-8 Rscript scripts/08_render.R`. For TeX edits alone use `latexmk -pdf predictotype.tex`. The supplied PDFs allow compilation without R.

## Data and scope

The [panel–trait inventory](tables/supplement_panel_traits.csv) records the archived training and scored sample counts. Blank counts indicate unavailable metadata in the archived summaries or a count that does not apply. The [inventory script](scripts/07u_panel_inventory.py) can refresh it when the original result summaries are present.

The matched tables in `data/benchmark/` are a snapshot. The pooled, mean_fold, target_gwas, transfer, prediction_null and prediction_signal CSVs come from `docs/results/predictotype/` in the repository. The pilot comes from `docs/results/redundant16/summary.csv`. Calibration uses `docs/results/calib30/summary.csv` and the cluster file `calib30/report/pairs.csv`. The locus plots use full measured, rrBLUP and Predictotype P-value vectors for plant tasks 223 and 110 from `transfer16w/results/`. No individual genotypes or human-level outcomes are bundled.

The nine-method transfer analysis uses prediction.csv and scans.csv from docs/results/transfer_compare/. The original five-method summaries are retained for provenance. Script 01b excludes constant SVR and RKHS predictions for tasks 221, 231 and 233, including three numerically invalid correlations in the raw export. The matched comparisons cover 249 transfers and 199 plant scans. See [all models](results/benchmark/all_models.csv) and [excluded correlations](results/benchmark/excluded_correlations.csv). The four-method simulation comparison uses the same 90 pairs. The matched mean-FDR figure uses the held-out summaries under data/benchmark/matched_fdr/. To recompute thresholds from archived regional events, run Rscript scripts/implementation/matched_fdr/02_compare.R from this directory before rebuilding. This optional step requires data.table. Script 01_events.py uses cluster archives to regenerate those events. The calibration check reproduces all four sets of source-supported regional recovery counts, unmatched counts, mean FDR and null FWER. Neither human cis analyses nor simulated calibration are pooled with the plant scans. No cross-species fit is reported.

The GBLUP follow-up uses the [per-transfer GWAS results](results/real_gblup_benchmark/gwas_per_transfer.csv), [measured matches](results/real_gblup_benchmark/gwas_measured_matches.csv) and [distinct-region totals](results/real_gblup_benchmark/gwas_collapsed_regions.csv). The empirical recovery and independent selfing figures use these [matched results](results/real_gblup_benchmark/) and the [independent selfing results](results/independent_selfing/), respectively. The repository-level [real GBLUP workflow](../scripts/real_gblup_benchmark/) and [selfing workflow](../scripts/independent_selfing/) record how the reports were generated.

The source-only simulation comparison uses measured training scans. All repeated settings within one genome pair stay together in the bootstrap. Intervals are conditional on the saved cutoffs. The R scripts rebuild the analyses and figures from the supplied tables. Model training from raw cohorts requires separate inputs and a cluster environment. See `scripts/implementation/` for the fitter and selected workflow sources. Cluster drivers preserve their original module names and paths and are provided for provenance. They are not part of the manuscript build.

Before submission, complete the dataset-level attribution and accession inventory for the 26 panel identifiers, review the target-genotype imputation assumptions, and update the matched comparisons if more results are available. The manuscript does not claim independent discovery from a predicted-trait scan.

## Plant locus review

[All nine methods](data/benchmark/plant/reviewed_matches.csv) and [merged windows](data/benchmark/plant/reviewed_regions.csv) retain repeated traits and identify their shared intervals. [Predictotype matches](results/benchmark/plant_matches.csv) include phenotype r and target marker LD. Use measured_pos and predicted_pos for annotation. In rice the original GWAS coordinates are MSU6 and annotation coordinates are IRGSP-1.0. [Shortlist](results/benchmark/gene_shortlist.csv) gives the three closest gene records per significant measured lead for transfers with Predictotype r ≥ 0.60. Empty matching_models means no qualifying regional match. Missing LD means no matching Predictotype lead. The [TPS1 marker data](results/benchmark/tps1_markers.csv) use M16 for Predictotype. Task 227 targets Ath1001 and 226 targets AtPoly.

The scripts under scripts/implementation/plant require external archives and annotation resources for regeneration. The build uses the saved tables, including the rice marker crosswalk, and requires no cluster connection.

## Rice grain length and human expression

The rice grain-length figure uses the [TEJ pairwise LD table](data/benchmark/plant/tej_ld.csv) and [public expression measurements](data/benchmark/plant/grain_expression.csv). The LD table uses MSU6, while the plotted marker coordinates use IRGSP-1.0 from reviewed_matches.csv. In plant/genes.csv the measured_bp and predicted_bp fields are distances to the gene. To refresh, run scripts/implementation/plant/tej_ld.py from transfer_compare and save stdout to the LD table. Run scripts/implementation/plant/grain_expression.py from the repository root with the directory of supplementary files from [GSE343654](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE343654), [GSE331540](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE331540) and [GSE326035](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE326035). [NCBI Gene 9269151](https://www.ncbi.nlm.nih.gov/gene/9269151) supplies the alias.

[Human cis leads](data/benchmark/cis_leads.csv) are from scripts/implementation/cluster/cis_leads.py run under transfer_compare. Marker IDs and positions are local to the input map. The table includes significant leads from measured and Predictotype scans. See scans.csv for the five-method counts.

## Within-population mouse results

The within-population mouse figures cover 19 traits and nine models. [Figure inputs](data/benchmark/mouse/) include the matched summary, annotations, LD results and the HDL and ALP marker scans. [Script 07d](scripts/07d_mouse.R) reconstructs the two figures and exports the [nine-method totals](results/benchmark/mouse_totals.csv). The regional comparison includes only significant measured markers with verified GRCm39 coordinates. The gold lines locate the gene midpoints at this scale. Filled points identify the same SNP in every row of each column.

[Full trait results](results/mouse/summary.csv), [LD matches](results/mouse/LD_matches.csv), [recovery heatmap](results/mouse/mouse_recovery.pdf) and [correlation heatmap](results/mouse/mouse_correlation.pdf) accompany the main figures. See [mouse analysis notes](results/mouse/README.md) for the source files and the requirements for repeating the upstream scans. The manuscript rebuild needs only the bundled summaries and plot inputs.

## Mouse and fly transfer

[Supplementary animal benchmark](results/benchmark/07g_animals.pdf) compares the nine models on shared tests. [Supplementary ALP figure](results/benchmark/07f_alpl.pdf) shows reciprocal ALP scans. The [transfer archive](results/overnight301/README.md) contains the additional BXD contrasts, the physical map, [matched comparisons](results/overnight301/common.csv) and [chromosome 4 peaks](results/overnight301/alp_peaks.csv). The 828 model comparisons form a separate follow-up analysis. They do not change the main benchmark denominators.

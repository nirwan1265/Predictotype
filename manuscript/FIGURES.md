# Figure and script guide

Run [10_build.sh](scripts/10_build.sh) to rebuild all figures, tables and the PDF. Vector PDF and 180 dpi PNG copies are under [results/benchmark](results/benchmark/). The paper uses the vector versions.

| Figure | Plot | Source |
|---|---|---|
| 1 | Predictotype model schematic | TikZ source in [predictotype.tex](predictotype.tex) |
| 2 | [Prediction and target-only GWAS design](results/benchmark/01_design.pdf) | [04_design](scripts/04_design.R) |
| 3 | [Maize prediction and recovery with calibrated source support](results/benchmark/07q_maize_composite.pdf) | [07q_main_composites](scripts/07q_main_composites.R) |
| 4 | [Prediction and recovery in independent selfing simulations](results/benchmark/07p_selfing_recovery.pdf) | [07p_selfing_recovery](scripts/07p_selfing_recovery.R) |
| 5 | [Species by method](results/benchmark/03_species.pdf) | [05_prediction](scripts/05_prediction.R) |
| 6 | [Transfer correlations by species](results/benchmark/04_transfer.pdf) | [05_prediction](scripts/05_prediction.R) |
| 7 | [Matched GWAS leads, distinct regions and species counts](results/benchmark/07o_transfer_recovery.pdf) | [07o_transfer_recovery](scripts/07o_transfer_recovery.R) |
| 8 | [GW5 and DOG1 with target LD across the plant matches](results/benchmark/07t_ld_composite.pdf) | [07q_main_composites](scripts/07q_main_composites.R) |
| 9 | [Soybean protein and barley heading date](results/benchmark/crop_lead_recovery.pdf) | [07i_crop_recovery](scripts/07i_crop_recovery.R) |
| 10 | [Reciprocal ALP scans and LD](results/benchmark/07f_alpl.pdf) | [07g_transfer](scripts/07g_transfer.R) |
| S1 | [Pooled and mean-fold correlations](results/benchmark/02_within.pdf) | [05_prediction](scripts/05_prediction.R) |
| S2 | [Phenotype correlation and marker LD by lead](results/benchmark/07a_lead_ld.pdf) | [07a_leads](scripts/07a_leads.R) |
| S3 | [Rice grain length and expression](results/benchmark/07c_grain.pdf) | [07c_grain](scripts/07c_grain.R) |
| S4 | [Raffinose and TPS1](results/benchmark/07b_tps1.pdf) | [07b_tps1](scripts/07b_tps1.R) |
| S5 | [Animal prediction and GWAS recovery](results/benchmark/07g_animals.pdf) | [07g_transfer](scripts/07g_transfer.R) |
| S6 | [Mouse recovery across nine methods](results/benchmark/07d_mouse.pdf) | [07d_mouse](scripts/07d_mouse.R) |
| S7 | [Mouse HDL near Apoa2 and ALP near Alpl](results/benchmark/07e_mouse_loci.pdf) | [07d_mouse](scripts/07d_mouse.R) |
| S8 | [Fly startle response](results/startle/startle.pdf) | [figure](scripts/implementation/startle/figure.R) |
| S9 | [Calibrated regional calls](results/benchmark/06_calibration.pdf) | [06_simulation](scripts/06_simulation.R) |
| S10 | [Differences within 90 genome pairs](results/benchmark/06b_pairs.pdf) | [06b_pairs](scripts/06b_pairs.R) |
| S11 | [Simulated architectures](results/benchmark/05_simulation.pdf) | [06_simulation](scripts/06_simulation.R) |
| S12 | [Matched mean FDR](results/benchmark/06d_fdr.pdf) | [06d_fdr](scripts/06d_fdr.R) |
| S13 | [Original nine-method GWAS recovery](results/benchmark/06c_recovery.pdf) | [06c_recovery](scripts/06c_recovery.R) |

[Physical-coordinate ALP plot](results/overnight301/alpl_physical.pdf) uses [07h](scripts/07h_alpl_map.R). See the [additional ALP panels](results/overnight301/) for diet and sex comparisons.


[00](scripts/00_extract_loci.py) optionally refreshes the locus input from the original cluster archives. [01](scripts/01_validate.R) checks paired inputs and denominators. [02](scripts/02_summarize.R) computes descriptive summaries and [02b](scripts/02b_pairs.R) computes paired intervals. [03](scripts/03_theme.R) defines the supplied theme using current ggplot2 legend and line width arguments. Legends move below dense panels to avoid covering observations. [08](scripts/08_render.R) runs the R scripts in order. [09](scripts/09_verify.R) checks the completed PDF, TeX log and figure count.

The [model source](scripts/implementation/) keeps original module names so imports resolve. Legacy scripts with unnumbered names in this directory are only for the prior draft.

The [DGRP startle figure](results/startle/startle.pdf) compares both sexes across nine models. Run `Rscript scripts/implementation/startle/figure.R` from this directory to regenerate it from the [dense scan summaries](results/startle/README.md).

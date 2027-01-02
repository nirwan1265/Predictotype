# From manuscript/, run LC_ALL=en_US.UTF-8 Rscript scripts/08_render.R
source("scripts/02_summarize.R")
source("scripts/02b_pairs.R")
source("scripts/03_theme.R")
for(s in c("04_design","05_prediction","06_simulation","06b_pairs","06d_fdr","06c_recovery","07a_leads","07_loci","07b_tps1","07c_grain","07d_mouse","07g_transfer","07h_alpl_map","07i_crop_recovery","07o_transfer_recovery","07p_selfing_recovery","07q_main_composites")) source(paste0("scripts/",s,".R"))
writeLines(capture.output(sessionInfo()),file.path(dest,"session.txt"))

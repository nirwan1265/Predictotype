# From manuscript/, plot predictions and held-out causal-region recovery.
source("scripts/03_theme.R")
dest <- "results/benchmark"
local({
  input <- "results/independent_selfing"
  scores <- read.csv(file.path(input, "eight_model_prediction.csv"))
  recovery <- subset(read.csv(file.path(input, "eight_model_fdr.csv")), mode == "held_out")
  stopifnot(length(unique(scores$pair)) == 30, nrow(scores) == 960, nrow(recovery) == 16)
  means <- aggregate(r ~ model, scores, mean)
  models <- means$model[order(means$r, decreasing = TRUE)]
  labels <- c(WeightedGBLUP = "Weighted GBLUP", M1_LD_Major = "Nine-learner variant",
              Predictotype = "Predictotype", FixedSnpGBLUP = "Fixed-SNP GBLUP",
              LightGBM = "LightGBM", NoMajor = "Predictotype without Major",
              rrBLUP = "rrBLUP", BayesR = "BayesR")
  colors <- c(WeightedGBLUP = "#AA4499", M1_LD_Major = "#56B4E9",
              Predictotype = "#0072B2", FixedSnpGBLUP = "#D55E00",
              LightGBM = "#9D6800", NoMajor = "#606060", rrBLUP = "#252525",
              BayesR = "#117733")
  shapes <- c(WeightedGBLUP = 15, M1_LD_Major = 2, Predictotype = 18,
              FixedSnpGBLUP = 19, LightGBM = 8, NoMajor = 3, rrBLUP = 4, BayesR = 0)
  means$model <- factor(means$model, rev(models))
  recovery$model <- factor(recovery$model, models)
  recovery$budget <- factor(recovery$budget, c(.05, .1), c("5% target", "10% target"))
  compact <- theme(axis.title = element_text(size = 12), axis.text = element_text(size = 11),
                   strip.text = element_text(size = 11, face = "bold"))
  a <- ggplot(means, aes(r, model, color = model, shape = model)) +
    geom_segment(aes(x = 0, xend = r, yend = model), linewidth = 1) +
    geom_point(size = 3.5) +
    geom_text(aes(label = sprintf("%.3f", r)), nudge_x = .032, hjust = 0,
              size = 3.6, color = "black") +
    scale_y_discrete(labels = labels) +
    scale_x_continuous(breaks = seq(0, .6, .2), limits = c(0, .72),
                       expand = expansion(mult = 0)) +
    scale_color_manual(values = colors) + scale_shape_manual(values = shapes) +
    labs(title = "A   Prediction in 30 population pairs", x = "Mean transfer correlation",
         y = "Model") + plot_theme + clear + compact
  b <- ggplot(recovery, aes(100 * FDR, recovered, color = model, shape = model)) +
    geom_vline(data = data.frame(budget = factor(levels(recovery$budget), levels(recovery$budget)),
                               value = c(5, 10)),
               aes(xintercept = value), inherit.aes = FALSE,
               linetype = "dashed", color = "grey55", linewidth = .35) +
    geom_point(size = 2.9, stroke = 1.05) +
    facet_wrap(~budget, nrow = 1) +
    scale_color_manual(values = colors, labels = labels, guide = "none") +
    scale_shape_manual(values = shapes, labels = labels, guide = "none") +
    scale_x_continuous(breaks = seq(2, 10, 2), limits = c(1.5, 11)) +
    scale_y_continuous(breaks = seq(40, 120, 20), limits = c(30, 120)) +
    labs(title = "B   Causal-region recovery in 15 held-out pairs",
         x = "Achieved mean false discovery rate (%)", y = "Causal regions recovered") +
    plot_theme + compact
  draw(a + b + plot_layout(widths = c(1, 1.35)), "07p_selfing_recovery", 11.8, 4.5)
})

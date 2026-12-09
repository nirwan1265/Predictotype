# Plot committed CSV results only; no genotypes, model fitting or GWAS.
# From repository root: Rscript scripts/plot_benchmarks.R
library(ggplot2)

plot_theme <- theme_minimal(base_size = 24) +
  theme(
    plot.title = element_text(size = 24, face = "bold", hjust = 0.5, margin = margin(b = 10)),
    axis.title.x = element_text(size = 24, face = "bold"),
    axis.title.y = element_text(size = 24, face = "bold"),
    axis.text.x = element_text(size = 24, color = "black"),
    axis.text.y = element_text(size = 24, color = "black"),
    axis.line = element_line(color = "black"),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey95", linewidth = 0.25),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 24)
  )
strip_t <- theme(strip.text = element_text(size = 22, face = "bold"),
                 legend.key.width = grid::unit(3.5, "lines"))
NOTITLE <- theme(plot.title = element_blank(), plot.caption = element_blank())
TAG <- theme(plot.tag = element_text(size = 34, face = "bold"))

d <- read.csv("docs/results/benchmark_summary.csv", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(d[c("dataset", "selection", "model")]))
labels <- c(rrblup = "rrBLUP", svm = "SVR", random_forest = "Random forest",
            xgboost = "XGBoost", elastic_net = "Elastic net", lasso = "LASSO",
            rnn = "RNN (one-step LSTM)", dnn = "DNN", cnn = "CNN")
dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)

plot_one <- function(x, filename, selection_labels = FALSE) {
  stopifnot(all(x$successful_splits == 5), all(x$failed_splits == 0),
            all(is.finite(x$correlation_mean)), all(x$model %in% names(labels)))
  x$label <- unname(labels[x$model])
  if (selection_labels) x$label <- paste(x$label,
    ifelse(x$selection == "all", "(all SNPs)", "(GWAS SNPs)"))
  x <- x[order(x$correlation_mean, x$label), ]
  x$label <- factor(x$label, levels = x$label)
  x$family <- factor(x$family, levels = c("ML", "DL"))
  x$lo <- x$correlation_mean - x$correlation_sd
  x$hi <- x$correlation_mean + x$correlation_sd
  p <- ggplot(x, aes(x = correlation_mean, y = label, color = family)) +
    geom_segment(aes(x = lo, xend = hi, yend = label), linewidth = 1.2) +
    geom_point(size = 4.5) +
    geom_text(aes(x = hi + 0.025, label = sprintf("%.3f", correlation_mean)),
              hjust = 0, size = 6, show.legend = FALSE) +
    scale_color_manual(values = c(ML = "#0072B2", DL = "#D55E00"), drop = TRUE) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                       expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_discrete(expand = expansion(add = 0.6)) +
    labs(x = "Test Pearson correlation (higher is better)", y = NULL) +
    plot_theme + strip_t + NOTITLE +
    theme(plot.margin = margin(15, 25, 15, 15))
  height <- if (selection_labels) 6.5 else 9
  ggsave(file.path("docs/figures", paste0(filename, ".png")), p,
         width = 14, height = height, dpi = 180, bg = "white")
  ggsave(file.path("docs/figures", paste0(filename, ".pdf")), p,
         width = 14, height = height, bg = "white")
}
for (dataset in c("Maize", "Wheat", "Rice", "Arabidopsis"))
  plot_one(d[d$dataset == dataset & d$selection == "all", ],
           paste0(tolower(dataset), "_benchmark"))
plot_one(d[d$dataset == "Maize" & d$model %in% c("rrblup", "lasso"), ],
         "maize_gwas_comparison", selection_labels = TRUE)
message("Saved five separate experiments as PNG and PDF. No models were fitted.")

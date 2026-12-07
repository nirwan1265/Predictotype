# Plot saved results only. Does not load genotypes, fit models or run GWAS.
# Run from repository root: Rscript scripts/plot_benchmarks.R
d <- read.csv("docs/results/benchmark_summary.csv", stringsAsFactors = FALSE)
d <- d[d$selection == "all", ]
models <- c("rrblup", "svm", "random_forest", "xgboost", "elastic_net", "lasso", "rnn", "dnn", "cnn")
labels <- c("rrBLUP", "SVR (radial)", "Random forest", "XGBoost", "Elastic net", "LASSO", "LSTM (one step)", "DNN", "CNN")
draw <- function() {
  par(mfrow = c(1, 2), mar = c(4.5, 8.5, 4.5, 1.2), oma = c(3.2, 0, 2.3, 0),
      family = "sans", fg = "#25364A", col.axis = "#526273", col.lab = "#25364A")
  for (dataset in c("Maize", "Wheat")) {
    x <- d[d$dataset == dataset, ]; x <- x[match(models, x$model), ]
    ypos <- rev(seq_along(models))
    plot(NA, xlim = c(0.2, 0.9), ylim = c(0.5, 9.5), axes = FALSE,
         xlab = "Held-out Pearson correlation (higher is better)", ylab = "")
    abline(v = seq(0.2, 0.9, 0.1), col = "#E7ECF0", lwd = 1)
    axis(1, at = seq(0.2, 0.9, 0.1), tick = FALSE, cex.axis = 0.9)
    axis(2, at = ypos, labels = labels, las = 1, tick = FALSE, cex.axis = 0.95)
    color <- ifelse(models %in% c("dnn", "cnn", "rnn"), "#D37B32", "#247D91")
    ok <- is.finite(x$correlation_mean)
    segments(x$correlation_mean[ok] - x$correlation_sd[ok], ypos[ok],
             x$correlation_mean[ok] + x$correlation_sd[ok], ypos[ok],
             col = color[ok], lwd = 2.5)
    points(x$correlation_mean[ok], ypos[ok], pch = 21, bg = color[ok], col = "white", cex = 1.6)
    text(0.895, ypos[ok] + 0.23, sprintf("%.3f", x$correlation_mean[ok]),
         adj = 1, cex = 0.8, col = "#25364A")
    if (any(!ok)) text(0.53, ypos[!ok], "Not run across five splits", cex = 0.8, col = "#7D8791")
    title(main = if (dataset == "Maize") "Maize | flowering time" else "Wheat | grain yield, environment 1",
          cex.main = 1.05, line = 2.1)
    mtext(if (dataset == "Maize") "220 train / 56 test; ~2,524 QC-passing SNPs" else
      "479 train / 120 test; pre-imputed DArT markers", side = 3, line = 0.55, cex = 0.8)
  }
  mtext("Genomic prediction: two datasets, fixed model settings", outer = TRUE, side = 3,
        line = 0.5, cex = 1.25, font = 2)
  mtext("Dots: five-split means. Lines: +/- 1 SD, not confidence intervals. Seeds 123-127; repeated 80/20 holdouts.",
        outer = TRUE, side = 1, line = 0.7, cex = 0.8)
  mtext("Neural models reserve 20% of training for stopping. Wheat CNN uses column order, not a genomic map.",
        outer = TRUE, side = 1, line = 1.9, cex = 0.8)
}
dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)
png("docs/figures/benchmark_comparison.png", width = 2100, height = 1150, res = 170)
draw()
dev.off()
pdf("docs/figures/benchmark_comparison.pdf", width = 12.35, height = 6.76)
draw()
dev.off()

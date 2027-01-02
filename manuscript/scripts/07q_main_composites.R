# Run through 08_render.R, after the primary tables and regional scans are built.
source("scripts/03_theme.R")
dest <- "results/benchmark"
local({
  compact <- theme(axis.text = element_text(size = 12), axis.title = element_text(size = 13),
                   plot.title = element_text(size = 13), strip.text = element_text(size = 12),
                   plot.margin = margin(8, 9, 8, 9))
  no_legend <- theme(legend.position = "none")
  colors <- c(Predictotype = "#0072B2", LightGBM = "#9D6800",
              WeightedGBLUP = "#AA4499", rrBLUP = "#666666", FixedSnpGBLUP = "#D55E00")
  labels <- c(Predictotype = "Predictotype", LightGBM = "LightGBM",
              WeightedGBLUP = "Weighted GBLUP", rrBLUP = "rrBLUP",
              FixedSnpGBLUP = "Fixed-SNP GBLUP")

  accuracy <- subset(read.csv(file.path(dest, "simulation.csv")), setting == "Causal SNPs")
  accuracy$level <- factor(accuracy$level, levels = c(10, 50, 200, 500))
  a <- ggplot(accuracy, aes(level, r, color = model, shape = model, group = model)) +
    geom_line(linewidth = .85) + geom_point(size = 3) +
    scale_color_manual(values = colors) + scale_shape_manual(values = c(Predictotype = 16, rrBLUP = 1)) +
    labs(title = "A   Prediction accuracy", x = "Causal SNPs", y = "Mean target correlation") +
    compact + theme(legend.position = "bottom", legend.direction = "horizontal",
                    legend.text = element_text(size = 10), legend.background = element_blank())

  cal <- read.csv(file.path(dest, "calibrated.csv"))
  screens <- c("Source GWAS", "rrBLUP + support", "Predictotype", "Predictotype + support")
  selected <- cal[cal$level == "5%" & cal$label %in% screens, ]
  stopifnot(nrow(selected) == length(screens))
  selected$label <- factor(selected$label, rev(screens))
  calls <- rbind(transform(selected, n_calls = recovered, metric = "B   Causal recovery"),
                 transform(selected, n_calls = unmatched, metric = "C   Unmatched calls"))
  bc <- ggplot(calls, aes(n_calls, label, fill = label)) +
    geom_col(width = .65) + geom_text(aes(label = scales::comma(n_calls)), hjust = -.15, size = 3.9) +
    facet_wrap(~metric) +
    scale_fill_manual(values = c("Source GWAS" = "#777777", "rrBLUP + support" = "#999999",
                                 "Predictotype" = "#56B4E9", "Predictotype + support" = "#0072B2")) +
    scale_x_continuous(breaks = c(0, 5000, 10000, 15000), labels = c("0", "5k", "10k", "15k"),
                       limits = c(0, 22200), expand = expansion(mult = 0)) +
    labs(x = "Leads across signal scans", y = "Association screen") + compact + clear + no_legend
  draw((a | bc) + plot_layout(widths = c(1, 2.45)),
       "07q_maize_composite", 13.2, 4.8)

  cor_wide <- read.csv(file.path(dest, "transfer.csv"))
  order <- c("Predictotype", "rrBLUP", "RKHS", "LightGBM", "XGBoost", "SVR", "RF", "BayesB", "BayesCpi")
  cor <- do.call(rbind, lapply(order, function(k) {
    data.frame(species = cor_wide$species, model = k, r = cor_wide[[k]])
  }))
  cor$species <- factor(cor$species, c("rice", "maize", "Arabidopsis", "human"),
                         c("Rice\n(207)", "Maize\n(14)", "Arab.\n(13)", "Human\n(15)"))
  cor$model <- factor(cor$model, rev(order))
  cor$best <- cor$r == ave(cor$r, cor$species, FUN = max)
  heat <- ggplot(cor, aes(species, model, fill = r)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.3f", r), color = r < .28,
                  fontface = ifelse(best, "bold", "plain")), size = 3.8) +
    scale_colour_manual(values = c("black", "white")) +
    scale_fill_viridis_c(limits = c(0, .52)) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(labels = function(v) sub("BayesCpi", "BayesCπ", v, fixed = TRUE)) +
    labs(title = "A   Mean target correlation", x = NULL, y = "Model") +
    compact + no_legend + theme(panel.grid = element_blank(), axis.line = element_blank())

  folder <- "results/real_gblup_benchmark"
  overall <- read.csv(file.path(folder, "gwas_overall.csv"))
  distinct <- read.csv(file.path(folder, "gwas_collapsed_regions.csv"))
  scans <- subset(read.csv(file.path(folder, "gwas_per_transfer.csv")), model == "LightGBM")
  lgb_matches <- subset(read.csv(file.path(folder, "gwas_measured_matches.csv")),
                   model == "LightGBM" & region == "True")
  stopifnot(nrow(lgb_matches) == sum(scans$regional))
  bars <- rbind(data.frame(model = c(overall$model, "LightGBM"),
                            n = c(overall$regional, sum(scans$regional)), panel = "B   Matched leads"),
                data.frame(model = c(distinct$model, "LightGBM"),
                            n = c(distinct$recovered, length(unique(lgb_matches$region_id))),
                            panel = "C   Distinct regions"))
  bars$row <- match(bars$model, rev(names(labels)))
  stripes <- do.call(rbind, lapply(which(bars$model == "Predictotype"), function(i) {
    bar <- bars[i, ]
    step <- 1
    offset <- seq(-step, bar$n - step / 10, by = step)
    left <- pmax(0, offset)
    right <- pmin(bar$n, offset + step)
    data.frame(panel = bar$panel, x = left, xend = right,
               y = bar$row - .28 + .56 * (left - offset) / step,
               yend = bar$row - .28 + .56 * (right - offset) / step)
  }))
  recovery <- ggplot(bars, aes(n, row, fill = model)) +
    geom_col(orientation = "y", width = .58) +
    geom_segment(data = stripes, aes(x, y, xend = xend, yend = yend),
                 inherit.aes = FALSE, color = "white", linewidth = .3) +
    geom_text(aes(label = n), hjust = -.22, size = 4) +
    scale_fill_manual(values = colors) +
    scale_x_continuous(breaks = seq(0, 20, 5), limits = c(0, 22.5), expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = seq_along(labels), labels = unname(rev(labels))) +
    facet_wrap(~panel, nrow = 1) + labs(x = "Number recovered", y = "Model") + compact + clear
  draw((heat | recovery) + plot_layout(widths = c(1, 1.75)),
       "07s_transfer_composite", 13.3, 5.2)

  scan_style <- compact + theme(strip.text.y = element_text(size = 10))
  rice <- p2 + labs(title = "A   Rice seed width (GW5)") + scan_style
  arabidopsis <- p1 + labs(title = "B   Arabidopsis flowering (DOG1)") + scan_style
  hits <- read.csv(file.path(dest, "plant_matches.csv"))
  stopifnot(nrow(hits) == 20)
  hits$species <- ifelse(hits$species == "rice", "Rice", "Arabidopsis")
  hits$type <- ifelse(hits$marker == hits$predicted_lead, "Exact SNP", "Nearby SNP")
  ld <- ggplot(hits, aes(prediction_r, dosage_r2, shape = type, color = species)) +
    geom_point(size = 3.1, stroke = 1.1) +
    scale_shape_manual(values = c("Exact SNP" = 16, "Nearby SNP" = 1)) +
    scale_color_manual(values = c(Rice = "#0072B2", Arabidopsis = "#A44978")) +
    scale_y_continuous(breaks = seq(0, 1, .25), limits = c(0, 1.02)) +
    labs(title = "C   All 20 regional matches", x = "Phenotype correlation",
         y = expression("Target LD (" * r^2 * ")")) +
    compact + theme(legend.position = "bottom", legend.direction = "vertical",
                    legend.text = element_text(size = 10), legend.background = element_blank())
  draw((rice | arabidopsis | ld) + plot_layout(widths = c(1, 1.1, .92)),
       "07t_ld_composite", 13.5, 6)
})

# From manuscript/, use the audited transfer GWAS report.
source("scripts/03_theme.R")
dest <- "results/benchmark"
local({
  input <- "results/real_gblup_benchmark"
  totals <- read.csv(file.path(input, "gwas_overall.csv"))
  distinct <- read.csv(file.path(input, "gwas_collapsed_regions.csv"))
  species <- read.csv(file.path(input, "gwas_by_species.csv"))
  scans <- read.csv(file.path(input, "gwas_per_transfer.csv"))
  matches <- read.csv(file.path(input, "gwas_measured_matches.csv"))
  methods <- c("Predictotype", "LightGBM", "WeightedGBLUP", "rrBLUP", "FixedSnpGBLUP")
  labels <- setNames(c("Predictotype", "LightGBM", "Weighted GBLUP", "rrBLUP",
                       "Fixed-SNP GBLUP"), methods)
  colors <- setNames(c("#0072B2", "#E69F00", "#CC79A7", "#777777", "#D55E00"), methods)
  stopifnot(length(unique(scans$task)) == 199, all(totals$measured == 195),
            sum(unique(species[c("species", "measured")])$measured) == 195,
            all(distinct$measured_regions == 159))

  lgb <- subset(scans, model == "LightGBM")
  lgb_matches <- subset(matches, model == "LightGBM" & region == "True")
  missing_lgb <- subset(scans, !task %in% lgb$task)
  stopifnot(all(missing_lgb$measured == 0), nrow(lgb_matches) == sum(lgb$regional))
  totals <- rbind(totals[c("model", "regional")],
                  data.frame(model = "LightGBM", regional = sum(lgb$regional)))
  distinct <- rbind(distinct[c("model", "recovered")],
                    data.frame(model = "LightGBM",
                               recovered = length(unique(lgb_matches$region_id))))
  species <- rbind(species[c("species", "model", "regional")],
                   aggregate(regional ~ species + model, lgb, sum))
  top <- rbind(data.frame(model = totals$model, count = totals$regional,
                          panel = "A   Matched leads across scans"),
               data.frame(model = distinct$model, count = distinct$recovered,
                          panel = "B   Distinct regions"))
  bottom <- setNames(species, c("panel", "model", "count"))
  bottom$panel <- c(rice = "Rice (86 leads)", Arabidopsis = "Arabidopsis (95 leads)",
                    maize = "Maize (14 leads)")[bottom$panel]
  bottom$panel <- factor(bottom$panel,
                         c("Rice (86 leads)", "Arabidopsis (95 leads)", "Maize (14 leads)"))

  bars <- function(d, limit, breaks) {
    d$row <- match(d$model, rev(methods))
    focus <- subset(d, model == "Predictotype" & count > 0)
    stripes <- do.call(rbind, lapply(seq_len(nrow(focus)), function(i) {
      bar <- focus[i, ]
      step <- limit / 24
      offset <- seq(-step, bar$count - step / 10, by = step)
      left <- pmax(0, offset)
      right <- pmin(bar$count, offset + step)
      data.frame(panel = bar$panel, x = left, xend = right,
                 y = bar$row - .32 + .64 * (left - offset) / step,
                 yend = bar$row - .32 + .64 * (right - offset) / step)
    }))
    ggplot(d, aes(count, row, fill = model)) +
      geom_col(orientation = "y", width = .66) +
      geom_segment(data = stripes, aes(x, y, xend = xend, yend = yend),
                   inherit.aes = FALSE, color = "white", linewidth = .3) +
      geom_text(aes(label = count), hjust = -.35, size = 4) +
      facet_wrap(~panel, nrow = 1) +
      scale_fill_manual(values = colors) +
      scale_y_continuous(breaks = seq_along(methods), labels = unname(labels[rev(methods)])) +
      scale_x_continuous(breaks = breaks, limits = c(0, limit), expand = expansion(mult = 0)) +
      plot_theme + clear +
      theme(axis.text = element_text(size = 12), axis.title = element_text(size = 13),
            strip.text = element_text(size = 12, face = "bold"),
            panel.spacing.x = grid::unit(17, "pt"))
  }
  overall <- bars(top, 23, seq(0, 20, 5)) + labs(x = "Number recovered", y = "Model")
  by_species <- bars(bottom, 15.7, seq(0, 15, 5)) +
    labs(title = "C   Measured leads recovered by species", x = "Measured leads recovered",
         y = "Model")
  draw(overall / by_species, "07o_transfer_recovery", 10.1, 6.7)
})

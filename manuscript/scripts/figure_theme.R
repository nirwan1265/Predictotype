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


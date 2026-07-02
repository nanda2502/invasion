library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

input_file <- "ecology_metrics_results.csv"
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)

results <- read_csv(input_file, show_col_types = FALSE)

ribbon_panel <- function(data, y, se, title, y_label, color) {
  ggplot(data, aes(x = prop_conformists, y = .data[[y]])) +
    geom_hline(
      yintercept = if (y == "S_mean") 0 else NA_real_,
      linetype = "dashed",
      linewidth = 0.35,
      color = "grey45",
      na.rm = TRUE
    ) +
    geom_ribbon(
      aes(
        ymin = .data[[y]] - .data[[se]],
        ymax = .data[[y]] + .data[[se]]
      ),
      fill = color,
      alpha = 0.18,
      linewidth = 0
    ) +
    geom_line(color = color, linewidth = 0.85) +
    geom_point(color = color, size = 1.35) +
    labs(
      title = title,
      x = "Frequency of conformists",
      y = y_label
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 11),
      axis.title = element_text(size = 10)
    )
}

p_selection <- ribbon_panel(
  results,
  "S_mean",
  "S_se",
  "Selection gradient",
  expression(G[C] - G[P]),
  "#1B6CA8"
)

p_corr <- ribbon_panel(
  results,
  "payoff_freq_corr_mean",
  "payoff_freq_corr_se",
  "Payoff-frequency alignment",
  "Correlation",
  "#2D8B57"
)

p_top <- ribbon_panel(
  results,
  "top_quartile_slot_share_mean",
  "top_quartile_slot_share_se",
  "High-payoff slot share",
  "Top quartile share",
  "#B05A2A"
)

p_payoff <- ribbon_panel(
  results,
  "mean_payoff_in_repertoires_mean",
  "mean_payoff_in_repertoires_se",
  "Mean repertoire payoff",
  "Mean payoff",
  "#6F5AA8"
)

fig <- (p_selection | p_corr) / (p_top | p_payoff) +
  plot_annotation(
    title = "Conformity exploits, then erodes, a payoff-frequency signal",
    subtitle = "Focused ABM run: K = 12, L = 3, alpha = beta = 2, rho = 0.167, lambda = 0; ribbons show +/- 1 SE across 5 replicates",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "grey25")
    )
  )

ggsave(
  file.path(out_dir, "ecology_metrics.png"),
  fig,
  width = 9,
  height = 6.2,
  dpi = 300
)

ggsave(
  file.path(out_dir, "ecology_metrics.pdf"),
  fig,
  width = 9,
  height = 6.2
)

message("Wrote ", file.path(out_dir, "ecology_metrics.png"))
message("Wrote ", file.path(out_dir, "ecology_metrics.pdf"))

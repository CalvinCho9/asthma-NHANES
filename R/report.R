read_result <- function(name) {
  utils::read.csv(file.path(results_dir, paste0(name, ".csv")), check.names = FALSE)
}

save_plot <- function(plot, filename, width, height) {
  ggplot2::ggsave(file.path(results_dir, filename), plot, device = ragg::agg_png,
                  width = width, height = height, dpi = 180, bg = "white")
}

write_figures <- function() {
  equipment <- read_result("equipment_means")
  comparison <- read_result("equipment_differences")
  transition <- comparison[comparison$analyzer_transition, ]
  jump <- transition$ci_excludes_zero
  plot_data <- read_result("prevalence")
  plot_data <- plot_data[plot_data$period != "2021-23", ]
  plot_data$period <- factor(plot_data$period, period_labels[1:3])
  plot_data$outcome <- factor(plot_data$outcome, unname(outcomes))
  plot_data$income <- factor(plot_data$income, rev(income_levels))
  plot_data$analyzer_era <- if (jump) ifelse(plot_data$period == "2013-18", "After", "Before") else "All"
  note <- if (jump) "The analyzer changed between 2011–12 and 2013–14. The panel shows observed prevalence." else
    "Points show observed prevalence with design-based 95% confidence intervals."
  caption <- paste("2021–23 is omitted because of the pandemic gap and sampling changes.", note, sep = "\n")
  pd <- ggplot2::position_dodge(width = 0.27)
  trend <- ggplot2::ggplot(plot_data, ggplot2::aes(period, prevalence_pct, color = income)) +
    ggplot2::geom_line(ggplot2::aes(group = interaction(income, analyzer_era)), position = pd,
                       linewidth = 0.55, alpha = 0.7) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_low_pct, ymax = ci_high_pct),
                           position = pd, width = 0.12) +
    ggplot2::geom_point(position = pd, size = 2.3) +
    ggplot2::facet_wrap(~outcome, scales = "free_y") +
    ggplot2::scale_color_manual(values = c(Low = "#A34035", Middle = "#4B6578", High = "#087A73")) +
    ggplot2::labs(x = NULL, y = "Weighted prevalence (%)", color = "Income",
                  title = "Observed asthma prevalence by income",
                  caption = caption) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 10), plot.caption.position = "plot",
                   plot.caption = ggplot2::element_text(hjust = 0))
  save_plot(trend, "prevalence_trend.png", 11, 4.7)

  equipment$midpoint <- ifelse(equipment$cycle == "2021-23", 2022.6, years + 1)
  equipment$era <- ifelse(equipment$midpoint < 2013, "Before switch",
                          ifelse(equipment$cycle == "2021-23", "2021–23", "After switch"))
  equipment_plot <- ggplot2::ggplot(equipment, ggplot2::aes(midpoint, mean_cells_ul)) +
    ggplot2::geom_vline(xintercept = 2013, linetype = "dashed", color = "#777777") +
    ggplot2::geom_line(ggplot2::aes(group = era), color = "#087A73", linewidth = 0.55) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_low, ymax = ci_high),
                           width = 0.3, color = "#087A73") +
    ggplot2::geom_point(size = 2.5, color = "#087A73") +
    ggplot2::scale_x_continuous(breaks = equipment$midpoint, labels = equipment$cycle) +
    ggplot2::labs(x = "NHANES cycle", y = "Weighted mean (cells/µL)",
                  title = "Blood eosinophils in adults without current asthma",
                  caption = "Dashed line marks the transition to the Beckman Coulter DxH 800. Bars show 95% CIs.") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), plot.caption.position = "plot",
                   plot.caption = ggplot2::element_text(hjust = 0))
  save_plot(equipment_plot, "equipment_check.png", 9.5, 4.8)
}

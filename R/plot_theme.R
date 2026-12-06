# Plot style shared by every figure in the report.

# Project palette: main blue, neutral grey, orange accent.
palette_project <- c(
  main   = "#3b6ea5",
  grey   = "#9aa5b1",
  accent = "#c9733a"
)

# Colours for the two forest types (the only grouping shown in colour).
palette_forest_type <- c(
  "Type 1" = "#3b6ea5",
  "Type 2" = "#c9733a"
)

# Nine tints built from the three project colours, for network communities.
palette_communities <- c(
  "#3b6ea5", "#c9733a", "#9aa5b1", "#1f3d5c", "#8fb3d9",
  "#7a4420", "#e3b08a", "#5c6670", "#d5dae0"
)

#' Minimal ggplot2 theme used across the report.
#'
#' @param base_size Base font size in points.
#' @return A ggplot2 theme object.
theme_project <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#e6e9ed", linewidth = 0.3),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 2),
      plot.subtitle = ggplot2::element_text(colour = "#5c6670"),
      plot.title.position = "plot",
      axis.title = ggplot2::element_text(colour = "#3a4048"),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0),
      legend.position = "bottom"
    )
}

#' Save a figure into the figures/ folder with fixed settings.
#'
#' @param plot A ggplot object.
#' @param file_name File name inside figures/ (snake_case, with .png).
#' @param width,height Size in inches.
#' @return The plot, invisibly, so the call can end a knitr chunk.
save_figure <- function(plot, file_name, width = 8, height = 5) {
  ggplot2::ggsave(
    filename = here::here("figures", file_name),
    plot = plot, width = width, height = height, dpi = 150, bg = "white"
  )
  invisible(plot)
}

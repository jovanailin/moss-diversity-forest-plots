# Plot style shared by every figure in the report.

# Project palette: main blue, orange accent, neutral grey.
palette_project <- c(
  main   = "#3b6ea5",
  accent = "#c9733a",
  grey   = "#9aa5b1"
)

# Text and grid colours.
text_dark <- "#1f2933"
text_grey <- "#52606d"
grid_grey <- "#e4e7eb"

# Colours and legend labels for the two forest types.
palette_forest_type <- c("Type 1" = "#3b6ea5", "Type 2" = "#c9733a")
forest_type_labels <- c("Type 1" = "Forest type 1", "Type 2" = "Forest type 2")

# Qualitative palette for network communities. It starts with the project
# blue and orange; the two greys are reserved for the smallest communities.
palette_communities <- c(
  "#3b6ea5", "#c9733a", "#4f9d69", "#8a63a8", "#d1a126",
  "#3fa7b5", "#b4526b", "#52606d", "#9aa5b1"
)

#' Colour (and fill) scale for forest type, labelled in words.
#'
#' @param ... Passed to `ggplot2::scale_colour_manual()`.
#' @return A ggplot2 scale.
scale_colour_forest_type <- function(...) {
  ggplot2::scale_colour_manual(
    values = palette_forest_type, labels = forest_type_labels, name = NULL,
    aesthetics = c("colour", "fill"), ...
  )
}

#' ggplot2 theme used across the report.
#'
#' @param base_size Base font size in points.
#' @param grid Which major gridlines to draw: "y" (horizontal), "x"
#'   (vertical), "both" or "none".
#' @return A ggplot2 theme object.
theme_project <- function(base_size = 11.5, grid = c("y", "x", "both", "none")) {
  grid <- match.arg(grid)
  line <- ggplot2::element_line(colour = grid_grey, linewidth = 0.35)
  blank <- ggplot2::element_blank()
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = text_dark),
      plot.title = ggplot2::element_text(face = "bold", size = 13.5, colour = text_dark, margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(size = 10, colour = text_grey, lineheight = 1.15, margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(size = 8.5, colour = text_grey, hjust = 0, lineheight = 1.15, margin = ggplot2::margin(t = 8)),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.margin = ggplot2::margin(10, 14, 8, 10),
      panel.grid.minor = blank,
      panel.grid.major.x = if (grid %in% c("x", "both")) line else blank,
      panel.grid.major.y = if (grid %in% c("y", "both")) line else blank,
      axis.title = ggplot2::element_text(size = base_size - 1, colour = text_grey),
      axis.text = ggplot2::element_text(size = base_size - 2, colour = text_grey),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 1, colour = text_dark, hjust = 0),
      legend.position = "top",
      legend.justification = "left",
      legend.location = "plot",
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.margin = ggplot2::margin(0, 0, 2, 0),
      legend.text = ggplot2::element_text(size = base_size - 1.5, colour = text_grey),
      legend.title = ggplot2::element_text(size = base_size - 1.5, colour = text_grey),
      legend.key.size = ggplot2::unit(0.9, "lines")
    )
}

#' Add a title that states the finding, a subtitle and an optional caption.
#'
#' Works for single ggplots and for patchwork compositions. Long text is
#' wrapped to the figure width so nothing is clipped.
#'
#' @param plot A ggplot or patchwork object.
#' @param title Finding stated in one sentence.
#' @param subtitle What is plotted (sample size, method).
#' @param caption Optional reading hint.
#' @param width Figure width in inches, used for wrapping.
#' @return The plot with titles.
add_titles <- function(plot, title, subtitle, caption = NULL, width = 7.5) {
  wrap <- function(x, chars_per_inch) {
    if (is.null(x)) return(NULL)
    paste(strwrap(x, width = round(width * chars_per_inch)), collapse = "\n")
  }
  title <- wrap(title, 9.6)
  subtitle <- wrap(subtitle, 14.5)
  caption <- wrap(caption, 15.5)
  if (inherits(plot, "patchwork")) {
    plot + patchwork::plot_annotation(title = title, subtitle = subtitle, caption = caption, theme = theme_project())
  } else {
    plot + ggplot2::labs(title = title, subtitle = subtitle, caption = caption)
  }
}

#' Save a figure into the figures/ folder at 300 dpi.
#'
#' Uses the ragg device when it is installed (sharper text), otherwise the
#' default PNG device.
#'
#' @param plot A ggplot object.
#' @param file_name File name inside figures/ (snake_case, with .png).
#' @param width,height Size in inches. Use 7.5 for single and 9 for wide
#'   figures so text has the same size everywhere.
#' @return The plot, invisibly.
save_figure <- function(plot, file_name, width = 7.5, height = 5) {
  device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  ggplot2::ggsave(
    filename = here::here("figures", file_name),
    plot = plot, width = width, height = height, dpi = 300, bg = "white", device = device
  )
  invisible(plot)
}

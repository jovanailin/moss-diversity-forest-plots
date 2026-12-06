# Descriptive statistics and diversity indices.

#' Summary statistics for a set of numeric variables.
#'
#' @param data Data frame.
#' @param variables Character vector of column names.
#' @return Data frame with n, mean, sd, median, min and max per variable.
describe_variables <- function(data, variables) {
  rows <- lapply(variables, function(v) {
    x <- data[[v]]
    data.frame(
      variable = variable_label(v),
      n = sum(!is.na(x)),
      mean = mean(x, na.rm = TRUE),
      sd = stats::sd(x, na.rm = TRUE),
      median = stats::median(x, na.rm = TRUE),
      min = min(x, na.rm = TRUE),
      max = max(x, na.rm = TRUE)
    )
  })
  do.call(rbind, rows)
}

#' Add diversity measures computed from the species matrix.
#'
#' Shannon index: H = -sum(p_i * ln(p_i)), with p_i the share of species i
#' in the plot. Richness is the number of species present.
#'
#' @param environment Output of `load_environment()`.
#' @param species Output of `load_species()`.
#' @return `environment` with columns total_abundance, richness and shannon.
add_diversity <- function(environment, species) {
  stopifnot(identical(rownames(species), environment$plot_id))
  environment$total_abundance <- rowSums(species)
  environment$richness <- vegan::specnumber(species)
  environment$shannon <- vegan::diversity(species, index = "shannon")
  environment
}

#' Mean of selected variables per locality.
#'
#' @param data Plot-level data frame.
#' @param variables Character vector of numeric columns.
#' @return One row per locality, with the forest type and the means.
summarise_by_locality <- function(data, variables) {
  out <- stats::aggregate(data[, variables], by = list(locality = data$locality), FUN = mean)
  first <- !duplicated(data$locality)
  out$forest_type <- data$forest_type[first][match(out$locality, data$locality[first])]
  out$plots <- as.vector(table(data$locality)[as.character(out$locality)])
  out[, c("locality", "forest_type", "plots", variables)]
}

#' Box plots of each variable by locality, coloured by forest type.
#'
#' @param data Plot-level data frame.
#' @param variables Character vector of numeric columns.
#' @return A ggplot object.
plot_by_locality <- function(data, variables) {
  long <- tidyr::pivot_longer(
    data[, c("locality", "forest_type", variables)],
    cols = dplyr::all_of(variables), names_to = "variable", values_to = "value"
  )
  long$variable <- factor(variable_label(long$variable), levels = variable_label(variables))
  ggplot2::ggplot(long, ggplot2::aes(x = locality, y = value, colour = forest_type)) +
    ggplot2::geom_boxplot(outlier.shape = NA, linewidth = 0.4) +
    ggplot2::geom_jitter(width = 0.12, height = 0, size = 1, alpha = 0.7) +
    ggplot2::facet_wrap(~variable, scales = "free_y", ncol = 4) +
    ggplot2::scale_colour_manual(values = palette_forest_type, name = "Forest type") +
    ggplot2::labs(x = NULL, y = "Value (units as recorded)") +
    theme_project() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Heat map of pairwise Pearson correlations.
#'
#' @param data Data frame.
#' @param variables Numeric columns to correlate.
#' @return A ggplot object.
plot_correlation_matrix <- function(data, variables) {
  corr <- stats::cor(data[, variables])
  long <- as.data.frame(as.table(corr), responseName = "r")
  long$Var1 <- factor(variable_label(as.character(long$Var1)), levels = variable_label(variables))
  long$Var2 <- factor(variable_label(as.character(long$Var2)), levels = rev(variable_label(variables)))
  ggplot2::ggplot(long, ggplot2::aes(Var1, Var2, fill = r)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", r)), size = 3) +
    ggplot2::scale_fill_gradient2(
      low = palette_project[["accent"]], mid = "white", high = palette_project[["main"]],
      limits = c(-1, 1), name = "Pearson r"
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_project() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid.major = ggplot2::element_blank(), legend.position = "right"
    )
}

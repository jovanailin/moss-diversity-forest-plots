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

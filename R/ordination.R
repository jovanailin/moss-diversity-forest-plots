# Constrained and unconstrained ordination of the species matrix.

#' Fit a canonical correspondence analysis.
#'
#' @param species Species matrix (plots x species).
#' @param environment Plot-level data frame with the constraints.
#' @param constraints Character vector of constraint columns.
#' @return A `vegan::cca` object.
fit_cca <- function(species, environment, constraints) {
  form <- stats::as.formula(paste("species ~", paste(constraints, collapse = " + ")))
  vegan::cca(form, data = environment)
}

#' Length of the first DCA axis, in standard deviation units of turnover.
#'
#' A common rule of thumb: above about 4 SD species responses are unimodal
#' along the gradient and correspondence-based methods (CA, CCA) fit better
#' than linear ones (PCA, RDA).
#'
#' @param species Species matrix.
#' @return A single number.
gradient_length <- function(species) {
  dca <- vegan::decorana(species)
  diff(range(vegan::scores(dca, display = "sites", choices = 1)))
}

#' Inertia partition and adjusted R squared of a CCA.
#'
#' @param model A `vegan::cca` object.
#' @return One-row data frame.
cca_fit_summary <- function(model) {
  r2 <- vegan::RsquareAdj(model)
  data.frame(
    constraints = model$CCA$rank,
    total_inertia = model$tot.chi,
    constrained_inertia = model$CCA$tot.chi,
    proportion_constrained = r2$r.squared,
    adjusted_r_squared = r2$adj.r.squared
  )
}

#' Eigenvalues of the constrained axes as shares of total inertia.
#'
#' @param model A `vegan::cca` object.
#' @return Data frame: axis, eigenvalue, proportion_of_total, cumulative.
cca_axis_table <- function(model) {
  eig <- model$CCA$eig
  data.frame(
    axis = factor(names(eig), levels = names(eig)),
    eigenvalue = unname(eig),
    proportion_of_total = unname(eig) / model$tot.chi,
    cumulative = cumsum(unname(eig)) / model$tot.chi
  )
}

#' Permutation tests for a CCA: whole model, axes and marginal terms.
#'
#' The null distribution is built by permuting the rows of the community
#' data (reduced-model permutation in vegan). With `blocks`, rows are only
#' shuffled within the blocks.
#'
#' @param model A `vegan::cca` object.
#' @param n_permutations Number of permutations.
#' @param seed Random seed.
#' @param blocks Optional factor restricting permutations within its levels.
#' @return List of data frames `overall`, `axes` and `terms`.
cca_permutation_tests <- function(model, n_permutations = 999, seed = 42, blocks = NULL) {
  control <- permute::how(nperm = n_permutations)
  if (!is.null(blocks)) control <- permute::how(nperm = n_permutations, blocks = blocks)
  tidy <- function(x, label) {
    out <- data.frame(term = rownames(x), df = x$Df, chi_square = x$ChiSquare, f = x$F, p_value = x$`Pr(>F)`)
    names(out)[1] <- label
    out[out[[1]] != "Residual", ]
  }
  set.seed(seed)
  overall <- tidy(vegan::anova.cca(model, permutations = control), "model")
  set.seed(seed)
  axes <- tidy(vegan::anova.cca(model, by = "axis", permutations = control), "axis")
  set.seed(seed)
  terms <- tidy(vegan::anova.cca(model, by = "margin", permutations = control), "term")
  list(overall = overall, axes = axes, terms = terms)
}

#' Variance inflation factors of the CCA constraints.
#'
#' @param model A `vegan::cca` object.
#' @return Data frame: term, vif.
cca_vif_table <- function(model) {
  v <- vegan::vif.cca(model)
  data.frame(term = names(v), vif = as.numeric(v), row.names = NULL)
}

#' Scree plot of the constrained axes.
#'
#' @param model A `vegan::cca` object.
#' @param axis_tests Optional `axes` table from `cca_permutation_tests()`;
#'   axes with p < 0.05 are drawn in the main colour.
#' @return A ggplot object.
plot_cca_axes <- function(model, axis_tests = NULL) {
  tab <- cca_axis_table(model)
  tab$supported <- "Not tested"
  if (!is.null(axis_tests)) {
    tab$supported <- ifelse(axis_tests$p_value < 0.05, "Permutation p < 0.05", "Permutation p >= 0.05")
  }
  ggplot2::ggplot(tab, ggplot2::aes(axis, proportion_of_total, fill = supported)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::scale_fill_manual(
      values = c(
        "Permutation p < 0.05" = palette_project[["main"]],
        "Permutation p >= 0.05" = palette_project[["grey"]],
        "Not tested" = palette_project[["grey"]]
      ), name = NULL
    ) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    ggplot2::labs(x = "Constrained axis", y = "Share of total inertia") +
    theme_project()
}

#' CCA biplot: plots, species and constraint arrows on the first two axes.
#'
#' All scores use the same scaling (vegan scaling 2, "species"), so the
#' positions of plots, species and arrows are mutually consistent. Arrows
#' are multiplied by one common factor so they fill the plot; only their
#' direction and relative length carry meaning.
#'
#' @param model A `vegan::cca` object.
#' @param environment Plot-level data frame (for forest type and locality).
#' @param n_species Number of species to label, chosen by total abundance.
#' @param species Species matrix, used to rank species by abundance.
#' @return A ggplot object.
plot_cca_biplot <- function(model, environment, species, n_species = 12) {
  site <- as.data.frame(vegan::scores(model, display = "sites", choices = 1:2, scaling = "species"))
  spp <- as.data.frame(vegan::scores(model, display = "species", choices = 1:2, scaling = "species"))
  arrows <- as.data.frame(vegan::scores(model, display = "bp", choices = 1:2, scaling = "species"))
  names(site) <- names(spp) <- names(arrows) <- c("axis1", "axis2")

  site$forest_type <- environment$forest_type
  site$locality_code <- environment$locality_code
  centroids <- stats::aggregate(site[, c("axis1", "axis2")], list(locality_code = site$locality_code), mean)

  spp$species <- rownames(spp)
  top <- names(sort(colSums(species), decreasing = TRUE))[seq_len(n_species)]
  spp$label <- ifelse(spp$species %in% top, spp$species, "")

  multiplier <- 0.8 * max(abs(site[, 1:2])) / max(abs(arrows[, 1:2]))
  arrows[, 1:2] <- arrows[, 1:2] * multiplier
  arrows$label <- variable_label(sub("Type 2$", "", rownames(arrows)))

  eig <- model$CCA$eig / model$tot.chi
  ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, colour = "#e6e9ed") +
    ggplot2::geom_vline(xintercept = 0, colour = "#e6e9ed") +
    ggplot2::geom_point(data = spp, ggplot2::aes(axis1, axis2), shape = 3, size = 1.2, colour = palette_project[["grey"]]) +
    ggrepel::geom_text_repel(
      data = spp, ggplot2::aes(axis1, axis2, label = label),
      size = 2.6, colour = "#5c6670", fontface = "italic", max.overlaps = Inf, segment.colour = NA
    ) +
    ggplot2::geom_point(data = site, ggplot2::aes(axis1, axis2, colour = forest_type), size = 2.2, alpha = 0.85) +
    ggplot2::geom_segment(
      data = arrows, ggplot2::aes(x = 0, y = 0, xend = axis1, yend = axis2),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.18, "cm")), colour = "#3a4048", linewidth = 0.4
    ) +
    ggrepel::geom_text_repel(
      data = arrows, ggplot2::aes(axis1, axis2, label = label),
      size = 3, colour = "#3a4048", fontface = "bold", min.segment.length = Inf
    ) +
    ggrepel::geom_label_repel(
      data = centroids, ggplot2::aes(axis1, axis2, label = locality_code),
      size = 2.8, alpha = 0.85, colour = "#3a4048", seed = 1,
      min.segment.length = 0, segment.colour = "#9aa5b1"
    ) +
    ggplot2::scale_colour_manual(values = palette_forest_type, name = "Forest type") +
    ggplot2::labs(
      x = sprintf("CCA1 (%.1f%% of total inertia)", 100 * eig[1]),
      y = sprintf("CCA2 (%.1f%% of total inertia)", 100 * eig[2])
    ) +
    theme_project()
}

#' Non-metric multidimensional scaling on Bray-Curtis dissimilarities.
#'
#' @param species Species matrix.
#' @param seed Random seed for the random starts.
#' @return A `vegan::metaMDS` object (two dimensions).
run_nmds <- function(species, seed = 42) {
  set.seed(seed)
  vegan::metaMDS(species, distance = "bray", k = 2, trymax = 100, trace = 0)
}

#' Correlation of environmental variables with the NMDS configuration.
#'
#' @param nmds Output of `run_nmds()`.
#' @param environment Plot-level data frame.
#' @param variables Numeric columns to fit.
#' @param n_permutations Number of permutations.
#' @param seed Random seed.
#' @return A `vegan::envfit` object.
fit_nmds_vectors <- function(nmds, environment, variables, n_permutations = 999, seed = 42) {
  set.seed(seed)
  vegan::envfit(nmds, environment[, variables], permutations = n_permutations)
}

#' NMDS plot with plots coloured by forest type and fitted vectors.
#'
#' @param nmds Output of `run_nmds()`.
#' @param environment Plot-level data frame.
#' @param vectors Optional output of `fit_nmds_vectors()`.
#' @return A ggplot object.
plot_nmds <- function(nmds, environment, vectors = NULL) {
  site <- as.data.frame(vegan::scores(nmds, display = "sites"))
  names(site) <- c("axis1", "axis2")
  site$forest_type <- environment$forest_type
  site$locality_code <- environment$locality_code
  centroids <- stats::aggregate(site[, c("axis1", "axis2")], list(locality_code = site$locality_code), mean)

  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data = site, ggplot2::aes(axis1, axis2, colour = forest_type), size = 2.2, alpha = 0.85)
  if (!is.null(vectors)) {
    arrows <- as.data.frame(vegan::scores(vectors, display = "vectors"))
    names(arrows) <- c("axis1", "axis2")
    arrows[, 1:2] <- arrows[, 1:2] * 0.8 * max(abs(site[, 1:2])) / max(abs(arrows[, 1:2]))
    arrows$label <- variable_label(rownames(arrows))
    p <- p +
      ggplot2::geom_segment(
        data = arrows, ggplot2::aes(x = 0, y = 0, xend = axis1, yend = axis2),
        arrow = ggplot2::arrow(length = ggplot2::unit(0.18, "cm")), colour = "#3a4048", linewidth = 0.4
      ) +
      ggrepel::geom_text_repel(
        data = arrows, ggplot2::aes(axis1, axis2, label = label),
        size = 3, colour = "#3a4048", fontface = "bold", min.segment.length = Inf
      )
  }
  p +
    ggrepel::geom_label_repel(
      data = centroids, ggplot2::aes(axis1, axis2, label = locality_code),
      size = 2.8, alpha = 0.85, colour = "#3a4048", seed = 1,
      min.segment.length = 0, segment.colour = "#9aa5b1"
    ) +
    ggplot2::scale_colour_manual(values = palette_forest_type, name = "Forest type") +
    ggplot2::labs(x = "NMDS1", y = "NMDS2", subtitle = sprintf("Bray-Curtis, stress = %.3f", nmds$stress)) +
    theme_project()
}

#' PERMANOVA of community composition by forest type, with dispersion check.
#'
#' Two versions are run. The plot-level test treats the 35 plots as
#' independent. The locality-level test pools the five plots of each
#' locality and permutes whole localities, which is the correct unit because
#' forest type is constant within a locality; with seven localities all
#' permutations are enumerated.
#'
#' @param species Species matrix.
#' @param environment Plot-level data frame.
#' @param n_permutations Number of permutations for the plot-level tests.
#' @param seed Random seed.
#' @return List with data frames `permanova` and `dispersion`.
run_permanova_forest_type <- function(species, environment, n_permutations = 999, seed = 42) {
  distances <- vegan::vegdist(species, method = "bray")
  set.seed(seed)
  plot_level <- vegan::adonis2(distances ~ forest_type, data = environment, permutations = n_permutations)

  pooled <- rowsum(species, group = as.character(environment$locality))
  first <- !duplicated(environment$locality)
  locality_type <- data.frame(
    forest_type = environment$forest_type[first][match(rownames(pooled), environment$locality[first])]
  )
  set.seed(seed)
  locality_level <- vegan::adonis2(
    vegan::vegdist(pooled, method = "bray") ~ forest_type,
    data = locality_type, permutations = permute::how(nperm = 9999)
  )

  dispersion <- vegan::betadisper(distances, environment$forest_type)
  set.seed(seed)
  dispersion_test <- vegan::permutest(dispersion, permutations = n_permutations)

  permanova <- data.frame(
    unit = c("Plots (n = 35)", "Localities (n = 7, pooled plots)"),
    r_squared = c(plot_level$R2[1], locality_level$R2[1]),
    pseudo_f = c(plot_level$F[1], locality_level$F[1]),
    p_value = c(plot_level$`Pr(>F)`[1], locality_level$`Pr(>F)`[1])
  )
  dispersion_table <- data.frame(
    forest_type = names(dispersion$group.distances),
    mean_distance_to_centroid = unname(dispersion$group.distances),
    f = dispersion_test$tab$F[1],
    p_value = dispersion_test$tab$`Pr(>F)`[1]
  )
  list(permanova = permanova, dispersion = dispersion_table)
}

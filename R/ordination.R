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
#' The adjusted R squared of a CCA is estimated by permutation in vegan, so
#' it depends on the random number state. Call `set.seed()` before using
#' this function to get a reproducible value.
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

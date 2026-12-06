# All figure functions. They only draw; every number comes from the
# analysis functions in the other files. Titles are added in the report
# with `add_titles()`.

# ---- helpers ---------------------------------------------------------------

#' Add a display order for localities.
#'
#' Type 1 localities come first, then type 2; within a type, localities are
#' sorted by their median Shannon index (highest first). The new column is
#' used only for plotting; the analysis keeps the original `locality` factor.
#'
#' @param environment Plot-level data frame with `shannon`.
#' @return `environment` with the factor `locality_ordered`.
add_locality_order <- function(environment) {
  med <- stats::aggregate(shannon ~ locality + forest_type, data = environment, FUN = stats::median)
  med <- med[order(med$forest_type, -med$shannon), ]
  environment$locality_ordered <- factor(as.character(environment$locality), levels = as.character(med$locality))
  environment
}

# Text layer with a white halo, used for all labels placed over data.
halo_text <- function(data, mapping, colour = text_dark, size = 3.1, fontface = "plain", ...) {
  ggrepel::geom_text_repel(
    data = data, mapping = mapping, colour = colour, size = size, fontface = fontface,
    bg.color = "white", bg.r = 0.18, seed = 1, max.overlaps = Inf,
    segment.colour = palette_project[["grey"]], segment.size = 0.3, ...
  )
}

# Convex hull of a set of points, per group.
group_hulls <- function(data, group) {
  parts <- lapply(split(data, data[[group]]), function(d) d[grDevices::chull(d$axis1, d$axis2), ])
  do.call(rbind, parts)
}

# Layers shared by the CCA and NMDS maps: hulls, plots, locality names.
ordination_site_layers <- function(site) {
  centroids <- stats::aggregate(site[, c("axis1", "axis2")], list(label = site$locality), mean)
  # Unlabelled copies of the plots make the locality names keep clear of them.
  label_data <- rbind(centroids, data.frame(label = "", site[, c("axis1", "axis2")]))
  list(
    ggplot2::geom_polygon(
      data = group_hulls(site, "forest_type"),
      ggplot2::aes(axis1, axis2, fill = forest_type, colour = forest_type),
      alpha = 0.08, linewidth = 0.3, show.legend = FALSE
    ),
    ggplot2::geom_point(data = site, ggplot2::aes(axis1, axis2, colour = forest_type), size = 2, alpha = 0.8),
    halo_text(
      label_data, ggplot2::aes(axis1, axis2, label = label),
      size = 3, fontface = "bold", point.padding = 0.5, box.padding = 0.5,
      min.segment.length = 0.2, force = 4, max.iter = 20000
    )
  )
}

# Rescale arrows so the longest has a given length.
rescale_arrows <- function(arrows, longest) {
  len <- sqrt(arrows$axis1^2 + arrows$axis2^2)
  arrows[, c("axis1", "axis2")] <- arrows[, c("axis1", "axis2")] * longest / max(len)
  arrows
}

# ---- descriptive figures ---------------------------------------------------

#' Dot plot of each variable by locality: the five plots and their median.
#'
#' Localities are on the vertical axis in display order, so their names stay
#' horizontal. Points are the plots; the vertical bar is the locality median.
#'
#' @param data Plot-level data frame with `locality_ordered`.
#' @param variables Character vector of numeric columns.
#' @param ncol Number of panel columns.
#' @return A ggplot object.
plot_by_locality <- function(data, variables, ncol = 4) {
  long <- tidyr::pivot_longer(
    data[, c("locality_ordered", "forest_type", variables)],
    cols = dplyr::all_of(variables), names_to = "variable", values_to = "value"
  )
  long$variable <- factor(variable_label(long$variable), levels = variable_label(variables))
  long$locality_ordered <- factor(long$locality_ordered, levels = rev(levels(data$locality_ordered)))
  medians <- stats::aggregate(value ~ locality_ordered + forest_type + variable, data = long, FUN = stats::median)
  medians$y <- as.numeric(medians$locality_ordered)

  ggplot2::ggplot(long, ggplot2::aes(x = value, y = locality_ordered, colour = forest_type)) +
    ggplot2::geom_point(size = 1.8, alpha = 0.5, position = ggplot2::position_jitter(width = 0, height = 0.13, seed = 1)) +
    ggplot2::geom_segment(
      data = medians, ggplot2::aes(x = value, xend = value, y = y - 0.32, yend = y + 0.32),
      linewidth = 1.1, lineend = "round"
    ) +
    ggplot2::facet_wrap(~variable, scales = "free_x", ncol = ncol) +
    scale_colour_forest_type() +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_project(grid = "x") +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(colour = text_dark),
      panel.spacing.x = ggplot2::unit(1.1, "lines"), panel.spacing.y = ggplot2::unit(0.9, "lines")
    )
}

#' Lower triangle of the Pearson correlation matrix.
#'
#' @param data Data frame.
#' @param variables Numeric columns, in the order they should appear.
#' @param strong Absolute correlation from which a cell is outlined.
#' @return A ggplot object.
plot_correlation_matrix <- function(data, variables, strong = 0.7) {
  corr <- stats::cor(data[, variables])
  labels <- variable_label(variables)
  wrapped <- vapply(labels, function(x) paste(strwrap(x, width = 11), collapse = "\n"), character(1))
  idx <- which(lower.tri(corr), arr.ind = TRUE)
  long <- data.frame(
    row = factor(labels[idx[, "row"]], levels = rev(labels[-1])),
    col = factor(wrapped[idx[, "col"]], levels = wrapped[-length(wrapped)]),
    r = corr[idx]
  )
  long$strong <- abs(long$r) >= strong

  ggplot2::ggplot(long, ggplot2::aes(col, row, fill = r)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1.2) +
    ggplot2::geom_tile(data = long[long$strong, ], fill = NA, colour = text_dark, linewidth = 0.6, width = 0.94, height = 0.94) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f", r), fontface = ifelse(strong, "bold", "plain")),
      size = 3.3, colour = text_dark
    ) +
    ggplot2::scale_fill_gradient2(
      low = palette_project[["accent"]], mid = "white", high = palette_project[["main"]],
      midpoint = 0, limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), name = "Pearson r"
    ) +
    ggplot2::guides(fill = ggplot2::guide_colourbar(barwidth = 9, barheight = 0.5, title.vjust = 1)) +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_project(grid = "none") +
    ggplot2::theme(axis.text = ggplot2::element_text(colour = text_dark, lineheight = 0.95))
}

# ---- GLM figures -----------------------------------------------------------

#' Response against each predictor with a single-predictor GLM line.
#'
#' Panels are ordered by the deviance explained, and each carries its R
#' squared and Holm-adjusted p-value from `fit_single_predictor_models()`.
#'
#' @param data Plot-level data frame.
#' @param response Name of the response column.
#' @param predictors Character vector of numeric predictor columns.
#' @param single Output of `fit_single_predictor_models()` for the response.
#' @return A ggplot object.
plot_response_vs_predictors <- function(data, response, predictors, single) {
  single <- single[single$term %in% predictors, ]
  single <- single[order(-single$deviance_explained), ]
  ordered_labels <- variable_label(single$term)
  long <- tidyr::pivot_longer(
    data[, c(response, "forest_type", predictors)],
    cols = dplyr::all_of(predictors), names_to = "variable", values_to = "value"
  )
  long$variable <- factor(variable_label(long$variable), levels = ordered_labels)
  p_text <- ifelse(single$p_holm < 0.001, "p < 0.001", sprintf("p = %.3f", single$p_holm))
  notes <- data.frame(
    variable = factor(ordered_labels, levels = ordered_labels),
    label = sprintf("R² = %.2f, %s", single$deviance_explained, p_text)
  )
  top <- max(data[[response]]) * 1.3

  ggplot2::ggplot(long, ggplot2::aes(x = value, y = .data[[response]])) +
    ggplot2::geom_smooth(
      method = "glm", formula = y ~ x, method.args = list(family = stats::gaussian()),
      colour = text_grey, fill = palette_project[["grey"]], alpha = 0.22, linewidth = 0.6
    ) +
    ggplot2::geom_point(ggplot2::aes(colour = forest_type), size = 1.7, alpha = 0.8) +
    ggplot2::geom_text(
      data = notes, ggplot2::aes(x = -Inf, y = top, label = label),
      hjust = -0.06, vjust = 1, size = 3, colour = text_grey
    ) +
    ggplot2::facet_wrap(~variable, scales = "free_x", ncol = 4) +
    scale_colour_forest_type() +
    ggplot2::scale_y_continuous(breaks = 0:3) +
    ggplot2::coord_cartesian(ylim = c(NA, top)) +
    ggplot2::labs(x = NULL, y = variable_label(response)) +
    theme_project(grid = "y") +
    ggplot2::theme(panel.spacing.x = ggplot2::unit(1.1, "lines"), panel.spacing.y = ggplot2::unit(0.9, "lines"))
}

#' Coefficient plot (estimate and 95% interval) for several models.
#'
#' Predictors are ordered by the absolute estimate in the model named
#' `order_by`. Each estimate is printed next to its interval.
#'
#' @param coefficients Data frame with term, estimate, conf_low, conf_high
#'   and a factor `model`.
#' @param x_label Label of the horizontal axis.
#' @param order_by Level of `model` used to order the predictors.
#' @param reference Position of the "no effect" line.
#' @return A ggplot object.
plot_coefficients <- function(coefficients, x_label, order_by, reference = 0) {
  coefficients <- coefficients[coefficients$term != "(Intercept)", ]
  ref <- coefficients[coefficients$model == order_by, ]
  term_order <- ref$term[order(abs(ref$estimate))]
  coefficients$term <- factor(variable_label(coefficients$term), levels = variable_label(term_order))
  # Reverse the dodge order so the first model is drawn on top within a row.
  coefficients$model_dodge <- factor(coefficients$model, levels = rev(levels(coefficients$model)))
  dodge <- ggplot2::position_dodge(width = 0.66)
  colours <- stats::setNames(unname(palette_project[c("grey", "main", "accent")]), levels(coefficients$model))

  ggplot2::ggplot(coefficients, ggplot2::aes(x = estimate, y = term, colour = model, group = model_dodge)) +
    ggplot2::geom_vline(xintercept = reference, colour = text_grey, linewidth = 0.35) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = conf_low, xmax = conf_high), linewidth = 0.8, position = dodge) +
    ggplot2::geom_point(ggplot2::aes(shape = model), size = 2.3, position = dodge) +
    ggplot2::geom_text(
      ggplot2::aes(x = conf_high, label = sub("^-(0\\.00)$", "\\1", sprintf("%.2f", estimate))),
      position = dodge, hjust = -0.25, size = 2.6, show.legend = FALSE
    ) +
    ggplot2::scale_colour_manual(values = colours, name = NULL) +
    ggplot2::scale_shape_manual(values = c(16, 15, 17), name = NULL) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.04, 0.09))) +
    ggplot2::labs(x = x_label, y = NULL) +
    theme_project(grid = "x") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(colour = text_dark, size = 10))
}

#' Residuals-versus-fitted and normal Q-Q plots for a fitted GLM.
#'
#' @param model A fitted `glm`.
#' @param labels Point labels (plot IDs); the three largest absolute
#'   residuals are labelled in both panels.
#' @return A patchwork of two ggplot panels.
plot_glm_diagnostics <- function(model, labels) {
  diag <- data.frame(
    fitted = stats::fitted(model),
    residual = stats::residuals(model, type = "deviance"),
    std_residual = stats::rstandard(model),
    label = labels
  )
  diag$flagged <- rank(-abs(diag$residual)) <= 3
  diag$label[!diag$flagged] <- ""
  diag$theoretical <- stats::qqnorm(diag$std_residual, plot.it = FALSE)$x

  panel <- function(x, y, x_label, y_label, heading, reference) {
    ggplot2::ggplot(diag, ggplot2::aes(.data[[x]], .data[[y]])) +
      reference +
      ggplot2::geom_point(ggplot2::aes(colour = flagged), size = 1.9, alpha = 0.85, show.legend = FALSE) +
      halo_text(diag, ggplot2::aes(label = label), colour = palette_project[["accent"]], size = 3, fontface = "bold", box.padding = 0.4) +
      ggplot2::scale_colour_manual(values = c("FALSE" = palette_project[["main"]], "TRUE" = palette_project[["accent"]])) +
      ggplot2::labs(x = x_label, y = y_label, title = heading) +
      theme_project(grid = "y") +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 10.5, face = "bold", colour = text_dark))
  }
  p1 <- panel(
    "fitted", "residual", "Fitted Shannon index", "Deviance residual", "Residuals against fitted values",
    ggplot2::geom_hline(yintercept = 0, colour = text_grey, linewidth = 0.35)
  )
  p2 <- panel(
    "theoretical", "std_residual", "Theoretical normal quantile", "Standardised residual", "Normal Q-Q plot",
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = text_grey, linewidth = 0.35)
  )
  patchwork::wrap_plots(p1, p2, ncol = 2)
}

# ---- ordination figures ----------------------------------------------------

#' Bar chart of the constrained axes with their share of total inertia.
#'
#' @param model A `vegan::cca` object.
#' @param axis_tests `axes` table from `cca_permutation_tests()`.
#' @return A ggplot object.
plot_cca_axes <- function(model, axis_tests) {
  tab <- cca_axis_table(model)
  levels_support <- c("Supported (permutation p < 0.05)", "Not supported")
  tab$support <- factor(ifelse(axis_tests$p_value < 0.05, levels_support[1], levels_support[2]), levels = levels_support)
  ggplot2::ggplot(tab, ggplot2::aes(axis, proportion_of_total, fill = support)) +
    ggplot2::geom_col(width = 0.68) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.1f%%", 100 * proportion_of_total)),
      vjust = -0.5, size = 3, colour = text_grey
    ) +
    ggplot2::scale_fill_manual(values = stats::setNames(unname(palette_project[c("main", "grey")]), levels_support), name = NULL) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::labs(x = "Constrained axis", y = "Share of total inertia") +
    theme_project(grid = "y") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(colour = text_dark))
}

# Short arrow labels for the ordination panels.
arrow_label <- function(name) {
  short <- c(tree_count = "Woody plants", shrub_count = "Shrubs", stream_distance = "Stream distance", forest_type = "Forest type 2")
  ifelse(name %in% names(short), short[name], variable_label(name))
}

# Panel with the environmental arrows only, labelled at the tips.
ordination_arrow_panel <- function(arrows) {
  # Unlabelled points along every arrow make the labels keep clear of the
  # arrow shafts.
  steps <- seq(0.05, 0.95, by = 0.05)
  shafts <- do.call(rbind, lapply(steps, function(k) {
    data.frame(axis1 = arrows$axis1 * k, axis2 = arrows$axis2 * k, label = "")
  }))
  label_data <- rbind(arrows[, c("axis1", "axis2", "label")], shafts)
  list(
    ggplot2::geom_segment(
      data = arrows, ggplot2::aes(x = 0, y = 0, xend = axis1, yend = axis2),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.16, "cm"), type = "closed"),
      colour = text_grey, linewidth = 0.4
    ),
    halo_text(
      label_data, ggplot2::aes(axis1, axis2, label = label),
      colour = text_dark, size = 3, point.size = 1, point.padding = 0.4, box.padding = 0.35,
      force = 3, max.iter = 20000, min.segment.length = 0.4
    )
  )
}

# Elements shared by all ordination panels.
ordination_panel_base <- function(heading, x_label, y_label, xlim, ylim) {
  list(
    ggplot2::geom_hline(yintercept = 0, colour = grid_grey, linewidth = 0.35),
    ggplot2::geom_vline(xintercept = 0, colour = grid_grey, linewidth = 0.35),
    ggplot2::coord_equal(xlim = xlim, ylim = ylim),
    scale_colour_forest_type(),
    ggplot2::labs(x = x_label, y = y_label, title = heading),
    theme_project(grid = "none"),
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 10.5, face = "bold", colour = text_dark),
      panel.border = ggplot2::element_rect(colour = grid_grey, fill = NA, linewidth = 0.4)
    )
  )
}

#' CCA triplot split into three panels with the same axes.
#'
#' Plots, environmental variables and species are drawn side by side so
#' that their labels do not cover each other. All scores use the same
#' scaling (vegan scaling 2, "species"). Arrows are rescaled by one common
#' factor so they fit the map; only direction and relative length carry
#' meaning.
#'
#' @param model A `vegan::cca` object.
#' @param environment Plot-level data frame (forest type and locality).
#' @param species Species matrix, used to rank species by total abundance.
#' @param n_species Number of species to label.
#' @return A patchwork of three ggplot panels.
plot_cca_biplot <- function(model, environment, species, n_species = 10) {
  get_scores <- function(display) {
    out <- as.data.frame(vegan::scores(model, display = display, choices = 1:2, scaling = "species"))
    names(out) <- c("axis1", "axis2")
    out
  }
  site <- get_scores("sites")
  site$forest_type <- environment$forest_type
  site$locality <- environment$locality
  spp <- get_scores("species")
  spp$species <- rownames(spp)
  top <- names(sort(colSums(species), decreasing = TRUE))[seq_len(n_species)]
  spp$labelled <- spp$species %in% top
  arrows <- rescale_arrows(get_scores("bp"), longest = 1.5)
  arrows$label <- arrow_label(sub("Type 2$", "", rownames(arrows)))

  eig <- model$CCA$eig / model$tot.chi
  xlim <- range(c(site$axis1, spp$axis1, arrows$axis1)) + c(-0.3, 0.75)
  ylim <- range(c(site$axis2, spp$axis2, arrows$axis2)) + c(-0.2, 0.2)
  x_label <- sprintf("CCA1 (%.1f%%)", 100 * eig[1])
  y_label <- sprintf("CCA2 (%.1f%% of total inertia)", 100 * eig[2])
  no_y <- ggplot2::theme(axis.title.y = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank())

  p_sites <- ggplot2::ggplot() +
    ordination_panel_base("Plots", x_label, y_label, xlim, ylim) +
    ordination_site_layers(site)
  p_env <- ggplot2::ggplot() +
    ordination_panel_base("Environmental variables", x_label, y_label, xlim, ylim) +
    ordination_arrow_panel(arrows) + no_y
  p_species <- ggplot2::ggplot() +
    ordination_panel_base("Species", x_label, y_label, xlim, ylim) +
    ggplot2::geom_point(data = spp[!spp$labelled, ], ggplot2::aes(axis1, axis2), size = 1.3, colour = palette_project[["grey"]], alpha = 0.6) +
    ggplot2::geom_point(data = spp[spp$labelled, ], ggplot2::aes(axis1, axis2), size = 1.8, colour = text_dark) +
    halo_text(
      spp[spp$labelled, ], ggplot2::aes(axis1, axis2, label = species),
      size = 2.9, fontface = "italic", box.padding = 0.4, min.segment.length = 0
    ) + no_y
  patchwork::wrap_plots(p_sites, p_env, p_species, ncol = 3, guides = "collect") &
    ggplot2::theme(legend.position = "top", legend.justification = "left")
}

#' NMDS map in the same visual language as the CCA figure.
#'
#' Left panel: plots. Right panel: environmental variables fitted to the
#' map, on the same axes.
#'
#' @param nmds Output of `run_nmds()`.
#' @param environment Plot-level data frame.
#' @param vectors Output of `fit_nmds_vectors()`.
#' @return A patchwork of two ggplot panels.
plot_nmds <- function(nmds, environment, vectors) {
  site <- as.data.frame(vegan::scores(nmds, display = "sites"))
  names(site) <- c("axis1", "axis2")
  site$forest_type <- environment$forest_type
  site$locality <- environment$locality
  arrows <- as.data.frame(vegan::scores(vectors, display = "vectors"))
  names(arrows) <- c("axis1", "axis2")
  arrows <- rescale_arrows(arrows, longest = 1.7)
  arrows$label <- arrow_label(rownames(arrows))

  xlim <- range(c(site$axis1, arrows$axis1)) + c(-0.3, 0.3)
  ylim <- range(c(site$axis2, arrows$axis2)) + c(-0.25, 0.25)
  p_sites <- ggplot2::ggplot() +
    ordination_panel_base("Plots", "NMDS1", "NMDS2", xlim, ylim) +
    ordination_site_layers(site)
  p_env <- ggplot2::ggplot() +
    ordination_panel_base("Environmental variables", "NMDS1", "NMDS2", xlim, ylim) +
    ordination_arrow_panel(arrows) +
    ggplot2::theme(axis.title.y = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank())
  patchwork::wrap_plots(p_sites, p_env, ncol = 2, guides = "collect") &
    ggplot2::theme(legend.position = "top", legend.justification = "left")
}

# ---- network figures -------------------------------------------------------

#' Bar chart of how often label propagation returns each community count.
#'
#' @param counts Data frame with `communities` and `runs`.
#' @return A ggplot object.
plot_label_propagation_runs <- function(counts) {
  counts$modal <- counts$runs == max(counts$runs)
  ggplot2::ggplot(counts, ggplot2::aes(communities, runs, fill = modal)) +
    ggplot2::geom_col(width = 0.68, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(label = runs), vjust = -0.5, size = 3.2, colour = text_grey) +
    ggplot2::scale_fill_manual(values = c("TRUE" = palette_project[["main"]], "FALSE" = palette_project[["grey"]])) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::labs(x = "Number of communities found", y = "Runs") +
    theme_project(grid = "y") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(colour = text_dark))
}

#' Network map with nodes coloured by community.
#'
#' Each connected component is laid out on its own (Kamada-Kawai) and the
#' components are then packed together. Colours are assigned by community
#' size, so the largest communities get the most distinct colours. Only
#' well-connected nodes are labelled.
#'
#' @param graph An `igraph` graph.
#' @param membership Integer vector of community membership per node.
#' @param min_degree_label Smallest degree for which a node is labelled.
#' @param seed Seed for the layout.
#' @return A ggplot object.
plot_network <- function(graph, membership, min_degree_label = 6, seed = 42) {
  set.seed(seed)
  layout <- igraph::layout_components(graph, layout = function(g) igraph::layout_with_kk(g, weights = NA))
  membership <- as.integer(membership)
  by_size <- as.integer(names(sort(table(membership), decreasing = TRUE)))
  community_levels <- sort(unique(membership))
  colours <- stats::setNames(rep(palette_communities, length.out = length(by_size)), by_size)
  nodes <- data.frame(
    id = igraph::V(graph)$name, x = layout[, 1], y = layout[, 2],
    abundance = igraph::V(graph)$abundance,
    degree = igraph::degree(graph),
    community = factor(membership, levels = community_levels)
  )
  # Label well-connected nodes with the species name when it is known.
  species <- igraph::vertex_attr(graph, "species")
  names_or_ids <- if (is.null(species)) nodes$id else species
  components <- igraph::components(graph)
  in_pair <- components$csize[components$membership] == 2
  nodes$label <- ifelse(nodes$degree >= min_degree_label | in_pair, names_or_ids, "")
  ends <- igraph::as_data_frame(graph, what = "edges")
  ends[c("x", "y")] <- nodes[match(ends$from, nodes$id), c("x", "y")]
  ends[c("xend", "yend")] <- nodes[match(ends$to, nodes$id), c("x", "y")]

  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = ends, ggplot2::aes(x = x, y = y, xend = xend, yend = yend, linewidth = weight),
      colour = palette_project[["grey"]], alpha = 0.55, lineend = "round", show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = nodes, ggplot2::aes(x, y, fill = community, size = abundance),
      shape = 21, colour = "white", stroke = 0.5
    ) +
    halo_text(
      nodes, ggplot2::aes(x, y, label = label),
      size = 2.9, fontface = if (is.null(species)) "bold" else "italic",
      box.padding = 0.3, point.padding = 0.25, min.segment.length = 0.3
    ) +
    ggplot2::scale_fill_manual(values = colours[as.character(community_levels)], name = "Community") +
    ggplot2::scale_size_area(max_size = 7.5, guide = "none") +
    ggplot2::scale_linewidth_continuous(range = c(0.25, 1.8)) +
    ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(size = 3.6), nrow = 1)) +
    ggplot2::coord_equal(clip = "off") +
    theme_project(grid = "none") +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank())
}

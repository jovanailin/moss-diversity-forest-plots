# Community detection on the supplied network (nodes and weighted edges).

#' Build an undirected weighted graph from the node and edge sheets.
#'
#' The edge sheet lists every connection twice, once in each direction
#' (A-B and B-A, with the same weight). For an undirected graph that would
#' create parallel edges, so the reciprocal copies are collapsed to one.
#'
#' @param network Output of `load_network()`.
#' @return An `igraph` graph with vertex attribute `abundance` and edge
#'   attribute `weight`.
build_network <- function(network) {
  edges <- network$edges
  a <- pmin(edges$from, edges$to)
  b <- pmax(edges$from, edges$to)
  key <- paste(a, b)
  stopifnot(all(tapply(edges$weight, key, function(w) length(unique(w)) == 1)))
  unique_edges <- data.frame(from = a, to = b, weight = edges$weight)[!duplicated(key), ]
  igraph::graph_from_data_frame(unique_edges, vertices = network$nodes, directed = FALSE)
}

#' Run label propagation many times with different seeds.
#'
#' Label propagation updates node labels in random order and breaks ties at
#' random, so one run is one draw from a set of possible partitions.
#'
#' @param graph An `igraph` graph with edge weights.
#' @param seeds Integer vector of seeds.
#' @return Data frame: seed, communities, modularity.
label_propagation_runs <- function(graph, seeds = 1:200) {
  rows <- lapply(seeds, function(s) {
    set.seed(s)
    cl <- igraph::cluster_label_prop(graph, weights = igraph::E(graph)$weight)
    data.frame(seed = s, communities = length(cl), modularity = igraph::modularity(cl))
  })
  do.call(rbind, rows)
}

#' Deterministic community detection by greedy modularity optimisation.
#'
#' @param graph An `igraph` graph with edge weights.
#' @return An `igraph` communities object.
detect_communities <- function(graph) {
  igraph::cluster_fast_greedy(graph, weights = igraph::E(graph)$weight)
}

#' Plot the network with nodes coloured by community.
#'
#' @param graph An `igraph` graph.
#' @param membership Integer vector of community membership per node.
#' @param seed Seed for the force-directed layout.
#' @return A ggplot object.
plot_network <- function(graph, membership, seed = 42) {
  set.seed(seed)
  layout <- igraph::layout_with_fr(graph, weights = NULL)
  nodes <- data.frame(
    id = igraph::V(graph)$name, x = layout[, 1], y = layout[, 2],
    abundance = igraph::V(graph)$abundance,
    community = factor(as.integer(membership))
  )
  ends <- igraph::as_data_frame(graph, what = "edges")
  ends$x <- nodes$x[match(ends$from, nodes$id)]
  ends$y <- nodes$y[match(ends$from, nodes$id)]
  ends$xend <- nodes$x[match(ends$to, nodes$id)]
  ends$yend <- nodes$y[match(ends$to, nodes$id)]

  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = ends, ggplot2::aes(x = x, y = y, xend = xend, yend = yend, linewidth = weight),
      colour = palette_project[["grey"]], alpha = 0.6
    ) +
    ggplot2::geom_point(
      data = nodes, ggplot2::aes(x, y, fill = community, size = abundance),
      shape = 21, colour = "white", stroke = 0.4
    ) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(x, y, label = id), size = 2.2, vjust = -1.3, colour = "#3a4048") +
    ggplot2::scale_fill_manual(values = rep(palette_communities, length.out = nlevels(nodes$community)), name = "Community") +
    ggplot2::scale_size_continuous(range = c(2, 7), name = "Abundance (as supplied)") +
    ggplot2::scale_linewidth_continuous(range = c(0.2, 1.6), name = "Edge weight") +
    ggplot2::guides(
      fill = ggplot2::guide_legend(override.aes = list(size = 4), nrow = 1, order = 1),
      size = ggplot2::guide_legend(override.aes = list(fill = palette_project[["grey"]]), order = 2),
      linewidth = ggplot2::guide_legend(order = 3)
    ) +
    theme_project() +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(), legend.box = "vertical",
      legend.spacing.y = ggplot2::unit(0, "pt")
    )
}

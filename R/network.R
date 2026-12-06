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

# Data loading and cleaning.
#
# The xlsx files in data/ carry English column headers. They were translated
# from the original short codes by data-raw/translate_data.R, which changed
# the header row only. `variable_map` keeps the link to the original codes.

# Environmental variables: original header, current header and plot label.
# Meanings and units follow the doctoral thesis the data come from (Ilic 2019,
# section 4.2.4.1); see `variable_units`.
variable_map <- data.frame(
  original = c("pH", "sm", "st", "hc", "lc", "sd", "tn", "bn", "ft"),
  name = c(
    "soil_ph", "soil_moisture", "soil_temperature", "herb_cover",
    "litter_cover", "stream_distance", "tree_count", "shrub_count",
    "forest_type"
  ),
  label = c(
    "Soil pH", "Soil moisture", "Soil temperature", "Herb cover",
    "Litter cover", "Distance from stream", "Number of woody plants",
    "Number of shrubs", "Forest type"
  ),
  stringsAsFactors = FALSE
)

# Units of the environmental variables, in the order of `variable_map`.
variable_units <- c(
  "pH units", "% (mass of water in fresh soil)", "\u00b0C", "% cover", "% cover",
  "m (0 where there is no stream)", "count", "count",
  "1 = beech-dominated deciduous forest, 2 = conifer plantation"
)

# Mapping from the plot ID prefix to the locality name used by the team.
locality_map <- data.frame(
  code = c("ST", "PD", "D", "V", "LV", "J", "KB"),
  locality = c(
    "Strazilovo", "Papratski Do", "Dumbovo", "Vrdnik",
    "Lazin Vir", "Jazak", "Kanov Breg"
  ),
  stringsAsFactors = FALSE
)

# Continuous or count predictors (everything except the forest type code).
numeric_predictors <- setdiff(variable_map$name, "forest_type")

#' Human-readable label for a variable name.
#'
#' @param name Character vector of English variable names.
#' @return Character vector of labels.
variable_label <- function(name) {
  extra <- c(
    shannon = "Shannon index", richness = "Species richness",
    total_abundance = "Total abundance"
  )
  lookup <- c(stats::setNames(variable_map$label, variable_map$name), extra)
  out <- unname(lookup[name])
  ifelse(is.na(out), name, out)
}

#' Read one sheet from the data/ folder.
#'
#' @param file_name File name inside data/.
#' @param sheet Sheet index or name.
#' @return A data frame.
read_data_sheet <- function(file_name, sheet = 1) {
  suppressMessages(
    as.data.frame(readxl::read_excel(here::here("data", file_name), sheet = sheet))
  )
}

#' Load the environmental table, one row per sampling plot.
#'
#' Reads `environment_with_shannon.xlsx`, which holds every column of the
#' other three environment files plus the Shannon index supplied with the
#' data. The locality is derived from the plot ID prefix with `locality_map`.
#'
#' @return Data frame with plot_id, locality_code, locality, the nine
#'   environmental variables, forest_type as a factor and shannon_supplied.
load_environment <- function() {
  raw <- read_data_sheet("environment_with_shannon.xlsx")
  stopifnot(all(c("plot_id", variable_map$name, "shannon_index") %in% names(raw)))
  names(raw)[names(raw) == "shannon_index"] <- "shannon_supplied"

  raw$locality_code <- sub("[0-9]+$", "", raw$plot_id)
  raw$locality <- locality_map$locality[match(raw$locality_code, locality_map$code)]
  stopifnot(!anyNA(raw$locality))
  raw$locality <- factor(raw$locality, levels = locality_map$locality)
  raw$forest_type <- factor(raw$forest_type, levels = c(1, 2), labels = c("Type 1", "Type 2"))

  raw[, c("plot_id", "locality_code", "locality", variable_map$name, "shannon_supplied")]
}

#' Load the species abundance matrix (plots in rows, species in columns).
#'
#' The sheet has no plot ID column. Rows are in the same order as in the
#' environmental table (35 rows, seven blocks of five), so plot IDs are taken
#' from there. One column header contains a stray space ("Eur _pul") and is
#' cleaned in code.
#'
#' @param plot_ids Plot IDs in row order, from `load_environment()`.
#' @return Numeric data frame with plot IDs as row names.
load_species <- function(plot_ids) {
  raw <- read_data_sheet("species_abundance.xlsx")
  stopifnot(nrow(raw) == length(plot_ids))
  names(raw) <- gsub(" ", "", names(raw))
  rownames(raw) <- plot_ids
  raw
}

#' Load the network sheets.
#'
#' Nodes are species, labelled S1 to S54; an edge weight is the number of
#' microplots in which two species occur together. The species names come from
#' Table 24 of the thesis (Ilic 2019) and are kept in `network_species.csv`.
#'
#' @return List with `nodes` (node_id, abundance, species, liverwort,
#'   thesis_community) and `edges` (from, to, weight).
load_network <- function() {
  nodes <- read_data_sheet("network_nodes.xlsx")
  stopifnot(identical(names(nodes), c("node_id", "abundance")))
  species <- utils::read.csv(here::here("data", "network_species.csv"), stringsAsFactors = FALSE)
  stopifnot(setequal(species$node_id, nodes$node_id))
  extra <- species[match(nodes$node_id, species$node_id), c("species", "liverwort", "thesis_community")]
  nodes <- cbind(nodes, extra, row.names = NULL)
  edges <- read_data_sheet("network_edges.xlsx")
  list(nodes = nodes, edges = edges)
}

#' Check that the duplicated data files agree with each other.
#'
#' The repository holds four versions of the environmental table and two of
#' the species table. This confirms they contain the same numbers, so that
#' reading only one of each is safe.
#'
#' @return Data frame with one row per comparison and a logical `identical`.
check_data_consistency <- function() {
  base <- read_data_sheet("environment.xlsx")
  no_ft <- read_data_sheet("environment_without_forest_type.xlsx")
  by_loc <- read_data_sheet("environment_by_locality.xlsx")
  with_h <- read_data_sheet("environment_with_shannon.xlsx")
  spec <- read_data_sheet("species_abundance.xlsx")
  spec_copy <- read_data_sheet("species_abundance_working_copy.xlsx")
  same <- function(a, b) isTRUE(all.equal(a, b, check.attributes = FALSE))
  data.frame(
    comparison = c(
      "environment vs environment_without_forest_type (8 shared variables)",
      "environment vs environment_by_locality (9 variables)",
      "environment vs environment_with_shannon (9 variables)",
      "species_abundance vs species_abundance_working_copy (sheet 1)"
    ),
    identical = c(
      same(base[, 2:9], no_ft[, 2:9]),
      same(base[, 2:10], by_loc[, 2:10]),
      same(base[, 2:10], with_h[, 2:10]),
      same(spec, spec_copy)
    )
  )
}

# Translate the column headers of the data files to English.
#
# The files in data/ came with short codes or non-English headers. This
# script rewrites only the header row (row 1) of the sheets listed below.
# It does not touch any data cell, the row order, or the number of rows and
# columns. Species columns (abbreviated Latin names) and the edge list
# (already "from", "to", "weight") are left exactly as they were.
#
# The script was run once, on the files as they were in commit 5a21ec5
# (under their old file names). It is safe to run again: a header that is
# already translated is left alone. The check at the end compares every
# cell below the header row with the version stored in that commit.
#
# Run from the project root:  Rscript data-raw/translate_data.R

library(openxlsx)

original_commit <- "5a21ec5"

# Old header -> new header. An empty old header means the cell was blank.
environment_headers <- c(
  pH = "soil_ph",
  sm = "soil_moisture",
  st = "soil_temperature",
  hc = "herb_cover",
  lc = "litter_cover",
  sd = "stream_distance",
  tn = "tree_count",
  bn = "shrub_count",
  ft = "forest_type",
  Shannon = "shannon_index"
)

# One entry per file: old file name (as in the original commit), the header
# of the first column before and after, and the remaining header mapping.
files <- list(
  list(
    new = "environment.xlsx", old = "Env.xlsx",
    first = c(old = "", new = "plot_id"), headers = environment_headers
  ),
  list(
    new = "environment_without_forest_type.xlsx", old = "Env2.xlsx",
    first = c(old = "A", new = "plot_id"), headers = environment_headers
  ),
  list(
    new = "environment_by_locality.xlsx", old = "EnvN.xlsx",
    first = c(old = "site", new = "locality_code"), headers = environment_headers
  ),
  list(
    new = "environment_with_shannon.xlsx", old = "EnvV.xlsx",
    first = c(old = "A", new = "plot_id"), headers = environment_headers
  ),
  list(
    new = "network_nodes.xlsx", old = "nodes.xlsx",
    first = c(old = "oznaka", new = "node_id"), headers = c(Abudance = "abundance")
  )
)

# Files whose contents are not changed (only renamed), checked as well.
unchanged <- c(
  "species_abundance.xlsx" = "Spec.xlsx",
  "species_abundance_working_copy.xlsx" = "Spec_1.xlsx",
  "network_edges.xlsx" = "edges.xlsx"
)

translate_headers <- function(path, first, headers) {
  workbook <- loadWorkbook(path)
  header <- read.xlsx(path, sheet = 1, rows = 1, colNames = FALSE, skipEmptyCols = FALSE)
  header <- if (is.null(header)) character(0) else unlist(header[1, ], use.names = FALSE)
  n_cols <- ncol(read.xlsx(path, sheet = 1, startRow = 2, colNames = FALSE, skipEmptyCols = FALSE))
  # A blank first header cell is dropped by the reader; put it back.
  if (length(header) == n_cols - 1) header <- c("", header)
  header[is.na(header)] <- ""
  stopifnot(length(header) == n_cols)

  translated <- header
  if (header[1] == first[["old"]]) translated[1] <- first[["new"]]
  hit <- match(header, names(headers))
  translated[!is.na(hit)] <- unname(headers[hit[!is.na(hit)]])

  if (!identical(translated, header)) {
    writeData(workbook, sheet = 1, x = as.data.frame(t(translated)), startRow = 1, startCol = 1, colNames = FALSE)
    saveWorkbook(workbook, path, overwrite = TRUE)
  }
  invisible(translated)
}

# Read every cell of every sheet as text, without treating row 1 as a header.
read_all_cells <- function(path) {
  sheets <- readxl::excel_sheets(path)
  lapply(stats::setNames(sheets, sheets), function(s) {
    suppressMessages(as.matrix(readxl::read_excel(path, sheet = s, col_names = FALSE, col_types = "text")))
  })
}

# Compare a current file with its version in the original commit.
verify_file <- function(new_name, old_name, header_changed) {
  old_path <- tempfile(fileext = ".xlsx")
  on.exit(unlink(old_path))
  system2("git", c("show", sprintf("%s:data/%s", original_commit, old_name)), stdout = old_path)
  old <- read_all_cells(old_path)
  new <- read_all_cells(file.path("data", new_name))
  stopifnot(identical(names(old), names(new)))
  for (s in names(old)) {
    a <- old[[s]]
    b <- new[[s]]
    # Sheet 1 of a translated file: compare everything below the header row.
    # readxl drops a leading blank header cell together with nothing else, so
    # the dimensions are the same before and after.
    rows <- if (header_changed && s == names(old)[1]) -1 else seq_len(nrow(a))
    stopifnot(identical(dim(a), dim(b)))
    same <- identical(unname(a[rows, , drop = FALSE]), unname(b[rows, , drop = FALSE]))
    if (!same) stop("Data cells differ in ", new_name, ", sheet ", s)
  }
  TRUE
}

for (f in files) translate_headers(file.path("data", f$new), f$first, f$headers)

for (f in files) verify_file(f$new, f$old, header_changed = TRUE)
for (i in seq_along(unchanged)) verify_file(names(unchanged)[i], unchanged[[i]], header_changed = FALSE)
message("All data cells are identical to commit ", original_commit, ".")

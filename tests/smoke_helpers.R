# Run from the repository root; no participant data or pipeline execution.
stopifnot(file.exists("00_config.R"), file.exists("run_stage.R"))
r_files <- list.files(".", pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
stopifnot(length(r_files) >= 16L)
for (path in r_files) parse(file = path, encoding = "UTF-8")
cat("PASS: parsed", length(r_files), "R files\n")

helpers <- new.env(parent = globalenv())
sys.source("00_config.R", envir = helpers)
stopifnot(isTRUE(all.equal(helpers$normalize_01(c(2, 4, 6)), c(0, 0.5, 1))),
          identical(helpers$normalize_01(c(7, 7)), c(0.5, 0.5)),
          helpers$find_elbow_point(c(1, 2)) == 2L,
          helpers$find_elbow_point_cumulative(c(1, 2)) == 2L)
boot <- helpers$build_case_bootstrap_indices(
  list(c(2L, 5L, 2L, 1L, 3L), c(5L, 5L, 2L, 4L)), c(2L, 5L), 2L)
stopifnot(identical(boot$indices[[1]], c(1L, 2L, 1L)),
          identical(boot$indices[[2]], c(2L, 2L, 1L)))
cat("PASS: normalization, small-input elbow, and case-index mapping\n")

# Extract one function without sourcing modules with noninteractive autoruns.
nodes <- parse("04_patient_clustering.R", encoding = "UTF-8")
found <- FALSE
for (node in nodes) {
  if (is.call(node) && identical(node[[1]], as.name("<-")) &&
      identical(node[[2]], as.name("calculate_silhouette_blockwise"))) {
    eval(node, envir = helpers)
    found <- TRUE
  }
}
stopifnot(found)
reference_silhouette <- function(x, labels) {
  distances <- as.matrix(dist(x))
  groups <- split(seq_len(nrow(x)), labels)
  mean(vapply(seq_len(nrow(x)), function(i) {
    own <- groups[[as.character(labels[i])]]
    if (length(own) == 1L) return(0)
    a <- mean(distances[i, setdiff(own, i)])
    other <- groups[names(groups) != as.character(labels[i])]
    b <- min(vapply(other, function(g) mean(distances[i, g]), numeric(1)))
    if (max(a, b) == 0) 0 else (b - a) / max(a, b)
  }, numeric(1)))
}
x <- matrix(c(0, 0, 0, 1, 1, 0, 8, 8, 8, 9, 9, 8, 20, 20), ncol = 2, byrow = TRUE)
labels <- c(3L, 3L, 3L, 7L, 7L, 7L, 12L)
expected <- reference_silhouette(x, labels)
for (block in c(1L, 2L, 20L)) {
  invisible(capture.output(actual <- helpers$calculate_silhouette_blockwise(x, labels, block)))
  stopifnot(abs(actual - expected) < 1e-12)
}
if (requireNamespace("cluster", quietly = TRUE)) {
  # cluster::silhouette requires consecutive integer labels.
  lib_score <- mean(cluster::silhouette(match(labels, unique(labels)), dist(x))[, 3])
  stopifnot(abs(expected - lib_score) < 1e-12)
}
cat("PASS: blockwise silhouette agrees with direct distances, including singleton\n")

source("examples/generate_synthetic_input.R", local = helpers)
path <- tempfile(fileext = ".csv")
helpers$generate_synthetic_input(path, n_cases = 30L, n_controls = 30L, n_features = 12L)
demo <- read.csv(path, check.names = FALSE)
stopifnot(nrow(demo) == 60L, ncol(demo) == 14L,
          !anyDuplicated(demo$f.eid), all(grepl("^SYN", demo$f.eid)),
          all(table(demo$phenotype) == 30L),
          all(vapply(demo[-c(1L, 2L)], function(x) all(is.finite(x)), logical(1))))
overwrite <- tryCatch({helpers$generate_synthetic_input(path); FALSE}, error = function(e) TRUE)
unlink(path)
stopifnot(overwrite)
cat("PASS: synthetic input schema and overwrite protection\n")

entry <- new.env(parent = globalenv())
sys.source("run_stage.R", envir = entry)
if (!interactive()) {
  err <- tryCatch(entry$run_stage(), error = function(e) e)
  stopifnot(inherits(err, "error"), grepl("interactive R", conditionMessage(err)))
}
cat("PASS: wrapper rejects unintended noninteractive analysis\n")
cat("All lightweight checks passed. Full pipeline was not executed.\n")

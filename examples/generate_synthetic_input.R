# Artificial input-format demonstration; contains no source participant data.
generate_synthetic_input <- function(path = "input/synthetic_demo.csv",
                                     n_cases = 300L, n_controls = 300L,
                                     n_features = 40L, seed = 20261117L) {
  counts <- c(n_cases, n_controls, n_features)
  if (length(n_cases) != 1L || length(n_controls) != 1L ||
      length(n_features) != 1L || !is.numeric(counts) ||
      any(!is.finite(counts)) || any(counts != floor(counts)) ||
      n_cases < 30L || n_controls < 30L || n_features < 12L) {
    stop("Use integer counts: at least 30 cases, 30 controls, and 12 features.")
  }
  if (file.exists(path)) stop("Refusing to overwrite an existing input file: ", path)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  n <- n_cases + n_controls
  phenotype <- c(rep(1L, n_cases), rep(0L, n_controls))
  artificial_groups <- rep(1:3, length.out = n_cases)
  measurements <- matrix(rnorm(n * n_features), nrow = n)
  for (j in seq_len(n_features)) {
    measurements[seq_len(n_cases), j] <- measurements[seq_len(n_cases), j] +
      0.8 + 0.6 * (artificial_groups == ((j - 1L) %% 3L + 1L))
  }
  colnames(measurements) <- sprintf("synthetic_feature_%02d", seq_len(n_features))
  demo <- data.frame(f.eid = sprintf("SYN%06d", seq_len(n)),
                     phenotype = phenotype, measurements, check.names = FALSE)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(demo, path, row.names = FALSE, quote = TRUE)
  message("Wrote artificial input: ", path, " (", n, " rows).")
  invisible(path)
}

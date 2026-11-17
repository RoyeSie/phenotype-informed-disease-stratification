#!/usr/bin/env Rscript
# Generate bootstrap indices (stratified by case/control)

library(data.table)

source("00_config.R")

generate_bootstrap_samples <- function(n_bootstrap = config$bootstrap_n) {
  set_working_dir("feature_selection")

  cat("====================================\n")
  cat("Generating Bootstrap Sample Indices\n")
  cat("====================================\n\n")

  input_path <- get_input_path()
  cat("Loading dataset:", input_path, "\n")
  disease_data <- fread(input_path)
  n_samples <- nrow(disease_data)
  y <- disease_data$phenotype

  case_idx <- which(y == 1)
  control_idx <- which(y == 0)
  n_cases <- length(case_idx)
  n_controls <- length(control_idx)

  cat("Total samples:", n_samples, "\n")
  cat("Cases:", n_cases, "\n")
  cat("Controls:", n_controls, "\n")
  cat("Case proportion:", round(n_cases / n_samples, 3), "\n\n")

  bootstrap_indices <- list()

  cat("Generating", n_bootstrap, "stratified bootstrap samples...\n")
  for (i in 1:n_bootstrap) {
    set.seed(config$bootstrap_seed_base + i)

    sampled_cases <- sample(case_idx, n_cases, replace = TRUE)
    sampled_controls <- sample(control_idx, n_controls, replace = TRUE)
    bootstrap_indices[[i]] <- c(sampled_cases, sampled_controls)

    if (i %% 50 == 0) {
      cat("  Generated", i, "bootstrap samples\n")
    }
  }

  output_file <- resolve_bootstrap_file()
  save(bootstrap_indices, file = output_file)
  cat("\nBootstrap indices saved to:", output_file, "\n")

  cat("\n=== Bootstrap Summary ===\n")
  cat("Number of bootstrap samples:", length(bootstrap_indices), "\n")
  cat("Sample size per bootstrap:", length(bootstrap_indices[[1]]), "\n")
  cat("File saved:", output_file, "\n")

  return(bootstrap_indices)
}

if (!interactive()) {
  generate_bootstrap_samples(config$bootstrap_n)
}

#!/usr/bin/env Rscript
# Elastic Net bootstrap and selection

library(data.table)
library(glmnet)
library(parallel)
library(doParallel)
library(foreach)

source("00_config.R")

setup_parallel_glmnet <- function(n_cores = config$elnet_n_cores) {
  cat("Setting up parallel backend with", n_cores, "cores...\n")
  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  clusterEvalQ(cl, {
    library(glmnet)
    library(data.table)
  })
  return(cl)
}

run_elnet_bootstrap_fixed <- function(bootstrap_file = NULL, n_cores = config$elnet_n_cores, batch_size = config$batch_size, alpha = 0.5) {
  set_working_dir("feature_selection")

  cat("====================================\n")
  cat("Parallel Elastic Net with Pre-defined Bootstrap Samples\n")
  cat("====================================\n\n")

  cl <- setup_parallel_glmnet(n_cores)

  disease_data <- fread(get_input_path())
  X <- as.matrix(disease_data[, -c("f.eid", "phenotype"), with = FALSE])
  y <- disease_data$phenotype
  feature_names <- colnames(X)

  cat("Normalizing features...\n")
  X_normalized <- apply(X, 2, normalize_01)

  if (is.null(bootstrap_file)) {
    bootstrap_file <- resolve_bootstrap_file()
  }
  cat("Loading bootstrap indices from:", bootstrap_file, "\n")
  load(bootstrap_file)
  n_bootstrap <- length(bootstrap_indices)
  cat("Number of bootstrap samples:", n_bootstrap, "\n")
  cat("Batch size:", batch_size, "\n")
  cat("Number of cores:", n_cores, "\n")
  cat("Alpha (mixing parameter):", alpha, "\n\n")

  elnet_coefficients <- matrix(0, nrow = n_bootstrap, ncol = ncol(X_normalized))
  colnames(elnet_coefficients) <- feature_names
  elnet_selected <- matrix(0, nrow = n_bootstrap, ncol = ncol(X_normalized))
  colnames(elnet_selected) <- feature_names

  n_batches <- ceiling(n_bootstrap / batch_size)
  start_time <- Sys.time()

  for (batch in 1:n_batches) {
    start_idx <- (batch - 1) * batch_size + 1
    end_idx <- min(batch * batch_size, n_bootstrap)
    current_batch_size <- end_idx - start_idx + 1

    cat("Processing batch", batch, "of", n_batches, "(samples", start_idx, "to", end_idx, ")...\n")

    batch_bootstrap_indices <- bootstrap_indices[start_idx:end_idx]
    clusterExport(cl, c("X_normalized", "y", "batch_bootstrap_indices", "alpha"), envir = environment())

    batch_results <- foreach(i = 1:current_batch_size, .packages = c("glmnet")) %dopar% {
      sample_idx <- batch_bootstrap_indices[[i]]
      X_boot <- X_normalized[sample_idx, ]
      y_boot <- y[sample_idx]

      cv_elnet <- cv.glmnet(
        X_boot, y_boot,
        alpha = alpha,
        family = "binomial",
        nfolds = 5
      )

      best_lambda <- cv_elnet$lambda.min
      elnet_model <- glmnet(
        X_boot, y_boot,
        alpha = alpha,
        lambda = best_lambda,
        family = "binomial"
      )

      coef_values <- as.numeric(coef(elnet_model)[-1])
      selected <- as.numeric(coef_values != 0)

      list(coefficients = coef_values, selected = selected)
    }

    for (i in 1:current_batch_size) {
      global_idx <- start_idx + i - 1
      elnet_coefficients[global_idx, ] <- batch_results[[i]]$coefficients
      elnet_selected[global_idx, ] <- batch_results[[i]]$selected
    }

    elapsed <- difftime(Sys.time(), start_time, units = "mins")
    cat("  Batch", batch, "completed. Total time:", round(elapsed, 2), "mins\n")
    cat("  Progress:", round(end_idx / n_bootstrap * 100, 1), "%\n\n")
  }

  stopCluster(cl)

  elnet_results <- data.frame(
    feature = feature_names,
    mean_coef = colMeans(elnet_coefficients),
    sd_coef = apply(elnet_coefficients, 2, sd),
    median_coef = apply(elnet_coefficients, 2, median),
    selection_freq = colMeans(elnet_selected),
    stringsAsFactors = FALSE
  )

  elnet_results <- elnet_results[order(elnet_results$selection_freq, decreasing = TRUE), ]

  fwrite(elnet_results, file.path(config$data_dir_feature_selection, config$files$elnet_results_csv))
  save(elnet_coefficients, elnet_selected,
       file = file.path(config$data_dir_feature_selection, config$files$elnet_coeffs_rdata))

  cat("=== Elastic Net Complete ===\n")
  total_time <- difftime(Sys.time(), start_time, units = "mins")
  cat("Total time:", round(total_time, 2), "minutes\n")

  return(elnet_results)
}

select_elnet_features <- function() {
  set_working_dir("feature_selection")
  cat("====================================\n")
  cat("Elastic Net Feature Selection using Elbow Method\n")
  cat("====================================\n\n")

  elnet_results <- fread(file.path(config$data_dir_feature_selection, config$files$elnet_results_csv))
  cat("Loaded Elastic Net results with", nrow(elnet_results), "features\n")

  elnet_results <- elnet_results[order(selection_freq, decreasing = TRUE)]
  elbow_idx <- find_elbow_point(elnet_results$selection_freq)

  cat("Elbow point detected at index:", elbow_idx, "\n")
  cat("Selection frequency at elbow:", round(elnet_results$selection_freq[elbow_idx], 3), "\n")

  selected_features <- elnet_results$feature[1:elbow_idx]
  cat("Elastic Net selected", length(selected_features), "features\n\n")

  selected_df <- data.frame(feature = selected_features)
  fwrite(selected_df, file.path(config$data_dir_feature_selection, config$files$selected_features_elnet))

  return(selected_features)
}

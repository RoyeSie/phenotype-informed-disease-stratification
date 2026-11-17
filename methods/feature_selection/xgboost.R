#!/usr/bin/env Rscript
# XGBoost bootstrap and selection (single pass)

library(data.table)
library(xgboost)

source("00_config.R")

run_xgboost_bootstrap <- function(bootstrap_file = NULL, n_cores = config$xgb_n_cores) {
  set_working_dir("feature_selection")

  cat("====================================\n")
  cat("XGBoost Bootstrap (Full)\n")
  cat("====================================\n\n")

  disease_data <- fread(get_input_path())
  X <- as.matrix(disease_data[, -c("f.eid", "phenotype"), with = FALSE])
  y <- disease_data$phenotype
  feature_names <- colnames(X)
  y_numeric <- as.numeric(y)

  cat("Normalizing features...\n")
  X_normalized <- apply(X, 2, normalize_01)

  if (is.null(bootstrap_file)) {
    bootstrap_file <- resolve_bootstrap_file()
  }
  cat("Loading bootstrap indices from:", bootstrap_file, "\n")
  load(bootstrap_file)

  n_bootstrap <- length(bootstrap_indices)
  cat("Processing bootstrap samples 1-", n_bootstrap, "\n", sep = "")
  cat("Number of bootstrap samples:", n_bootstrap, "\n")
  cat("XGBoost cores:", n_cores, "\n\n")

  xgb_gain <- matrix(0, nrow = n_bootstrap, ncol = ncol(X_normalized))
  colnames(xgb_gain) <- feature_names
  xgb_cover <- matrix(0, nrow = n_bootstrap, ncol = ncol(X_normalized))
  colnames(xgb_cover) <- feature_names
  xgb_frequency <- matrix(0, nrow = n_bootstrap, ncol = ncol(X_normalized))
  colnames(xgb_frequency) <- feature_names

  params <- list(
    objective = "binary:logistic",
    eval_metric = "logloss",
    max_depth = 6,
    eta = 0.1,
    nthread = n_cores
  )

  start_time <- Sys.time()

  for (i in 1:n_bootstrap) {
    sample_idx <- bootstrap_indices[[i]]
    X_boot <- X_normalized[sample_idx, ]
    y_boot <- y_numeric[sample_idx]

    dtrain <- xgb.DMatrix(data = X_boot, label = y_boot)

    set.seed(config$bootstrap_seed_base + i)
    xgb_model <- xgb.train(
      params = params,
      data = dtrain,
      nrounds = config$xgb_nrounds,
      verbose = 0
    )

    importance <- xgb.importance(feature_names = colnames(X_boot), model = xgb_model)

    gain_vec <- rep(0, ncol(X_normalized))
    cover_vec <- rep(0, ncol(X_normalized))
    freq_vec <- rep(0, ncol(X_normalized))
    names(gain_vec) <- feature_names
    names(cover_vec) <- feature_names
    names(freq_vec) <- feature_names

    if (!is.null(importance) && nrow(importance) > 0) {
      valid_features <- importance$Feature[importance$Feature %in% feature_names]
      if (length(valid_features) > 0) {
        importance_valid <- importance[importance$Feature %in% valid_features, ]
        gain_vec[importance_valid$Feature] <- importance_valid$Gain
        cover_vec[importance_valid$Feature] <- importance_valid$Cover
        freq_vec[importance_valid$Feature] <- importance_valid$Frequency
      }
    }

    xgb_gain[i, ] <- gain_vec
    xgb_cover[i, ] <- cover_vec
    xgb_frequency[i, ] <- freq_vec

    if (i %% 10 == 0) {
      elapsed <- difftime(Sys.time(), start_time, units = "mins")
      cat("  Bootstrap", i, "completed. Total time:", round(elapsed, 2), "mins\n")
      cat("  Progress:", round(i / n_bootstrap * 100, 1), "%\n")
    }
  }

  xgb_results <- data.frame(
    feature = feature_names,
    mean_gain = colMeans(xgb_gain),
    mean_cover = colMeans(xgb_cover),
    mean_frequency = colMeans(xgb_frequency),
    stringsAsFactors = FALSE
  )

  xgb_results <- xgb_results[order(xgb_results$mean_gain, decreasing = TRUE), ]

  fwrite(xgb_results, file.path(config$data_dir_feature_selection, config$files$xgb_results_csv))
  save(xgb_gain, xgb_cover, xgb_frequency,
       file = file.path(config$data_dir_feature_selection, config$files$xgb_importance_rdata))

  cat("\n=== XGBoost Complete ===\n")
  total_time <- difftime(Sys.time(), start_time, units = "mins")
  cat("Total time:", round(total_time, 2), "minutes\n")

  return(xgb_results)
}

select_xgboost_features_mean_gain <- function() {
  set_working_dir("feature_selection")
  cat("====================================\n")
  cat("XGBoost Feature Selection using Cumulative Gain + Elbow Method\n")
  cat("====================================\n\n")

  xgb_results <- fread(file.path(config$data_dir_feature_selection, config$files$xgb_results_csv))
  cat("Loaded XGBoost results with", nrow(xgb_results), "features\n")

  xgb_results_filtered <- xgb_results[mean_gain > quantile(mean_gain, 0.1)]
  cat("After filtering low gains:", nrow(xgb_results_filtered), "features remain\n")

  elbow_idx <- find_elbow_point_cumulative(xgb_results_filtered$mean_gain)

  cat("Elbow point detected at index:", elbow_idx, "\n")
  cat("Mean gain at elbow:", round(xgb_results_filtered$mean_gain[elbow_idx], 6), "\n")

  selected_features <- xgb_results_filtered$feature[1:elbow_idx]
  cat("XGBoost (Cumulative Gain) selected", length(selected_features), "features\n\n")

  selected_df <- data.frame(feature = selected_features)
  fwrite(selected_df, file.path(config$data_dir_feature_selection, config$files$selected_features_xgb_mean))

  return(selected_features)
}

select_xgboost_features_bootstrap_freq <- function() {
  set_working_dir("feature_selection")
  cat("====================================\n")
  cat("XGBoost Feature Selection using Bootstrap Frequency + Elbow Method\n")
  cat("====================================\n\n")

  load(file.path(config$data_dir_feature_selection, config$files$xgb_importance_rdata))

  cat("Processing", nrow(xgb_gain), "bootstrap samples...\n")

  feature_names <- colnames(xgb_gain)
  feature_selected_count <- rep(0, length(feature_names))
  names(feature_selected_count) <- feature_names

  for (i in 1:nrow(xgb_gain)) {
    bootstrap_gains <- xgb_gain[i, ]
    nonzero_features <- feature_names[bootstrap_gains > 0]
    if (length(nonzero_features) > 0) {
      sorted_gains <- sort(bootstrap_gains[bootstrap_gains > 0], decreasing = TRUE)

      if (length(sorted_gains) >= 3) {
        elbow_idx <- find_elbow_point(sorted_gains)
        selected_features_this_bootstrap <- names(sorted_gains)[1:elbow_idx]

        feature_selected_count[selected_features_this_bootstrap] <-
          feature_selected_count[selected_features_this_bootstrap] + 1
      }
    }

    if (i %% 50 == 0) {
      cat("  Processed", i, "bootstrap samples\n")
    }
  }

  selection_frequency <- feature_selected_count / nrow(xgb_gain)

  xgb_freq_results <- data.frame(
    feature = feature_names,
    selection_freq = selection_frequency,
    selection_count = feature_selected_count,
    stringsAsFactors = FALSE
  )

  xgb_freq_results <- xgb_freq_results[order(xgb_freq_results$selection_freq, decreasing = TRUE), ]
  elbow_idx <- find_elbow_point(xgb_freq_results$selection_freq)

  cat("Elbow point detected at index:", elbow_idx, "\n")
  cat("Selection frequency at elbow:", round(xgb_freq_results$selection_freq[elbow_idx], 3), "\n")

  selected_features <- xgb_freq_results$feature[1:elbow_idx]
  cat("XGBoost (Bootstrap Frequency) selected", length(selected_features), "features\n\n")

  fwrite(xgb_freq_results, file.path(config$data_dir_feature_selection, config$files$xgb_selection_freq_csv))
  selected_df <- data.frame(feature = selected_features)
  fwrite(selected_df, file.path(config$data_dir_feature_selection, config$files$selected_features_xgb_freq))

  return(selected_features)
}

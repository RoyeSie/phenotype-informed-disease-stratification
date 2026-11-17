#!/usr/bin/env Rscript
# Feature selection orchestration and dataset creation

library(data.table)

source("00_config.R")
source("methods/feature_selection/lasso.R")
source("methods/feature_selection/elnet.R")
source("methods/feature_selection/xgboost.R")

create_filtered_datasets <- function(lasso_features, elnet_features, xgb_mean_features, xgb_freq_features) {
  set_working_dir("feature_selection")

  cat("====================================\n")
  cat("Creating Filtered Datasets\n")
  cat("====================================\n\n")

  original_data <- fread(get_input_path())
  cat("Original data dimensions:", dim(original_data), "\n\n")

  cat("Creating LASSO filtered dataset...\n")
  lasso_columns <- c("f.eid", "phenotype", lasso_features)
  available_lasso <- lasso_columns[lasso_columns %in% colnames(original_data)]
  missing_lasso <- lasso_columns[!lasso_columns %in% colnames(original_data)]
  if (length(missing_lasso) > 0) {
    cat("Warning: Missing LASSO features:", paste(missing_lasso, collapse = ", "), "\n")
  }
  lasso_data <- original_data[, available_lasso, with = FALSE]
  fwrite(lasso_data, file.path(config$data_dir_feature_selection, config$files$dataset_lasso))
  cat("LASSO dataset saved with", ncol(lasso_data), "columns\n")

  cat("Creating Elastic Net filtered dataset...\n")
  elnet_columns <- c("f.eid", "phenotype", elnet_features)
  available_elnet <- elnet_columns[elnet_columns %in% colnames(original_data)]
  missing_elnet <- elnet_columns[!elnet_columns %in% colnames(original_data)]
  if (length(missing_elnet) > 0) {
    cat("Warning: Missing Elastic Net features:", paste(missing_elnet, collapse = ", "), "\n")
  }
  elnet_data <- original_data[, available_elnet, with = FALSE]
  fwrite(elnet_data, file.path(config$data_dir_feature_selection, config$files$dataset_elnet))
  cat("Elastic Net dataset saved with", ncol(elnet_data), "columns\n")

  cat("Creating XGBoost (Mean Gain) filtered dataset...\n")
  xgb_mean_columns <- c("f.eid", "phenotype", xgb_mean_features)
  available_xgb_mean <- xgb_mean_columns[xgb_mean_columns %in% colnames(original_data)]
  missing_xgb_mean <- xgb_mean_columns[!xgb_mean_columns %in% colnames(original_data)]
  if (length(missing_xgb_mean) > 0) {
    cat("Warning: Missing XGBoost Mean features:", paste(missing_xgb_mean, collapse = ", "), "\n")
  }
  xgb_mean_data <- original_data[, available_xgb_mean, with = FALSE]
  fwrite(xgb_mean_data, file.path(config$data_dir_feature_selection, config$files$dataset_xgb_mean))
  cat("XGBoost (Mean Gain) dataset saved with", ncol(xgb_mean_data), "columns\n")

  cat("Creating XGBoost (Bootstrap Frequency) filtered dataset...\n")
  xgb_freq_columns <- c("f.eid", "phenotype", xgb_freq_features)
  available_xgb_freq <- xgb_freq_columns[xgb_freq_columns %in% colnames(original_data)]
  missing_xgb_freq <- xgb_freq_columns[!xgb_freq_columns %in% colnames(original_data)]
  if (length(missing_xgb_freq) > 0) {
    cat("Warning: Missing XGBoost Frequency features:", paste(missing_xgb_freq, collapse = ", "), "\n")
  }
  xgb_freq_data <- original_data[, available_xgb_freq, with = FALSE]
  fwrite(xgb_freq_data, file.path(config$data_dir_feature_selection, config$files$dataset_xgb_freq))
  cat("XGBoost (Bootstrap Frequency) dataset saved with", ncol(xgb_freq_data), "columns\n\n")

  cat("=== Feature Selection Summary ===\n")
  cat("LASSO selected features:", length(lasso_features), "\n")
  cat("Elastic Net selected features:", length(elnet_features), "\n")
  cat("XGBoost (Mean Gain) selected features:", length(xgb_mean_features), "\n")
  cat("XGBoost (Bootstrap Frequency) selected features:", length(xgb_freq_features), "\n\n")

  cat("Files created:\n")
  cat("-", config$files$selected_features_lasso, "\n")
  cat("-", config$files$selected_features_elnet, "\n")
  cat("-", config$files$selected_features_xgb_mean, "\n")
  cat("-", config$files$selected_features_xgb_freq, "\n")
  cat("-", config$files$dataset_lasso, "\n")
  cat("-", config$files$dataset_elnet, "\n")
  cat("-", config$files$dataset_xgb_mean, "\n")
  cat("-", config$files$dataset_xgb_freq, "\n")
}

run_automated_feature_selection <- function() {
  cat("========================================\n")
  cat("Automated Feature Selection Pipeline\n")
  cat("========================================\n\n")

  lasso_features <- select_lasso_features()
  elnet_features <- select_elnet_features()
  xgb_mean_features <- select_xgboost_features_mean_gain()
  xgb_freq_features <- select_xgboost_features_bootstrap_freq()

  create_filtered_datasets(lasso_features, elnet_features, xgb_mean_features, xgb_freq_features)

  cat("=== Pipeline Complete ===\n")

  return(list(
    lasso = lasso_features,
    elnet = elnet_features,
    xgboost_mean_gain = xgb_mean_features,
    xgboost_bootstrap_freq = xgb_freq_features
  ))
}

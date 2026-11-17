# Global configuration and shared helpers

detect_parallel_cores <- function(reserve = 2) {
  total <- NA_integer_
  if (requireNamespace("parallel", quietly = TRUE)) {
    total <- parallel::detectCores(logical = TRUE)
  }
  if (is.na(total) || total < 1) {
    total <- 4
  }
  return(max(1L, total - reserve))
}

default_cores <- detect_parallel_cores(2)

get_config_dir <- function() {
  this_file <- NULL
  if (!is.null(sys.frame(1)$ofile)) {
    this_file <- sys.frame(1)$ofile
  } else {
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(file_arg) == 1) {
      this_file <- sub("^--file=", "", file_arg)
    }
  }
  if (is.null(this_file)) {
    return(normalizePath(getwd(), winslash = "/", mustWork = FALSE))
  }
  return(normalizePath(dirname(this_file), winslash = "/", mustWork = FALSE))
}

default_root_dir <- get_config_dir()

config <- list(
  data_dir_feature_selection = default_root_dir,
  data_dir_clustering = default_root_dir,
  input_dir = NULL,
  auto_output_dir = TRUE,
  output_root_dir = "process",
  auto_output_prefix = TRUE,
  run_started_at = NULL,
  run_output_dir = NULL,
  bootstrap_n = 250,
  bootstrap_seed_base = 1000,
  parallel_n_cores = default_cores,
  lasso_n_cores = default_cores,
  elnet_n_cores = default_cores,
  xgb_n_cores = default_cores,
  batch_size = 25,
  xgb_nrounds = 50,
  consistency_n_boot = 250,
  consistency_k_range = 5:10,
  patient_k_range = 3:10,
  files = list(
    input_imputed = "Disease_features_imputed.csv",
    bootstrap_indices = NULL,
    lasso_results_csv = "lasso_bootstrap_results.csv",
    lasso_coeffs_rdata = "lasso_bootstrap_coefficients.RData",
    elnet_results_csv = "elnet_bootstrap_results.csv",
    elnet_coeffs_rdata = "elnet_bootstrap_coefficients.RData",
    xgb_results_csv = "xgboost_bootstrap_results.csv",
    xgb_importance_rdata = "xgboost_bootstrap_importance.RData",
    xgb_selection_freq_csv = "xgboost_bootstrap_selection_frequency.csv",
    selected_features_lasso = "selected_features_lasso.csv",
    selected_features_elnet = "selected_features_elnet.csv",
    selected_features_xgb_mean = "selected_features_xgboost_mean_gain.csv",
    selected_features_xgb_freq = "selected_features_xgboost_bootstrap_freq.csv",
    dataset_lasso = "Disease_features_lasso_selected.csv",
    dataset_elnet = "Disease_features_elnet_selected.csv",
    dataset_xgb_mean = "Disease_features_xgboost_mean_gain_selected.csv",
    dataset_xgb_freq = "Disease_features_xgboost_bootstrap_freq_selected.csv",
    consistency_kmeans_csv = "svd_kmeans_consistency_results.csv",
    consistency_hclust_csv = "svd_hclust_consistency_results.csv",
    consistency_gmm_csv = "svd_gmm_consistency_results.csv",
    consistency_kmeans_rdata = "svd_kmeans_consistency_analysis.RData",
    consistency_hclust_rdata = "svd_hclust_consistency_analysis.RData",
    consistency_gmm_rdata = "svd_gmm_consistency_analysis.RData",
    rankings_balanced = "fc_rankings_balanced.csv",
    rankings_conservative = "fc_rankings_conservative.csv",
    rankings_exploratory = "fc_rankings_exploratory.csv",
    detailed_metrics = "fc_detailed_metrics.csv",
    final_features_prefix = "Disease_final_",
    representatives_suffix = "_representatives.csv",
    cluster_assignments_suffix = "_cluster_assignments.csv",
    patient_final_file = "Disease_final_10_features.csv",
    patient_cases_normalized = "Disease_final_10_features_cases_normalized.csv",
    patient_silhouette_png = "patient_clustering_silhouette.png",
    patient_silhouette_csv = "patient_clustering_silhouette_table.csv",
    patient_ch_csv = "patient_clustering_CH_table.csv",
    patient_db_csv = "patient_clustering_DB_table.csv",
    patient_results_rdata = "patient_clustering_results.RData"
  )
)

set_working_dir <- function(stage = c("feature_selection", "clustering")) {
  stage <- match.arg(stage)
  if (stage == "feature_selection") {
    setwd(normalizePath(config$data_dir_feature_selection, winslash = "/", mustWork = FALSE))
  } else {
    setwd(normalizePath(config$data_dir_clustering, winslash = "/", mustWork = FALSE))
  }
}

get_input_dir <- function() {
  if (!is.null(config$input_dir)) {
    return(config$input_dir)
  }
  return(config$data_dir_feature_selection)
}

get_input_path <- function(filename = config$files$input_imputed) {
  if (file.exists(filename)) {
    return(filename)
  }
  return(file.path(get_input_dir(), filename))
}

infer_input_prefix <- function(filename = config$files$input_imputed) {
  base <- basename(filename)
  base <- sub("\\.[^.]+$", "", base)
  return(base)
}

apply_input_prefix_to_files <- function(prefix = NULL) {
  if (!isTRUE(config$auto_output_prefix)) {
    return(invisible(NULL))
  }

  if (is.null(prefix) || !nzchar(prefix)) {
    prefix <- infer_input_prefix()
  }
  if (!nzchar(prefix)) {
    return(invisible(NULL))
  }

  config$files$dataset_lasso <<- paste0(prefix, "_features_lasso_selected.csv")
  config$files$dataset_elnet <<- paste0(prefix, "_features_elnet_selected.csv")
  config$files$dataset_xgb_mean <<- paste0(prefix, "_features_xgboost_mean_gain_selected.csv")
  config$files$dataset_xgb_freq <<- paste0(prefix, "_features_xgboost_bootstrap_freq_selected.csv")
  config$files$final_features_prefix <<- paste0(prefix, "_final_")

  final_suffix <- "final_10_features.csv"
  match_final <- regexpr("final_\\d+_features\\.csv$", config$files$patient_final_file)
  if (match_final > 0) {
    final_suffix <- substr(config$files$patient_final_file, match_final, nchar(config$files$patient_final_file))
  }
  config$files$patient_final_file <<- paste0(prefix, "_", final_suffix)

  norm_suffix <- "final_10_features_cases_normalized.csv"
  match_norm <- regexpr("final_\\d+_features_cases_normalized\\.csv$", config$files$patient_cases_normalized)
  if (match_norm > 0) {
    norm_suffix <- substr(config$files$patient_cases_normalized, match_norm, nchar(config$files$patient_cases_normalized))
  }
  config$files$patient_cases_normalized <<- paste0(prefix, "_", norm_suffix)

  return(prefix)
}

init_run_output_dir <- function(output_root = config$output_root_dir, run_time = NULL) {
  if (!isTRUE(config$auto_output_dir)) {
    return(invisible(NULL))
  }

  if (is.null(config$run_started_at)) {
    config$run_started_at <<- Sys.time()
  }
  if (is.null(run_time)) {
    run_time <- config$run_started_at
  }

  ts <- format(run_time, "%Y%m%d_%H%M%S")
  output_dir <- file.path(output_root, ts)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)

  if (is.null(config$input_dir)) {
    config$input_dir <<- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  }
  config$data_dir_feature_selection <<- output_dir
  config$data_dir_clustering <<- output_dir
  config$run_output_dir <<- output_dir

  return(output_dir)
}

normalize_01 <- function(x) {
  x_min <- min(x, na.rm = TRUE)
  x_max <- max(x, na.rm = TRUE)
  if (x_max - x_min == 0) return(rep(0.5, length(x)))
  return((x - x_min) / (x_max - x_min))
}

find_elbow_point <- function(values) {
  n <- length(values)
  if (n < 3) return(n)

  x <- 1:n
  x1 <- 1; y1 <- values[1]
  x2 <- n; y2 <- values[n]

  distances <- abs((y2 - y1) * x - (x2 - x1) * values + x2 * y1 - y2 * x1) /
    sqrt((y2 - y1)^2 + (x2 - x1)^2)

  elbow_index <- which.max(distances)
  return(elbow_index)
}

find_elbow_point_cumulative <- function(values) {
  n <- length(values)
  if (n < 3) return(n)

  cum_values <- cumsum(values)
  total <- sum(values)
  cum_pct <- cum_values / total

  x <- 1:n
  x1 <- 1; y1 <- cum_pct[1]
  x2 <- n; y2 <- cum_pct[n]

  distances <- abs((y2 - y1) * x - (x2 - x1) * cum_pct + x2 * y1 - y2 * x1) /
    sqrt((y2 - y1)^2 + (x2 - x1)^2)

  elbow_index <- which.max(distances)
  return(elbow_index)
}

resolve_bootstrap_file <- function(bootstrap_file = NULL) {
  if (is.null(bootstrap_file) && !is.null(config$files$bootstrap_indices)) {
    return(config$files$bootstrap_indices)
  }
  if (is.null(bootstrap_file)) {
    bootstrap_file <- file.path(
      config$data_dir_feature_selection,
      paste0("bootstrap_indices_", config$bootstrap_n, ".RData")
    )
  }
  return(bootstrap_file)
}

load_bootstrap_indices <- function(bootstrap_file = NULL) {
  bootstrap_file <- resolve_bootstrap_file(bootstrap_file)
  if (!file.exists(bootstrap_file)) {
    stop("Bootstrap index file not found: ", bootstrap_file)
  }
  load(bootstrap_file)
  if (!exists("bootstrap_indices")) {
    stop("bootstrap_indices not found in file: ", bootstrap_file)
  }
  return(bootstrap_indices)
}

format_final_features_file <- function(k) {
  return(paste0(config$files$final_features_prefix, k, "_features.csv"))
}

format_representatives_file <- function(feature_set, cluster_method, k) {
  return(paste0(feature_set, "_", cluster_method, "_K", k, config$files$representatives_suffix))
}

format_cluster_assignments_file <- function(feature_set, cluster_method, k) {
  return(paste0(feature_set, "_", cluster_method, "_K", k, config$files$cluster_assignments_suffix))
}

build_case_bootstrap_indices <- function(bootstrap_indices, case_indices, n_boot) {
  n_boot_use <- min(n_boot, length(bootstrap_indices))
  if (n_boot_use < n_boot) {
    warning(
      "Requested n_boot = ", n_boot, " but only ", length(bootstrap_indices),
      " available. Using ", n_boot_use, "."
    )
  }
  boot_subset <- bootstrap_indices[1:n_boot_use]
  case_bootstrap <- lapply(boot_subset, function(idx) {
    case_full <- idx[idx %in% case_indices]
    case_positions <- match(case_full, case_indices)
    case_positions <- case_positions[!is.na(case_positions)]
    return(case_positions)
  })
  return(list(indices = case_bootstrap, n_boot = n_boot_use))
}

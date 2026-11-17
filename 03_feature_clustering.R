#!/usr/bin/env Rscript
# Feature clustering consistency and final selection

library(data.table)
library(mclust)
library(parallel)
library(doParallel)
library(foreach)

source("00_config.R")

load_all_feature_sets <- function() {
  set_working_dir("clustering")

  cat("Loading and preprocessing all datasets...\n")

  cat("Loading LASSO data...\n")
  lasso_data <- fread(config$files$dataset_lasso)
  feature_cols_lasso <- setdiff(colnames(lasso_data), c("f.eid", "phenotype"))
  full_features_lasso <- lasso_data[, ..feature_cols_lasso]
  normalized_lasso <- as.data.table(lapply(full_features_lasso, normalize_01))
  case_indices_lasso <- which(lasso_data$phenotype == 1)
  case_lasso <- normalized_lasso[case_indices_lasso, ]

  cat("Loading Elastic Net data...\n")
  elnet_data <- fread(config$files$dataset_elnet)
  feature_cols_elnet <- setdiff(colnames(elnet_data), c("f.eid", "phenotype"))
  full_features_elnet <- elnet_data[, ..feature_cols_elnet]
  normalized_elnet <- as.data.table(lapply(full_features_elnet, normalize_01))
  case_indices_elnet <- which(elnet_data$phenotype == 1)
  case_elnet <- normalized_elnet[case_indices_elnet, ]

  cat("Loading XGBoost data...\n")
  xgb_data <- fread(config$files$dataset_xgb_mean)
  feature_cols_xgb <- setdiff(colnames(xgb_data), c("f.eid", "phenotype"))
  full_features_xgb <- xgb_data[, ..feature_cols_xgb]
  normalized_xgb <- as.data.table(lapply(full_features_xgb, normalize_01))
  case_indices_xgb <- which(xgb_data$phenotype == 1)
  case_xgb <- normalized_xgb[case_indices_xgb, ]

  return(list(
    LASSO = list(data = case_lasso, case_indices = case_indices_lasso),
    ELNET = list(data = case_elnet, case_indices = case_indices_elnet),
    XGB = list(data = case_xgb, case_indices = case_indices_xgb)
  ))
}

setup_parallel_cluster <- function(n_cores = config$parallel_n_cores) {
  cat("Setting up parallel backend with", n_cores, "cores...\n")
  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  clusterEvalQ(cl, {
    library(mclust)
  })
  return(cl)
}

compute_kmeans_svd_consistency_parallel <- function(feature_data, n_boot = 500, k = 6, n_cores = config$parallel_n_cores,
                                                   bootstrap_indices = NULL) {
  cat("Computing K-means consistency in SVD space with k =", k, "\n")
  cat("Feature data dimensions:", dim(feature_data), "\n")

  Nf <- ncol(feature_data)
  if (Nf < 2) {
    cat("Warning: Less than 2 features, cannot compute consistency\n")
    return(list(overall_consistency = NA, pair_consistencies = NA))
  }

  pair_names <- combn(colnames(feature_data), 2, FUN = function(x) paste(x, collapse = ":"))

  if (is.null(bootstrap_indices)) {
    stop("bootstrap_indices must be provided (use pre-generated indices).")
  }
  n_boot_use <- min(n_boot, length(bootstrap_indices))
  if (n_boot_use < n_boot) {
    cat("Requested n_boot =", n_boot, "but only", length(bootstrap_indices),
        "available. Using", n_boot_use, "\n")
  }
  bootstrap_indices <- bootstrap_indices[1:n_boot_use]
  cat("Using pre-generated bootstrap indices:", n_boot_use, "\n")

  cl <- setup_parallel_cluster(n_cores)
  clusterExport(cl, c("feature_data", "k", "Nf", "bootstrap_indices"), envir = environment())

  start_time <- Sys.time()

  bootstrap_results <- foreach(b = 1:n_boot_use) %dopar% {
    sample_idx <- bootstrap_indices[[b]]
    data_b <- feature_data[sample_idx, ]

    sv <- svd(as.matrix(data_b), nu = 0, nv = ncol(data_b))
    F <- sweep(sv$v, 2, sv$d, `*`)
    rownames(F) <- colnames(data_b)
    r <- length(sv$d)
    Fq <- F[, 1:r, drop = FALSE]

    clust_res <- tryCatch(
      kmeans(Fq, centers = k, nstart = 20, iter.max = 100)$cluster,
      error = function(e) sample(1:k, Nf, replace = TRUE)
    )
    names(clust_res) <- colnames(feature_data)

    pairs <- combn(names(clust_res), 2)
    pair_indicators <- apply(pairs, 2, function(p) as.numeric(clust_res[p[1]] == clust_res[p[2]]))
    return(pair_indicators)
  }

  stopCluster(cl)

  pair_mat <- do.call(cbind, bootstrap_results)
  rownames(pair_mat) <- pair_names

  elapsed_time <- difftime(Sys.time(), start_time, units = "mins")
  cat("Bootstrap completed in", round(elapsed_time, 2), "minutes\n")

  pair_consistencies <- apply(pair_mat, 1, function(x) 1 - 4 * var(x))
  overall_consistency <- mean(pair_consistencies)

  cat("Overall consistency:", round(overall_consistency, 4), "\n\n")

  return(list(
    overall_consistency = overall_consistency,
    pair_consistencies = pair_consistencies,
    pair_matrix = pair_mat
  ))
}

compute_hclust_svd_consistency_parallel <- function(feature_data, n_boot = 500, k = 6, n_cores = config$parallel_n_cores,
                                                   bootstrap_indices = NULL) {
  cat("Computing Hierarchical clustering consistency in SVD space with k =", k, "\n")
  cat("Feature data dimensions:", dim(feature_data), "\n")

  Nf <- ncol(feature_data)
  if (Nf < 2) {
    cat("Warning: Less than 2 features, cannot compute consistency\n")
    return(list(overall_consistency = NA, pair_consistencies = NA))
  }

  pair_names <- combn(colnames(feature_data), 2, FUN = function(x) paste(x, collapse = ":"))

  if (is.null(bootstrap_indices)) {
    stop("bootstrap_indices must be provided (use pre-generated indices).")
  }
  n_boot_use <- min(n_boot, length(bootstrap_indices))
  if (n_boot_use < n_boot) {
    cat("Requested n_boot =", n_boot, "but only", length(bootstrap_indices),
        "available. Using", n_boot_use, "\n")
  }
  bootstrap_indices <- bootstrap_indices[1:n_boot_use]
  cat("Using pre-generated bootstrap indices:", n_boot_use, "\n")

  cl <- setup_parallel_cluster(n_cores)
  clusterExport(cl, c("feature_data", "k", "Nf", "bootstrap_indices"), envir = environment())

  start_time <- Sys.time()

  bootstrap_results <- foreach(b = 1:n_boot_use) %dopar% {
    sample_idx <- bootstrap_indices[[b]]
    data_b <- feature_data[sample_idx, ]

    sv <- svd(as.matrix(data_b), nu = 0, nv = ncol(data_b))
    F <- sweep(sv$v, 2, sv$d, `*`)
    rownames(F) <- colnames(data_b)
    r <- length(sv$d)
    Fq <- F[, 1:r, drop = FALSE]

    clust_res <- tryCatch({
      dist_mat <- dist(Fq)
      hc_res <- hclust(dist_mat, method = "ward.D2")
      cutree(hc_res, k = k)
    }, error = function(e) {
      sample(1:k, Nf, replace = TRUE)
    })

    names(clust_res) <- colnames(feature_data)

    pairs <- combn(names(clust_res), 2)
    pair_indicators <- apply(pairs, 2, function(p) as.numeric(clust_res[p[1]] == clust_res[p[2]]))
    return(pair_indicators)
  }

  stopCluster(cl)

  pair_mat <- do.call(cbind, bootstrap_results)
  rownames(pair_mat) <- pair_names

  elapsed_time <- difftime(Sys.time(), start_time, units = "mins")
  cat("Bootstrap completed in", round(elapsed_time, 2), "minutes\n")

  pair_consistencies <- apply(pair_mat, 1, function(x) 1 - 4 * var(x))
  overall_consistency <- mean(pair_consistencies)

  cat("Overall consistency:", round(overall_consistency, 4), "\n\n")

  return(list(
    overall_consistency = overall_consistency,
    pair_consistencies = pair_consistencies,
    pair_matrix = pair_mat
  ))
}

compute_gmm_svd_consistency_parallel <- function(feature_data, n_boot = 500, k = 6, n_cores = config$parallel_n_cores,
                                                bootstrap_indices = NULL) {
  cat("Computing GMM consistency in SVD space with k =", k, "\n")
  cat("Feature data dimensions:", dim(feature_data), "\n")

  Nf <- ncol(feature_data)
  if (Nf < 2) {
    cat("Warning: Less than 2 features, cannot compute consistency\n")
    return(list(overall_consistency = NA, pair_consistencies = NA))
  }

  pair_names <- combn(colnames(feature_data), 2, FUN = function(x) paste(x, collapse = ":"))

  if (is.null(bootstrap_indices)) {
    stop("bootstrap_indices must be provided (use pre-generated indices).")
  }
  n_boot_use <- min(n_boot, length(bootstrap_indices))
  if (n_boot_use < n_boot) {
    cat("Requested n_boot =", n_boot, "but only", length(bootstrap_indices),
        "available. Using", n_boot_use, "\n")
  }
  bootstrap_indices <- bootstrap_indices[1:n_boot_use]
  cat("Using pre-generated bootstrap indices:", n_boot_use, "\n")

  cl <- setup_parallel_cluster(n_cores)
  clusterExport(cl, c("feature_data", "k", "Nf", "bootstrap_indices"), envir = environment())

  start_time <- Sys.time()

  bootstrap_results <- foreach(b = 1:n_boot_use, .packages = c("mclust")) %dopar% {
    sample_idx <- bootstrap_indices[[b]]
    data_b <- feature_data[sample_idx, ]

    sv <- svd(as.matrix(data_b), nu = 0, nv = ncol(data_b))
    F <- sweep(sv$v, 2, sv$d, `*`)
    rownames(F) <- colnames(data_b)
    r <- length(sv$d)
    Fq <- F[, 1:r, drop = FALSE]

    clust_res <- tryCatch({
      gmm_result <- Mclust(Fq, G = k, verbose = FALSE)
      classification <- gmm_result$classification
      if (is.null(classification) || any(is.na(classification))) {
        sample(1:k, Nf, replace = TRUE)
      } else {
        classification
      }
    }, error = function(e) {
      sample(1:k, Nf, replace = TRUE)
    })

    names(clust_res) <- colnames(feature_data)

    pairs <- combn(names(clust_res), 2)
    pair_indicators <- apply(pairs, 2, function(p) as.numeric(clust_res[p[1]] == clust_res[p[2]]))
    return(pair_indicators)
  }

  stopCluster(cl)

  pair_mat <- do.call(cbind, bootstrap_results)
  rownames(pair_mat) <- pair_names

  elapsed_time <- difftime(Sys.time(), start_time, units = "mins")
  cat("Bootstrap completed in", round(elapsed_time, 2), "minutes\n")

  pair_consistencies <- apply(pair_mat, 1, function(x) 1 - 4 * var(x))
  overall_consistency <- mean(pair_consistencies)

  cat("Overall consistency:", round(overall_consistency, 4), "\n\n")

  return(list(
    overall_consistency = overall_consistency,
    pair_consistencies = pair_consistencies,
    pair_matrix = pair_mat
  ))
}

run_kmeans_consistency_analysis <- function(k_range = config$consistency_k_range, n_boot = config$consistency_n_boot,
                                           n_cores = config$parallel_n_cores, base_seed = 2024, bootstrap_file = NULL) {
  set_working_dir("clustering")

  cat("K-means Feature Clustering Consistency Analysis (SVD)\n")
  cat("Base random seed (unused with pre-generated indices):", base_seed, "\n\n")

  feature_sets <- load_all_feature_sets()
  bootstrap_indices_full <- load_bootstrap_indices(bootstrap_file)
  n_boot_use <- min(n_boot, length(bootstrap_indices_full))
  if (n_boot_use < n_boot) {
    cat("Requested n_boot =", n_boot, "but only", length(bootstrap_indices_full),
        "available. Using", n_boot_use, "\n")
  }

  case_bootstrap_by_method <- list()
  for (method_name in names(feature_sets)) {
    method_info <- feature_sets[[method_name]]
    case_bootstrap_by_method[[method_name]] <- build_case_bootstrap_indices(
      bootstrap_indices_full,
      method_info$case_indices,
      n_boot_use
    )
  }

  results_kmeans <- list()
  detailed_results <- list()

  for (k in k_range) {
    k_results <- list()
    k_detailed <- list()

    for (method_name in names(feature_sets)) {
      feature_data <- feature_sets[[method_name]]$data
      boot_info <- case_bootstrap_by_method[[method_name]]

      result <- compute_kmeans_svd_consistency_parallel(
        feature_data,
        n_boot = boot_info$n_boot,
        k = k,
        n_cores = n_cores,
        bootstrap_indices = boot_info$indices
      )

      k_results[[method_name]] <- result$overall_consistency
      k_detailed[[method_name]] <- list(
        overall = result$overall_consistency,
        pairs = result$pair_consistencies
      )
    }

    results_kmeans[[paste0("K", k)]] <- k_results
    detailed_results[[paste0("K", k)]] <- k_detailed
  }

  method_names <- names(feature_sets)
  df_kmeans <- data.frame(matrix(NA, nrow = length(method_names), ncol = length(k_range)))
  rownames(df_kmeans) <- method_names
  colnames(df_kmeans) <- paste0("K", k_range)

  for (k_name in names(results_kmeans)) {
    for (method in method_names) {
      df_kmeans[method, k_name] <- results_kmeans[[k_name]][[method]]
    }
  }

  fwrite(df_kmeans, config$files$consistency_kmeans_csv, row.names = TRUE)
  save(results_kmeans, detailed_results, df_kmeans,
       file = config$files$consistency_kmeans_rdata)

  cat("K-means analysis complete.\n")
  print(round(df_kmeans, 4))

  return(list(summary = df_kmeans, detailed = detailed_results, raw = results_kmeans))
}

run_hclust_consistency_analysis <- function(k_range = config$consistency_k_range, n_boot = config$consistency_n_boot,
                                           n_cores = config$parallel_n_cores, base_seed = 2024, bootstrap_file = NULL) {
  set_working_dir("clustering")

  cat("Hierarchical Clustering Feature Consistency Analysis (SVD)\n")
  cat("Base random seed (unused with pre-generated indices):", base_seed, "\n\n")

  feature_sets <- load_all_feature_sets()
  bootstrap_indices_full <- load_bootstrap_indices(bootstrap_file)
  n_boot_use <- min(n_boot, length(bootstrap_indices_full))
  if (n_boot_use < n_boot) {
    cat("Requested n_boot =", n_boot, "but only", length(bootstrap_indices_full),
        "available. Using", n_boot_use, "\n")
  }

  case_bootstrap_by_method <- list()
  for (method_name in names(feature_sets)) {
    method_info <- feature_sets[[method_name]]
    case_bootstrap_by_method[[method_name]] <- build_case_bootstrap_indices(
      bootstrap_indices_full,
      method_info$case_indices,
      n_boot_use
    )
  }

  results_hclust <- list()
  detailed_results <- list()

  for (k in k_range) {
    k_results <- list()
    k_detailed <- list()

    for (method_name in names(feature_sets)) {
      feature_data <- feature_sets[[method_name]]$data
      boot_info <- case_bootstrap_by_method[[method_name]]

      result <- compute_hclust_svd_consistency_parallel(
        feature_data,
        n_boot = boot_info$n_boot,
        k = k,
        n_cores = n_cores,
        bootstrap_indices = boot_info$indices
      )

      k_results[[method_name]] <- result$overall_consistency
      k_detailed[[method_name]] <- list(
        overall = result$overall_consistency,
        pairs = result$pair_consistencies
      )
    }

    results_hclust[[paste0("K", k)]] <- k_results
    detailed_results[[paste0("K", k)]] <- k_detailed
  }

  method_names <- names(feature_sets)
  df_hclust <- data.frame(matrix(NA, nrow = length(method_names), ncol = length(k_range)))
  rownames(df_hclust) <- method_names
  colnames(df_hclust) <- paste0("K", k_range)

  for (k_name in names(results_hclust)) {
    for (method in method_names) {
      df_hclust[method, k_name] <- results_hclust[[k_name]][[method]]
    }
  }

  fwrite(df_hclust, config$files$consistency_hclust_csv, row.names = TRUE)
  save(results_hclust, detailed_results, df_hclust,
       file = config$files$consistency_hclust_rdata)

  cat("Hierarchical analysis complete.\n")
  print(round(df_hclust, 4))

  return(list(summary = df_hclust, detailed = detailed_results, raw = results_hclust))
}

run_gmm_consistency_analysis <- function(k_range = config$consistency_k_range, n_boot = config$consistency_n_boot,
                                        n_cores = config$parallel_n_cores, base_seed = 2024, bootstrap_file = NULL) {
  set_working_dir("clustering")

  cat("GMM Feature Clustering Consistency Analysis (SVD)\n")
  cat("Base random seed (unused with pre-generated indices):", base_seed, "\n\n")

  feature_sets <- load_all_feature_sets()
  bootstrap_indices_full <- load_bootstrap_indices(bootstrap_file)
  n_boot_use <- min(n_boot, length(bootstrap_indices_full))
  if (n_boot_use < n_boot) {
    cat("Requested n_boot =", n_boot, "but only", length(bootstrap_indices_full),
        "available. Using", n_boot_use, "\n")
  }

  case_bootstrap_by_method <- list()
  for (method_name in names(feature_sets)) {
    method_info <- feature_sets[[method_name]]
    case_bootstrap_by_method[[method_name]] <- build_case_bootstrap_indices(
      bootstrap_indices_full,
      method_info$case_indices,
      n_boot_use
    )
  }

  results_gmm <- list()
  detailed_results <- list()

  for (k in k_range) {
    k_results <- list()
    k_detailed <- list()

    for (method_name in names(feature_sets)) {
      feature_data <- feature_sets[[method_name]]$data
      boot_info <- case_bootstrap_by_method[[method_name]]

      result <- compute_gmm_svd_consistency_parallel(
        feature_data,
        n_boot = boot_info$n_boot,
        k = k,
        n_cores = n_cores,
        bootstrap_indices = boot_info$indices
      )

      k_results[[method_name]] <- result$overall_consistency
      k_detailed[[method_name]] <- list(
        overall = result$overall_consistency,
        pairs = result$pair_consistencies
      )
    }

    results_gmm[[paste0("K", k)]] <- k_results
    detailed_results[[paste0("K", k)]] <- k_detailed
  }

  method_names <- names(feature_sets)
  df_gmm <- data.frame(matrix(NA, nrow = length(method_names), ncol = length(k_range)))
  rownames(df_gmm) <- method_names
  colnames(df_gmm) <- paste0("K", k_range)

  for (k_name in names(results_gmm)) {
    for (method in method_names) {
      df_gmm[method, k_name] <- results_gmm[[k_name]][[method]]
    }
  }

  fwrite(df_gmm, config$files$consistency_gmm_csv, row.names = TRUE)
  save(results_gmm, detailed_results, df_gmm,
       file = config$files$consistency_gmm_rdata)

  cat("GMM analysis complete.\n")
  print(round(df_gmm, 4))

  return(list(summary = df_gmm, detailed = detailed_results, raw = results_gmm))
}

load_consistency_results <- function() {
  set_working_dir("clustering")

  kmeans_results <- fread(config$files$consistency_kmeans_csv)
  kmeans_results$Method <- "K-means"
  setnames(kmeans_results, "V1", "FeatureSet")

  hclust_results <- fread(config$files$consistency_hclust_csv)
  hclust_results$Method <- "HClust"
  setnames(hclust_results, "V1", "FeatureSet")

  gmm_results <- fread(config$files$consistency_gmm_csv)
  gmm_results$Method <- "GMM"
  setnames(gmm_results, "V1", "FeatureSet")

  all_results <- rbind(kmeans_results, hclust_results, gmm_results)
  return(all_results)
}

calculate_metrics <- function(all_results) {
  metrics <- data.table()

  for (method in unique(all_results$Method)) {
    for (feature_set in unique(all_results$FeatureSet)) {
      subset_data <- all_results[Method == method & FeatureSet == feature_set]

      k_values <- config$consistency_k_range
      k_cols <- paste0("K", k_values)
      k_cols <- k_cols[k_cols %in% colnames(subset_data)]
      if (length(k_cols) == 0) {
        stop("No matching K columns found for consistency_k_range in results.")
      }
      k_values <- as.integer(sub("^K", "", k_cols))
      consistency_values <- as.numeric(subset_data[1, k_cols, with = FALSE])

      mean_consistency <- mean(consistency_values, na.rm = TRUE)
      sd_consistency <- sd(consistency_values, na.rm = TRUE)
      min_consistency <- min(consistency_values, na.rm = TRUE)
      max_consistency <- max(consistency_values, na.rm = TRUE)

      stability <- 1 - (sd_consistency / mean_consistency)

      best_k_idx <- which.max(consistency_values)
      best_k <- k_values[best_k_idx]
      best_consistency <- consistency_values[best_k_idx]

      above_090 <- which(consistency_values >= 0.90)
      optimal_k <- ifelse(length(above_090) > 0,
                          k_values[max(above_090)],
                          best_k)
      optimal_consistency <- consistency_values[which(k_values == optimal_k)]

      penalty <- sum(pmax(0, 0.90 - consistency_values))

      conservative_score <- 0.8 * min_consistency + 0.2 * stability
      balanced_score <- 0.5 * mean_consistency + 0.3 * stability + 0.2 * (1 - penalty / 0.5)
      exploratory_score <- 0.4 * mean_consistency + 0.3 * (optimal_k / 10) + 0.3 * stability

      result_row <- data.table(
        Method = method,
        FeatureSet = feature_set,
        Mean_C = mean_consistency,
        SD_C = sd_consistency,
        Min_C = min_consistency,
        Max_C = max_consistency,
        Stability = stability,
        Best_K = best_k,
        Best_C = best_consistency,
        Optimal_K = optimal_k,
        Optimal_C = optimal_consistency,
        Conservative = conservative_score,
        Balanced = balanced_score,
        Exploratory = exploratory_score
      )

      metrics <- rbind(metrics, result_row)
    }
  }

  return(metrics)
}

rank_by_strategy <- function(metrics, strategy = "balanced") {
  score_col <- switch(strategy,
                      "conservative" = "Conservative",
                      "balanced" = "Balanced",
                      "exploratory" = "Exploratory",
                      "Balanced")

  setorderv(metrics, score_col, order = -1L)
  metrics[, Rank := 1:.N]

  output <- metrics[, .(
    Rank = Rank,
    Combination = paste0(FeatureSet, " + ", Method),
    Score = round(get(score_col), 4),
    Recommended_K = Optimal_K,
    Consistency_at_K = round(Optimal_C, 4),
    Mean_Consistency = round(Mean_C, 4),
    Stability = round(Stability, 4)
  )]

  return(list(full = metrics, ranked = output))
}

get_recommendation <- function(strategy = "balanced") {
  all_results <- load_consistency_results()
  metrics <- calculate_metrics(all_results)
  rankings <- rank_by_strategy(metrics, strategy)

  top <- rankings$full[1]

  recommendation <- list(
    strategy = strategy,
    best_combination = paste0(top$FeatureSet, " + ", top$Method),
    feature_selection = top$FeatureSet,
    clustering_method = top$Method,
    recommended_k = top$Optimal_K,
    expected_consistency = round(top$Optimal_C, 4),
    mean_consistency = round(top$Mean_C, 4),
    stability = round(top$Stability, 4),
    score = round(ifelse(strategy == "conservative", top$Conservative,
                         ifelse(strategy == "balanced", top$Balanced,
                                top$Exploratory)), 4)
  )

  return(list(
    recommendation = recommendation,
    top10 = rankings$ranked[1:min(10, nrow(rankings$ranked))],
    all_rankings = rankings$ranked,
    detailed_metrics = rankings$full
  ))
}

run_automated_selection <- function(strategy = "balanced", save_results = TRUE) {
  cat("Automated F+C Selection (", strategy, " strategy)\n", sep = "")

  results <- list()
  for (s in c("conservative", "balanced", "exploratory")) {
    results[[s]] <- get_recommendation(s)
  }

  if (save_results) {
    fwrite(results$balanced$all_rankings, config$files$rankings_balanced)
    fwrite(results$conservative$all_rankings, config$files$rankings_conservative)
    fwrite(results$exploratory$all_rankings, config$files$rankings_exploratory)
    fwrite(results$balanced$detailed_metrics, config$files$detailed_metrics)
  }

  for (s in c("conservative", "balanced", "exploratory")) {
    rec <- results[[s]]$recommendation
    cat(toupper(s), ":\n")
    cat("  ", rec$best_combination, " (K=", rec$recommended_k, ")\n", sep = "")
    cat("  Consistency:", rec$expected_consistency, "| Score:", rec$score, "\n\n")
  }

  return(results[[strategy]])
}

select_best_fc <- function() {
  all_results <- load_consistency_results()
  metrics <- calculate_metrics(all_results)
  rankings <- rank_by_strategy(metrics, "balanced")
  top <- rankings$full[1]

  return(list(
    feature_method = top$FeatureSet,
    cluster_method = top$Method,
    k = top$Optimal_K,
    consistency = round(top$Optimal_C, 4)
  ))
}

perform_final_clustering <- function(feature_set = "XGB", cluster_method = "HClust", k = 10, data_path = NULL) {
  set_working_dir("clustering")

  cat("Final Feature Clustering\n")
  cat("Feature Set:", feature_set, "\n")
  cat("Clustering Method:", cluster_method, "\n")
  cat("Number of clusters:", k, "\n\n")

  if (is.null(data_path)) {
    data_path <- switch(feature_set,
      "LASSO" = config$files$dataset_lasso,
      "ELNET" = config$files$dataset_elnet,
      "XGB" = config$files$dataset_xgb_mean,
      stop("Unknown feature set. Use 'LASSO', 'ELNET', or 'XGB'")
    )
  }

  cat("Loading data from:", data_path, "\n")
  full_data <- fread(data_path)
  cat("Full data dimensions:", nrow(full_data), "x", ncol(full_data), "\n")

  feature_cols <- setdiff(colnames(full_data), c("f.eid", "phenotype"))
  cat("Number of features:", length(feature_cols), "\n")

  full_features <- full_data[, ..feature_cols]
  normalized_features <- as.data.table(lapply(full_features, normalize_01))

  case_indices <- which(full_data$phenotype == 1)
  case_data <- normalized_features[case_indices, ]
  cat("Cases for clustering:", nrow(case_data), "\n\n")

  cat("Performing SVD transformation...\n")
  sv <- svd(as.matrix(case_data), nu = 0, nv = ncol(case_data))
  F <- sweep(sv$v, 2, sv$d, `*`)
  rownames(F) <- colnames(case_data)
  r <- length(sv$d)
  cat("SVD dimensions:", r, "\n\n")

  cat("Performing", cluster_method, "clustering...\n")

  if (cluster_method == "HClust") {
    dist_mat <- dist(F)
    hc_result <- hclust(dist_mat, method = "ward.D2")
    clusters <- cutree(hc_result, k = k)
  } else if (cluster_method == "K-means") {
    km_result <- kmeans(F, centers = k, nstart = 50, iter.max = 100)
    clusters <- km_result$cluster
  } else if (cluster_method == "GMM") {
    gmm_result <- Mclust(F, G = k, verbose = FALSE)
    clusters <- gmm_result$classification
  } else {
    stop("Unknown clustering method. Use 'HClust', 'K-means', or 'GMM'")
  }

  cluster_sizes <- table(clusters)
  cat("Cluster sizes:\n")
  print(cluster_sizes)

  return(list(
    clusters = clusters,
    svd_coordinates = F,
    feature_names = colnames(case_data),
    cluster_sizes = cluster_sizes,
    method = cluster_method,
    feature_set = feature_set,
    k = k
  ))
}

select_representatives <- function(clustering_result, selection_method = "composite", feature_set = NULL) {
  set_working_dir("clustering")

  cat("Selecting Representative Features\n")
  cat("Selection method:", selection_method, "\n\n")

  if (is.null(feature_set)) {
    feature_set <- clustering_result$feature_set
  }

  clusters <- clustering_result$clusters
  k <- clustering_result$k
  representatives <- list()

  if (feature_set == "XGB") {
    if (file.exists(config$files$xgb_importance_rdata)) {
      load(config$files$xgb_importance_rdata)
      if (exists("xgb_gain")) {
        feature_names <- colnames(xgb_gain)
        mean_gains <- colMeans(xgb_gain, na.rm = TRUE)
        sd_gains <- apply(xgb_gain, 2, sd, na.rm = TRUE)

        importance_data <- data.table(
          feature = feature_names,
          importance = mean_gains,
          sd_importance = sd_gains
        )

        importance_data <- importance_data[importance > 0]
      } else {
        stop("xgb_gain not found in RData file")
      }
    } else if (file.exists(config$files$xgb_results_csv)) {
      importance_data <- fread(config$files$xgb_results_csv)

      if ("mean_gain" %in% colnames(importance_data)) {
        setnames(importance_data, "mean_gain", "importance")
      }
      if ("sd_gain" %in% colnames(importance_data)) {
        setnames(importance_data, "sd_gain", "sd_importance")
      } else if ("cv_gain" %in% colnames(importance_data)) {
        importance_data[, sd_importance := importance * cv_gain]
      } else {
        importance_data[, sd_importance := importance * 0.2]
      }
    } else {
      stop("Neither XGBoost RData nor CSV file found")
    }
  } else if (feature_set == "LASSO") {
    if (file.exists(config$files$lasso_coeffs_rdata)) {
      load(config$files$lasso_coeffs_rdata)
      if (exists("lasso_coefficients")) {
        feature_names <- colnames(lasso_coefficients)
        mean_coefs <- colMeans(lasso_coefficients, na.rm = TRUE)
        sd_coefs <- apply(lasso_coefficients, 2, sd, na.rm = TRUE)

        importance_data <- data.table(
          feature = feature_names,
          importance = abs(mean_coefs),
          sd_importance = abs(sd_coefs)
        )

        importance_data <- importance_data[importance > 0]
      } else {
        stop("lasso_coefficients not found in RData file")
      }
    } else if (file.exists(config$files$lasso_results_csv)) {
      importance_data <- fread(config$files$lasso_results_csv)
      if ("selection_freq" %in% colnames(importance_data)) {
        importance_data[, importance := selection_freq]
        importance_data[, sd_importance := importance * 0.2]
      } else {
        stop("No usable data in LASSO CSV file")
      }
    } else {
      stop("No LASSO results file found")
    }
  } else if (feature_set == "ELNET") {
    if (file.exists(config$files$elnet_coeffs_rdata)) {
      load(config$files$elnet_coeffs_rdata)
      if (exists("elnet_coefficients")) {
        feature_names <- colnames(elnet_coefficients)
        mean_coefs <- colMeans(elnet_coefficients, na.rm = TRUE)
        sd_coefs <- apply(elnet_coefficients, 2, sd, na.rm = TRUE)

        importance_data <- data.table(
          feature = feature_names,
          importance = abs(mean_coefs),
          sd_importance = abs(sd_coefs)
        )

        importance_data <- importance_data[importance > 0]
      } else {
        stop("elnet_coefficients not found in RData file")
      }
    } else if (file.exists(config$files$elnet_results_csv)) {
      importance_data <- fread(config$files$elnet_results_csv)
      if ("selection_freq" %in% colnames(importance_data)) {
        importance_data[, importance := selection_freq]
        importance_data[, sd_importance := importance * 0.2]
      } else {
        stop("No usable data in Elastic Net CSV file")
      }
    } else {
      stop("No Elastic Net results file found")
    }
  } else {
    stop("Unknown feature set")
  }

  cat("Loaded importance data for", nrow(importance_data), "features\n")
  cat("Mean importance:", round(mean(importance_data$importance), 4), "\n")

  for (i in 1:k) {
    cluster_features <- names(clusters)[clusters == i]
    cat("\nCluster", i, ":", length(cluster_features), "features\n")

    if (length(cluster_features) == 0) {
      cat("  Warning: Empty cluster\n")
      representatives[[i]] <- NA
      next
    }

    if (length(cluster_features) == 1) {
      representatives[[i]] <- cluster_features[1]
      cat("  Single feature:", cluster_features[1], "\n")
      next
    }

    cluster_importance <- importance_data[feature %in% cluster_features]

    if (nrow(cluster_importance) == 0) {
      representatives[[i]] <- cluster_features[1]
      cat("  No importance data, selected first feature:", cluster_features[1], "\n")
      next
    }

    if (selection_method == "importance") {
      selected <- cluster_importance[which.max(importance)]$feature
    } else if (selection_method == "stability") {
      cluster_importance[, cv := sd_importance / (importance + 1e-10)]
      selected <- cluster_importance[which.min(cv)]$feature
    } else if (selection_method == "composite") {
      cluster_importance[, cv := sd_importance / (importance + 1e-10)]
      cluster_importance[, composite := importance * (1 - cv / (1 + cv))]
      selected <- cluster_importance[which.max(composite)]$feature
    } else if (selection_method == "centroid") {
      cluster_coords <- clustering_result$svd_coordinates[cluster_features, ]
      centroid <- colMeans(cluster_coords)
      distances <- apply(cluster_coords, 1, function(x) sqrt(sum((x - centroid)^2)))
      selected <- names(distances)[which.min(distances)]
    } else {
      stop("Unknown selection method")
    }

    representatives[[i]] <- selected

    selected_info <- cluster_importance[feature == selected]
    if (nrow(selected_info) > 0) {
      cat("  Selected:", selected, "\n")
      cat("    Importance:", round(selected_info$importance, 4), "\n")
      if (selection_method == "composite") {
        cat("    Composite score:", round(selected_info$composite, 4), "\n")
      }
    }
  }

  final_features <- unlist(representatives)
  final_features <- final_features[!is.na(final_features)]

  cat("\nFinal Representative Features:\n")
  for (i in 1:length(representatives)) {
    if (!is.na(representatives[[i]])) {
      cat(sprintf("Cluster %2d: %s\n", i, representatives[[i]]))
    }
  }

  return(list(
    representatives = representatives,
    final_features = final_features,
    selection_method = selection_method,
    clustering_result = clustering_result
  ))
}

run_final_feature_selection <- function(ranking_position = 1, selection_method = "composite", custom_k = NULL) {
  set_working_dir("clustering")

  cat("Final Feature Selection Pipeline\n")

  if (!file.exists(config$files$rankings_balanced)) {
    cat("Running consistency comparison first...\n")
    results <- run_automated_selection("balanced")
  }

  rankings <- fread(config$files$rankings_balanced)
  cat("Loaded rankings with", nrow(rankings), "combinations\n\n")

  selected_combo <- rankings[ranking_position]
  cat("Selected combination (Rank", ranking_position, "):\n")
  cat("  ", selected_combo$Combination, "\n")
  cat("  Recommended K:", selected_combo$Recommended_K, "\n")
  cat("  Consistency:", selected_combo$Consistency_at_K, "\n\n")

  combo_parts <- strsplit(selected_combo$Combination, " \\+ ")[[1]]
  feature_set <- combo_parts[1]
  cluster_method <- combo_parts[2]

  k_value <- ifelse(!is.null(custom_k), custom_k, selected_combo$Recommended_K)
  cat("Using K =", k_value, "\n\n")

  clustering_result <- perform_final_clustering(
    feature_set = feature_set,
    cluster_method = cluster_method,
    k = k_value
  )

  rep_result <- select_representatives(
    clustering_result,
    selection_method = selection_method,
    feature_set = feature_set
  )

  output_df <- data.frame(
    cluster = 1:k_value,
    representative = unlist(rep_result$representatives),
    cluster_size = as.numeric(clustering_result$cluster_sizes)
  )

  cluster_assignment <- data.frame(
    feature = names(clustering_result$clusters),
    cluster = clustering_result$clusters
  )

  reps_file <- format_representatives_file(feature_set, cluster_method, k_value)
  assignments_file <- format_cluster_assignments_file(feature_set, cluster_method, k_value)
  fwrite(output_df, reps_file)
  fwrite(cluster_assignment, assignments_file)

  cat("\nResults Saved:\n")
  cat("Representatives:", reps_file, "\n")
  cat("All assignments:", assignments_file, "\n")

  original_data_file <- switch(feature_set,
    "LASSO" = config$files$dataset_lasso,
    "ELNET" = config$files$dataset_elnet,
    "XGB" = config$files$dataset_xgb_mean,
    stop("Unknown feature set. Use 'LASSO', 'ELNET', or 'XGB'")
  )

  if (!file.exists(original_data_file)) {
    stop("Filtered dataset not found: ", original_data_file)
  }

  original_data <- fread(original_data_file)

  final_cols <- c("f.eid", "phenotype", rep_result$final_features)
  available_cols <- final_cols[final_cols %in% colnames(original_data)]
  missing_cols <- final_cols[!final_cols %in% colnames(original_data)]

  if (length(missing_cols) > 0) {
    cat("Warning: Some features not found in original data:\n")
    cat(paste(missing_cols, collapse = ", "), "\n")
  }

  final_data <- original_data[, ..available_cols]

  final_filename <- format_final_features_file(k_value)
  fwrite(final_data, final_filename)
  cat("Final dataset:", final_filename, "\n")
  cat("Dimensions:", nrow(final_data), "x", ncol(final_data), "\n\n")

  config$files$patient_final_file <<- final_filename
  if (grepl("_features\\.csv$", final_filename)) {
    config$files$patient_cases_normalized <<- sub(
      "_features\\.csv$",
      "_features_cases_normalized.csv",
      final_filename
    )
  } else {
    config$files$patient_cases_normalized <<- paste0(final_filename, "_cases_normalized.csv")
  }

  return(list(
    representatives = rep_result,
    clustering = clustering_result,
    final_features = rep_result$final_features,
    output_files = c(
      reps_file,
      assignments_file,
      final_filename
    )
  ))
}

quick_select_features <- function() {
  result <- run_final_feature_selection(
    ranking_position = 1,
    selection_method = "composite"
  )

  cat("\nFINAL", length(result$final_features), "FEATURES\n")
  print(result$final_features)

  return(result$final_features)
}

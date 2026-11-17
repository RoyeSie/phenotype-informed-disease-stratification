#!/usr/bin/env Rscript
# Patient clustering analysis using final features

library(data.table)
library(cluster)
library(mclust)
library(parallelDist)
library(fastcluster)
library(ggplot2)
library(clusterCrit)

source("00_config.R")

prepare_final_data <- function(final_file = config$files$patient_final_file) {
  set_working_dir("clustering")

  final_data <- fread(final_file)
  case_data <- final_data[phenotype == 1]
  cat("Total cases:", nrow(case_data), "\n")

  feature_cols <- setdiff(colnames(case_data), c("f.eid", "phenotype"))
  cat("Features:", length(feature_cols), "\n")

  feature_matrix <- as.matrix(case_data[, ..feature_cols])

  normalized_matrix <- apply(feature_matrix, 2, function(x) {
    x_min <- min(x, na.rm = TRUE)
    x_max <- max(x, na.rm = TRUE)
    if (x_max - x_min == 0) {
      return(rep(0.5, length(x)))
    }
    return((x - x_min) / (x_max - x_min))
  })

  case_normalized <- data.table(
    f.eid = case_data$f.eid,
    normalized_matrix
  )

  output_file <- config$files$patient_cases_normalized
  fwrite(case_normalized, output_file)
  cat("\nSaved normalized case data to:", output_file, "\n")
  cat("Dimensions:", nrow(case_normalized), "x", ncol(case_normalized), "\n\n")

  return(list(
    data = normalized_matrix,
    ids = case_data$f.eid,
    feature_names = feature_cols
  ))
}

perform_kmeans <- function(data, k) {
  set.seed(42)
  km_result <- kmeans(data, centers = k, nstart = 50, iter.max = 5000)
  return(km_result$cluster)
}

perform_hclust <- function(data, k, n_cores = config$parallel_n_cores) {
  dist_mat <- parDist(data, method = "euclidean", threads = n_cores)
  hc_result <- fastcluster::hclust(dist_mat, method = "ward.D2")
  clusters <- cutree(hc_result, k = k)
  return(clusters)
}

perform_gmm <- function(data, k) {
  set.seed(42)
  data_reduced <- data
  gmm_result <- Mclust(data_reduced, G = k, verbose = FALSE)
  if (is.null(gmm_result$classification)) {
    return(sample(1:k, nrow(data), replace = TRUE))
  }
  return(gmm_result$classification)
}

calculate_silhouette_blockwise <- function(data, clusters, block_size = 1000L) {
  data <- as.matrix(data)
  n <- nrow(data)
  if (length(clusters) != n || anyNA(clusters) || !is.numeric(data) || any(!is.finite(data))) {
    stop("Exact blockwise silhouette requires finite numeric data and one non-missing cluster label per row.")
  }
  if (length(block_size) != 1L || !is.finite(block_size) || block_size < 1 || block_size != floor(block_size)) stop("block_size must be a positive integer.")
  membership <- match(clusters, unique(clusters))
  groups <- split(seq_len(n), membership)
  if (length(groups) < 2L) return(NA_real_)
  sizes <- lengths(groups)
  widths <- numeric(n)
  starts <- seq.int(1L, n, by = block_size)
  for (batch in seq_along(starts)) {
    idx <- seq.int(starts[batch], min(n, starts[batch] + block_size - 1L))
    cat(sprintf("  Silhouette block %d/%d: cases %d-%d of %d...\n", batch, length(starts), idx[1L], tail(idx, 1L), n))
    flush.console()
    distances <- matrix(0, length(idx), n)
    # Direct differences avoid cancellation for nearly identical observations.
    for (j in seq_len(ncol(data))) {
      delta <- outer(data[idx, j], data[, j], "-")
      distances <- distances + delta * delta
    }
    distances <- sqrt(distances)
    distances[cbind(seq_along(idx), idx)] <- 0
    means <- matrix(0, length(idx), length(groups))
    for (g in seq_along(groups)) means[, g] <- rowSums(distances[, groups[[g]], drop = FALSE]) / sizes[g]
    own <- membership[idx]
    own_size <- sizes[own]
    own_cell <- cbind(seq_along(idx), own)
    a <- means[own_cell] * own_size / pmax(own_size - 1L, 1L)
    means[own_cell] <- Inf
    b <- apply(means, 1L, min)
    denominator <- pmax(a, b)
    s <- numeric(length(idx))
    valid <- own_size > 1L & denominator > 0
    s[valid] <- (b[valid] - a[valid]) / denominator[valid]
    widths[idx] <- s
    rm(distances, means, delta)
  }
  score <- mean(widths)
  cat(sprintf("  Exact blockwise silhouette completed: %.6f\n", score))
  return(score)
}

calculate_silhouette <- function(data, clusters, method_name, k) {
  if (length(unique(clusters)) < 2) return(NA)
  if (nrow(data) > 65536L) {
    cat(sprintf(paste0("\n  Case count (%d) exceeds the standard silhouette limit (65,536).\n",
      "  Using exact Euclidean silhouette in blocks of 1,000 cases for %s K=%s.\n",
      "  All cases are evaluated against all cases; no sampling or approximation.\n"), nrow(data), method_name, k))
    return(calculate_silhouette_blockwise(data, clusters, block_size = 1000L))
  }
  dist_mat <- dist(data)
  sil <- silhouette(clusters, dist_mat)
  return(mean(sil[, 3]))
}

open_png_device <- function(path, width = 1200, height = 800) {
  if (requireNamespace("Cairo", quietly = TRUE)) {
    ok <- tryCatch({
      Cairo::CairoPNG(path, width = width, height = height)
      TRUE
    }, error = function(e) FALSE)
    if (ok) {
      return(invisible(TRUE))
    }
  }
  png(path, width = width, height = height)
  invisible(TRUE)
}

infer_gwas_prefix <- function(final_file) {
  base <- basename(final_file)
  base <- sub("\\.csv$", "", base, ignore.case = TRUE)
  match <- regexpr("^ukb_([^_]+)_final", base, perl = TRUE)
  if (match > 0) {
    prefix <- regmatches(base, match)
    prefix <- sub("^ukb_", "", prefix)
    prefix <- sub("_final.*$", "", prefix)
    return(prefix)
  }
  return(base)
}

method_to_tag <- function(method) {
  tag <- tolower(method)
  tag <- gsub("[^a-z0-9]+", "", tag)
  return(tag)
}

cluster_cases_by_method <- function(data, method, k) {
  if (method == "K-means") {
    return(perform_kmeans(data, k))
  }
  if (method == "HClust") {
    return(perform_hclust(data, k, n_cores = config$parallel_n_cores))
  }
  if (method == "GMM") {
    return(perform_gmm(data, k))
  }
  stop("Unknown clustering method: ", method)
}

score_clustering_results <- function(results) {
  score_data <- results[!is.na(silhouette) & !is.na(ch) & !is.na(db)]
  if (nrow(score_data) == 0) {
    return(NULL)
  }

  sil_min <- min(score_data$silhouette)
  sil_max <- max(score_data$silhouette)
  ch_min <- min(score_data$ch)
  ch_max <- max(score_data$ch)
  db_min <- min(score_data$db)
  db_max <- max(score_data$db)

  score_data[, sil_norm := if (sil_max > sil_min) (silhouette - sil_min) / (sil_max - sil_min) else 0]
  score_data[, ch_norm := if (ch_max > ch_min) (ch - ch_min) / (ch_max - ch_min) else 0]
  score_data[, db_norm := if (db_max > db_min) (db - db_min) / (db_max - db_min) else 0]
  score_data[, scoreA := sil_norm + ch_norm + (1 - db_norm)]

  score_data[, rank_sil := rank(-silhouette, ties.method = "min")]
  score_data[, rank_ch := rank(-ch, ties.method = "min")]
  score_data[, rank_db := rank(db, ties.method = "min")]
  score_data[, scoreB := -(rank_sil + rank_ch + rank_db)]

  return(score_data[])
}

write_keep_and_pheno <- function(cases_sub_ids, controls, prefix_tag) {
  keep_dt <- rbindlist(list(
    controls[, .(FID = ID, IID = ID)],
    cases_sub_ids[, .(FID = f.eid, IID = f.eid)]
  ), use.names = FALSE)

  fwrite(keep_dt, paste0(prefix_tag, "_ids.txt"),
         col.names = FALSE, sep = "\t", quote = FALSE)

  pheno12 <- rbindlist(list(
    controls[, .(FID = ID, IID = ID, pheno = 1L)],
    cases_sub_ids[, .(FID = f.eid, IID = f.eid, pheno = 2L)]
  ), use.names = TRUE)

  fwrite(pheno12, paste0(prefix_tag, "_pheno12.txt"),
         col.names = TRUE, sep = "\t", quote = FALSE)

  pheno01 <- copy(pheno12)
  pheno01[, pheno := fifelse(pheno == 2L, 1L, 0L)]
  fwrite(pheno01, paste0(prefix_tag, "_pheno01.txt"),
         col.names = TRUE, sep = "\t", quote = FALSE)
}

generate_gwas_outputs <- function(data_matrix, case_ids, method, k, gwas_prefix = NULL,
                                  final_file = config$files$patient_final_file) {
  set_working_dir("clustering")

  prefix_base <- if (!is.null(gwas_prefix)) gwas_prefix else infer_gwas_prefix(final_file)
  method_tag <- method_to_tag(method)
  run_tag <- paste0(prefix_base, "_", method_tag, "_K", k)

  clusters <- cluster_cases_by_method(data_matrix, method, k)
  cases_lab <- data.table(f.eid = case_ids, cluster = as.integer(clusters))

  fwrite(cases_lab, paste0(run_tag, "_case_clusters.csv"))

  final <- fread(final_file)
  controls <- final[phenotype == 0, .(f.eid)]
  setnames(controls, "f.eid", "ID")
  if (nrow(controls) == 0) {
    warning("No controls found in ", final_file, ". Outputs will include cases only.")
    controls <- data.table(ID = character())
  }

  cluster_ids <- sort(unique(cases_lab$cluster))
  for (g in cluster_ids) {
    cases_g <- cases_lab[cluster == g, .(f.eid)]
    prefix_tag <- paste0(run_tag, "_c", g, "_plus_ctrl")
    write_keep_and_pheno(cases_g, controls, prefix_tag)
  }

  cat("\nGWAS file summary (", method, " K=", k, ")\n", sep = "")
  for (g in cluster_ids) {
    ng <- cases_lab[cluster == g, .N]
    cat(sprintf("c%d cases: %d | controls: %d | total for GWAS: %d\n",
                g, ng, nrow(controls), ng + nrow(controls)))
  }

  return(list(
    method = method,
    k = k,
    run_tag = run_tag,
    clusters = cases_lab
  ))
}

run_clustering_analysis <- function(k_range = config$patient_k_range) {
  set_working_dir("clustering")

  cat("Patient Clustering Analysis\n")

  cat("[Step 1] Preparing data...\n")
  data_obj <- prepare_final_data()
  data_matrix <- data_obj$data

  cat("Data ready for clustering:\n")
  cat("- Patients:", nrow(data_matrix), "\n")
  cat("- Features:", ncol(data_matrix), "\n\n")

  results <- data.table(
    k = integer(),
    method = character(),
    silhouette = numeric(),
    ch = numeric(),
    db = numeric(),
    time_seconds = numeric()
  )

  cat("[Step 2] Running clustering algorithms...\n")
  cat("K range:", paste(k_range, collapse = ", "), "\n\n")

  for (k in k_range) {
    cat(sprintf("Processing K = %d\n", k))

    cat("  K-means...")
    start_time <- Sys.time()
    km_clusters <- perform_kmeans(data_matrix, k)
    km_time <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    km_sil <- calculate_silhouette(data_matrix, km_clusters, "K-means", k)
    ch_db_vals <- clusterCrit::intCriteria(as.matrix(data_matrix), as.integer(km_clusters),
                                           c("Calinski_Harabasz", "Davies_Bouldin"))
    ch_val <- ch_db_vals$calinski_harabasz
    db_val <- ch_db_vals$davies_bouldin
    results <- rbind(results, data.table(k = k, method = "K-means",
                                         silhouette = km_sil, ch = ch_val, db = db_val, time_seconds = km_time))
    cat(sprintf(" done (%.1fs, silhouette = %.3f)\n", km_time, km_sil))

    cat("  Hierarchical...")
    start_time <- Sys.time()
    hc_clusters <- perform_hclust(data_matrix, k, n_cores = config$parallel_n_cores)
    hc_time <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    hc_sil <- calculate_silhouette(data_matrix, hc_clusters, "HClust", k)
    ch_db_vals <- clusterCrit::intCriteria(as.matrix(data_matrix), as.integer(hc_clusters),
                                           c("Calinski_Harabasz", "Davies_Bouldin"))
    ch_val <- ch_db_vals$calinski_harabasz
    db_val <- ch_db_vals$davies_bouldin
    results <- rbind(results, data.table(k = k, method = "HClust",
                                         silhouette = hc_sil, ch = ch_val, db = db_val, time_seconds = hc_time))
    cat(sprintf(" done (%.1fs, silhouette = %.3f)\n", hc_time, hc_sil))

    cat("  GMM...")
    start_time <- Sys.time()
    gmm_clusters <- perform_gmm(data_matrix, k)
    gmm_time <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    gmm_sil <- calculate_silhouette(data_matrix, gmm_clusters, "GMM", k)
    ch_db_vals <- clusterCrit::intCriteria(as.matrix(data_matrix), as.integer(gmm_clusters),
                                           c("Calinski_Harabasz", "Davies_Bouldin"))
    ch_val <- ch_db_vals$calinski_harabasz
    db_val <- ch_db_vals$davies_bouldin
    results <- rbind(results, data.table(k = k, method = "GMM",
                                         silhouette = gmm_sil, ch = ch_val, db = db_val, time_seconds = gmm_time))
    cat(sprintf(" done (%.1fs, silhouette = %.3f)\n", gmm_time, gmm_sil))

    cat("\n")
  }

  cat("[Step 3] Creating visualization...\n")

  plot_data <- results[!is.na(silhouette)]

  open_png_device(config$files$patient_silhouette_png, width = 1200, height = 800)

  p <- ggplot(plot_data, aes(x = k, y = silhouette, color = method, group = method)) +
    geom_line(size = 2) +
    geom_point(size = 4) +
    scale_x_continuous(breaks = k_range) +
    scale_y_continuous(limits = c(0, max(plot_data$silhouette) * 1.1)) +
    labs(
      title = "Patient Clustering Performance: Silhouette Scores",
      subtitle = "Comparison of K-means, Hierarchical, and GMM clustering",
      x = "Number of Clusters (K)",
      y = "Average Silhouette Score",
      color = "Method"
    ) +
    theme_minimal(base_size = 16) +
    theme(
      plot.title = element_text(size = 20, face = "bold"),
      plot.subtitle = element_text(size = 14),
      legend.position = "bottom",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      panel.grid.minor = element_blank()
    ) +
    scale_color_manual(values = c("K-means" = "#E41A1C",
                                 "HClust" = "#377EB8",
                                 "GMM" = "#4DAF4A"))

  print(p)
  dev.off()

  cat("Plot saved as:", config$files$patient_silhouette_png, "\n\n")

  cat("[Step 4] Creating summary table...\n")

  summary_table <- data.table::dcast(results, k ~ method, value.var = "silhouette")
  setnames(summary_table, "k", "K")

  numeric_cols <- setdiff(names(summary_table), "K")
  summary_table[, (numeric_cols) := lapply(.SD, function(x) round(x, 4)),
                .SDcols = numeric_cols]

  fwrite(summary_table, config$files$patient_silhouette_csv)

  cat("\nSilhouette Score Summary:\n")
  print(summary_table)

  ch_table <- data.table::dcast(results, k ~ method, value.var = "ch")
  setnames(ch_table, "k", "K")
  num_cols_ch <- setdiff(names(ch_table), "K")
  ch_table[, (num_cols_ch) := lapply(.SD, function(x) round(x, 4)), .SDcols = num_cols_ch]
  fwrite(ch_table, config$files$patient_ch_csv)
  cat("\nCalinski-Harabasz (CH) Summary:\n")
  print(ch_table)

  db_table <- data.table::dcast(results, k ~ method, value.var = "db")
  setnames(db_table, "k", "K")
  num_cols_db <- setdiff(names(db_table), "K")
  db_table[, (num_cols_db) := lapply(.SD, function(x) round(x, 4)), .SDcols = num_cols_db]
  fwrite(db_table, config$files$patient_db_csv)
  cat("\nDavies-Bouldin (DB) Summary:\n")
  print(db_table)

  cat("\n[Step 5] Finding optimal configuration...\n")

  best_row <- results[which.max(silhouette)]

  best_by_method <- results[, .(best_k = k[which.max(silhouette)],
                               best_silhouette = max(silhouette, na.rm = TRUE)),
                           by = method]

  cat("\nBest configuration by method:\n")
  print(best_by_method)

  cat("\nRECOMMENDATION:\n")
  cat(sprintf("Method: %s\n", best_row$method))
  cat(sprintf("Number of clusters: %d\n", best_row$k))
  cat(sprintf("Silhouette score: %.4f\n", best_row$silhouette))

  save(results, summary_table, best_row, best_by_method,
       file = config$files$patient_results_rdata)

  cat("\n[Step 6] Auto selection and GWAS file generation...\n")

  score_data <- score_clustering_results(results)
  auto_outputs <- list()

  if (is.null(score_data)) {
    cat("No valid rows for auto selection. Skipping.\n")
  } else {
    best_a <- score_data[which.max(scoreA)]
    best_b <- score_data[which.max(scoreB)]

    cat("Scheme A best: ", best_a$method, " K=", best_a$k, "\n", sep = "")
    cat("Scheme B best: ", best_b$method, " K=", best_b$k, "\n", sep = "")

    selected <- unique(rbindlist(list(
      best_a[, .(method, k, scheme = "A")],
      best_b[, .(method, k, scheme = "B")]
    )))

    for (i in 1:nrow(selected)) {
      sel <- selected[i]
      auto_outputs[[paste0(sel$scheme, "_", sel$method, "_K", sel$k)]] <- generate_gwas_outputs(
        data_matrix = data_matrix,
        case_ids = data_obj$ids,
        method = sel$method,
        k = sel$k
      )
    }
  }

  return(list(
    results = results,
    summary = summary_table,
    best = best_row,
    best_by_method = best_by_method,
    auto_scores = score_data,
    auto_outputs = auto_outputs,
    data_info = list(
      n_patients = nrow(data_matrix),
      n_features = ncol(data_matrix),
      feature_names = data_obj$feature_names
    )
  ))
}

if (!interactive()) {
  run_clustering_analysis(k_range = config$patient_k_range)
}

#!/usr/bin/env Rscript
# Main entry point for the modular pipeline

source("00_config.R")
source("01_bootstrap_indices.R")
source("02_feature_selection.R")
source("03_feature_clustering.R")
source("04_patient_clustering.R")

run_pipeline <- function(
  run_bootstrap = TRUE,
  run_feature_selection_bootstrap = TRUE,
  run_feature_selection_post = TRUE,
  run_consistency = FALSE,
  run_final_features = FALSE,
  run_patient_clustering = FALSE
) {
  output_dir <- init_run_output_dir()
  if (!is.null(output_dir)) {
    cat("Process directory:", output_dir, "\n\n")
  }
  apply_input_prefix_to_files()

  if (run_bootstrap) {
    generate_bootstrap_samples(config$bootstrap_n)
  }

  if (run_feature_selection_bootstrap) {
    run_lasso_bootstrap_fixed()
    run_elnet_bootstrap_fixed()
    run_xgboost_bootstrap()
  }

  if (run_feature_selection_post) {
    run_automated_feature_selection()
  }

  if (run_consistency) {
    bootstrap_file <- resolve_bootstrap_file()
    run_kmeans_consistency_analysis(bootstrap_file = bootstrap_file)
    run_hclust_consistency_analysis(bootstrap_file = bootstrap_file)
    run_gmm_consistency_analysis(bootstrap_file = bootstrap_file)
  }

  if (run_final_features) {
    run_final_feature_selection()
  }

  if (run_patient_clustering) {
    run_clustering_analysis()
  }
}

if (!interactive()) {
  run_pipeline()
}

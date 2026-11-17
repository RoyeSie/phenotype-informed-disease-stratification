# Portable entry point for the clustering framework.
# Source this file from R or RStudio, then call run_stage().

.clusterframework_root <- local({
  this_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(this_file) || !nzchar(this_file)) {
    normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  } else {
    normalizePath(dirname(this_file), winslash = "/", mustWork = FALSE)
  }
})

.clusterframework_required_packages <- c(
  "data.table",
  "glmnet",
  "xgboost",
  "doParallel",
  "foreach",
  "mclust",
  "cluster",
  "parallelDist",
  "fastcluster",
  "ggplot2",
  "clusterCrit"
)

check_clusterframework_packages <- function() {
  installed <- vapply(
    .clusterframework_required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
  missing_packages <- .clusterframework_required_packages[!installed]

  if (length(missing_packages) > 0) {
    install_command <- sprintf(
      "install.packages(c(%s))",
      paste(sprintf('"%s"', missing_packages), collapse = ", ")
    )
    stop(
      "Missing required R packages: ",
      paste(missing_packages, collapse = ", "),
      "\nInstall them, restart R if necessary, and run run_stage() again:\n",
      install_command,
      call. = FALSE
    )
  }

  cat(
    "R package check: OK (",
    length(.clusterframework_required_packages),
    " required packages found).\n",
    sep = ""
  )
  invisible(TRUE)
}

run_stage <- function(input_file = NULL,
                      stage = c("all", "part1", "part2"),
                      run_dir = NULL,
                      n_cores = NULL) {
  stage <- match.arg(stage)

  if (!interactive()) {
    stop(
      "Please run this function from an interactive R or RStudio session. ",
      "Rscript support will be added separately."
    )
  }

  if (!is.null(n_cores)) {
    valid_n_cores <- length(n_cores) == 1L &&
      is.numeric(n_cores) &&
      is.finite(n_cores) &&
      n_cores >= 1 &&
      n_cores == floor(n_cores)
    if (!valid_n_cores) {
      stop("n_cores must be one positive integer or NULL.", call. = FALSE)
    }
    n_cores <- as.integer(n_cores)

    detected_cores <- parallel::detectCores(logical = TRUE)
    if (!is.na(detected_cores) && n_cores > detected_cores) {
      warning(
        "n_cores (", n_cores, ") exceeds the detected logical cores (",
        detected_cores, "). This may reduce performance."
      )
    }
  }

  # main.R sources every pipeline module, so all required packages are checked
  # before any input is read or a results directory is created.
  check_clusterframework_packages()

  project_root <- .clusterframework_root
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(project_root)

  required_files <- c(
    "main.R",
    "00_config.R",
    "01_bootstrap_indices.R",
    "02_feature_selection.R",
    "03_feature_clustering.R",
    "04_patient_clustering.R"
  )
  missing_files <- required_files[!file.exists(file.path(project_root, required_files))]
  if (length(missing_files) > 0) {
    stop("Missing pipeline files: ", paste(missing_files, collapse = ", "))
  }

  results_root <- file.path(project_root, "results")
  dir.create(results_root, recursive = TRUE, showWarnings = FALSE)
  results_root <- normalizePath(results_root, winslash = "/", mustWork = TRUE)

  if (!is.null(run_dir)) {
    run_dir <- normalizePath(run_dir, winslash = "/", mustWork = FALSE)
    allowed_prefix <- paste0(tolower(results_root), "/")
    if (!startsWith(tolower(run_dir), allowed_prefix)) {
      stop("run_dir must be located inside: ", results_root)
    }
  }

  # When resuming, recover the original input path if it was not provided again.
  if (is.null(input_file) && !is.null(run_dir)) {
    info_file <- file.path(run_dir, "run_info.rds")
    if (file.exists(info_file)) {
      input_file <- readRDS(info_file)$input_file
    }
  }

  if (is.null(input_file) || !nzchar(input_file)) {
    stop("input_file is required for a new run.")
  }
  if (!file.exists(input_file)) {
    stop("Input file does not exist: ", input_file)
  }
  input_file <- normalizePath(input_file, winslash = "/", mustWork = TRUE)

  if (is.null(run_dir)) {
    input_prefix <- tools::file_path_sans_ext(basename(input_file))
    folder_prefix <- gsub("[^A-Za-z0-9._-]+", "_", input_prefix)
    run_id <- paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_", Sys.getpid())
    run_dir <- file.path(results_root, paste0(folder_prefix, "_", run_id))
  }
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)

  source(file.path(project_root, "main.R"), chdir = TRUE)

  if (!is.null(n_cores)) {
    config$parallel_n_cores <<- n_cores
    config$lasso_n_cores <<- n_cores
    config$elnet_n_cores <<- n_cores
    config$xgb_n_cores <<- n_cores
  }
  active_n_cores <- config$parallel_n_cores

  config$input_dir <<- dirname(input_file)
  config$files$input_imputed <<- input_file
  config$auto_output_dir <<- FALSE
  config$data_dir_feature_selection <<- run_dir
  config$data_dir_clustering <<- run_dir
  config$run_output_dir <<- run_dir
  config$run_started_at <<- Sys.time()

  info_file <- file.path(run_dir, "run_info.rds")
  old_info <- if (file.exists(info_file)) readRDS(info_file) else list()
  run_info <- modifyList(old_info, list(
    project_root = project_root,
    input_file = input_file,
    run_dir = run_dir,
    n_cores = active_n_cores,
    last_stage = stage,
    last_started_at = Sys.time()
  ))
  if (is.null(run_info$created_at)) {
    run_info$created_at <- Sys.time()
  }
  saveRDS(run_info, info_file)
  writeLines(run_dir, file.path(run_dir, "run_dir.txt"))
  writeLines(
    c("RUNNING", paste0("stage=", stage), paste0("started_at=", Sys.time())),
    file.path(run_dir, "run_status.txt")
  )

  cat("Project directory:", project_root, "\n")
  cat("Input file:", input_file, "\n")
  cat("Results directory:", run_dir, "\n")
  cat("Stage:", stage, "\n\n")
  cat("Parallel worker cores:", active_n_cores, "\n\n")

  tryCatch({
    if (stage == "part1") {
      run_pipeline(
        run_bootstrap = TRUE,
        run_feature_selection_bootstrap = TRUE,
        run_feature_selection_post = TRUE,
        run_consistency = FALSE,
        run_final_features = FALSE,
        run_patient_clustering = FALSE
      )
    } else if (stage == "part2") {
      run_pipeline(
        run_bootstrap = FALSE,
        run_feature_selection_bootstrap = FALSE,
        run_feature_selection_post = FALSE,
        run_consistency = TRUE,
        run_final_features = TRUE,
        run_patient_clustering = TRUE
      )
    } else {
      run_pipeline(
        run_bootstrap = TRUE,
        run_feature_selection_bootstrap = TRUE,
        run_feature_selection_post = TRUE,
        run_consistency = TRUE,
        run_final_features = TRUE,
        run_patient_clustering = TRUE
      )
    }

    run_info$last_completed_at <- Sys.time()
    run_info$last_status <- "COMPLETED"
    saveRDS(run_info, info_file)
    writeLines(
      c("COMPLETED", paste0("stage=", stage), paste0("completed_at=", Sys.time())),
      file.path(run_dir, "run_status.txt")
    )
  }, error = function(e) {
    run_info$last_completed_at <- Sys.time()
    run_info$last_status <- "FAILED"
    run_info$error_message <- conditionMessage(e)
    saveRDS(run_info, info_file)
    writeLines(
      c(
        "FAILED",
        paste0("stage=", stage),
        paste0("failed_at=", Sys.time()),
        paste0("error=", conditionMessage(e))
      ),
      file.path(run_dir, "run_status.txt")
    )
    stop(e)
  })

  cat("\nPipeline stage completed.\n")
  cat("Results directory:", run_dir, "\n")
  invisible(run_dir)
}

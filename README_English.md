# Clustering Framework User Guide

## 1. Input data

Prepare one CSV file with one participant per row and at least the following columns:

| Column | Description |
|---|---|
| `f.eid` | Unique participant ID; duplicates are not allowed |
| `phenotype` | `1` = case and `0` = control |
| Other columns | Numeric features used for feature selection and clustering |

Feature imputation should be completed before running the pipeline, and feature columns should not contain `NA`. Place the CSV file in the `input/` folder after extraction.

## 2. Running the pipeline

Open R or RStudio and set the working directory to the extracted folder:

```r
setwd("path/to/ClusteringFramework_Portable")
source("run_stage.R")

run_stage(
  input_file = "input/Disease.csv",
  stage = "all"
)
```

To specify the number of parallel worker cores, add `n_cores`:

```r
run_stage(
  input_file = "input/Disease.csv",
  stage = "all",
  n_cores = 20
)
```

If `n_cores` is omitted, the default is the number of detected logical cores minus 2, with a minimum of 1. For example, a system with 40 detected cores uses 38 by default. Not every analysis step supports parallel execution, so some steps may still use only one core.

All outputs are saved under:

```text
results/Disease_timestamp_PID/
```

To run the pipeline in two parts:

```r
run_dir <- run_stage(
  input_file = "input/Disease.csv",
  stage = "part1"
)

run_stage(
  stage = "part2",
  run_dir = run_dir
)
```

After restarting R, source `run_stage.R` again and provide the original `run_dir` to continue part2.

### 2.1 Checking and installing missing R packages

Every call to `run_stage()` first checks all required packages. This check occurs before the input data are read, a results directory is created, or any analysis stage begins.

If all packages are available, R displays `R package check: OK`. If any package is missing, the run stops and prints both the missing package names and an installation command. Install them and then run the same `run_stage()` command again.

You may also run the following code before the first analysis:

```r
required_packages <- c(
  "data.table", "glmnet", "xgboost", "doParallel", "foreach",
  "mclust", "cluster", "parallelDist", "fastcluster",
  "ggplot2", "clusterCrit"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}
```

`Cairo` is optional. If it is unavailable, the pipeline uses the standard R PNG device.

## 3. Key files for downstream GWAS and PRS analyses

`<prefix>` is derived from the input CSV filename, `N` is the final number of selected features, and `cX` denotes a case subgroup.

| File | Purpose |
|---|---|
| `<prefix>_final_N_features.csv` | IDs, phenotype, and final representative features for the full cohort |
| `<prefix>_final_N_features_cases_normalized.csv` | Normalized case features for subgroup descriptions and radar plots |
| `..._case_clusters.csv` | Case IDs and cluster labels; used to construct subgroup phenotypes and PRS stacking inputs |
| `..._cX_plus_ctrl_ids.txt` | FID/IID file containing subgroup cases and controls; a starting file for PLINK `--keep` |
| `..._cX_plus_ctrl_pheno12.txt` | `1` = control and `2` = case; used for PLINK 1.9 and PRS training/testing preparation |
| `..._cX_plus_ctrl_pheno01.txt` | `0` = control and `1` = case; used for PLINK2 or preparation of SAIGE phenotype/covariate files |
| `run_info.rds` | Stores the input path and run directory for resuming part2 after restarting R |
| `run_status.txt` | Reports whether the current stage is RUNNING, COMPLETED, or FAILED |

If Scheme A and Scheme B select different patient-clustering solutions, two sets of clustering and GWAS files are retained. Do not remove either set before deciding which solution to use.

### 3.1 Other output files

| File type | Meaning |
|---|---|
| `bootstrap_indices_*.RData` | Indices for stratified bootstrap samples |
| `lasso_*`, `elnet_*`, `xgboost_*` | Bootstrap results, coefficients, or importance values from each feature-selection method |
| `selected_features_*.csv` | Feature lists selected by each method |
| `<prefix>_features_*_selected.csv` | Complete filtered datasets from each feature-selection method |
| `svd_*_consistency_results.csv` | Consistency results across K for K-means, HClust, and GMM |
| `fc_detailed_metrics.csv` | Detailed metrics for feature-selection and clustering combinations |
| `fc_rankings_*.csv` | Balanced, conservative, and exploratory rankings |
| `*_representatives.csv` | Representative feature selected from each feature cluster |
| `*_cluster_assignments.csv` | Feature-cluster assignment for every selected feature |
| `patient_clustering_*_table.csv` | Silhouette, CH, and DB metric tables |
| `patient_clustering_silhouette.png` | Silhouette comparison across methods and K values |
| `patient_clustering_results.RData` | Complete R object from patient clustering |
| `run_dir.txt` | Absolute path of the current results directory |

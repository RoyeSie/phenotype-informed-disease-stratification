# Read-only dependency report; does not install packages or start analysis.
required <- c("data.table", "glmnet", "xgboost", "doParallel", "foreach",
              "mclust", "cluster", "parallelDist", "fastcluster",
              "ggplot2", "clusterCrit")
optional <- "Cairo"
packages <- c(required, optional)
available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
versions <- vapply(packages, function(p) {
  if (available[[p]]) as.character(utils::packageVersion(p)) else NA_character_
}, character(1))
report <- data.frame(package = packages, required = packages %in% required,
                     available = unname(available), version = unname(versions))
cat(R.version.string, "\n")
print(report, row.names = FALSE)
missing <- required[!available[required]]
if (length(missing)) {
  cat("\nMissing required packages. Install in your chosen R environment:\n")
  cat('install.packages(c(', paste(sprintf('"%s"', missing), collapse = ", "),
      '))\n', sep = "")
} else {
  cat("\nAll required packages are present. This is not a full pipeline test.\n")
}
invisible(report)

# Hierarchical clustering method

cluster_hclust <- function(data, k) {
  dist_mat <- dist(data)
  hc_result <- hclust(dist_mat, method = "ward.D2")
  cutree(hc_result, k = k)
}

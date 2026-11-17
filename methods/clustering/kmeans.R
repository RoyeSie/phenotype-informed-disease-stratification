# K-means clustering method

cluster_kmeans <- function(data, k) {
  set.seed(42)
  kmeans(data, centers = k, nstart = 50, iter.max = 100)$cluster
}

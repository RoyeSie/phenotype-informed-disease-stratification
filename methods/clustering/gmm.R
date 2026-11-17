# GMM clustering method

cluster_gmm <- function(data, k) {
  Mclust(data, G = k, verbose = FALSE)$classification
}

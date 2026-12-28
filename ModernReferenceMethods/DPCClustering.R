DPCClustering <- function(X, k_clusters, dc_percent = 0.02, dist_method = "euclidean") {
  if (inherits(X, "dist")) {
    dist_mat <- as.matrix(X)
  } else {
    dist_mat <- as.matrix(dist(as.matrix(X), method = dist_method))
  }
  
  n <- nrow(dist_mat)
  if (n < k_clusters) stop("Liczba obserwacji musi byæ wiêksza lub równa k_clusters.")
  
  upper_dists <- dist_mat[upper.tri(dist_mat)]
  dc <- as.numeric(quantile(upper_dists, probs = dc_percent))
  if (dc == 0) dc <- min(upper_dists[upper_dists > 0])
  
  rho <- rowSums(exp(-(dist_mat / dc)^2)) - 1
  
  ord_rho <- order(rho, decreasing = TRUE)
  delta <- numeric(n)
  nneigh <- integer(n)
  
  delta[ord_rho[1]] <- max(dist_mat[ord_rho[1], ])
  nneigh[ord_rho[1]] <- 0
  
  for (i in 2:n) {
    idx <- ord_rho[i]
    higher_idx <- ord_rho[1:(i - 1)]
    dists_to_higher <- dist_mat[idx, higher_idx]
    
    min_pos <- which.min(dists_to_higher)
    delta[idx] <- dists_to_higher[min_pos]
    nneigh[idx] <- higher_idx[min_pos]
  }
  
  rho_norm <- if (sd(rho) > 0) as.numeric(scale(rho)) else rho
  delta_norm <- if (sd(delta) > 0) as.numeric(scale(delta)) else delta
  gamma <- rho_norm * delta_norm
  
  centers <- order(gamma, decreasing = TRUE)[1:k_clusters]
  
  clusters <- integer(n)
  clusters[centers] <- seq_len(k_clusters)
  
  for (i in 1:n) {
    idx <- ord_rho[i]
    if (clusters[idx] == 0) {
      clusters[idx] <- clusters[nneigh[idx]]
    }
  }
  
  return(clusters)
}

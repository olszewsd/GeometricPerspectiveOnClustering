library(FNN)

SNNDPCClustering <- function(X, k_clusters, k_nn = 15) {
  X_mat <- as.matrix(X)
  n <- nrow(X_mat)
  
  if (n < k_clusters) stop("Liczba obserwacji musi byæ wiêksza lub równa k_clusters.")
  if (k_nn >= n) k_nn <- n - 1
  
  dist_mat <- as.matrix(dist(X_mat, method = "euclidean"))
  
  knn_res <- get.knn(X_mat, k = k_nn)
  nn_indices <- knn_res$nn.index
  
  snn_sim <- matrix(0, nrow = n, ncol = n)
  for (i in 1:(n - 1)) {
    nn_i <- nn_indices[i, ]
    for (j in (i + 1):n) {
      nn_j <- nn_indices[j, ]
      if (j %in% nn_i || i %in% nn_j) {
        shared <- intersect(nn_i, nn_j)
        if (length(shared) > 0) {
          dist_sum <- sum(dist_mat[i, shared] + dist_mat[j, shared])
          sim <- (length(shared)^2) / (dist_sum + 1e-8)
          snn_sim[i, j] <- sim
          snn_sim[j, i] <- sim
        }
      }
    }
  }
  
  rho <- apply(snn_sim, 1, function(row) {
    sum(sort(row, decreasing = TRUE)[1:k_nn])
  })
  
  snn_dist <- 1 / (snn_sim + 1e-5)
  diag(snn_dist) <- 0
  
  ord_rho <- order(rho, decreasing = TRUE)
  delta <- numeric(n)
  nneigh <- integer(n)
  
  delta[ord_rho[1]] <- max(snn_dist[ord_rho[1], ])
  for (i in 2:n) {
    idx <- ord_rho[i]
    higher_idx <- ord_rho[1:(i - 1)]
    dists_to_higher <- snn_dist[idx, higher_idx]
    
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
    if (clusters[idx] == 0 && snn_sim[idx, nneigh[idx]] > 0) {
      clusters[idx] <- clusters[nneigh[idx]]
    }
  }
  
  unassigned <- which(clusters == 0)
  while (length(unassigned) > 0) {
    progress <- FALSE
    for (idx in unassigned) {
      neighbor_clusters <- clusters[nn_indices[idx, ]]
      assigned_neighbors <- neighbor_clusters[neighbor_clusters > 0]
      if (length(assigned_neighbors) > 0) {
        freq_table <- sort(table(assigned_neighbors), decreasing = TRUE)
        clusters[idx] <- as.integer(names(freq_table)[1])
        progress <- TRUE
      }
    }
    unassigned <- which(clusters == 0)
    
    if (!progress && length(unassigned) > 0) {
      assigned <- which(clusters > 0)
      for (idx in unassigned) {
        nearest <- assigned[which.min(dist_mat[idx, assigned])]
        clusters[idx] <- clusters[nearest]
      }
      break
    }
  }
  
  return(clusters)
}
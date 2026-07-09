library(FNN)

GeometricDBSCAN <- function(X, k = 5, w = 1.0, minPts = 5) {
  X <- as.matrix(X)
  n <- nrow(X)
  
  knn_res <- FNN::get.knn(X, k = k)
  
  max_knn_dist <- knn_res$nn.dist[, k]
  
  epsilony <- max_knn_dist * w
  
  macierz_odleglosci <- as.matrix(dist(X, method = "euclidean"))
  
  cluster_labels <- rep(-1, n)
  current_cluster <- 0
  
  get_neighbors <- function(point_idx) {
    which(macierz_odleglosci[point_idx, ] <= epsilony[point_idx])
  }
  
  for (i in 1:n) {
    if (cluster_labels[i] != -1) next
    
    neighbors <- get_neighbors(i)
    
    if (length(neighbors) < minPts) {
      cluster_labels[i] <- 0
    } else {
      current_cluster <- current_cluster + 1
      cluster_labels[i] <- current_cluster
      
      seeds <- neighbors
      seeds <- seeds[seeds != i]
      
      idx <- 1
      while (idx <= length(seeds)) {
        current_point <- seeds[idx]
        
        if (cluster_labels[current_point] == 0) {
          cluster_labels[current_point] <- current_cluster
        }
        
        if (cluster_labels[current_point] == -1) {
          cluster_labels[current_point] <- current_cluster
          
          current_neighbors <- get_neighbors(current_point)
          
          if (length(current_neighbors) >= minPts) {
            nowe_punkty <- setdiff(current_neighbors, seeds)
            seeds <- c(seeds, nowe_punkty)
          }
        }
        idx <- idx + 1
      }
    }
  }
  
  return(cluster_labels)
}
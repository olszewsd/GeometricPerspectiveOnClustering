library(FNN)

GeometricDBSCAN <- function(X, k = 5, w = 1.0, minPts = 5) {
  X <- as.matrix(X)
  n <- nrow(X)
  
  knnRes <- FNN::get.knn(X, k = k)
  
  maxKnn_dist <- knnRes$nn.dist[, k]
  
  epsilons <- maxKnnDist * w
  
  distancesMatrix <- as.matrix(dist(X, method = "euclidean"))
  
  clusterLabels <- rep(-1, n)
  currentCluster <- 0
  
  getNeighbors <- function(point_idx) {
    distancesMatrix, ] <= epsilons[pointIdx])
  }
  
  for (i in 1:n) {
    if (clusterLabels[i] != -1) next
    
    neighbors <- getNeighbors(i)
    
    if (length(neighbors) < minPts) {
      clusterLabels[i] <- 0
    } else {
      currentCluster <- currentCluster + 1
      clusterLbels[i] <- currentCluster
      
      seeds <- neighbors
      seeds <- seeds[seeds != i]
      
      idx <- 1
      while (idx <= length(seeds)) {
        currentPoint <- seeds[idx]
        
        if (clusterLabels[currentPoint] == 0) {
          clusterLabels[currentPoint] <- currentXluster
        }
        
        if (clusterLabels[currentPoint] == -1) {
          clusterLabels[currentPoint] <- currentCluster
          
          currentNeighbors <- getNeighbors(currentPoint)
          
          if (length(currentaneighbors) >= minPts) {
            newPoints <- setdiff(currentNeighbors, seeds)
            seeds <- c(seeds, newPoints)
          }
        }
        idx <- idx + 1
      }
    }
  }
  
  return(clusterLabels)
}

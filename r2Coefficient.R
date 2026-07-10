library(FNN)
library(igraph)

r2Coefficient <- function(X, k = 10) {
  X <- as.matrix(X)
  n <- nrow(X)
  
  euclideanMatrix <- as.matrix(dist(X, method = "euclidean"))
  
  knnRes <- FNN::get.knn(X, k = k)
  
  edges <- data.frame(
    od = rep(1:n, each = k),
    do = as.vector(t(knnRes$nn.index)),
    weight = as.vector(t(knnRes$nn.dist))
  )
  
  g <- graph_from_data_frame(edges[, c("od", "do")], directed = FALSE)
  E(g)$weight <- edges$weight
  
  g <- simplify(g, edge.attr.comb = "min")
  
  geodesicMatrix <- distances(g, algorithm = "dijkstra")
  
  euclideanVector <- euclideanMatrix[lower.tri(euclideanMatrix)]
  geodesicVector <- geodesicMatrix[lower.tri(geodesicMatrix)]
  
  correctIndices <- is.finite(geodesicVector)
  euclideanVector <- euclideanVector[correctIndices]
  geodesicVector <- geodesicVector[correctIndices]
  
  model <- lm(euclideanVector ~ geodesicVector)
  r2 <- summary(model)$r.squared
  
  return(r2)
}

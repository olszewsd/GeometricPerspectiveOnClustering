gRBF <- function(X, epsilon = 1, lambda = 1e-8){
  
  X <- as.matrix(X)
  
  n <- nrow(X)
  d <- ncol(X)
  
  D2 <- as.matrix(dist(X))^2
  
  K <- exp(-D2/(2*epsilon^2))
  
  K <- K + lambda * diag(n)
  
  W <- solve(K, X)
  
  metric <- vector("list", n)
  
  for(i in 1:n){
    
    x <- X[i,]
    
    J <- matrix(0, d, d)
    
    for(j in 1:n){
      
      r <- x - X[j,]
      
      phi <- exp(-sum(r^2)/(2*epsilon^2))
      
      gradphi <- -(r/epsilon^2)*phi
      
      J <- J + tcrossprod(W[j,], gradphi)
      
    }
    
    metric[[i]] <- t(J) %*% J
    
  }
  
  list(weights = W,
       metric = metric)
}
FitRBF <- function(X, g, epsilon = 1, lambda = 1e-8){
  
  X <- as.matrix(X)
  
  n <- nrow(X)
  d <- ncol(X)
  
  D2 <- as.matrix(dist(X))^2
  
  K <- exp(-D2/(2*epsilon^2))
  
  K <- K + lambda*diag(n)
  
  coeff <- vector("list", d)
  
  for(i in 1:d){
    
    coeff[[i]] <- vector("list", d)
    
    for(j in i:d){
      
      y <- sapply(g, function(G) G[i,j])
      
      a <- solve(K, y)
      
      coeff[[i]][[j]] <- a
      coeff[[j]][[i]] <- a
    }
  }
  
  list(coeff=coeff,
       X=X,
       epsilon=epsilon)
}
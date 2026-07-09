MetricGradient <- function(model, x){
  
  X <- model$X
  
  eps <- model$epsilon
  
  d <- ncol(X)
  
  n <- nrow(X)
  
  dg <- array(0,c(d,d,d))
  
  for(m in 1:n){
    
    r <- x-X[m,]
    
    phi <- exp(-sum(r^2)/(2*eps^2))
    
    grad <- -(r/eps^2)*phi
    
    for(i in 1:d)
      for(j in i:d){
        
        a <- model$coeff[[i]][[j]][m]
        
        dg[i,j,] <- dg[i,j,] + a*grad
        dg[j,i,] <- dg[i,j,]
        
      }
  }
  
  dg
}
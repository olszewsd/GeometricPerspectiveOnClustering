MetricHessian <- function(model, x){
  
  X <- model$X
  
  eps <- model$epsilon
  
  d <- ncol(X)
  
  n <- nrow(X)
  
  d2g <- array(0,c(d,d,d,d))
  
  for(m in 1:n){
    
    r <- x-X[m,]
    
    phi <- exp(-sum(r^2)/(2*eps^2))
    
    H <- matrix(0,d,d)
    
    for(k in 1:d)
      for(l in 1:d){
        
        delta <- ifelse(k==l,1,0)
        
        H[k,l] <-
          phi*((r[k]*r[l])/eps^4 -
                 delta/eps^2)
        
      }
    
    for(i in 1:d)
      for(j in i:d){
        
        a <- model$coeff[[i]][[j]][m]
        
        d2g[i,j,,] <- d2g[i,j,,] + a*H
        d2g[j,i,,] <- d2g[i,j,,]
        
      }
    
  }
  
  d2g
}
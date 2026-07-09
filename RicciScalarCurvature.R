RicciScalarCurvature <- function(g, dg, d2g){
  
  d <- nrow(g)
  
  ginv <- solve(g)
  
  dginv <- array(0,c(d,d,d))
  
  for(m in 1:d)
    for(i in 1:d)
      for(j in 1:d){
        
        s <- 0
        
        for(a in 1:d)
          for(b in 1:d){
            
            s <- s -
              ginv[i,a]*
              dg[a,b,m]*
              ginv[b,j]
            
          }
        
        dginv[i,j,m] <- s
      }
  
  Gamma <- array(0,c(d,d,d))
  
  for(k in 1:d)
    for(i in 1:d)
      for(j in 1:d){
        
        s <- 0
        
        for(l in 1:d){
          
          A <-
            dg[j,l,i] +
            dg[i,l,j] -
            dg[i,j,l]
          
          s <- s + ginv[k,l]*A
          
        }
        
        Gamma[k,i,j] <- 0.5*s
      }
  
  dGamma <- array(0,c(d,d,d,d))
  
  for(m in 1:d)
    for(k in 1:d)
      for(i in 1:d)
        for(j in 1:d){
          
          s <- 0
          
          for(l in 1:d){
            
            A <-
              dg[j,l,i] +
              dg[i,l,j] -
              dg[i,j,l]
            
            dA <-
              d2g[j,l,i,m] +
              d2g[i,l,j,m] -
              d2g[i,j,l,m]
            
            s <- s +
              dginv[k,l,m]*A +
              ginv[k,l]*dA
            
          }
          
          dGamma[k,i,j,m] <- 0.5*s
        }
  
  Ric <- matrix(0,d,d)
  
  for(i in 1:d)
    for(j in 1:d){
      
      term <- 0
      
      for(k in 1:d)
        term <- term + dGamma[k,i,j,k]
      
      for(k in 1:d)
        term <- term - dGamma[k,i,k,j]
      
      for(k in 1:d)
        for(l in 1:d){
          
          term <- term +
            Gamma[k,i,j]*
            Gamma[l,k,l]
          
        }
      
      for(k in 1:d)
        for(l in 1:d){
          
          term <- term -
            Gamma[l,i,k]*
            Gamma[k,j,l]
          
        }
      
      Ric[i,j] <- term
      
    }
  
  R <- sum(ginv * Ric)
  
  list(
    Ricci = Ric,
    Scalar = R,
    Gamma = Gamma
  )
}
ChristoffelSymbol <- array(0,c(d,d,d))

ginv <- solve(g)

for(k in 1:d)
  for(i in 1:d)
    for(j in 1:d){
      
      s <- 0
      
      for(l in 1:d){
        
        s <- s +
          ginv[k,l]*
          (dg[j,l,i] +
             dg[i,l,j] -
             dg[i,j,l])
        
      }
      
      ChristoffelSymbol[k,i,j] <- 0.5*s
    }
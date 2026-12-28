kernelRBF <- function(r, eps) {
  exp(-(eps * r)^2)
}

estimateLocalCoords <- function(manifoldData, intrinsicDim, kNeighbors = 10) {
  numSamples <- nrow(manifoldData)
  distMat <- as.matrix(dist(manifoldData))
  adjMat <- matrix(Inf, nrow = numSamples, ncol = numSamples)
  diag(adjMat) <- 0
  
  for (i in 1:numSamples) {
    neighbors <- order(distMat[i, ])[2:(kNeighbors + 1)]
    adjMat[i, neighbors] <- distMat[i, neighbors]
    adjMat[neighbors, i] <- distMat[neighbors, i]
  }
  
  for (k in 1:numSamples) {
    for (i in 1:numSamples) {
      adjMat[i, ] <- pmin(adjMat[i, ], adjMat[i, k] + adjMat[k, ])
    }
  }
  
  localCoords <- cmdscale(adjMat, k = intrinsicDim)
  return(localCoords)
}

FitRBF <- function(manifoldData, intrinsicDim, kNeighbors = 10, eps = 1.0, lambda = 1e-8) {
  yTrain <- as.matrix(manifoldData)
  xTrain <- estimateLocalCoords(yTrain, intrinsicDim, kNeighbors)
  numSamples <- nrow(xTrain)
  distMat <- as.matrix(dist(xTrain))
  phiMat <- kernelRBF(distMat, eps)
  systemMat <- phiMat + diag(lambda, numSamples)
  weights <- solve(systemMat, yTrain)
  return(list(centers = xTrain, weights = weights, eps = eps))
}

args <- commandArgs(trailingOnly = TRUE)
inputPath <- if (length(args) >= 1) args[1] else "manifoldData.csv"
intrinsicDim <- if (length(args) >= 2) as.integer(args[2]) else 2
kNeighbors <- if (length(args) >= 3) as.integer(args[3]) else 12
eps <- if (length(args) >= 4) as.numeric(args[4]) else 0.8
lambda <- if (length(args) >= 5) as.numeric(args[5]) else 1e-8
outputPath <- if (length(args) >= 6) args[6] else "modelRBF.rds"

manifoldData <- as.matrix(read.csv(inputPath))
modelRBF <- FitRBF(manifoldData, intrinsicDim, kNeighbors, eps, lambda)
saveRDS(modelRBF, file = outputPath)

kernelRBF <- function(r, eps) {
  exp(-(eps * r)^2)
}

FitRBF <- function(xTrain, yTrain, eps = 1.0, lambda = 1e-8) {
  numSamples <- nrow(xTrain)
  distMat <- as.matrix(dist(xTrain))
  phiMat <- kernelRBF(distMat, eps)
  systemMat <- phiMat + diag(lambda, numSamples)
  weights <- solve(systemMat, yTrain)
  return(list(centers = xTrain, weights = weights, eps = eps))
}

set.seed(123)
numSamples <- 300
theta <- runif(numSamples, 0.3, pi - 0.3)
phi <- runif(numSamples, 0.2, 2 * pi - 0.2)
xTrain <- cbind(theta, phi)

yTrain <- cbind(
  sin(theta) * cos(phi),
  sin(theta) * sin(phi),
  cos(theta)
)

modelRBF <- FitRBF(xTrain, yTrain, eps = 0.8, lambda = 1e-9)
saveRDS(modelRBF, file = "modelRBF.rds")

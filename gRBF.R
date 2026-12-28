gradRBF <- function(x, centers, eps) {
  diff <- -sweep(centers, 2, x, "-")
  rSquared <- rowSums(diff^2)
  phi <- exp(-(eps^2) * rSquared)
  grad <- -2 * (eps^2) * diff * phi
  return(grad)
}

gRBF <- function(x, modelRBF) {
  centers <- modelRBF$centers
  weights <- modelRBF$weights
  eps <- modelRBF$eps
  dPhiDx <- gradRBF(x, centers, eps)
  jacobian <- t(weights) %*% dPhiDx
  metric <- t(jacobian) %*% jacobian
  return(list(metric = metric, jacobian = jacobian))
}

computeDiscreteMetricField <- function(modelRBF) {
  centers <- modelRBF$centers
  numPoints <- nrow(centers)
  metricField <- lapply(1:numPoints, function(i) {
    pt <- centers[i, ]
    res <- gRBF(pt, modelRBF)
    list(
      index = i,
      localCoords = pt,
      metric = res$metric,
      jacobian = res$jacobian
    )
  })
  return(metricField)
}

args <- commandArgs(trailingOnly = TRUE)
modelPath <- if (length(args) >= 1) args[1] else "modelRBF.rds"
outputPath <- if (length(args) >= 2) args[2] else "discreteMetricField.rds"

modelRBF <- readRDS(modelPath)
discreteMetricField <- computeDiscreteMetricField(modelRBF)
saveRDS(discreteMetricField, file = outputPath)

print(discreteMetricField[[1]]$localCoords)
print(round(discreteMetricField[[1]]$metric, 6))

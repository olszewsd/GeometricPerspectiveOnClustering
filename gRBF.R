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

modelRBF <- readRDS("modelRBF.rds")

xTest <- c(pi / 3, pi / 4)
metricResult <- gRBF(xTest, modelRBF)
gApprox <- metricResult$metric

gExact <- matrix(c(
  1, 0,
  0, sin(xTest[1])^2
), nrow = 2, byrow = TRUE)

print(round(gApprox, 6))
print(round(gExact, 6))
print(norm(gApprox - gExact, type = "F"))

gridTheta <- seq(0.5, pi - 0.5, length.out = 5)
gridPhi <- seq(0.5, 2 * pi - 0.5, length.out = 5)
gridPoints <- as.matrix(expand.grid(theta = gridTheta, phi = gridPhi))

discreteMetricField <- lapply(1:nrow(gridPoints), function(i) {
  pt <- gridPoints[i, ]
  list(
    coords = pt,
    g = gRBF(pt, modelRBF)$metric
  )
})

print(round(discreteMetricField[[13]]$coords, 3))
print(round(discreteMetricField[[13]]$g, 5))

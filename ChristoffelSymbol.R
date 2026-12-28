computeMetricDerivatives <- function(x, modelRBF, stepSize = 1e-5) {
  dim <- length(x)
  dg <- array(0, dim = c(dim, dim, dim))
  for (k in 1:dim) {
    dx <- rep(0, dim)
    dx[k] <- stepSize
    gPlus <- gRBF(x + dx, modelRBF)$metric
    gMinus <- gRBF(x - dx, modelRBF)$metric
    dg[, , k] <- (gPlus - gMinus) / (2 * stepSize)
  }
  return(dg)
}

computeChristoffelAtPoint <- function(x, modelRBF, stepSize = 1e-5) {
  dim <- length(x)
  g <- gRBF(x, modelRBF)$metric
  gInv <- solve(g)
  dg <- computeMetricDerivatives(x, modelRBF, stepSize)
  gamma <- array(0, dim = c(dim, dim, dim))
  for (k in 1:dim) {
    for (i in 1:dim) {
      for (j in 1:dim) {
        sumVal <- 0
        for (l in 1:dim) {
          term <- dg[l, j, i] + dg[i, l, j] - dg[i, j, l]
          sumVal <- sumVal + gInv[k, l] * term
        }
        gamma[k, i, j] <- 0.5 * sumVal
      }
    }
  }
  return(gamma)
}

computeDiscreteChristoffelField <- function(modelRBF, stepSize = 1e-5) {
  centers <- modelRBF$centers
  numPoints <- nrow(centers)
  christoffelField <- lapply(1:numPoints, function(idx) {
    pt <- centers[idx, ]
    gamma <- computeChristoffelAtPoint(pt, modelRBF, stepSize)
    list(
      index = idx,
      localCoords = pt,
      christoffel = gamma
    )
  })
  return(christoffelField)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  modelPath <- if (length(args) >= 1) args[1] else "modelRBF.rds"
  outputPath <- if (length(args) >= 2) args[2] else "discreteChristoffelField.rds"
  stepSize <- if (length(args) >= 3) as.numeric(args[3]) else 1e-5

  modelRBF <- readRDS(modelPath)
  discreteChristoffelField <- computeDiscreteChristoffelField(modelRBF, stepSize)
  saveRDS(discreteChristoffelField, file = outputPath)

  print(discreteChristoffelField[[1]]$localCoords)
  print(round(discreteChristoffelField[[1]]$christoffel, 6))
}

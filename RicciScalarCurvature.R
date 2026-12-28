computeChristoffelDerivatives <- function(x, modelRBF, stepSize = 1e-4) {
  dim <- length(x)
  dGamma <- array(0, dim = c(dim, dim, dim, dim))
  for (m in 1:dim) {
    dx <- rep(0, dim)
    dx[m] <- stepSize
    gammaPlus <- computeChristoffelAtPoint(x + dx, modelRBF, stepSize)
    gammaMinus <- computeChristoffelAtPoint(x - dx, modelRBF, stepSize)
    dGamma[, , , m] <- (gammaPlus - gammaMinus) / (2 * stepSize)
  }
  return(dGamma)
}

computeRicciAtPoint <- function(x, modelRBF, christoffelAtX = NULL, stepSize = 1e-4) {
  dim <- length(x)
  g <- gRBF(x, modelRBF)$metric
  gInv <- solve(g)
  gamma <- if (is.null(christoffelAtX)) computeChristoffelAtPoint(x, modelRBF, stepSize) else christoffelAtX
  dGamma <- computeChristoffelDerivatives(x, modelRBF, stepSize)
  ricciTensor <- matrix(0, nrow = dim, ncol = dim)

  for (i in 1:dim) {
    for (j in 1:dim) {
      val <- 0
      for (k in 1:dim) {
        val <- val + dGamma[k, i, j, k] - dGamma[k, i, k, j]
        for (l in 1:dim) {
          val <- val + gamma[k, k, l] * gamma[l, i, j] - gamma[k, j, l] * gamma[l, i, k]
        }
      }
      ricciTensor[i, j] <- val
    }
  }

  ricciScalar <- sum(diag(gInv %*% ricciTensor))
  return(list(ricciTensor = ricciTensor, ricciScalar = ricciScalar))
}

computeDiscreteRicciField <- function(modelRBF, discreteChristoffelField = NULL, stepSize = 1e-4) {
  centers <- modelRBF$centers
  numPoints <- nrow(centers)
  ricciField <- lapply(1:numPoints, function(idx) {
    pt <- centers[idx, ]
    gammaX <- if (!is.null(discreteChristoffelField)) discreteChristoffelField[[idx]]$christoffel else NULL
    res <- computeRicciAtPoint(pt, modelRBF, gammaX, stepSize)
    list(
      index = idx,
      localCoords = pt,
      ricciTensor = res$ricciTensor,
      ricciScalar = res$ricciScalar
    )
  })
  return(ricciField)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  modelPath <- if (length(args) >= 1) args[1] else "modelRBF.rds"
  christoffelPath <- if (length(args) >= 2) args[2] else "discreteChristoffelField.rds"
  outputPath <- if (length(args) >= 3) args[3] else "discreteRicciField.rds"
  stepSize <- if (length(args) >= 4) as.numeric(args[4]) else 1e-4

  modelRBF <- readRDS(modelPath)
  discreteChristoffelField <- if (file.exists(christoffelPath)) readRDS(christoffelPath) else NULL
  discreteRicciField <- computeDiscreteRicciField(modelRBF, discreteChristoffelField, stepSize)
  saveRDS(discreteRicciField, file = outputPath)

  print(discreteRicciField[[1]]$localCoords)
  print(round(discreteRicciField[[1]]$ricciTensor, 6))
  print(round(discreteRicciField[[1]]$ricciScalar, 6))
}

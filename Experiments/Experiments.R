library(mclust)
library(dbscan)
library(Rtsne)
library(aricode)
library(clValid)

# Compute Dunn index safely handling noise points (label 0) and single-cluster edge cases
calculateDunnIndex <- function(dataMatrix, clusterLabels) {
  validIndices <- which(clusterLabels != 0)
  cleanData <- dataMatrix[validIndices, , drop = FALSE]
  cleanLabels <- clusterLabels[validIndices]
  
  if (length(unique(cleanLabels)) < 2) {
    return(NA)
  }
  
  distMatrix <- dist(cleanData)
  return(dunn(distance = distMatrix, clusters = cleanLabels))
}

# Built-in clustering wrappers returning an integer vector of cluster assignments
runHierarchicalComplete <- function(dataMatrix, numClusters = 3) {
  hcModel <- hclust(dist(dataMatrix), method = "complete")
  return(cutree(hcModel, k = numClusters))
}

runHierarchicalSingle <- function(dataMatrix, numClusters = 3) {
  hcModel <- hclust(dist(dataMatrix), method = "single")
  return(cutree(hcModel, k = numClusters))
}

runGmmClustering <- function(dataMatrix, numClusters = 3) {
  gmmModel <- Mclust(dataMatrix, G = numClusters, verbose = FALSE)
  return(as.integer(gmmModel$classification))
}

runKmeansClustering <- function(dataMatrix, numClusters = 3) {
  kmModel <- kmeans(dataMatrix, centers = numClusters, nstart = 25)
  return(kmModel$cluster)
}

runDbscanClustering <- function(dataMatrix, epsValue = 0.5, minPtsValue = 5) {
  dbModel <- dbscan(dataMatrix, eps = epsValue, minPts = minPtsValue)
  return(dbModel$cluster)
}

runOpticsClustering <- function(dataMatrix, epsValue = 1.0, minPtsValue = 5, epsClValue = 0.5) {
  optModel <- optics(dataMatrix, eps = epsValue, minPts = minPtsValue)
  optExtracted <- extractDBSCAN(optModel, eps_cl = epsClValue)
  return(optExtracted$cluster)
}

# Main experiment runner
runClusteringExperiment <- function(inputData, groundTruth, externalScriptPath = NULL, externalMethodName = NULL, externalParams = list()) {
  set.seed(42)
  dataMatrix <- as.matrix(scale(inputData))
  numTrueClusters <- length(unique(groundTruth))
  
  # Register default methods
  clusteringMethods <- list(
    "Hierarchical Complete" = function(d) runHierarchicalComplete(d, numClusters = numTrueClusters),
    "Hierarchical Single"   = function(d) runHierarchicalSingle(d, numClusters = numTrueClusters),
    "GMM"                   = function(d) runGmmClustering(d, numClusters = numTrueClusters),
    "K-Means"               = function(d) runKmeansClustering(d, numClusters = numTrueClusters),
    "DBSCAN"                = function(d) runDbscanClustering(d, epsValue = 0.8, minPtsValue = 5),
    "OPTICS"                = function(d) runOpticsClustering(d, epsValue = 1.5, minPtsValue = 5, epsClValue = 0.8)
  )
  
  # Dynamically load external clustering method if provided
  if (!is.null(externalScriptPath) && !is.null(externalMethodName)) {
    source(externalScriptPath, local = TRUE)
    if (exists(externalMethodName, mode = "function")) {
      customFunc <- get(externalMethodName, mode = "function")
      clusteringMethods[[externalMethodName]] <- function(d) {
        do.call(customFunc, c(list(dataMatrix = d), externalParams))
      }
    } else {
      warning(paste("Function", externalMethodName, "not found in", externalScriptPath))
    }
  }
  
  # Execute clustering and evaluate in original space
  resultsList <- list()
  metricsDf <- data.frame(
    method = character(),
    amiScore = numeric(),
    dunnIndex = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (methodName in names(clusteringMethods)) {
    predictedClusters <- clusteringMethods[[methodName]](dataMatrix)
    resultsList[[methodName]] <- predictedClusters
    
    amiVal <- AMI(groundTruth, predictedClusters)
    dunnVal <- calculateDunnIndex(dataMatrix, predictedClusters)
    
    metricsDf <- rbind(metricsDf, data.frame(
      method = methodName,
      amiScore = round(amiVal, 4),
      dunnIndex = round(dunnVal, 4),
      stringsAsFactors = FALSE
    ))
  }
  
  print(metricsDf)
  
  # Compute 2D t-SNE projection (removing exact duplicates if present)
  uniqueIdx <- !duplicated(dataMatrix)
  tsneInput <- dataMatrix[uniqueIdx, , drop = FALSE]
  tsneOut <- Rtsne(tsneInput, dims = 2, perplexity = min(30, floor((nrow(tsneInput) - 1) / 3)), verbose = FALSE)
  coords2d <- tsneOut$Y
  
  # Plot results using base R plot
  numMethods <- length(resultsList)
  gridCols <- ceiling(sqrt(numMethods))
  gridRows <- ceiling(numMethods / gridCols)
  par(mfrow = c(gridRows, gridCols), mar = c(4, 4, 3, 1))
  
  for (methodName in names(resultsList)) {
    labelsSubset <- resultsList[[methodName]][uniqueIdx]
    uniqueClusters <- sort(unique(labelsSubset))
    
    # Assign black color (1) to noise (0), palette colors to valid clusters
    colorPalette <- rainbow(max(length(uniqueClusters), 3))
    pointColors <- ifelse(labelsSubset == 0, "black", colorPalette[as.factor(labelsSubset)])
    
    plot(
      coords2d[, 1], coords2d[, 2],
      col = pointColors,
      pch = 19,
      xlab = "t-SNE 1",
      ylab = "t-SNE 2",
      main = methodName
    )
    
    legendLabels <- ifelse(uniqueClusters == 0, "Noise (0)", paste("Cluster", uniqueClusters))
    legendColors <- ifelse(uniqueClusters == 0, "black", colorPalette[as.factor(uniqueClusters)])
    legend("topright", legend = legendLabels, col = legendColors, pch = 19, cex = 0.7, bty = "n")
  }
  
  par(mfrow = c(1, 1))
  return(list(metrics = metricsDf, clusters = resultsList, tsneCoords = coords2d))
}

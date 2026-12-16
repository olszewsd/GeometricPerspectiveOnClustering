library(hopkins)
library(diptest)

assessGMMSuitability <- function(inputData, varianceThreshold = 0.80, randomSeed = 100) {
  set.seed(randomSeed)
  
  numericData <- inputData[, sapply(inputData, is.numeric), drop = FALSE]
  numericData <- na.omit(numericData)
  
  if (ncol(numericData) < 1 || nrow(numericData) < 20) {
    stop("Zbiór danych musi zawierać co najmniej 1 kolumnę numeryczną i 20 obserwacji.")
  }
  
  nonConstantCols <- apply(numericData, 2, var) > 0
  scaledFeatures <- scale(numericData[, nonConstantCols, drop = FALSE])
  
  numRows <- nrow(scaledFeatures)
  numCols <- ncol(scaledFeatures)
  
  sampleSizeM <- max(5, min(ceiling(numRows * 0.10), numRows - 1))
  hopkinsStat <- as.numeric(hopkins::hopkins(scaledFeatures, m = sampleSizeM))
  
  pcaModel <- prcomp(scaledFeatures, center = FALSE, scale. = FALSE)
  cumulativeVariance <- cumsum(pcaModel$sdev^2) / sum(pcaModel$sdev^2)
  selectedPcCount <- which(cumulativeVariance >= varianceThreshold)[1]
  if (is.na(selectedPcCount)) {
    selectedPcCount <- numCols
  }
  
  dipStatistics <- numeric(selectedPcCount)
  pValues <- numeric(selectedPcCount)
  
  for (pcIndex in seq_len(selectedPcCount)) {
    dipTestResult <- diptest::dip.test(pcaModel$x[, pcIndex])
    dipStatistics[pcIndex] <- as.numeric(dipTestResult$statistic)
    pValues[pcIndex] <- as.numeric(dipTestResult$p.value)
  }
  
  minPValue <- min(pValues)
  mostMultimodalPcIndex <- which.min(pValues)
  maxDipStat <- dipStatistics[mostMultimodalPcIndex]
  
  if (hopkinsStat <= 0.65) {
    gmmSuitability <- "None (Brak tendencji do klastrowania / szum jednostajny)"
  } else if (hopkinsStat > 0.75 && minPValue < 0.01 && maxDipStat >= 0.03) {
    gmmSuitability <- "High (Optymalny - wyraźne, dobrze odseparowane mody gaussowskie)"
  } else if (hopkinsStat > 0.75 && minPValue < 0.05) {
    gmmSuitability <- "Moderate (Umiarkowany - klastry zachodzą na siebie; zalecana pełna kowariancja)"
  } else if (hopkinsStat > 0.75 && minPValue >= 0.05) {
    gmmSuitability <- "Low / Very Low (Skupiska istnieją, ale rzuty są jednomodalne - ryzyko rozmaitości/wstęg)"
  } else {
    gmmSuitability <- "Low (Słaba struktura skupisk)"
  }
  
  assessmentResult <- list(
    hopkinsH = round(hopkinsStat, 4),
    maxDipD = round(maxDipStat, 4),
    minPValue = round(minPValue, 4),
    analyzedPcs = selectedPcCount,
    mostMultimodalPc = paste0("PC", mostMultimodalPcIndex),
    gmmSuitability = gmmSuitability
  )
  
  return(assessmentResult)
}

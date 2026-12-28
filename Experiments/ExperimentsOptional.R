library(mclust)
library(dbscan)
library(clusterCrit)
library(aricode)
library(ggplot2)
library(reshape2)
library(densityClust)

K <- length(unique(true_labels))
D <- dist(X)

evaluateClustering <- function(labels, X, truth) {
  labels <- as.integer(as.factor(labels))
  if (any(labels == 0))
    labels[labels == 0] <- max(labels) + 1
  
  ami <- AMI(truth, labels)
  
  dunn <- intCriteria(
    as.matrix(X),
    labels,
    "Dunn"
  )$dunn
  
  c(
    AMI = ami,
    Dunn = dunn
  )
}

results <- data.frame()

hcComplete <- hclust(D, method = "complete")
clComplete <- cutree(hcComplete, k = K)

results <- rbind(
  results,
  cbind(
    Method = "HC Complete",
    t(evaluateClustering(cl_complete, X, trueLabels))
  )
)

hcSingle <- hclust(D, method = "single")
clSingle <- cutree(hc_single, k = K)

results <- rbind(
  results,
  cbind(
    Method = "HC Single",
    t(evaluateClustering(cl_single, X, trueLabels))
  )
)

gmm <- Mclust(X, G = K)

results <- rbind(
  results,
  cbind(
    Method = "GMM",
    t(evaluateClustering(
      gmm$classification,
      X,
      true_labels
    ))
  )
)

set.seed(123)

km <- kmeans(
  X,
  centers = K,
  nstart = 50
)

results <- rbind(
  results,
  cbind(
    Method = "K-means",
    t(evaluateClustering(
      km$cluster,
      X,
      trueLabels
    ))
  )
)

eps1 <- 0.5
minPts <- 5

db1 <- dbscan(
  X,
  eps = eps1,
  minPts = minPts
)

results <- rbind(
  results,
  cbind(
    Method = paste0("DBSCAN eps=", eps1),
    t(evaluateClustering(
      db1$cluster,
      X,
      trueLabels
    ))
  )
)

eps2 <- 1.0

db2 <- GeometricDBSCAN(
  X,
  k = 20,
  w = 1 - r2Coefficient(
    X,
    k = 20
  ),
  minPts = 4
)

results <- rbind(
  results,
  cbind(
    Method = paste0("DBSCAN eps=", eps2),
    t(evaluateClustering(
      db2$cluster,
      X,
      trueLabels
    ))
  )
)

opt <- optics(
  X,
  minPts = minPts
)

opt_clusters <- extractDBSCAN(
  opt,
  eps = eps1
)$cluster

results <- rbind(
  results,
  cbind(
    Method = "OPTICS",
    t(evaluateClustering(
      optClusters,
      X,
      trueLabels
    ))
  )
)

dc <- densityClust(X)
dc <- findClusters(dc)

results <- rbind(
  results,
  cbind(
    Method = "Density Peak",
    t(evaluateClustering(
      dc$clusters,
      X,
      trueLabels
    ))
  )
)

results$AMI <- as.numeric(results$AMI)
results$Dunn <- as.numeric(results$Dunn)

print(results)

results_long <- melt(
  results,
  id.vars = "Method"
)

ggplot(
  resultsLong,
  aes(
    x = Method,
    y = value,
    fill = variable
  )
) +
  geom_bar(
    stat = "identity",
    position = "dodge"
  ) +
  theme_bw(base_size = 13) +
  labs(
    title = "Comparison of Clustering Algorithms",
    x = "Method",
    y = "Score"
  ) +
  theme(
    axis.text.x = elementText(
      angle = 45,
      hjust = 1
    )
  )

ggplot(
  results,
  aes(
    AMI,
    Dunn,
    label = Method
  )
) +
  geom_point(
    size = 4,
    color = "steelblue"
  ) +
  geom_text(
    nudge_y = 0.01
  ) +
  theme_bw(base_size = 13) +
  labs(
    title = "Clustering Performance",
    x = "Adjusted Mutual Information",
    y = "Dunn Index"
  )

par(mfrow = c(1, 2))

plot(hcComplete)

plot(hcSingle)

par(mfrow = c(1, 1))

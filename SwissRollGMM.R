library(scatterplot3d)
library(RColorBrewer)
library(mclust)
library(clValid)
library(cluster)

set.seed(528)

# Liczba punktów
n <- 2000

# Parametry Swiss Roll
t <- runif(n, 1.5*pi, 4.5*pi)
h <- runif(n, 0, 15)

# Wspó³rzêdne
x <- t * cos(t)
y <- h
z <- t * sin(t)

# Dane
X <- data.frame(x, y, z)

# Klasteryzacja GMM
swissRollGMM <- Mclust(X, G = 4)
swissRollGMM <- predict(swissRollGMM)$classification

# Kolory
cols <- brewer.pal(k, "Set1")

# Wykres 3D
scatterplot3d(
  X$x,
  X$y,
  X$z,
  color = swissRollGMM,
  pch = 16,
  angle = 55,
  main = "Swiss Roll dataset clustered by GMM",
  xlab = "",
  ylab = "",
  zlab = ""
)

message(paste("Dunn index:", round(dunn(dist(X), swissRollGMM), 4)))

s <- summary(silhouette(swissRollGMM, dist(X)))

message(paste("Silhouette:", round(s$avg.width, 4)))
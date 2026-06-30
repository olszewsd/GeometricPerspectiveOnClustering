# 1. INSTALACJA I ŁADOWANIE POTRZEBNYCH PAKIETÓW
pakiety <- c("FNN", "dbscan", "mclust", "scatterplot3d", "cluster")
for (p in pakiety) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(FNN)
library(dbscan)
library(mclust)
library(scatterplot3d)
library(cluster)

# 2. DEFINICJA ADAPTACYJNEGO DBSCAN
adaptive_dbscan <- function(X, k = 5, w = 1.0, minPts = 5) {
  X <- as.matrix(X)
  n <- nrow(X)
  knn_res <- FNN::get.knn(X, k = k)
  epsilony <- knn_res$nn.dist[, k] * w
  macierz_odleglosci <- as.matrix(dist(X, method = "euclidean"))
  
  cluster_labels <- rep(-1, n)
  current_cluster <- 0
  
  get_neighbors <- function(point_idx) {
    which(macierz_odleglosci[point_idx, ] <= epsilony[point_idx])
  }
  
  for (i in 1:n) {
    if (cluster_labels[i] != -1) next
    neighbors <- get_neighbors(i)
    if (length(neighbors) < minPts) {
      cluster_labels[i] <- 0 
    } else {
      current_cluster <- current_cluster + 1
      cluster_labels[i] = current_cluster
      seeds <- neighbors
      seeds <- seeds[seeds != i]
      idx <- 1
      while (idx <= length(seeds)) {
        current_point <- seeds[idx]
        if (cluster_labels[current_point] == 0) cluster_labels[current_point] <- current_cluster
        if (cluster_labels[current_point] == -1) {
          cluster_labels[current_point] <- current_cluster
          current_neighbors <- get_neighbors(current_point)
          if (length(current_neighbors) >= minPts) {
            nowe_punkty <- setdiff(current_neighbors, seeds)
            seeds <- c(seeds, nowe_punkty)
          }
        }
        idx <- idx + 1
      }
    }
  }
  return(cluster_labels)
}

# 3. GENEROWANIE ROZMAITOŚCI SWISS ROLL (4 segmenty/klastry)
set.seed(42)
n_punkty <- 400

# Generujemy t w 4 wyraźnych przedziałach, aby stworzyć naturalne etykiety (Ground Truth)
grupa <- sample(1:4, n_punkty, replace = TRUE)
t <- rep(0, n_punkty)
t[grupa == 1] <- runif(sum(grupa == 1), 1.5 * pi, 2.2 * pi)
t[grupa == 2] <- runif(sum(grupa == 2), 2.3 * pi, 3.0 * pi)
t[grupa == 3] <- runif(sum(grupa == 3), 3.1 * pi, 3.8 * pi)
t[grupa == 4] <- runif(sum(grupa == 4), 3.9 * pi, 4.6 * pi)
w_coord <- runif(n_punkty, 0, 10)

# Współrzędne 3D
x <- t * cos(t)
y <- w_coord
z <- t * sin(t)
X_swiss <- cbind(x, y, z)
K_target <- 4

# 4. URUCHOMIENIE ALGORYTMÓW KLASTERYZACJI
wyniki <- list()
wyniki[["Oryginalne Etykiety"]] <- grupa

# Adaptacyjny DBSCAN (w = 1.2)
wyniki[["Adaptacyjny (w=1.2)"]] <- adaptive_dbscan(X_swiss, k = 10, w = 1.2, minPts = 5)

# Adaptacyjny DBSCAN z inną wartością w (w = 1.8 - szersze sąsiedztwo, mniej klastrów/szumu)
wyniki[["Adaptacyjny (w=1.8)"]] <- adaptive_dbscan(X_swiss, k = 10, w = 1.8, minPts = 5)

# K-Średnich
wyniki[["K-Means"]] <- kmeans(X_swiss, centers = K_target, nstart = 20)$cluster

# Hierarchiczna (Ward)
hc <- hclust(dist(X_swiss), method = "ward.D2")
wyniki[["Hierarchical"]] <- cutree(hc, k = K_target)

# GMM
gmm_model <- Mclust(X_swiss, G = K_target, verbose = FALSE)
wyniki[["GMM"]] <- gmm_model$classification

# Standardowy DBSCAN
wyniki[["Standard DBSCAN"]] <- dbscan::dbscan(X_swiss, eps = 2.2, minPts = 5)$cluster

# OPTICS
optics_res <- dbscan::optics(X_swiss, minPts = 5)
optics_cut <- dbscan::extractDBSCAN(optics_res, eps_cl = 2.2)
wyniki[["OPTICS"]] <- optics_cut$cluster

# 5. WIZUALIZACJA W PROFILU 2x4 (Siatka wykresów 3D)
par(mfrow = c(2, 4), mar = c(2, 2, 3, 2))

tytuly <- names(wyniki)
for (i in 1:length(wyniki)) {
  lbls <- wyniki[[tytuly[i]]]
  
  # Kolorowanie: Szum (<=0) dostaje kolor szary, reszta unikalne barwy
  unikalne <- unique(lbls[lbls > 0])
  paleta <- rainbow(max(4, length(unikalne)))
  
  kolory <- rep("grey60", length(lbls))
  for (j in seq_along(unikalne)) {
    kolory[lbls == unikalne[j]] <- paleta[j]
  }
  if (tytuly[i] == "Oryginalne Etykiety") kolory <- rainbow(4)[lbls]
  
  # Rysowanie wykresu 3D
  scatterplot3d(X_swiss[,1], X_swiss[,2], X_swiss[,3], 
                col = kolory, pch = 19, cex.symbols = 0.6,
                main = tytuly[i], xlab = "", ylab = "", zlab = "",
                axis = TRUE, tick.marks = FALSE)
}

# Resetowanie okna graficznego
par(mfrow = c(1, 1))
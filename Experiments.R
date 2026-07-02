pakiety <- c("FNN", "dbscan", "mclust", "aricode", "cluster")
for (p in pakiety) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(FNN)
library(dbscan)
library(mclust)
library(aricode)
library(cluster)

oblicz_dunn <- function(X, labels) {
  # Usuwamy punkty oznaczone jako szum (0), jeśli algorytm je generuje
  wazne_punkty <- labels > 0
  if (sum(wazne_punkty) < 2 || length(unique(labels[wazne_punkty])) < 2) return(NA)
  
  X_clean <- X[wazne_punkty, , drop = FALSE]
  labels_clean <- labels[wazne_punkty]
  
  dists <- as.matrix(dist(X_clean))
  klastry <- unique(labels_clean)
  
  # Średnica wewnątrzklastrowa (max odległość wewnątrz tego samego klastra)
  max_intradist <- 0
  for (k in klastry) {
    idx <- which(labels_clean == k)
    if (length(idx) > 1) {
      max_intradist <- max(max_intradist, max(dists[idx, idx]))
    }
  }
  
  # Odległość międzyklastrowa (min odległość między różnymi klastrami)
  min_interdist <- Inf
  for (i in 1:(length(klastry)-1)) {
    for (j in (i+1):length(klastry)) {
      idx_i <- which(labels_clean == klastry[i])
      idx_j <- which(labels_clean == klastry[j])
      min_interdist <- min(min_interdist, min(dists[idx_i, idx_j]))
    }
  }
  
  if (max_intradist == 0) return(NA)
  return(min_interdist / max_intradist)
}

# Liczba klastrów dla metod wymagających parametru k (k-means, hierarchiczna, GMM)
K_target <- 3 

wyniki <- list()

# A. Adaptacyjny DBSCAN
wyniki$Adaptive_DBSCAN <- GeometricDBSCAN(X, k = 6, w = 1 - r2Coefficient(X), minPts = 4)

# B. K-Średnich (k-means)
wyniki$K_Means <- kmeans(X, centers = K_target, nstart = 20)$cluster

# C. Hierarchiczna (Ward)
hc <- hclust(dist(X), method = "complete")
wyniki$Hierarchical <- cutree(hc, k = K_target)

# D. GMM (Model Mieszanin Gaussowskich)
gmm_model <- Mclust(X, G = K_target, verbose = FALSE)
wyniki$GMM <- gmm_model$classification

# E. Standardowy DBSCAN (parametr eps ustalony globalnie)
# Automatyczny dobór eps przy użyciu k-NN dist plot (przykładowo eps = 0.6)
wyniki$Standard_DBSCAN <- dbscan::dbscan(X, eps = 0.6, minPts = 4)$cluster

# F. OPTICS
optics_res <- dbscan::optics(X, minPts = 4)
# Wyciąganie klastrów metodą progowania eps_cl
optics_cut <- dbscan::extractDBSCAN(optics_res, eps_cl = 0.6)
wyniki$OPTICS <- optics_cut$cluster

metody <- names(wyniki)
tabela_wynikow <- data.frame(
  Algorytm = metody,
  AMI = sapply(wyniki, function(l) aricode::AMI(true_labels, l)),
  Dunn_Index = sapply(wyniki, function(l) oblicz_dunn(X, l))
)

print("--- WYNIKI PORÓWNANIA MIAR JAKOŚCI ---")
print(tabela_wynikow)

par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))

for (m in metody) {
  lbls <- wyniki[[m]]
  
  # Kodowanie kolorów: Szum (0 lub -1) na szaro, reszta według palety
  kolory <- lbls + 1
  kolory[lbls <= 0] <- "grey60" # punkty szumu
  
  plot(X, col = kolory, pch = 19, cex = 0.8,
       main = paste(m),
       xlab = "X1", ylab = "X2")
  
  # Dodanie podtytułu z wynikami miar w nagłówku wykresu
  text_ami <- paste0("AMI: ", round(tabela_wynikow$AMI[tabela_wynikow$Algorytm == m], 2))
  text_dunn <- paste0("Dunn: ", round(tabela_wynikow$Dunn_Index[tabela_wynikow$Algorytm == m], 2))
  mtext(paste(text_ami, "|", text_dunn), side = 3, line = 0.2, cex = 0.7, col = "blue")
}

# Resetowanie ustawień graficznych grafiki
par(mfrow = c(1, 1))
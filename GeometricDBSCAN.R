if (!requireNamespace("FNN", quietly = TRUE)) install.packages("FNN")
library(FNN)

#' Adaptacyjny DBSCAN z lokalnym epsilonem z grafu k-NN
#' @param X Macierz danych n x d (punkty x współrzędne)
#' @param k Liczba najbliższych sąsiadów do wyznaczenia lokalnego epsilona
#' @param w Współczynnik skalujący lokalny epsilon (parametr wejściowy)
#' @param minPts Minimalna liczba punktów w sąsiedztwie, aby punkt był rdzeniowy
#' @return Wektor z etykietami klastrów (0 oznacza szum/outliery)
GeometricDBSCAN <- function(X, k = 5, w = 1.0, minPts = 5) {
  X <- as.matrix(X)
  n <- nrow(X)
  
  # 1. Wyznaczenie k-NN oraz obliczenie indywidualnych wartości epsilon
  knn_res <- FNN::get.knn(X, k = k)
  
  # Najdłuższa krawędź w grafie k-NN dla każdego punktu (k-ta kolumna to max dystans)
  max_knn_dist <- knn_res$nn.dist[, k]
  
  # Indywidualny epsilon dla każdego punktu przemnożony przez w
  epsilony <- max_knn_dist * w
  
  # Pełna macierz odległości Euklidesa między wszystkimi punktami
  macierz_odleglosci <- as.matrix(dist(X, method = "euclidean"))
  
  # 2. Inicjalizacja struktur DBSCAN
  # Etykiety: -1 = nieodwiedzony, 0 = szum, >0 = identyfikator klastra
  cluster_labels <- rep(-1, n)
  current_cluster <- 0
  
  # Pomocnicza funkcja zwracająca sąsiadów punktu na podstawie jego lokalnego epsilona
  get_neighbors <- function(point_idx) {
    which(macierz_odleglosci[point_idx, ] <= epsilony[point_idx])
  }
  
  # 3. Główna pętla algorytmu DBSCAN
  for (i in 1:n) {
    # Jeśli punkt był już przetworzony, pomiń go
    if (cluster_labels[i] != -1) next
    
    # Znajdź sąsiadów punktu i według jego lokalnego epsilona
    neighbors <- get_neighbors(i)
    
    # Sprawdzenie warunku na punkt rdzeniowy (Core Point)
    if (length(neighbors) < minPts) {
      cluster_labels[i] <- 0 # Oznacz wstępnie jako szum
    } else {
      # Rozpocznij nowy klaster
      current_cluster <- current_cluster + 1
      cluster_labels[i] <- current_cluster
      
      # Klonowanie listy sąsiadów do przeszukiwania (kolejka / ziarno klastra)
      seeds <- neighbors
      seeds <- seeds[seeds != i] # Usuń samych siebie
      
      idx <- 1
      while (idx <= length(seeds)) {
        current_point <- seeds[idx]
        
        # Jeśli punkt był oznaczony jako szum, dołącz go do klastra brzegowego
        if (cluster_labels[current_point] == 0) {
          cluster_labels[current_point] <- current_cluster
        }
        
        # Jeśli punkt nie był jeszcze odwiedzony
        if (cluster_labels[current_point] == -1) {
          cluster_labels[current_point] <- current_cluster
          
          # Sprawdź sąsiadów bieżącego punktu (według JEGO lokalnego epsilona)
          current_neighbors <- get_neighbors(current_point)
          
          # Jeśli punkt jest rdzeniowy, rozszerz ziarno klastra
          if (length(current_neighbors) >= minPts) {
            # Dodaj tylko te punkty, których nie ma jeszcze w kolejce seeds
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
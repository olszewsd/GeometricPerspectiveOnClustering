if (!requireNamespace("FNN", quietly = TRUE)) install.packages("FNN")
if (!requireNamespace("igraph", quietly = TRUE)) install.packages("igraph")

library(FNN)
library(igraph)

#' Funkcja obliczająca R^2 pomiędzy odległościami Euklidesa a geodezyjnymi
#' @param X Macierz n x d (n punktów w d-wymiarowej przestrzeni)
#' @param k Liczba najbliższych sąsiadów do budowy grafu geodezyjnego (domyślnie 10)
#' @return Skalarna wartość współczynnika determinacji R^2
r2Coefficient <- function(X, k = 10) {
  X <- as.matrix(X)
  n <- nrow(X)
  
  # 1. Obliczenie pełnej macierzy odległości Euklidesa
  macierz_euklidesa <- as.matrix(dist(X, method = "euclidean"))
  
  # 2. Konstrukcja grafu k-NN dla odległości geodezyjnych
  # Znajdujemy k-najbliższych sąsiadów dla każdego punktu
  knn_res <- FNN::get.knn(X, k = k)
  
  # Tworzymy listę krawędzi (od, do, waga)
  krawedzie <- data.frame(
    od = rep(1:n, each = k),
    do = as.vector(t(knn_res$nn.index)),
    waga = as.vector(t(knn_res$nn.dist))
  )
  
  # Budujemy graf nieskierowany na podstawie sąsiedztwa
  g <- graph_from_data_frame(krawedzie[, c("od", "do")], directed = FALSE)
  E(g)$weight <- krawedzie$waga
  
  # Graf musi być uproszczony (usunięcie pętli i wielokrotnych krawędzi)
  g <- simplify(g, edge.attr.comb = "min")
  
  # 3. Obliczenie macierzy odległości geodezyjnych (najkrótsze ścieżki w grafie)
  macierz_geodezyjna <- distances(g, algorithm = "dijkstra")
  
  # Obsługa sytuacji, gdy graf jest niespójny (wartości Inf zastępujemy NA lub pomijamy)
  if (any(is.infinite(macierz_geodezyjna))) {
    warning("Graf rozmaitości jest niespójny dla podanego k. Odległości Inf zostaną pominięte.")
  }
  
  # 4. Wyciągnięcie dolnego trójkąta macierzy (bez przekątnej), aby uniknąć duplikacji par
  wektor_euklidesa <- macierz_euklidesa[lower.tri(macierz_euklidesa)]
  wektor_geodezyjny <- macierz_geodezyjna[lower.tri(macierz_geodezyjna)]
  
  # Filtrowanie ewentualnych wartości nieskończonych (jeśli graf był niespójny)
  poprawne_indeksy <- is.finite(wektor_geodezyjny)
  wektor_euklidesa <- wektor_euklidesa[poprawne_indeksy]
  wektor_geodezyjny <- wektor_geodezyjny[poprawne_indeksy]
  
  # 5. Obliczenie współczynnika determinacji R^2
  # Model: odległość euklidesowa = f(odległość geodezyjna)
  model <- lm(wektor_euklidesa ~ wektor_geodezyjny)
  r_kwadrat <- summary(model)$r.squared
  
  return(r_kwadrat)
}
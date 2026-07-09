library(FNN)
library(igraph)

r2Coefficient <- function(X, k = 10) {
  X <- as.matrix(X)
  n <- nrow(X)
  
  macierz_euklidesa <- as.matrix(dist(X, method = "euclidean"))
  
  knn_res <- FNN::get.knn(X, k = k)
  
  krawedzie <- data.frame(
    od = rep(1:n, each = k),
    do = as.vector(t(knn_res$nn.index)),
    waga = as.vector(t(knn_res$nn.dist))
  )
  
  g <- graph_from_data_frame(krawedzie[, c("od", "do")], directed = FALSE)
  E(g)$weight <- krawedzie$waga
  
  g <- simplify(g, edge.attr.comb = "min")
  
  macierz_geodezyjna <- distances(g, algorithm = "dijkstra")
  
  wektor_euklidesa <- macierz_euklidesa[lower.tri(macierz_euklidesa)]
  wektor_geodezyjny <- macierz_geodezyjna[lower.tri(macierz_geodezyjna)]
  
  poprawne_indeksy <- is.finite(wektor_geodezyjny)
  wektor_euklidesa <- wektor_euklidesa[poprawne_indeksy]
  wektor_geodezyjny <- wektor_geodezyjny[poprawne_indeksy]
  
  model <- lm(wektor_euklidesa ~ wektor_geodezyjny)
  r_kwadrat <- summary(model)$r.squared
  
  return(r_kwadrat)
}
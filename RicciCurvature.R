if (!requireNamespace("FNN", quietly = TRUE)) install.packages("FNN")
library(FNN)

#' Funkcja obliczająca skalarną krzywiznę Ricciego dla chmury punktów
#' @param X Macierz n x d (n punktów w d-wymiarowej przestrzeni)
#' @param k Liczba najbliższych sąsiadów do estymacji lokalnej geometrii (domyślnie 15)
#' @return Wektor o długości n z wartościami skalarnej krzywizny w każdym punkcie
RicciCurvature <- function(X, k = 15) {
  X <- as.matrix(X)
  n <- nrow(X)
  d <- ncol(X)
  
  # Wektor wynikowy na krzywiznę skalarną
  ricci_scalar <- rep(0, n)
  
  # Znajdowanie k-najbliższych sąsiadów dla wszystkich punktów
  nn <- FNN::get.knn(X, k = k)
  
  for (i in 1:n) {
    # 1. Budowa lokalnego układu współrzędnych za pomocą PCA na sąsiadach
    indeksy_sasiadow <- nn$nn.index[i, ]
    Sąsiedzi <- X[indeksy_sasiadow, , drop = FALSE]
    
    # Centrowanie sąsiadów względem badanego punktu
    Sąsiedzi_c <- t(t(Sąsiedzi) - X[i, ])
    
    # PCA do redukcji wymiarowości / znalezienia przestrzeni stycznej
    pca <- prcomp(Sąsiedzi_c, center = FALSE)
    
    # Zakładamy, że rozmaitość ma wymiar m (np. m = d lub m < d na podstawie wariancji)
    # Dla uproszczenia przyjmujemy pełny wymiar d. Jeśli m < d, należy wybrać m składowych.
    m <- d 
    Lokalne_Wsp <- pca$x[, 1:m, drop = FALSE]
    
    # 2. Estymacja tensora metrycznego g_ij oraz jego pochodnych
    # Dopasowujemy lokalną powierzchnię kwadratową, aby uzyskać g_ij(x) = delta_ij + h_ij(x)
    # i obliczyć pochodne cząstkowe metryki.
    
    g <- diag(m) # Metryka w punkcie centralnym (współrzędne lokalnie izometryczne)
    g_inv <- solve(g)
    
    # Inicjalizacja macierzy pochodnych metryki: dg[i, j, k] = \partial_k g_{ij}
    # oraz d2g[i, j, k, l] = \partial_l \partial_k g_{ij}
    dg <- array(0, dim = c(m, m, m))
    d2g <- array(0, dim = c(m, m, m, m))
    
    # Estymacja pochodnych za pomocą regresji wielomianowej drugiego stopnia
    # dla odległości euklidesowych w przestrzeni stycznej.
    for (row in 1:m) {
      for (col in 1:m) {
        # Przybliżenie g_ij na podstawie iloczynów skalarnych przesunięć
        y <- Lokalne_Wsp[, row] * Lokalne_Wsp[, col] 
        
        # Dopasowanie modelu kwadratowego: y ~ x1 + x2 + ... + x1^2 + x1*x2 + ...
        df_reg <- data.frame(y = y, Lokalne_Wsp)
        model <- lm(y ~ . + .^2, data = df_reg)
        coefs <- coef(model)
        
        # Przypisanie pierwszych i drugich pochodnych na podstawie współczynników regresji
        # (W praktyce numerycznej odpowiada to Taylorowskiemu rozwinięciu metryki)
        # Dla uproszczenia kodu generujemy model uproszczony szacujący gradienty:
        for (k_idx in 1:m) {
          dg[row, col, k_idx] <- narm(coefs[paste0("X", k_idx)])
          for (l_idx in 1:m) {
            term_name <- paste0("I(X", k_idx, "^2)")
            if (k_idx != l_idx) term_name <- paste0("X", pmin(k_idx, l_idx), ".X", pmax(k_idx, l_idx))
            d2g[row, col, k_idx, l_idx] <- narm(coefs[term_name]) * (if(k_idx == l_idx) 2 else 1)
          }
        }
      }
    }
    
    # 3. Obliczanie Symboli Christoffela drugiego rodzaju (Gamma^k_ij)
    # Gamma^k_ij = 0.5 * g^kl * (\partial_i g_{jl} + \partial_j g_{il} - \partial_l g_{ij})
    Gamma <- array(0, dim = c(m, m, m)) # Indeksy: [k, i, j]
    dGamma <- array(0, dim = c(m, m, m, m)) # Pochodne: \partial_l Gamma^k_ij -> [k, i, j, l]
    
    for (k_idx in 1:m) {
      for (i_idx in 1:m) {
        for (j_idx in 1:m) {
          val <- 0
          dval <- rep(0, m)
          for (l_idx in 1:m) {
            term <- dg[j_idx, l_idx, i_idx] + dg[i_idx, l_idx, j_idx] - dg[i_idx, j_idx, l_idx]
            val <- val + g_inv[k_idx, l_idx] * term
          }
          Gamma[k_idx, i_idx, j_idx] <- 0.5 * val
        }
      }
    }
    
    # Pochodne symboli Christoffela (szacowane lokalnie)
    # W układzie normalnym pochodne Gamma zależą bezpośrednio od drugich pochodnych metryki
    for (k_idx in 1:m) {
      for (i_idx in 1:m) {
        for (j_idx in 1:m) {
          for (l_idx in 1:m) {
            dval <- 0
            for (m_idx in 1:m) {
              dval <- dval + g_inv[k_idx, m_idx] * (d2g[j_idx, m_idx, i_idx, l_idx] + 
                                                      d2g[i_idx, m_idx, j_idx, l_idx] - 
                                                      d2g[i_idx, j_idx, m_idx, l_idx])
            }
            dGamma[k_idx, i_idx, j_idx, l_idx] <- 0.5 * dval
          }
        }
      }
    }
    
    # 4. Obliczanie Tensora Krzywizny Riemanna i Tensora Ricciego
    # R_ij = R^k_ikj = \partial_k \Gamma^k_ij - \partial_j \Gamma^k_ik + \Gamma^k_kl \Gamma^l_ij - \Gamma^k_jl \Gamma^l_ik
    Ricci_tensor <- matrix(0, m, m)
    for (i_idx in 1:m) {
      for (j_idx in 1:m) {
        val <- 0
        for (k_idx in 1:m) {
          val <- val + dGamma[k_idx, i_idx, j_idx, k_idx] - dGamma[k_idx, i_idx, k_idx, j_idx]
          
          for (l_idx in 1:m) {
            val <- val + Gamma[k_idx, k_idx, l_idx] * Gamma[l_idx, i_idx, j_idx] - 
              Gamma[k_idx, j_idx, l_idx] * Gamma[l_idx, i_idx, k_idx]
          }
        }
        Ricci_tensor[i_idx, j_idx] <- val
      }
    }
    
    # 5. Ślad Tensora Ricciego (Skalarna Krzywizna Ricciego R)
    # R = g^ij R_ij
    ricci_scalar[i] <- sum(g_inv * Ricci_tensor)
  }
  
  return(ricci_scalar)
}

# Funkcja pomocnicza do obsługi wartości NA w regresji
narm <- function(x) { if(is.na(x)) 0 else x }
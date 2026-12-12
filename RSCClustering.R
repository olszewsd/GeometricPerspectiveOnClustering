library(igraph)

RSCClustering <- function(sequences, k_clusters, pattern_len = 2, n_patterns = 100) {
  n <- length(sequences)
  if (n < k_clusters) stop("Liczba sekwencji musi byæ wiêksza lub równa k_clusters.")
  
  subseqs_per_item <- lapply(sequences, function(seq) {
    len <- length(seq)
    if (len < pattern_len) return(character(0))
    vapply(1:(len - pattern_len + 1), function(i) {
      paste(seq[i:(i + pattern_len - 1)], collapse = "\x1f")
    }, character(1))
  })
  
  all_unique_patterns <- unique(unlist(subseqs_per_item))
  if (length(all_unique_patterns) == 0) {
    stop("Brak podsekwencji o zadanej d³ugoœci pattern_len.")
  }
  
  sampled_patterns <- sample(
    all_unique_patterns, 
    size = min(n_patterns, length(all_unique_patterns)), 
    replace = FALSE
  )
  
  adj_mat <- matrix(0, nrow = n, ncol = n)
  for (pat in sampled_patterns) {
    matched_idx <- which(vapply(subseqs_per_item, function(s) pat %in% s, logical(1)))
    if (length(matched_idx) > 1) {
      adj_mat[matched_idx, matched_idx] <- adj_mat[matched_idx, matched_idx] + 1
    }
  }
  diag(adj_mat) <- 0
  
  g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", weighted = TRUE)
  wc <- cluster_walktrap(g)
  clusters <- cut_at(wc, no = k_clusters)
  
  return(as.integer(clusters))
}
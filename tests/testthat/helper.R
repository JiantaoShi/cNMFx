# Reference files were made with scikit-learn 1.7.2 and cNMF 1.7.1
fixture <- function(name) unname(as.matrix(read.table(test_path("fixtures", name))))

# Counts with known programs
simulate_counts <- function(k = 4, genes = 400, cells = 300, depth = 2000, seed = 1) {
  set.seed(seed)
  P <- matrix(rgamma(genes * k, 0.2), genes) * rlnorm(genes)
  P <- P / rep(colSums(P), each = genes)
  U <- matrix(rgamma(k * cells, 0.3), k)
  U <- U / rep(colSums(U), each = k)
  x <- matrix(rpois(genes * cells, depth * P %*% U), genes,
              dimnames = list(paste0("g", seq_len(genes)), paste0("c", seq_len(cells))))
  ok <- rowSums(x) > 0
  list(counts = x[ok, ], programs = P[ok, ], usage = t(U))
}

unit <- function(x) x / rep(sqrt(colSums(x^2)), each = nrow(x))

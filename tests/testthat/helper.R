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

# A spatial atlas with a panel that has real geometry and two planted programs
simulate_spatial <- function(genes = 200, features = 30, studies = 3, samples = 3,
                             tiles = 20, spots = 4, seed = 11) {
  set.seed(seed)
  gn <- sprintf("g%03d", seq_len(genes))
  block <- matrix(rnorm(genes * 5), genes, 5)
  w <- block[, sample(5, features, TRUE)] + matrix(rnorm(genes * features, sd = 0.6), genes, features)
  dimnames(w) <- list(gn, sprintf("P%02d", seq_len(features)))
  b1 <- rnorm(genes) * (runif(genes) < 0.15)
  b2 <- rnorm(genes) * (runif(genes) < 0.15)
  level <- exp(rnorm(genes, 1.5, 1))
  meta <- expand.grid(tile = seq_len(tiles), sample = seq_len(samples),
                      study = paste0("st", seq_len(studies)), stringsAsFactors = FALSE)
  meta$skey <- paste(meta$study, meta$sample, sep = "__")
  n <- nrow(meta)
  meta$a1 <- rnorm(n)
  meta$a2 <- rnorm(n)
  sc <- matrix(0L, genes, n * spots, dimnames = list(gn, paste0("sp", seq_len(n * spots))))
  for (i in seq_len(n)) {
    mu <- level * exp(0.8 * meta$a1[i] * b1 + 0.8 * meta$a2[i] * b2)
    for (s in seq_len(spots)) sc[, (i - 1L) * spots + s] <- rpois(genes, mu * runif(1, 2, 6))
  }
  list(spots = sc, tile_of = rep(seq_len(n), each = spots), meta = meta, panel = w,
       programs = cbind(b1 = b1, b2 = b2))
}

# The chain up to the decorrelated scores, used by several tests
activity_chain <- function(sim, lambda = 5e5, mu_min = 2, min_q = 8L, max_q = 40L) {
  tiles <- activity_pool(sim$spots, sim$tile_of)
  colnames(tiles) <- paste0(sim$meta$skey, "_t", sim$meta$tile)
  samp <- activity_pool(tiles, sim$meta$skey)
  ref <- activity_reference(samp, group = sub("__.*", "", colnames(samp)), verbose = FALSE)
  panel <- suppressWarnings(activity_panel(sim$panel, verbose = FALSE))
  y <- activity_ratio(tiles, ref, group = sim$meta$study, verbose = FALSE)
  gv <- activity_variance(y, sim$meta$skey, verbose = FALSE)
  proj <- suppressWarnings(activity_projector(panel, lambda = lambda, variance = gv,
                                              genes = gv$keep_genes, verbose = FALSE))
  gn <- rownames(tiles)
  cov <- activity_covariates(tiles, markers = list(A = gn[1:5], B = gn[6:10]),
                             n_spots = attr(tiles, "n_spots"))
  a <- activity_score(proj, y, verbose = FALSE)
  r <- activity_residuals(a, ~ skey + depth, data.frame(sim$meta, cov), verbose = FALSE)
  geo <- activity_geometry(r, proj, gv, mu_min = mu_min, min_q = min_q, max_q = max_q, verbose = FALSE)
  list(tiles = tiles, ref = ref, panel = panel, y = y, gv = gv, proj = proj,
       cov = cov, score = a, resid = r, geometry = geo)
}

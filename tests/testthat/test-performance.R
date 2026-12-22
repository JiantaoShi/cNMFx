test_that("sparse pooling matches the dense path with overlaps and ordering", {
  set.seed(723)
  x <- matrix(rpois(600, 0.3), 30, dimnames = list(paste0("g", 1:30), paste0("s", 1:20)))
  sp <- as(x, "CsparseMatrix")
  for (by in list(list(a = c(8L, 2L, 8L), b = 1:4, c = 2L),
                  factor(rep(c("d", "a"), 10), levels = c("d", "a")),
                  list(a = c("s2", "s6"), b = c("s8", "s6")),
                  list(a = c(-2L, -3L), b = 6:8))) {
    expect_equal(activity_pool(sp, by), activity_pool(x, by))
  }
})

test_that("pair-specific masking and normalisation preserve the original correlations", {
  set.seed(331)
  sel <- matrix(runif(800) > .4, 200)
  obs <- matrix(runif(800) > .2, 200)
  z <- matrix(rnorm(1600), 200)
  z[, 2] <- 0
  for (i in 1:4) for (j in i:4) {
    g <- .Call(cNMFx:::C_pair_genes, sel, obs, i, j)
    expect_identical(g, which((sel[, i] | sel[, j]) & obs[, i] & obs[, j]))
    a <- .Call(cNMFx:::C_pair_unit, z, g)
    b <- sweep(z[g, ], 2, colMeans(z[g, ]), "-")
    b <- sweep(b, 2, sqrt(colSums(b^2)), "/")
    b[!is.finite(b)] <- 0
    expect_equal(a, b, tolerance = 1e-13)
  }
})

test_that("grid diagnostics match distinct solves with and without gene weights", {
  set.seed(34)
  w <- matrix(rnorm(3000), 150, dimnames = list(paste0("g", 1:150), paste0("p", 1:20)))
  v <- setNames(rexp(150), rownames(w))
  for (scale in c(TRUE, FALSE)) {
    p <- activity_panel(w, scale = scale, verbose = FALSE)
    for (l in list(c(10, .02, 500000, 10), c(0, .1, 1))) for (vv in list(NULL, v, v * 0)) {
      one <- function(lam) activity_projector(p, lam, variance = vv, verbose = FALSE)
      want <- do.call(rbind, lapply(l, function(i) one(i)$diagnostics))
      rownames(want) <- NULL
      expect_equal(one(l), want, tolerance = 1e-9)
    }
  }
  w[, 2] <- w[, 1]
  p <- activity_panel(w, verbose = FALSE)
  expect_error(activity_projector(p, c(0, 1), verbose = FALSE), "singular")
})

test_that("cached and direct kmeans starts have the same inertia", {
  set.seed(932)
  z <- cNMFx:::unit_columns(matrix(rexp(73 * 100), 73))
  fit <- function(n, th) .Call(cNMFx:::C_kmeans, z, 4L, n, 40L, 19L, th)
  direct <- fit(3L, 1L)
  cached <- fit(24L, 2L)
  expect_identical(cached$inertia[1:3], direct$inertia)
  expect_identical(cached, fit(24L, 1L))
})

test_that("batched starts agree with individual nmf_cd calls", {
  set.seed(432)
  z <- matrix(rnorm(20 * 100), 20)
  y <- rbind(pmax(z, 0), pmax(-z, 0))
  seeds <- .Call(cNMFx:::C_seeds, 19L, 7L)
  want <- do.call(cbind, lapply(seeds, function(s) nmf_cd(y, 4, seed = s, max_iter = 30)$W))
  x <- as(y, "CsparseMatrix")
  got <- cNMFx:::run_nmf(x, 4L, seeds, 1, 1e-4, 30, 0, 0, FALSE, 2L, FALSE)$H
  expect_identical(unname(want), matrix(got, nrow(y)))
})

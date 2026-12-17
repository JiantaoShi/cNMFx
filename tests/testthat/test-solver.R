test_that("random numbers are those of numpy", {
  expect_identical(.Call(cNMFx:::C_seeds, 14L, 5L), c(59886188L, 1812018521L, 1173234957L, 683264407L, 1590974792L))
  expect_equal(.Call(cNMFx:::C_gauss, 7L, 5L),
               c(1.690525703800356, -0.4659373705408328, 0.0328201636785844, 0.40751628299650783, -0.7889230286257386),
               tolerance = 1e-14)
})

test_that("one sweep follows the scikit-learn solution path", {
  X <- t(fixture("fx_X.txt")) # genes x cells
  r <- cNMFx:::run_nmf(as(X, "CsparseMatrix"), 4L, 7L, 1, 1e-4, 1000, 0, 0, TRUE, 1L, FALSE)
  expect_lte(abs(r$iter - 89), 1)
  expect_true(r$converged)
  expect_equal(r$error, 0.25288766702155807, tolerance = 1e-5)
  expect_equal(r$H[, , 1], t(fixture("fx_H.txt")), tolerance = 1e-3)
  expect_equal(r$W[, , 1], fixture("fx_W.txt"), tolerance = 1e-3)
})

test_that("ridge penalties match scikit-learn", {
  X <- as(t(fixture("fx_X.txt")), "CsparseMatrix")
  r <- cNMFx:::run_nmf(X, 4L, 7L, 1, 1e-4, 1000, 0.01, 0.02, FALSE, 1L, FALSE)
  expect_equal(r$H[, , 1], t(fixture("fx_H2.txt")), tolerance = 1e-3)
})

test_that("the reported error is the error of the returned factors", {
  A <- t(fixture("fx_X.txt"))
  fit <- nmf_cd(A, 5, seed = 3)
  expect_true(all(fit$W >= 0) && all(fit$H >= 0))
  expect_equal(fit$error, sqrt(sum((A - tcrossprod(fit$W, fit$H))^2) / sum(A^2)), tolerance = 1e-5)
})

test_that("results do not depend on the number of threads", {
  x <- cnmf_prepare(simulate_counts()$counts, n_genes = 200, verbose = FALSE)
  a <- cnmf_factorize(x, 3:4, n_iter = 6, threads = 1, verbose = FALSE)
  b <- cnmf_factorize(x, 3:4, n_iter = 6, threads = 4, verbose = FALSE)
  expect_identical(a$runs, b$runs)
})

test_that("all instruction sets give the same solution", {
  on.exit(cnmf_simd("auto"))
  A <- simulate_counts(k = 3, genes = 150, cells = 90)$counts
  # 3 to 70 programs cover every padded width, including more than 8 vectors
  for (k in c(3, 17, 70)) {
    cnmf_simd("base")
    ref <- nmf_cd(A, k, max_iter = 5)
    for (s in c("avx2", "avx512")) {
      if (inherits(try(cnmf_simd(s), silent = TRUE), "try-error")) next
      expect_equal(nmf_cd(A, k, max_iter = 5)$H, ref$H, tolerance = 1e-3)
    }
  }
  succeed()
})

test_that("non-negative least squares satisfies the optimality conditions", {
  set.seed(2)
  D <- matrix(rgamma(60 * 8, 0.5), 60)
  Y <- matrix(rnorm(60 * 300, 0.3), 60)
  G <- crossprod(D)
  B <- crossprod(D, Y)
  X <- cNMFx:::nnls_gram(G, B, threads = 2L)
  g <- G %*% X - B
  expect_true(all(X >= 0))
  expect_lt(max(abs(g[X > 0])), 1e-5 * max(abs(B)))
  expect_gt(min(g[X == 0]), -1e-5 * max(abs(B)))
})

test_that("bad input is refused", {
  expect_error(nmf_cd(matrix(-1, 3, 3), 2), "non-negative")
  expect_error(nmf_cd(matrix(0, 3, 3), 2), "all zero")
  expect_error(nmf_cd(Matrix::sparseMatrix(1:70000, rep(1:2, 35000), x = 1), 2), "65536")
  x <- cnmf_prepare(simulate_counts()$counts, n_genes = 50, verbose = FALSE)
  expect_error(cnmf_factorize(x, 1), "k")
  expect_error(cnmf_factorize(x, 51), "larger than")
  expect_error(cnmf_factorize(x, 3, n_iter = 2.5), "n_iter")
})

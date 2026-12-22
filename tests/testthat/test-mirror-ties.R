test_that("rounded ties in score spread keep the first mirrored pattern", {
  z <- rbind(c(-1, 1, 1, -1), c(-1, 1, -1, 1))
  w <- cbind(L1 = c(1, 0), L2 = c(-1, 0))
  h <- crossprod(w, z)
  x <- structure(list(q = 2L, z = z, map = diag(2),
                      loading = matrix(c(1, 0, -1, 0, 1, 0), 3,
                        dimnames = list(letters[1:3], NULL))), class = "activity_geometry")
  run <- function(f) {
    p <- structure(list(w = w, h = h * c(1, f)), class = "activity_patterns")
    activity_axes(p, x, verbose = FALSE)$axes
  }
  expect_identical(run(1 - 1e-14), "L1")
  expect_identical(run(1 + 1e-14), "L1")
  expect_identical(run(1.2), "L2")
})

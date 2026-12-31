# A Visium lattice: six neighbours at the 100 um pitch, rows 86.6 um apart.
hex_lattice <- function(cols, rows) {
  g <- expand.grid(col = seq_len(cols), row = seq_len(rows))
  cbind(g$col * 100 + (g$row %% 2) * 50, g$row * 100 * sqrt(3) / 2)
}

# A Visium-like lattice with a direction planted in one slab.
simulate_field <- function(cols = 70, rows = 48, planted = TRUE, features = 40, seed = 11) {
  set.seed(seed)
  xy <- hex_lattice(cols, rows)
  n <- nrow(xy)
  fe <- sprintf("P%02d", seq_len(features))
  w <- stats::rnorm(features, sd = 0.15)
  names(w) <- fe
  w[1:6] <- c(2.1, 1.9, 1.7, -1.8, -1.6, -1.5)      # three features each side
  x0 <- 700; wid <- 600
  slab <- xy[, 1] > x0 & xy[, 1] < x0 + wid & xy[, 2] > 500 & xy[, 2] < 3400
  ramp <- if (planted) ifelse(slab, (xy[, 1] - x0) / wid, 0) * 3 else 0
  x <- matrix(stats::rnorm(features * n), features, n, dimnames = list(fe, NULL))
  for (q in 1:6) x[q, ] <- x[q, ] + sign(w[q]) * ramp
  list(x = x, loading = cbind(L1 = w), coords = xy, slab = slab)
}

test_that("the gradient operators recover a plane exactly", {
  g <- expand.grid(x = 1:30, y = 1:30)
  op <- activity_gradient(g, radius = 3)
  expect_s3_class(op, "activity_gradient")
  expect_true(all(op$fitted))
  z <- 0.7 * g$x - 0.3 * g$y + 5
  gr <- activity_gradient_apply(op, z)
  expect_equal(gr$x[, 1], rep(0.7, nrow(g)))
  expect_equal(gr$y[, 1], rep(-0.3, nrow(g)))
  # several scores at once give the same answer as one at a time
  m <- activity_gradient_apply(op, cbind(z, 2 * z))
  expect_equal(m$x[, 2], 2 * m$x[, 1])
})

test_that("the operators take values only from the points `use` marks", {
  g <- expand.grid(x = 1:30, y = 1:30)
  u <- rep(c(TRUE, FALSE), length.out = nrow(g))
  op <- activity_gradient(g, radius = 3, use = u)
  z <- 0.7 * g$x - 0.3 * g$y
  poisoned <- z
  poisoned[!u] <- 1e6
  expect_equal(activity_gradient_apply(op, poisoned)$x[op$fitted, 1],
               rep(0.7, sum(op$fitted)), tolerance = 1e-6)
})

test_that("the adjacency default covers the whole first ring of a hex lattice", {
  xy <- hex_lattice(20, 20)
  op <- activity_gradient(xy, radius = 250)
  # a Visium spot has six neighbours at the 100 um pitch and none nearer
  expect_gt(op$adjacency, 100)
  expect_lt(op$adjacency, 110)
  expect_equal(as.integer(stats::median(diff(op$adj_ptr))), 6L)
  # the smallest distance alone would connect nothing extra here, but on a
  # lattice whose rows are closer than its columns it leaves rows one spot thick
  rect <- as.matrix(expand.grid(x = (1:20) * 50, y = (1:20) * 86.6))
  expect_lt(cNMFx:::nearest_distance(rect, NULL), cNMFx:::ring_distance(rect, NULL))
})

test_that("connected components are found on the adjacency", {
  g <- expand.grid(x = 1:30, y = 1:30)
  op <- activity_gradient(g, radius = 3)
  inset <- (g$x < 10 & g$y < 10) | (g$x > 20 & g$y > 20)
  lab <- .Call(C_field_components, op$adj_ptr, op$adj_idx, inset)
  expect_equal(sort(tabulate(lab[lab > 0])), c(81L, 100L))
  expect_equal(sum(lab > 0), sum(inset))
})

test_that("a planted direction is recovered and passes the held-out test", {
  d <- simulate_field()
  set.seed(3)
  op <- activity_gradient(d$coords, radius = 250, use = cNMFx:::field_split(d$coords, 250))
  f <- activity_field(d$x, d$loading, gradient = op, replicates = 10, seed = 5, verbose = FALSE)
  s <- f$summary
  expect_equal(nrow(s), 1L)
  expect_true(s$pass)
  expect_gt(s$agree, 0.55)
  expect_gt(s$slope, 0.3)
  expect_gt(s$coherence, 0.8)
  # shifting each member on its own destroys the shared direction entirely
  expect_lt(s$regions_null, s$regions)
  expect_true(is.na(s$coherence_null) || s$coherence - s$coherence_null > 0.1)
  # the field points along the planted ramp inside the slab and not outside it
  fi <- f$field$L1
  expect_gt(mean(fi$ux[fi$in_region & d$slab], na.rm = TRUE), 0.3)
  expect_lt(mean(fi$ux[fi$in_region & !d$slab], na.rm = TRUE), 0.2)
})

test_that("permuting the score leaves the held-out accuracy at one half", {
  d <- simulate_field()
  set.seed(3)
  op <- activity_gradient(d$coords, radius = 250, use = cNMFx:::field_split(d$coords, 250))
  f <- activity_field(d$x, d$loading, gradient = op, nulls = "shift_score",
                      replicates = 20, seed = 5, verbose = FALSE)
  expect_lt(abs(f$summary$agree_null - 0.5), 0.03)
})

test_that("leaving a member out lowers its agreement with the field", {
  d <- simulate_field()
  set.seed(3)
  op <- activity_gradient(d$coords, radius = 250, use = cNMFx:::field_split(d$coords, 250))
  a <- activity_field(d$x, d$loading, gradient = op, nulls = "none", seed = 5,
                      coherence = "leave_one_out", verbose = FALSE)
  b <- activity_field(d$x, d$loading, gradient = op, nulls = "none", seed = 5,
                      coherence = "included", verbose = FALSE)
  expect_lt(a$summary$coherence, b$summary$coherence)
  expect_equal(a$summary$slope, b$summary$slope)
})

test_that("a section with no direction gives no result rather than an error", {
  d <- simulate_field(planted = FALSE)
  set.seed(3)
  op <- activity_gradient(d$coords, radius = 250, use = cNMFx:::field_split(d$coords, 250))
  f <- expect_warning(activity_field(d$x, d$loading, gradient = op, nulls = "none",
                                     seed = 5, verbose = FALSE), "no axis")
  expect_length(f$axes, 0L)
  expect_output(print(f), "no axis gave a testable region")
})

test_that("the angle with a covariate gradient is read against 2 / pi", {
  d <- simulate_field()
  set.seed(3)
  op <- activity_gradient(d$coords, radius = 250, use = cNMFx:::field_split(d$coords, 250))
  cv <- rbind(a = stats::rnorm(ncol(d$x)), b = stats::rnorm(ncol(d$x)))
  f <- activity_field(d$x, d$loading, gradient = op, covariates = cv,
                      nulls = "covariates", replicates = 10, seed = 5, verbose = FALSE)
  expect_equal(f$chance_cos, 2 / pi)
  expect_lt(abs(f$summary$cos_covariate - 2 / pi), 0.1)
  expect_lt(abs(f$summary$cos_null - 2 / pi), 0.1)
})

test_that("activity_field accepts an activity_axes object and checks its inputs", {
  d <- simulate_field()
  ax <- structure(list(loading = d$loading, axes = "L1"), class = "activity_axes")
  set.seed(3)
  op <- activity_gradient(d$coords, radius = 250, use = cNMFx:::field_split(d$coords, 250))
  expect_s3_class(activity_field(d$x, ax, gradient = op, nulls = "none", seed = 5,
                                 verbose = FALSE), "activity_field")
  expect_error(activity_field(d$x, d$loading, nulls = "none", verbose = FALSE),
               "give `gradient`")
  expect_error(activity_field(d$x[, 1:10], d$loading, gradient = op, verbose = FALSE),
               "points")
  expect_error(activity_field(d$x, d$loading, gradient = activity_gradient(d$coords, 250),
                              verbose = FALSE), "nothing is held out")
})

test_that("activity_field computes what the analysis script computes", {
  # the script's own code, transcribed, on the same input
  skip_if_not_installed("Matrix")
  d <- simulate_field(cols = 60, rows = 44, features = 60, seed = 21)
  xy <- d$coords
  n <- nrow(xy)
  set.seed(99)
  D <- cNMFx:::field_split(xy, radius = 250)
  op <- activity_gradient(xy, radius = 250, bandwidth = 125, use = D, adjacency = 110)
  w <- d$loading[, 1]

  nb <- local({
    dd <- as.matrix(stats::dist(xy))
    k <- which(dd > 0 & dd <= 250, arr.ind = TRUE)
    list(i = k[, 1], j = k[, 2])
  })
  # The scale is fitted on the discovery half and applied to both, as the
  # analysis script does, so no held-out point standardises itself.
  rms <- function(M) { s <- sqrt(rowMeans(M[, D, drop = FALSE]^2))
    s[s == 0 | !is.finite(s)] <- 1; M / s }
  Zp <- rms(d$x)
  Za <- as.numeric(rms(matrix(crossprod(w, d$x), 1, n)))
  sh2 <- w^2 / sum(w^2); o <- order(-sh2)
  mem <- o[seq_len(max(5L, min(25L, which(cumsum(sh2[o]) >= 0.5)[1])))]
  S <- Zp[mem, , drop = FALSE] * sign(w[mem])
  aw <- abs(w[mem]) / sum(abs(w[mem]))
  g <- activity_gradient_apply(op, t(S))
  vx <- as.numeric(g$x %*% aw); vy <- as.numeric(g$y %*% aw)
  nv <- sqrt(vx^2 + vy^2); nvz <- nv; nvz[nvz == 0] <- NA_real_
  snr <- nv / sqrt(pmax(sum(aw^2) * op$variance, .Machine$double.eps))
  inset <- snr >= 2 & op$fitted & is.finite(vx / nvz)
  lab <- .Call(C_field_components, op$adj_ptr, op$adj_idx, inset)
  inR <- lab %in% which(tabulate(lab[lab > 0]) >= 60L)
  H <- !D
  ok <- H[nb$i] & H[nb$j] & nb$i < nb$j
  u <- nb$i[ok]; v <- nb$j[ok]
  kp <- inR[u] & inR[v]
  u <- u[kp]; v <- v[kp]
  bx <- (vx[u] / nvz[u] + vx[v] / nvz[v]) / 2
  by <- (vy[u] / nvz[u] + vy[v] / nvz[v]) / 2
  nn <- sqrt(bx^2 + by^2); kk <- is.finite(nn) & nn > 0
  u <- u[kk]; v <- v[kk]
  proj <- (bx[kk] / nn[kk]) * (xy[v, 1] - xy[u, 1]) / 100 +
          (by[kk] / nn[kk]) * (xy[v, 2] - xy[u, 2]) / 100
  dz <- Za[v] - Za[u]

  f <- activity_field(d$x, d$loading, gradient = op, nulls = "none",
                      coherence = "included", verbose = FALSE)
  expect_equal(f$summary$spots, sum(inR))
  expect_equal(f$summary$pairs, length(u))
  expect_equal(f$summary$slope, unname(stats::coef(stats::lm(dz ~ proj + 0))[1]))
  expect_equal(f$summary$agree, mean(sign(dz) == sign(proj)))
})

test_that("a neighbourhood on a line gives no fit", {
  # four points in a row plus one far away: the plane is unidentified at the
  # four, and solve() on the normal matrix would return arbitrary slopes
  xy <- rbind(cbind(0:3 * 10, 0), c(1000, 1000))
  op <- activity_gradient(xy, radius = 50, min_neighbours = 3L)
  expect_false(any(op$fitted))
  # tilting one of them off the line identifies it again
  xy[2, 2] <- 7
  op2 <- activity_gradient(xy, radius = 50, min_neighbours = 3L)
  expect_true(any(op2$fitted))
})

test_that("the member surrogate keeps a member's spatial structure and calibrates the null", {
  skip_on_cran()
  set.seed(31)
  # A Visium-style lattice, where only same-parity positions exist: the lattice
  # that made a rigid shift of each member useless.
  g <- expand.grid(col = 0:39, row = 0:39)
  g <- g[(g$col + g$row) %% 2L == 0L, ]
  xy <- cbind(g$col * 50, g$row * 100 * sqrt(3) / 2)
  n <- nrow(xy); m <- 12L
  op <- activity_gradient(xy, radius = 250, bandwidth = 125)
  gr <- cNMFx:::field_graph(op)

  # members that are patchy but share nothing: a smooth bump each, in its own
  # random place, so no direction is common to them
  S <- vapply(seq_len(m), function(q) {
    c0 <- xy[sample.int(n, 1L), ]
    as.numeric(exp(-rowSums(sweep(xy, 2L, c0)^2) / (2 * 400^2)))
  }, numeric(n))
  tgt <- apply(S, 2L, function(v) cNMFx:::field_pair_cor(gr, v))
  sur <- vapply(seq_len(m), function(q) cNMFx:::field_surrogate(gr, S[, q], tgt[q]), numeric(n))

  # the surrogate keeps every point, the member's own values and its clumpiness
  expect_false(any(is.na(sur)))
  expect_equal(sort(sur[, 1L]), sort(S[, 1L]))
  scor <- vapply(seq_len(m), function(q) cNMFx:::field_pair_cor(gr, sur[, q]), 0)
  expect_true(all(scor > 0.5 * tgt))
  expect_true(mean(scor) > 0.5)

  # and unrelated members agree with the field rebuilt without them at a half
  aw <- rep(1 / m, m)
  co <- cNMFx:::field_build(op, sur, aw, loo = TRUE)$coherence
  expect_lt(abs(mean(co[is.finite(co)]) - 0.5), 0.06)
  ci <- cNMFx:::field_build(op, sur, aw, loo = FALSE)$coherence
  expect_gt(mean(ci[is.finite(ci)]), 0.52)   # the self-inclusion bias
})

test_that("a lattice-aware shift matches a usable share of the points", {
  set.seed(7)
  g <- expand.grid(col = 0:29, row = 0:29)
  g <- g[(g$col + g$row) %% 2L == 0L, ]
  xy <- cbind(g$col * 50, g$row * 100 * sqrt(3) / 2)
  hit <- vapply(seq_len(40), function(i) mean(!is.na(cNMFx:::field_shift(xy))), 0)
  expect_true(all(hit > 0.2))
  expect_gt(median(hit), 0.4)
})

test_that("the row scale is fitted on the discovery half, not on every point", {
  # A held-out point must not take part in the number it is divided by. Make
  # the two halves differ in scale and the two conventions part company.
  set.seed(4)
  g <- expand.grid(x = 1:24, y = 1:24)
  op <- activity_gradient(g, radius = 3, use = rep(c(TRUE, FALSE), length.out = nrow(g)))
  D <- op$used
  m <- matrix(rnorm(6 * nrow(g)), nrow = 6,
              dimnames = list(paste0("f", 1:6), NULL))
  m[, !D] <- m[, !D] * 8                       # the held-out half is far wider

  fitted_on_D <- cNMFx:::unit_rms(m, D)
  fitted_on_all <- cNMFx:::unit_rms(m)
  expect_equal(unname(sqrt(rowMeans(fitted_on_D[, D, drop = FALSE]^2))), rep(1, 6))
  expect_false(isTRUE(all.equal(fitted_on_D, fitted_on_all)))
  # The scale a point is divided by must not move when another point's value does.
  m2 <- m; m2[, !D] <- m2[, !D] * 3
  expect_equal(cNMFx:::unit_rms(m, D)[, D], cNMFx:::unit_rms(m2, D)[, D])
  expect_false(isTRUE(all.equal(cNMFx:::unit_rms(m)[, D], cNMFx:::unit_rms(m2)[, D])))

  # And activity_field() uses the discovery-half scale, so a change confined to
  # the held-out half cannot move the frozen field.
  lo <- matrix(c(1, 1, 1, 0, 0, 0), ncol = 1, dimnames = list(rownames(m), "L1"))
  f1 <- activity_field(m, lo, gradient = op, nulls = "none", member_range = c(2L, 6L),
                       min_region = 10L, min_pairs = 10L, verbose = FALSE)
  f2 <- activity_field(m2, lo, gradient = op, nulls = "none", member_range = c(2L, 6L),
                       min_region = 10L, min_pairs = 10L, verbose = FALSE)
  expect_equal(f1$field$L1$ux, f2$field$L1$ux)
  expect_equal(f1$field$L1$snr, f2$field$L1$snr)
})

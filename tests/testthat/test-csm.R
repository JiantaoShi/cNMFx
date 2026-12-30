same <- simulate_states()
drift <- simulate_states(drift = 0.35)
loss <- simulate_states(altered = c(A = 300, B = 700, C = 300))
run <- function(d, ..., n_sim = 5, n_boot = 0, nulls = "permuted", threads = 1)
  csm(d$counts, d$type, d$condition, "ref", d$sample, ..., n_sim = n_sim, n_boot = n_boot, nulls = nulls,
      threads = threads, verbose = FALSE)
pick <- function(r, v, class = "A") r$summary[[v]][r$summary$class == class]

test_that("csm_markers finds the planted genes, and controls that no type owns", {
  i <- same$condition == "ref"
  m <- csm_markers(same$counts[, i], same$type[i])
  planted <- split(sprintf("g%03d", 1:60), rep(c("A", "B", "C"), each = 20))
  for (t in names(planted)) expect_true(all(m$markers[[t]] %in% planted[[t]]))
  expect_length(intersect(m$controls, unlist(planted)), 0)
  expect_equal(unname(m$rate["g001", "A"]), mean(same$counts["g001", i & same$type == "A"] > 0))
  gone <- m$markers$A[1]
  expect_false(gone %in% unlist(csm_markers(same$counts[, i], same$type[i], exclude = gone)$markers))
  expect_error(csm_markers(same$counts, rep("A", ncol(same$counts))), "at least 2")
})

test_that("classifiers recover the types, and halves of the markers are disjoint", {
  i <- same$condition == "ref"
  x <- same$counts[, i]
  for (m in c("markers", "profile")) {
    p <- predict(csm_classifier(x, same$type[i], m), same$counts[, !i])
    expect_gt(mean(p == same$type[!i], na.rm = TRUE), 0.95)
  }
  a <- csm_classifier(x, same$type[i], half = "A")
  b <- csm_classifier(x, same$type[i], half = "B")
  expect_length(intersect(a$genes, b$genes), 0)
  expect_setequal(c(a$genes, b$genes), csm_classifier(x, same$type[i])$genes)
  none <- x[, 1:2]
  none[, 1] <- 0
  expect_true(is.na(predict(a, none)[1]))
  expect_warning(predict(a, x[-match(a$genes[1], rownames(x)), ]), "missing")
})

test_that("a marker classifier scores the fraction of markers and leaves ties open", {
  x <- matrix(c(1, 1, 0, 0,  1, 0, 1, 0,  0, 5, 1, 9), 4, dimnames = list(paste0("g", 1:4), paste0("c", 1:3)))
  k <- csm_classifier(x, c("u", "u", "v"), markers = list(u = c("g1", "g2"), v = c("g3", "g4")))
  expect_identical(unname(predict(k, x)), c("u", NA, "v"))
})

test_that("the change is estimated within samples and depth", {
  # One patient gives most altered cells and lacks gene g1 in both conditions
  n <- c(200, 40, 20, 400)
  s <- rep(c("p1", "p1", "p2", "p2"), n)
  cond <- rep(c("ref", "alt", "ref", "alt"), n)
  set.seed(3)
  x <- rbind(g1 = rbinom(660, 1, ifelse(s == "p1", 0.8, 0.1)), g2 = rep(5, 660), g3 = rpois(660, 3))
  colnames(x) <- paste0("c", 1:660)
  inside <- csm_shift(x, rep("A", 660), cond, "ref", s, bins = 1, min_cells = 10)
  pooled <- csm_shift(x, rep("A", 660), cond, "ref", bins = 1, min_cells = 10)
  expect_true(inside$paired)
  expect_lt(abs(inside$to["g1", "A"] - inside$from["g1", "A"]), 0.1)
  expect_gt(abs(pooled$to["g1", "A"] - pooled$from["g1", "A"]), 0.4)
  # Mantel-Haenszel by hand
  r <- tapply(x["g1", ], paste(s, cond), mean)
  w <- c(200 * 40 / 240, 20 * 400 / 420)
  expect_equal(inside$from["g1", "A"], sum(w * r[c("p1 ref", "p2 ref")]) / sum(w))
  expect_equal(inside$to["g1", "A"], sum(w * r[c("p1 alt", "p2 alt")]) / sum(w))
})

test_that("csm_simulate reaches the new rates whatever the coupling", {
  i <- drift$condition == "ref"
  s <- csm_shift(drift$counts, drift$type, drift$condition, "ref", drift$sample)
  x <- drift$counts[, i]
  a <- drift$type[i] == "A"
  expect_equal(csm_simulate(x, drift$type[i], s, scale = 0), x)
  expect_equal(csm_simulate(x, rep("other", ncol(x)), s), x)
  old <- Matrix::rowMeans(x[, a] > 0)
  fold <- s$to[, "A"] / s$from[, "A"]
  fold[is.na(fold)] <- 1 # never detected
  want <- ifelse(fold <= 1, old * fold, old + (1 - old) * (s$to[, "A"] - s$from[, "A"]) / (1 - s$from[, "A"]))
  spread <- numeric()
  for (r in c(0, 0.5, 1)) {
    set.seed(1)
    y <- replicate(10, {
      z <- csm_simulate(x, drift$type[i], s, coupling = r)[, a] > 0
      c(Matrix::rowMeans(z), var(Matrix::colSums(z[1:20, ])))
    })
    expect_lt(max(abs(rowMeans(y[seq_along(old), ]) - want)), 0.05)
    spread <- c(spread, mean(y[length(old) + 1, ]))
  }
  expect_true(all(diff(spread) > 0)) # coupled genes make cells more different
  set.seed(1)
  y <- csm_simulate(x, drift$type[i], s, features = "g001")
  expect_equal(y[-1, ], x[-1, ])
  expect_lt(sum(y["g001", ]), sum(x["g001", ]))
  expect_error(csm_simulate(x, drift$type[i], s, features = "nope"), "unknown")
})

test_that("means move as estimated", {
  i <- drift$condition == "ref"
  a <- drift$type[i] == "A"
  s <- csm_shift(drift$counts, drift$type, drift$condition, "ref", drift$sample, measure = "mean")
  set.seed(1)
  y <- replicate(20, Matrix::rowSums(csm_simulate(drift$counts[, i], drift$type[i], s)[, a]))
  old <- Matrix::rowSums(drift$counts[, i][, a])
  strong <- old > 100
  expect_equal(rowMeans(y)[strong], (old * s$to[, "A"] / s$from[, "A"])[strong], tolerance = 0.05)
  expect_error(csm_simulate(drift$counts[, i], drift$type[i], s, coupling = 1), "detection")
})

test_that("genes of a program change together", {
  i <- drift$condition == "ref"
  a <- drift$type[i] == "A"
  s <- csm_shift(drift$counts, drift$type, drift$condition, "ref", drift$sample, engine = "program",
                 programs = drift$programs, threads = 1)
  expect_equal(unname(rowSums(s$usage)), rep(1, ncol(drift$counts)))
  set.seed(1)
  y <- csm_simulate(drift$counts[, i], drift$type[i], s, threads = 1)
  expect_identical(dimnames(y), dimnames(drift$counts[, i]))
  expect_equal(y[, !a & drift$type[i] == "C"] |> Matrix::colSums() |> mean(),
               mean(Matrix::colSums(drift$counts[, i][, drift$type[i] == "C"])), tolerance = 0.05)
  score <- function(x) Matrix::colSums(x[21:40, ]) / Matrix::colSums(x)
  h <- drift$condition == "alt" & drift$type == "A"
  expect_equal(mean(score(y[, a])), mean(score(drift$counts[, h])), tolerance = 0.15)
  expect_gt(sd(score(y[, a])), 1.5 * sd(score(drift$counts[, i][, a])))
  # The same usages are found for the same cells under other names
  z <- drift$counts[, i]
  colnames(z) <- paste0("new", seq_len(ncol(z)))
  expect_equal(unname(program_usage(z, s$programs, 1, attr(s$usage, "sd"))[, 1]), unname(s$usage[i, 1]), tolerance = 1e-6)
  expect_error(csm_shift(drift$counts, drift$type, drift$condition, "ref", engine = "program"), "programs")
})

test_that("transitions and the decomposition add up", {
  b <- c("x", "x", "y", "y", NA, "x")
  a <- c("x", "y", "y", "x", "x", "x")
  t <- csm_transition(b, a, sample = c(1, 1, 1, 2, 2, 2))
  expect_equal(t$table["x", ], c(x = 2, y = 1, unassigned = 0))
  expect_equal(t$flow$net, unname(colSums(t$table) - rowSums(t$table)))
  expect_equal(apply(t$by_sample, 1:2, sum), t$table)
  expect_error(csm_transition(b, a[-1]), "same cells")

  set.seed(2)
  type <- sample(c("s", "t", "u"), 500, TRUE)
  cond <- rep(c("ref", "alt"), each = 250)
  class <- ifelse(runif(500) < 0.7, type, sample(c("s", "t", "u"), 500, TRUE))
  d <- csm_decompose(type, class, cond, "ref")
  expect_equal(d$difference, d$composition + d$state + d$interaction)
  expect_equal(d$reference, as.vector(100 * prop.table(table(class[cond == "ref"]))))
  # Classification by the type itself leaves nothing for the state
  p <- csm_decompose(type, type, cond, "ref")
  expect_equal(p$state, rep(0, 3))
  expect_equal(p$composition, p$difference)
})

test_that("csm tells a change of state from a change of composition", {
  r <- run(drift, engine = "program", programs = drift$programs)
  expect_lt(pick(r, "observed"), -8)
  expect_gt(pick(r, "ratio"), 0.6)
  expect_lt(abs(pick(r, "predicted") - pick(r, "state")), 5)
  expect_lt(max(abs(r$nulls$mean)), 1)
  expect_gt(r$transition$table["A", "B"], r$transition$table["A", "C"])
  expect_equal(sum(r$transition$table), sum(drift$condition == "ref"))
  f <- r$from_type
  expect_equal(c(tapply(f$before, f$type, sum)), c(table(drift$type[drift$condition == "ref"])), ignore_attr = TRUE)
  expect_equal(c(tapply(f$gain, f$type, sum)), rep(0, 3), ignore_attr = TRUE)
  expect_equal(f$type[f$class == "B"][which.max(f$gain[f$class == "B"])], "A")

  q <- run(loss, engine = "program", programs = loss$programs)
  expect_lt(pick(q, "observed"), -15)
  expect_lt(abs(pick(q, "predicted")), 1)
  expect_lt(abs(pick(q, "state")), 1)
})

test_that("independent genes move fewer cells than coupled ones", {
  free <- run(drift, coupling = 0)
  tied <- run(drift, coupling = 1)
  expect_lt(abs(pick(free, "predicted")), abs(pick(free, "state")))
  expect_gt(abs(pick(tied, "predicted")), 2 * abs(pick(free, "predicted")))
})

test_that("changes of detection are coupled by default, and nothing else is", {
  a <- run(drift)
  expect_equal(a$settings$coupling, 1)
  expect_equal(a$summary, run(drift, coupling = 1)$summary)
  expect_output(print(a), "detection, coupling 1")
  # Means and programs cannot be coupled: the default must not stop them
  m <- run(drift, measure = "mean")
  expect_equal(m$settings$coupling, 0)
  expect_equal(m$summary, run(drift, measure = "mean", coupling = 0)$summary)
  p <- run(drift, engine = "program", programs = drift$programs)
  expect_equal(p$settings$coupling, 0)
  expect_equal(p$summary, run(drift, engine = "program", programs = drift$programs, coupling = 0)$summary)
  expect_error(run(drift, engine = "program", programs = drift$programs, coupling = 1), "detection")
  expect_error(run(drift, coupling = 1.5), "must not exceed 1")

  # A given shift decides, not the arguments, and csm_simulate() follows the same rule
  i <- drift$condition == "ref"
  go <- function(s, ...) { set.seed(4); csm_simulate(drift$counts[, i], drift$type[i], s, ..., threads = 1) }
  s <- csm_shift(drift$counts, drift$type, drift$condition, "ref", drift$sample)
  expect_equal(run(drift, shift = s)$settings$coupling, 1)
  expect_equal(go(s), go(s, coupling = 1))
  expect_false(isTRUE(all.equal(go(s), go(s, coupling = 0))))
  s <- csm_shift(drift$counts, drift$type, drift$condition, "ref", drift$sample, measure = "mean")
  expect_equal(run(drift, shift = s)$settings$coupling, 0)
  expect_equal(go(s), go(s, coupling = 0))
})

test_that("csm gives the same result for any number of threads, and reports all parts", {
  a <- run(drift, n_boot = 8, nulls = c("permuted", "matched", "shuffled"), dose = c(0.5, 1, 3))
  expect_setequal(unique(a$nulls$null), c("permuted", "matched", "shuffled"))
  expect_true(all(a$summary$observed_lo <= a$summary$observed_hi))
  expect_true(all(a$summary$difference == a$summary$composition + a$summary$state + a$summary$interaction))
  # Coupled genes move more cells than were observed here, independent ones too few
  expect_lt(pick(a, "tipping"), 1)
  expect_gt(pick(run(drift, coupling = 0, dose = c(0.5, 1, 3)), "tipping"), 1)
  expect_equal(nrow(a$by_sample), 18)
  expect_output(print(a), "not a rate of misclassification")
  set.seed(5)
  one <- runif(1)
  set.seed(5)
  invisible(run(same, n_sim = 2))
  expect_identical(runif(1), one) # the generator of the session is left alone
  skip_on_os("windows")
  b <- run(drift, n_boot = 8, nulls = c("permuted", "matched", "shuffled"), dose = c(0.5, 1, 3), threads = 2)
  expect_equal(a$summary, b$summary)
  expect_equal(a$nulls, b$nulls)
})

test_that("csm accepts unpaired samples, other classifiers and a shift from other cells", {
  u <- simulate_states(drift = 0.35, paired = FALSE)
  r <- run(u, n_boot = 5)
  expect_false(r$settings$paired)
  expect_equal(unname(r$settings$n_samples), c(6, 6))

  i <- drift$condition == "ref"
  k <- csm_classifier(drift$counts[, i], drift$type[i], "profile")
  p <- run(drift, classifier = k, measure = "mean")
  f <- run(drift, classifier = function(x) predict(k, x), measure = "mean")
  # The random numbers differ because the function sees all genes
  expect_equal(p$summary$observed, f$summary$observed)
  expect_equal(p$summary$predicted, f$summary$predicted, tolerance = 0.2)

  s <- csm_shift(u$counts, u$type, u$condition, "ref", u$sample)
  g <- run(drift, shift = s)
  expect_null(g$nulls)
  expect_lt(pick(g, "predicted"), -1)
  expect_error(run(drift, classifier = function(x) "A"), "one label per cell")
  expect_error(run(drift, coupling = 1, measure = "mean"), "detection")
  bad <- drift
  bad$condition[1] <- "third"
  expect_error(run(bad), "exactly 2")
})

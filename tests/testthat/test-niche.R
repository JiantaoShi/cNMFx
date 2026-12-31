# activity_niche: the five checks, on a lattice where the answer is built in.

niche_toy <- function(seed = 1L, shift = 0) {
  set.seed(seed)
  g <- expand.grid(x = 1:30, y = 1:30)
  hot <- with(g, (x - 9)^2 + (y - 9)^2 < 20 | (x - 22)^2 + (y - 22)^2 < 20)
  m <- matrix(stats::rnorm(8 * nrow(g)), nrow = 8,
              dimnames = list(c("M1", "M2", "P1", "P2", "Q1", "Q2", "R1", "R2"), NULL))
  m[1:2, hot] <- m[1:2, hot] + 3        # defines the niche
  m[3:4, hot] <- m[3:4, hot] + 1.2      # really inside it
  m[7:8, !hot] <- m[7:8, !hot] + 1.2    # really outside it
  list(x = m, coords = g, hot = hot,
       panels = list(inside = c("P1", "P2"), flat = c("Q1", "Q2"),
                     outside = c("R1", "R2")))
}

test_that("the niche is found and the panels come out in the right order", {
  d <- niche_toy()
  nz <- activity_niche(d$x, c("M1", "M2"), d$panels, d$coords,
                       replicates = 100L, min_focus = 5L, verbose = FALSE)
  expect_s3_class(nz, "activity_niche")
  expect_equal(nz$n_foci, 2L)
  expect_gt(mean(d$hot[nz$mask]), 0.9)          # the mask is on the hot discs
  p <- nz$panels
  expect_gt(p$focus_best[p$panel == "inside"], 0)
  expect_lt(p$focus_best[p$panel == "outside"], 0)
  expect_lt(p$p_focus[p$panel == "inside"], 0.05)   # the surrogate null clears it
  expect_gt(p$p_focus[p$panel == "flat"], 0.05)
  expect_lt(p$p_diff[p$panel == "inside"], 0.05)
  expect_equal(p$focus_inward[p$panel == "inside"], 2L)
})

test_that("a gene cannot be read out of the mask it defines", {
  d <- niche_toy()
  bad <- c(d$panels, list(leaky = c("M1", "P1")))
  expect_error(activity_niche(d$x, c("M1", "M2"), bad, d$coords,
                              replicates = 0L, min_focus = 5L, verbose = FALSE),
               "both define the mask and are read out of it")
  ok <- activity_niche(d$x, c("M1", "M2"), bad, d$coords, replicates = 0L,
                       min_focus = 5L, allow_shared = TRUE, verbose = FALSE)
  expect_equal(ok$shared, "M1")
})

test_that("the positive control runs the same code and reports its verdict", {
  d <- niche_toy()
  pos <- niche_toy(seed = 7L)
  nz <- activity_niche(d$x, c("M1", "M2"), d$panels, d$coords,
                       positive = list(x = pos$x, coords = pos$coords, expect = "inside"),
                       replicates = 60L, min_focus = 5L, verbose = FALSE)
  expect_true(nz$power$checked)
  expect_true(nz$power$pass)
  expect_gt(nz$power$diff, 0)
  expect_lt(nz$power$p, 0.05)

  # A control that cannot detect the panel must say so rather than pass.
  flat <- niche_toy(seed = 11L)
  flat$x["P1", ] <- stats::rnorm(ncol(flat$x))
  flat$x["P2", ] <- stats::rnorm(ncol(flat$x))
  nf <- activity_niche(d$x, c("M1", "M2"), d$panels, d$coords,
                       positive = list(x = flat$x, coords = flat$coords, expect = "inside"),
                       replicates = 60L, min_focus = 5L, verbose = FALSE)
  expect_true(nf$power$checked)
  expect_false(nf$power$pass)
  expect_gt(nf$power$p, 0.05)
  expect_output(print(nf), "DOES NOT DETECT IT")

  # A control run without a null is not a check, and must not read as one.
  nu <- activity_niche(d$x, c("M1", "M2"), d$panels, d$coords,
                       positive = list(x = pos$x, coords = pos$coords, expect = "inside"),
                       replicates = 0L, min_focus = 5L, verbose = FALSE)
  expect_true(is.na(nu$power$pass))
  expect_output(print(nu), "NOT TESTED against a null")
})

test_that("without a positive control the object says the power is unknown", {
  d <- niche_toy()
  nz <- activity_niche(d$x, c("M1", "M2"), d$panels, d$coords,
                       replicates = 0L, min_focus = 5L, verbose = FALSE)
  expect_false(nz$power$checked)
  expect_output(print(nz), "no positive control")
})

test_that("the reference diagnostic separates a mask that holds a compartment from one that avoids it", {
  set.seed(3)
  g <- expand.grid(x = 1:30, y = 1:30)
  ring <- with(g, { r <- sqrt((x - 15)^2 + (y - 15)^2); r > 5 & r < 9 })
  core <- with(g, (x - 15)^2 + (y - 15)^2 < 16)
  m <- matrix(stats::rnorm(6 * nrow(g)), nrow = 6,
              dimnames = list(c("A1", "A2", "B1", "B2", "C1", "C2"), NULL))
  m[1:2, ring] <- m[1:2, ring] + 3      # a mask on the ring
  m[3:4, core] <- m[3:4, core] + 3      # a compartment in the core, which the ring avoids
  m[5:6, ring] <- m[5:6, ring] + 3      # a compartment on the ring itself
  nz <- activity_niche(m, c("A1", "A2"), list(read = c("B1", "B2")), g,
                       reference = list(core = c("B1", "B2"), onring = c("C1", "C2")),
                       replicates = 0L, min_focus = 5L, verbose = FALSE)
  dg <- nz$diagnostic
  expect_lt(dg$ratio[dg$reference == "core"], 1)
  expect_gt(dg$ratio[dg$reference == "onring"], 5)
  expect_output(print(nz), "the mask avoids it")
})

test_that("both arms are reported and can disagree where a covariate saturates the mask", {
  d <- niche_toy()
  # A share that saturates inside the niche, which the panel travels with.
  share <- ifelse(d$hot, 0.9, 0.1) + stats::rnorm(length(d$hot), sd = 0.02)
  nz <- activity_niche(d$x, c("M1", "M2"), d$panels, d$coords,
                       covariates = cbind(share = share),
                       replicates = 0L, min_focus = 5L, verbose = FALSE)
  expect_true(nz$controlled)
  p <- nz$panels
  expect_true(all(c("diff_controlled", "focus_best_controlled") %in% names(p)))
  expect_gt(p$focus_best[p$panel == "inside"], 0)
  # Holding the saturating share fixed removes most of what the panel showed.
  expect_lt(p$focus_best_controlled[p$panel == "inside"],
            p$focus_best[p$panel == "inside"])
  expect_output(print(nz), "composition held fixed")
})

test_that("a mask given as points is accepted, and bad input is refused", {
  d <- niche_toy()
  nz <- activity_niche(d$x, d$hot, d$panels, d$coords, min_focus = 5L, verbose = FALSE)
  expect_equal(nz$mask, unname(d$hot))
  expect_equal(nz$replicates, 0L)               # no score to surrogate
  expect_error(activity_niche(d$x, d$hot[-1], d$panels, d$coords, verbose = FALSE),
               "one entry per point")
  expect_error(activity_niche(d$x, c("M1", "M2"), d$panels, d$coords[-1, ], verbose = FALSE),
               "one row per column")
  expect_error(activity_niche(d$x, c("M1", "M2"), d$panels, d$coords,
                              min_focus = 10000L, verbose = FALSE),
               "no focus of")
  expect_error(suppressWarnings(
    activity_niche(d$x, c("M1", "M2"), list(none = c("ZZ1", "ZZ2")), d$coords,
                   verbose = FALSE)), "none of the panels share a feature")
})

test_that("the per-focus statistic answers an existence claim a pooled mean would miss", {
  set.seed(5)
  g <- expand.grid(x = 1:40, y = 1:40)
  cx <- seq(6, 36, by = 10); cy <- cx
  cen <- expand.grid(x = cx, y = cy)                       # 16 foci
  lab <- rep(0L, nrow(g))
  for (i in seq_len(nrow(cen)))
    lab[with(g, (x - cen$x[i])^2 + (y - cen$y[i])^2) < 6] <- i
  m <- matrix(stats::rnorm(4 * nrow(g)), nrow = 4,
              dimnames = list(c("M1", "M2", "P1", "P2"), NULL))
  m[1:2, lab > 0] <- m[1:2, lab > 0] + 3
  m[3:4, lab == 1L] <- m[3:4, lab == 1L] + 6               # one focus reacts
  nz <- activity_niche(m, c("M1", "M2"), list(rare = c("P1", "P2")), g,
                       replicates = 50L, min_focus = 5L, verbose = FALSE)
  expect_gte(nz$n_foci, 12L)
  p <- nz$panels
  expect_gt(p$focus_best / max(p$diff, 1e-9), 3)           # the max sees it
  expect_lt(p$p_focus, 0.05)
  expect_gt(p$p_diff, p$p_focus)           # the pooled mean is the weaker claim
  expect_equal(p$focus, 1L)                                # and names the right focus
})

fx <- function(...) test_path("fixtures", "starcat", ...)
query <- function() as.matrix(utils::read.delim(fx("query.txt"), row.names = 1))
reference <- function() starcat_reference(fx("py.starcat_consensus_spectra_normalized.filtered.txt"))

test_that("usages and scores are those of starCAT", {
  skip_if_not_installed("yaml")
  fit <- starcat(query(), reference(), method = "mu", scores = fx("scores.yaml"), threads = 2, verbose = FALSE)
  py <- t(cNMFx:::read_spectra(fx("query.usage.txt")))
  expect_equal(fit$usage, t(t(py)), tolerance = 1e-4)
  expect_equal(unname(rowSums(fit$usage_norm)), rep(1, 40))
  expect_length(fit$genes, 47)
  s <- utils::read.delim(fx("query.scores.txt"), row.names = 1)
  expect_identical(names(fit$scores), names(s))
  expect_equal(fit$scores$sum, s$sum, tolerance = 1e-4)
  expect_equal(fit$scores$weighted, s$weighted, tolerance = 1e-4)
  expect_identical(fit$scores$high, as.logical(s$high))
  expect_output(print(fit), "40 cells, 3 programs, 47 genes")

  f <- cnmf_write(fit, tempfile(), "q")
  expect_match(f[["usage_norm"]], "q.rf_usage_normalized.txt", fixed = TRUE)
  expect_setequal(utils::read.delim(f[["scores"]], colClasses = "character")$high, c("True", "False"))
})

test_that("the exact solution is optimal and does not depend on threads", {
  ref <- reference()
  a <- starcat(query(), ref, method = "nnls", threads = 1, verbose = FALSE)
  expect_identical(a, starcat(query(), ref, method = "nnls", threads = 3, verbose = FALSE))
  expect_identical(starcat(query(), ref, method = "mu", threads = 1, verbose = FALSE),
                   starcat(query(), ref, method = "mu", threads = 3, verbose = FALSE))
  X <- query()[a$genes, ]
  X <- X / apply(X, 1, function(v) sqrt(mean((v - mean(v))^2)))
  H <- ref$spectra[a$genes, ]
  g <- crossprod(H) %*% t(a$usage) - crossprod(H, X)
  scale <- max(abs(crossprod(H, X)))
  expect_lt(max(abs(g[t(a$usage) > 0])), 1e-6 * scale)
  expect_gt(min(g), -1e-6 * scale)
})

test_that("a program with huge values does not disturb the exact usages of the others", {
  s <- simulate_counts(k = 6, genes = 300, cells = 120)
  H <- s$programs / rowMeans(s$programs)
  dimnames(H) <- list(rownames(s$counts), paste0("p", 1:6))
  big <- H
  big[, 6] <- H[, 6] * 1e4
  share <- function(H, m) {
    u <- starcat(s$counts, H, method = m, threads = 1, verbose = FALSE)$usage[, 1:5]
    u / rowSums(u)
  }
  exact <- share(H, "nnls")
  expect_equal(share(big, "nnls"), exact, tolerance = 1e-6)
  # The updates of "mu" stop too early with such a program
  expect_gt(mean(abs(share(big, "mu") - exact)), 2 * mean(abs(share(H, "mu") - exact)))
})

test_that("scores with cut-offs ask for the usages they were made for", {
  skip_if_not_installed("yaml")
  expect_warning(a <- starcat(query(), reference(), method = "nnls", scores = fx("scores.yaml"), verbose = FALSE),
                 "cut-offs of high were set")
  expect_true(is.logical(a$scores$high))
  expect_silent(b <- starcat(query(), reference(), scores = fx("scores.yaml"), verbose = FALSE))
  expect_identical(b$method, "mu")
  expect_silent(starcat(query(), reference(), method = "nnls", verbose = FALSE))
})

test_that("all kinds of references work", {
  q <- query()
  ref <- cnmf_merge(stats::setNames(fx(c("A", "B", "C")), c("A", "B", "C")), verbose = FALSE)
  want <- starcat(q, ref, verbose = FALSE)
  expect_identical(colnames(want$usage), colnames(ref$starcat))
  expect_identical(starcat(q, ref$starcat, verbose = FALSE), want)
  expect_identical(starcat(Matrix::Matrix(q, sparse = TRUE), as.data.frame(ref$starcat), verbose = FALSE), want)
  single <- suppressWarnings(starcat(q, cnmf_read(fx("A")), verbose = FALSE)) # few genes: one empty cell
  expect_identical(colnames(single$usage), paste0("GEP", 1:4))
  f <- starcat(q, fx("py.starcat_consensus_spectra_normalized.filtered.txt"), verbose = FALSE)
  expect_equal(f$usage, starcat(q, reference(), verbose = FALSE)$usage)
})

test_that("problems with query and reference are reported", {
  q <- query()
  H <- reference()$spectra
  expect_error(starcat(unname(q), H), "gene names")
  expect_error(starcat(q[, 1, drop = FALSE], H), "at least 2 cells")
  expect_error(starcat(`rownames<-`(q, paste0("z", seq_len(nrow(q)))), H, verbose = FALSE), "shares no genes")
  expect_warning(starcat(q + 0.5, H, verbose = FALSE), "whole numbers")
  expect_warning(expect_warning(starcat(q[1:10, ], H, verbose = FALSE), "less than half"), "no counts")
  bad <- q
  bad[, 3] <- 0
  expect_warning(fit <- starcat(bad, H, verbose = FALSE), "1 cells have no counts")
  expect_identical(unname(fit$usage_norm[3, ]), numeric(3))
  H[5, 1] <- NA
  expect_warning(starcat(q, H, verbose = FALSE), "1 of 50 reference genes")
  expect_error(starcat(q, "TCAT.V9"), "neither a file nor one of TCAT.V1")
  expect_error(starcat(q, 1:3), "cannot use")
})

test_that("a published reference is unpacked once and then taken from the cache", {
  home <- file.path(tempfile(), "TCAT.V1")
  dir.create(home, recursive = TRUE)
  file.copy(fx("py.starcat_consensus_spectra_normalized.filtered.txt"), file.path(home, "TCAT.V1.reference.tsv"))
  tar <- tempfile(fileext = ".tar.gz")
  old <- setwd(dirname(home))
  on.exit(setwd(old))
  utils::tar(tar, "TCAT.V1", "gzip")
  setwd(old)
  cache <- tempfile()
  f <- file.path(cache, "TCAT.V1", "TCAT.V1.reference.tsv")
  expect_message(cNMFx:::fetch_reference(paste0("file://", tar), cache, f), "downloading")
  expect_identical(starcat_reference("TCAT.V1", cache = cache)$spectra, reference()$spectra)
})

test_that("the built-in lineage classifier follows its definition", {
  m <- utils::read.delim(system.file("extdata", "TCAT.V1.lineage.tsv", package = "cNMFx"), row.names = 1, check.names = FALSE)
  gep <- setdiff(rownames(m), "(Intercept)")
  expect_length(gep, 52)
  set.seed(1)
  U <- matrix(rgamma(200 * 52, 0.3), 200, dimnames = list(NULL, gep))
  Z <- scale(U) * sqrt(200 / 199)
  want <- colnames(m)[apply(Z %*% as.matrix(m[gep, ]) + rep(unlist(m["(Intercept)", ]), each = 200), 1, which.max)]
  expect_identical(cNMFx:::lineage_label(U), want)
  expect_identical(cNMFx:::lineage_label(U[, sample(52)]), want)
  expect_null(cNMFx:::lineage_label(U[, 1:10]))
})

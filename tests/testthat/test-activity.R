sim <- simulate_spatial()

test_that("activity_panel finds the orientation and keeps the feature lengths", {
  w <- sim$panel
  a <- suppressWarnings(activity_panel(w, verbose = FALSE))
  b <- suppressWarnings(activity_panel(t(w), verbose = FALSE))
  expect_identical(dim(a$w), dim(w))
  expect_equal(a$w, b$w)
  expect_equal(unname(a$length), unname(sqrt(colSums(w^2))))
  expect_equal(unname(sqrt(colSums(a$w^2))), rep(1, ncol(w)))
  expect_true(a$signed)
  expect_identical(dim(activity_panel(t(w), orientation = "genes", verbose = FALSE)$w), dim(t(w)))
})

test_that("activity_panel warns about a panel that cannot contrast genes", {
  w <- abs(sim$panel)
  expect_warning(activity_panel(w, verbose = FALSE), "no negative loadings")
  expect_false(suppressWarnings(activity_panel(w, verbose = FALSE))$signed)
  expect_true(activity_panel(w, transform = "center", verbose = FALSE)$signed)
  expect_true(activity_panel(w, transform = "clr", verbose = FALSE)$signed)
  expect_error(activity_panel(sim$panel, transform = "clr", verbose = FALSE), "non-negative")
})

test_that("activity_panel centres each source before combining them", {
  a <- sim$panel[1:120, 1:10]
  b <- sim$panel[81:200, 11:20]
  p <- activity_panel(list(x = a, y = b), transform = "center", scale = FALSE, verbose = FALSE)
  expect_equal(ncol(p$w), 20L)
  expect_equal(nrow(p$w), length(union(rownames(a), rownames(b))))
  expect_equal(colnames(p$w), c(paste0("x|", colnames(a)), paste0("y|", colnames(b))))
  # a gene that one source never saw sits at that source's centre, which is zero
  expect_true(all(p$w[setdiff(rownames(b), rownames(a)), 1:10] == 0))
  expect_equal(unname(p$w[rownames(a)[1], 1:10]), unname(a[1, ] - mean(a[1, ])))
})

test_that("activity_reference is the weighted mean and leaves its group out", {
  samp <- activity_pool(sim$spots, sim$meta$skey[sim$tile_of])
  g <- sub("__.*", "", colnames(samp))
  ref <- activity_reference(samp, group = g, min_present = 1, verbose = FALSE)
  tot <- colSums(samp)
  pooled <- rowSums(samp[ref$genes, ]) / sum(tot) * 1e5
  expect_equal(ref$reference, pooled)
  for (s in unique(g)) {
    i <- g != s
    expect_equal(ref$leave_out[, s],
                 rowSums(samp[ref$genes, i]) / sum(tot[i]) * 1e5)
  }
  expect_error(activity_reference(samp[, 1, drop = FALSE], verbose = FALSE), "at least 2 samples")
})

test_that("activity_pool keeps the order the labels appear in", {
  by <- rep(seq_len(30), each = 3)
  sp <- sim$spots[, seq_along(by)]
  p <- activity_pool(sp, by)
  expect_identical(colnames(p), as.character(seq_len(30)))  # not 1, 10, 11, ...
  expect_equal(unname(p[, "7"]), unname(rowSums(sp[, by == 7])))
  expect_identical(unname(attr(p, "n_spots")), rep(3L, 30))
  expect_error(activity_pool(sp, by, min_spots = 4L), "no unit has 4 spots")
  expect_identical(ncol(activity_pool(sp, by, min_spots = 3L)), 30L)
  expect_identical(colnames(activity_pool(sp, factor(by, levels = rev(seq_len(30))))),
                   as.character(rev(seq_len(30))))
})

test_that("activity_ratio is zero at the reference and minus one for a missing gene", {
  samp <- activity_pool(sim$spots, sim$meta$skey[sim$tile_of])
  ref <- activity_reference(samp, min_present = 1, verbose = FALSE)
  at_ref <- matrix(ref$reference, length(ref$genes), 1,
                   dimnames = list(ref$genes, "u1"))
  y <- activity_ratio(at_ref, ref, total = 1e5, verbose = FALSE)
  expect_equal(unname(y[, 1]), rep(0, length(ref$genes)))
  y2 <- activity_ratio(at_ref[-(1:3), , drop = FALSE], ref, total = 1e5, verbose = FALSE)
  expect_equal(unname(y2[1:3, 1]), rep(-1, 3))
})

test_that("pooling counts gives exactly the RNA-weighted mean of the spot scores", {
  ch <- activity_chain(sim)
  sel <- 1:6
  j <- sim$tile_of %in% sel
  tot <- colSums(sim$spots)
  ysp <- activity_ratio(sim$spots[, j], ch$ref, group = "st1", total = tot[j], verbose = FALSE)
  asp <- activity_score(ch$proj, ysp, verbose = FALSE)
  at <- activity_score(ch$proj, activity_ratio(ch$tiles[, sel], ch$ref, group = "st1",
                                               verbose = FALSE), verbose = FALSE)
  wmean <- vapply(sel, function(i) {
    k <- which(sim$tile_of[j] == i)
    w <- tot[j][k]
    as.vector(asp[, k, drop = FALSE] %*% (w / sum(w)))
  }, numeric(nrow(asp)))
  expect_equal(unname(at), wmean, tolerance = 1e-10)
})

test_that("activity_projector reports where the ridge sits and can be restricted", {
  p <- suppressWarnings(activity_panel(sim$panel, verbose = FALSE))
  big <- activity_projector(p, lambda = 5e5, verbose = FALSE)
  small <- activity_projector(p, lambda = 1e-6, verbose = FALSE)
  expect_gt(big$diagnostics$cor_panel, 0.9999)   # a weighted score, not a deconvolution
  expect_lt(small$diagnostics$cor_panel, 0.9)
  expect_gt(big$diagnostics$lambda, big$diagnostics$eigen_max)
  expect_equal(unname(big$m %*% p$w * 5e5 + crossprod(p$w) %*% (big$m %*% p$w)),
               unname(crossprod(p$w)), tolerance = 1e-6)

  scan <- activity_projector(p, lambda = c(1, 100, 1e5), verbose = FALSE)
  expect_s3_class(scan, "data.frame")
  expect_identical(nrow(scan), 3L)
  expect_true(all(diff(scan$cor_panel) > 0))

  sub <- activity_projector(p, lambda = 100, genes = rownames(p$w)[1:150], verbose = FALSE)
  expect_identical(ncol(sub$m), 150L)
  expect_equal(unname(sqrt(colSums(sub$panel$w^2))), rep(1, ncol(p$w)))
  expect_error(activity_projector(p, genes = "nothing", verbose = FALSE), "no gene in common")
})

test_that("activity_variance flags a loud sample and a dominating gene", {
  ch <- activity_chain(sim)
  y <- ch$y
  s <- sim$meta$skey
  loud <- s == s[1]
  y[, loud] <- y[, loud] * 40
  y["g007", s == s[length(s)]] <- y["g007", s == s[length(s)]] * 500
  gv <- activity_variance(y, s, verbose = FALSE)
  expect_false(s[1] %in% gv$keep_samples)
  expect_false("g007" %in% gv$keep_genes)
  expect_gt(gv$samples$fold[gv$samples$sample == s[1]], 10)
  expect_identical(gv$dof, sum(s %in% gv$keep_samples) - length(gv$keep_samples))
  expect_error(activity_variance(y, s, fold = 0.5, verbose = FALSE), "`fold` must be")
  expect_error(activity_variance(y, s[1:5], verbose = FALSE), "one value per unit")
})

test_that("activity_residuals leaves nothing of the design behind", {
  ch <- activity_chain(sim)
  d <- data.frame(sim$meta, ch$cov)
  r <- activity_residuals(ch$score, ~ skey + depth, d, verbose = FALSE)
  expect_identical(dim(r), dim(ch$score))
  expect_equal(max(abs(r %*% model.matrix(~ skey + depth, d))), 0, tolerance = 1e-8)
  expect_error(activity_residuals(ch$score, ~ nope, d, verbose = FALSE), "no column")
  expect_error(activity_residuals(ch$score, ~ skey, d[1:5, ], verbose = FALSE), "one row per unit")
})

test_that("activity_geometry whitens the null exactly and its map is the same thing", {
  ch <- activity_chain(sim)
  geo <- ch$geometry
  m <- ch$proj$m
  sig_g <- m %*% (ch$gv$variance[colnames(m)] * t(m))
  expect_equal(unname(crossprod(geo$forward, sig_g) %*% geo$forward), diag(geo$q), tolerance = 1e-8)
  expect_equal(unname(crossprod(geo$loading, geo$forward)), diag(geo$q), tolerance = 1e-8)
  expect_lt(geo$whitening_error, 1e-6)
  expect_equal(unname(geo$map %*% ch$y[colnames(m), ]),
               unname(crossprod(geo$forward, ch$score)), tolerance = 1e-8)
  expect_true(all(diff(geo$mu) <= 1e-10))  # ordered
  expect_error(activity_geometry(ch$score[-1, ], ch$proj, ch$gv, verbose = FALSE), "features")
})

test_that("activity_patterns takes its randomness from seed, not from set.seed", {
  ch <- activity_chain(sim)
  a <- activity_patterns(ch$geometry, k = 3L, n_run = 4L, seed = 1L, threads = 2L, verbose = FALSE)
  b <- activity_patterns(ch$geometry, k = 3L, n_run = 4L, seed = 1L, threads = 2L, verbose = FALSE)
  d <- activity_patterns(ch$geometry, k = 3L, n_run = 4L, seed = 99L, threads = 2L, verbose = FALSE)
  expect_equal(a$w, b$w)
  expect_false(isTRUE(all.equal(a$w, d$w)))
  # the restarts really differ: set.seed() alone would leave nmf_cd() untouched
  set.seed(1); r1 <- nmf_cd(pmax(ch$geometry$z, 0), k = 3L, max_iter = 50L)$W
  set.seed(2); r2 <- nmf_cd(pmax(ch$geometry$z, 0), k = 3L, max_iter = 50L)$W
  expect_identical(r1, r2)
  expect_false(identical(r1, nmf_cd(pmax(ch$geometry$z, 0), k = 3L, seed = 2L, max_iter = 50L)$W))
  expect_identical(dim(a$h), c(3L, ncol(ch$geometry$z)))
  expect_equal(unname(apply(a$h, 1, function(z) sqrt(mean(z^2)))), rep(1, 3), tolerance = 1e-8)
  expect_error(activity_patterns(ch$geometry, k = 1000L, verbose = FALSE), "larger than")
})

test_that("activity_axes collapses mirrors, screens lengths and maps to new data", {
  ch <- activity_chain(sim)
  pat <- activity_patterns(ch$geometry, k = 4L, n_run = 6L, threads = 2L, verbose = FALSE)
  ax <- suppressWarnings(activity_axes(pat, ch$geometry, panel = ch$proj$panel, verbose = FALSE))
  expect_lte(length(ax$axes), 4L)
  expect_identical(nrow(ax$score), length(ax$axes))
  if (!is.null(ax$mirrors)) expect_true(all(ax$mirrors$r <= -0.5))
  keep <- suppressWarnings(activity_axes(pat, ch$geometry, panel = ch$proj$panel,
                                         mirror = NA, verbose = FALSE))
  expect_identical(length(keep$axes), 4L)
  expect_true(all(c("median_quantile", "in_longest", "flagged") %in% names(ax$length_rank)))

  # the map is the whole axis, so scoring it back gives the same thing
  got <- predict(ax, ch$y, verbose = FALSE)
  back <- activity_residuals(got, ~ skey + depth, data.frame(sim$meta, ch$cov), verbose = FALSE)
  expect_equal(as.vector(back), as.vector(ax$score), tolerance = 1e-8)
  # and it works on single spots, which is the point of carrying it
  tot <- colSums(sim$spots)
  ysp <- activity_ratio(sim$spots[, 1:40], ch$ref, group = "st1", total = tot[1:40], verbose = FALSE)
  expect_identical(dim(predict(ax, ysp, verbose = FALSE)), c(length(ax$axes), 40L))
})

test_that("activity_axes flags an axis that only the longest features drive", {
  ch <- activity_chain(sim)
  pat <- activity_patterns(ch$geometry, k = 3L, n_run = 4L, threads = 2L, verbose = FALSE)
  ax0 <- activity_axes(pat, ch$geometry, mirror = NA, n_top = 6L, verbose = FALSE)
  lead <- ax0$top[[1]]$feature
  p <- ch$proj$panel
  p$length[] <- 1
  p$length[lead] <- 1000   # make exactly the leading features of axis 1 the longest
  expect_warning(activity_axes(pat, ch$geometry, panel = p, mirror = NA, n_top = 6L, verbose = FALSE),
                 "unusually long")
  ax <- suppressWarnings(activity_axes(pat, ch$geometry, panel = p, mirror = NA,
                                       n_top = 6L, verbose = FALSE))
  expect_true(ax$length_rank$flagged[1])
  expect_equal(ax$length_rank$median_rank[1], 1)
  # and it stays quiet when the leading features are the shortest of the panel
  p$length[] <- seq_along(p$length) + 10
  p$length[lead] <- seq_along(lead) * 1e-3
  quiet <- suppressWarnings(activity_axes(pat, ch$geometry, panel = p, mirror = NA,
                                          n_top = 6L, verbose = FALSE))
  expect_false(quiet$length_rank$flagged[1])
  expect_gt(quiet$length_rank$median_quantile[1], 0.5)
})

test_that("activity_reproducibility beats its own geometry null on planted programs", {
  ch <- activity_chain(sim)
  rep <- activity_reproducibility(ch$geometry, sim$meta$study, variance = ch$gv,
                                  projector = ch$proj, k = 3L, n_run = 6L,
                                  min_units = 40L, threads = 2L, verbose = FALSE)
  expect_identical(nrow(rep$summary), 2L)
  expect_gt(rep$summary$median_r[1], rep$summary$median_r[2])
  expect_gt(rep$summary$margin[1], 0.1)
  expect_identical(length(rep$groups), 3L)
  expect_error(activity_reproducibility(ch$geometry, sim$meta$study, variance = ch$gv,
                                        projector = ch$proj, min_units = 1e6, verbose = FALSE),
               "fewer than 2 groups")
})

test_that("the planted programs come back as axes", {
  ch <- activity_chain(sim)
  pat <- activity_patterns(ch$geometry, k = 4L, n_run = 8L, threads = 2L, verbose = FALSE)
  ax <- suppressWarnings(activity_axes(pat, ch$geometry, panel = ch$proj$panel, verbose = FALSE))
  best <- apply(abs(cor(t(ax$score), as.matrix(sim$meta[, c("a1", "a2")]))), 2, max)
  expect_true(all(best > 0.6))
})

test_that("the sign of a direction does not depend on what eigen() returns", {
  ch <- activity_chain(sim)
  geo <- ch$geometry
  # every direction's largest loading is positive
  top <- apply(geo$loading, 2L, function(u) u[which.max(abs(u))])
  expect_true(all(top > 0))
  # flipping what the decomposition hands back changes nothing
  flip <- diag(c(-1, 1)[(seq_len(geo$q) %% 2L) + 1L], geo$q)
  expect_equal(unname(crossprod(geo$loading %*% flip, geo$forward %*% flip)),
               diag(geo$q), tolerance = 1e-8)
  # and the identities still hold after the sign was fixed
  m <- ch$proj$m
  sig_g <- m %*% (ch$gv$variance[colnames(m)] * t(m))
  expect_equal(unname(crossprod(geo$forward, sig_g) %*% geo$forward), diag(geo$q), tolerance = 1e-8)
  expect_equal(unname(crossprod(geo$loading, geo$forward)), diag(geo$q), tolerance = 1e-8)
  expect_equal(unname(geo$map %*% ch$y[colnames(m), ]),
               unname(crossprod(geo$forward, ch$score)), tolerance = 1e-8)
})

test_that("the C ratio kernel equals the formula it replaces", {
  samp <- activity_pool(sim$spots, sim$meta$skey[sim$tile_of])
  g <- sub("__.*", "", colnames(samp))
  ref <- activity_reference(samp, group = g, min_present = 0.9, verbose = FALSE)
  cnt <- sim$spots[, 1:60]
  cnt[1:5, ] <- 0                      # genes present in the reference, absent here
  plain <- function(counts, den) {
    gn <- ref$genes
    e <- matrix(0, length(gn), ncol(counts), dimnames = list(gn, colnames(counts)))
    have <- intersect(gn, rownames(counts))
    e[have, ] <- as.matrix(counts[have, , drop = FALSE])
    e <- e / rep(colSums(counts), each = length(gn)) * ref$scale
    e / pmax(den, 1e-3) - 1
  }
  expect_equal(activity_ratio(cnt, ref, verbose = FALSE), plain(cnt, ref$reference[ref$genes]))
  grp <- rep(colnames(ref$leave_out), length.out = ncol(cnt))
  expect_equal(activity_ratio(cnt, ref, group = grp, verbose = FALSE),
               plain(cnt, ref$leave_out[ref$genes, grp]))
  # a gene the data does not carry sits at minus one, not at zero
  expect_true(all(activity_ratio(cnt, ref, verbose = FALSE)[1:5, ] == -1))
  # sparse and dense agree
  sp <- as(as(as(cnt, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  expect_equal(activity_ratio(sp, ref, group = grp, verbose = FALSE),
               activity_ratio(cnt, ref, group = grp, verbose = FALSE))
  # and `total` is still taken over every gene, not only the reference ones
  expect_equal(activity_ratio(cnt, ref, total = colSums(cnt), verbose = FALSE),
               activity_ratio(cnt, ref, verbose = FALSE))
})

test_that("the dense pooling kernel equals the general path", {
  sp <- sim$spots[, 1:120]
  by <- rep(seq_len(30), each = 4)
  general <- vapply(split(seq_len(ncol(sp)), factor(by, levels = unique(by))),
                    function(j) rowSums(sp[, j, drop = FALSE]), numeric(nrow(sp)))
  bare <- function(m) matrix(as.vector(m), nrow(m))
  got <- activity_pool(sp, by)
  expect_equal(bare(got), bare(general))
  sparse <- as(as(as(sp, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  expect_equal(bare(activity_pool(sparse, by)), bare(general))
  # overlapping units, which neighbourhoods need
  ov <- list(a = 1:10L, b = 5:15L, c = 1:120L)
  expect_equal(unname(activity_pool(sp, ov)[, "b"]), unname(rowSums(sp[, 5:15])))
})

test_that("activity_reproducibility reports the spread over several seeds", {
  ch <- activity_chain(sim)
  one <- activity_reproducibility(ch$geometry, sim$meta$study, variance = ch$gv,
                                  projector = ch$proj, k = 3L, n_run = 4L, seed = 1L,
                                  min_units = 40L, threads = 2L, verbose = FALSE)
  many <- activity_reproducibility(ch$geometry, sim$meta$study, variance = ch$gv,
                                   projector = ch$proj, k = 3L, n_run = 4L, seed = 1:3,
                                   min_units = 40L, threads = 2L, verbose = FALSE)
  expect_identical(one$summary$seeds, c(1L, 1L))
  expect_identical(many$summary$seeds, c(3L, 3L))
  expect_equal(one$summary$min_r, one$summary$max_r)
  expect_lte(many$summary$min_r[1], many$summary$median_r[1])
  expect_gte(many$summary$max_r[1], many$summary$median_r[1])
  expect_identical(sort(unique(many$per_pattern$seed)), 1:3)
  expect_gt(many$summary$margin[1], 0)
})

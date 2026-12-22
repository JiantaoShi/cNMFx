# Separating what a panel's own geometry produces from what the data adds,
# and turning what is left into axes.

#' Separate the data from the panel's own geometry
#'
#' Finds the directions along which panel scores vary more than the panel
#' itself would make them vary, and returns the scores in a space where
#' independent gene noise is isotropic.
#'
#' The features of a panel share genes, so the operator of
#' [activity_projector()] turns independent gene noise into strongly patterned
#' scores. With gene variances `v` that covariance is exactly
#' `Sigma_G = M diag(v) M'`, and it can be concentrated enough to dominate
#' anything found in the scores directly: on a panel of 1170 secreted protein
#' signatures it held the equivalent of 6 independent directions out of 1170,
#' and factorizing the raw scores recovered it rather than any biology.
#'
#' The remedy is to measure the observed covariance against that null rather
#' than on its own, by solving the generalized eigenproblem
#' `Sigma_O u = mu Sigma_G u`. A direction with `mu = 1` carries exactly the
#' variance that gene noise would give it. Directions with `mu` at or above
#' `mu_min` are kept. In the space they span the null covariance is the
#' identity, so two directions being uncorrelated there means uncorrelated
#' after the geometry is accounted for, and noise alone cannot correlate them.
#'
#' Give `x` as residuals from [activity_residuals()]. Sample identity in
#' particular has to be removed first, or the leading directions will be
#' differences between slides.
#'
#' The sign of a direction is fixed so that its largest loading is positive.
#' An eigenvector is otherwise defined only up to its sign, which a different
#' matrix library can return the other way round, and everything after this
#' would change with it.
#'
#' @param x Panel scores, features x units, usually residuals from
#'   [activity_residuals()].
#' @param projector The [activity_projector()] used to make them.
#' @param variance Gene variances from [activity_variance()], or a named
#'   vector.
#' @param mu_min Keep directions whose generalized eigenvalue is at least this.
#'   1 is the level of pure gene noise.
#' @param q Keep this many directions instead, ignoring `mu_min`.
#' @param min_q,max_q Bounds applied to the number chosen by `mu_min`.
#' @param trace_keep Fraction of the trace of the null covariance to keep when
#'   whitening. The rest is numerical noise.
#' @param verbose Print progress?
#' @return An object of class `activity_geometry`: a list with the decorrelated
#'   scores (`z`, directions x units), the map from features to directions
#'   (`forward`), the loadings of the directions over the features (`loading`),
#'   the map straight from genes to directions (`map`), the generalized
#'   eigenvalues (`mu`), and diagnostics.
#' @seealso [activity_patterns()], [activity_reproducibility()], [activity_axes()]
#' @export
activity_geometry <- function(x, projector, variance, mu_min = 2, q = NULL,
                              min_q = 20L, max_q = 200L, trace_keep = 0.999, verbose = TRUE) {
  if (!inherits(projector, "activity_projector"))
    stop("`projector` must come from activity_projector()", call. = FALSE)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.numeric(x) || is.null(dim(x))) stop("`x` must be a numeric matrix of features x units", call. = FALSE)
  m <- projector$m
  if (nrow(x) != nrow(m))
    stop("`x` has ", nrow(x), " features but the projector has ", nrow(m), call. = FALSE)
  if (!is.null(rownames(x)) && !identical(rownames(x), rownames(m)))
    stop("the features of `x` are not those of the projector, or not in the same order", call. = FALSE)
  if (ncol(x) < 3L) stop("`x` needs at least 3 units", call. = FALSE)
  trace_keep <- check_number(trace_keep, "trace_keep")
  v <- match_variance(variance, colnames(m))

  sig_g <- m %*% (v * t(m))
  sig_o <- tcrossprod(x) / (ncol(x) - 1)
  tr <- sum(diag(sig_o)) / sum(diag(sig_g))

  eg <- eigen(sig_g, symmetric = TRUE)
  val <- pmax(eg$values, 0)
  if (sum(val) <= 0) stop("the null covariance is zero; check `variance`", call. = FALSE)
  p <- which(cumsum(val) / sum(val) >= trace_keep)[1L]
  if (is.na(p)) p <- length(val)
  p <- max(p, 1L)
  if (val[p] <= 0) p <- max(sum(val > 0), 1L)
  wg <- eg$vectors[, seq_len(p), drop = FALSE] *
    rep(1 / sqrt(val[seq_len(p)]), each = nrow(m))

  es <- eigen(crossprod(wg, sig_o) %*% wg, symmetric = TRUE)
  mu <- es$values
  if (is.null(q)) {
    q <- min(max(sum(mu >= mu_min), check_count(min_q, "min_q")), check_count(max_q, "max_q"), length(mu))
  } else {
    q <- min(check_count(q, "q"), length(mu))
  }
  vs <- es$vectors[, seq_len(q), drop = FALSE]
  forward <- wg %*% vs
  loading <- eg$vectors[, seq_len(p), drop = FALSE] %*% (sqrt(val[seq_len(p)]) * vs)
  # An eigenvector is only defined up to its sign, and a different matrix
  # library can return the other one. Everything downstream would then change:
  # the positive and negative parts of a flipped direction swap rows of the
  # matrix activity_patterns() factorizes, so the same seed starts elsewhere.
  # Fix the sign here: the largest loading of a direction is positive. Turning
  # the direction, its loadings, its scores and its map over together leaves
  # B'T = I and the whitening exactly as they were.
  sgn <- apply(loading, 2L, function(u) if (u[which.max(abs(u))] < 0) -1 else 1)
  forward <- forward * rep(sgn, each = nrow(forward))
  loading <- loading * rep(sgn, each = nrow(loading))
  nm <- paste0("D", seq_len(q))
  dimnames(forward) <- dimnames(loading) <- list(rownames(m), nm)
  z <- crossprod(forward, x)
  rownames(z) <- nm

  chk <- crossprod(forward, sig_g) %*% forward
  err <- max(abs(chk - diag(diag(chk), q)))
  say(verbose, "trace ratio ", signif(tr, 4), "; ", sum(mu >= mu_min), " directions at mu >= ", mu_min,
      ", keeping ", q, " that carry ", signif(sum(mu[seq_len(q)]) / sum(mu), 3), " of the residual variance")
  if (err > 1e-6) warning("the null is not diagonal in the new space (largest off-diagonal ", signif(err, 2),
                          "); lower `trace_keep`", call. = FALSE)
  structure(list(z = z, forward = forward, loading = loading, map = crossprod(forward, m),
                 mu = mu, q = q, mu_min = mu_min, trace_ratio = tr,
                 variance_kept = sum(mu[seq_len(q)]) / sum(mu),
                 participation = sum(val)^2 / sum(val^2), whitening_error = err,
                 features = rownames(m), genes = colnames(m), units = colnames(x)),
            class = "activity_geometry")
}

#' @export
print.activity_geometry <- function(x, ...) {
  cat(sprintf("activity geometry: %d directions of %d features over %d units\n",
              x$q, length(x$features), ncol(x$z)))
  cat(sprintf("  trace ratio %.3g, mu of the first %.4g, %d directions at mu >= %g\n",
              x$trace_ratio, x$mu[1], sum(x$mu >= x$mu_min), x$mu_min))
  cat(sprintf("  they carry %.1f%% of the residual variance; the null spans %.3g directions\n",
              100 * x$variance_kept, x$participation))
  invisible(x)
}


#' Find patterns in the decorrelated scores
#'
#' Factorizes the decorrelated scores into `k` patterns by consensus
#' non-negative matrix factorization, repeated from different random starts.
#'
#' The scores are signed, which non-negative factorization cannot take, so the
#' positive and negative parts are stacked into one non-negative matrix and the
#' two halves of each resulting pattern are subtracted again. Patterns of all
#' the restarts are then grouped and averaged.
#'
#' Each restart gets its own seed, derived from `seed`. Note that
#' [nmf_cd()] takes its randomness from its `seed` argument and not from R, so
#' calling `set.seed()` before it does nothing.
#'
#' @param x An [activity_geometry()] object, or a matrix of directions x units.
#' @param k Number of patterns.
#' @param n_run Random starts.
#' @param seed Seed the restart seeds are drawn from.
#' @param method How the restarts are combined: `"hclust"` averages groups from
#'   average linkage on correlation distance, `"kmeans"` uses the clustering of
#'   [cnmf_consensus()].
#' @param max_iter Largest number of passes per start.
#' @param threads Number of threads; one restart per thread.
#' @param verbose Print progress?
#' @return An object of class `activity_patterns`: a list with the patterns
#'   (`w`, directions x k), their scores over the units (`h`, k x units, scaled
#'   to unit variance), and the settings.
#' @seealso [activity_reproducibility()], [activity_axes()]
#' @export
activity_patterns <- function(x, k = 10L, n_run = 30L, seed = 1L,
                              method = c("hclust", "kmeans"), max_iter = 300L,
                              threads = cnmf_threads(), verbose = TRUE) {
  method <- match.arg(method)
  z <- as_direction_matrix(x)
  k <- check_count(k, "k", 2L)
  n_run <- check_count(n_run, "n_run")
  threads <- check_count(threads, "threads")
  if (k > nrow(z)) stop("`k` is larger than the ", nrow(z), " directions available", call. = FALSE)
  w <- consensus_patterns(z, k, n_run, seed, method, max_iter, threads, verbose)
  rownames(w) <- rownames(z)
  colnames(w) <- paste0("L", seq_len(k))
  h <- crossprod(w, z)
  h <- h / sqrt(rowSums(h^2) / ncol(h))
  structure(list(w = w, h = h, k = k, n_run = n_run, seed = seed, method = method),
            class = "activity_patterns")
}

as_direction_matrix <- function(x) {
  if (inherits(x, "activity_geometry")) return(x$z)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.numeric(x) || is.null(dim(x)))
    stop("`x` must come from activity_geometry(), or be a directions x units matrix", call. = FALSE)
  x
}

consensus_patterns <- function(z, k, n_run, seed, method, max_iter, threads, verbose) {
  y <- rbind(pmax(z, 0), pmax(-z, 0))
  seeds <- as.integer(.Call(C_seeds, check_count(seed, "seed", 0L), n_run))
  if (n_run < 2L) stop("at least 2 starts are needed", call. = FALSE)
  say(verbose, "fitting ", n_run, " starts of k = ", k, " on ", min(n_run, threads), " threads")
  # Pack one matrix for all starts. Keep only the direction weights.
  X <- as(as(as(y, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  if (!length(X@x) || !all(is.finite(X@x)))
    stop("the directions must be finite and not all zero", call. = FALSE)
  all <- run_nmf(X, k, seeds, 1L, 1e-4, max_iter, 0, 0, FALSE, threads, FALSE)$H
  dim(all) <- c(nrow(y), k * n_run)
  all <- all[seq_len(nrow(z)), , drop = FALSE] - all[-seq_len(nrow(z)), , drop = FALSE]
  keep <- colSums(abs(all)) > 0
  all <- all[, keep, drop = FALSE]
  if (ncol(all) < k) stop("only ", ncol(all), " non-empty patterns were found for k = ", k, call. = FALSE)
  if (method == "kmeans") {
    cl <- cluster_spectra(unit_columns(abs(all)), k, 20L, seed, threads)$cluster
  } else {
    d <- stats::as.dist(1 - stats::cor(all))
    if (anyNA(d)) stop("some patterns are constant, so they cannot be correlated", call. = FALSE)
    cl <- stats::cutree(stats::hclust(d, method = "average"), k = k)
  }
  vapply(seq_len(k), function(i) {
    j <- cl == i
    if (!any(j)) stop("grouping the starts left an empty pattern; use a smaller `k`", call. = FALSE)
    rowMeans(all[, j, drop = FALSE])
  }, numeric(nrow(all)))
}

#' @export
print.activity_patterns <- function(x, ...) {
  cat(sprintf("activity patterns: %d patterns over %d directions and %d units (%d starts, %s)\n",
              x$k, nrow(x$w), ncol(x$h), x$n_run, x$method))
  invisible(x)
}


#' Do the patterns come back in independent groups of data?
#'
#' Fits patterns inside each group on its own, then asks how well each pattern
#' of one group is matched by the patterns of the others. The same is done on
#' data that has the panel's geometry but no biology, which is the level a
#' result has to beat.
#'
#' Fitting the whole dataset and then checking it against the groups it was
#' fitted on would let one large group carry the answer, so the groups are kept
#' strictly apart. A group needs at least `min_units` units, by default five
#' per direction, which is why keeping more directions can leave fewer groups
#' usable; `q` in [activity_geometry()] trades the two against each other.
#'
#' The number this returns moves with the random starts. On one dataset of 3073
#' spatial tiles the median best match ran from 0.385 to 0.509 over
#' implementations that differed only in where the starts landed, while the
#' null stayed near 0.21 and the share matched in every other group did not
#' move at all. Give several `seed` values: each is fitted in turn and the
#' summary then carries the range as well, which is what should be reported.
#'
#' @param geometry An [activity_geometry()] object.
#' @param group The group of each unit, such as the study it came from.
#' @param variance Gene variances, for the null. Taken from `projector` when
#'   that was built with them.
#' @param projector The [activity_projector()] behind `geometry`, needed for
#'   the null.
#' @param k,n_run,method,max_iter,threads Passed to [activity_patterns()].
#' @param seed One seed, or several. With several the whole comparison is
#'   repeated for each and the summary carries the spread.
#' @param match_r A pattern counts as matched at this correlation or above.
#' @param min_units Smallest group that is fitted. Five per direction by
#'   default.
#' @param null Fit the geometry null as well?
#' @param verbose Print progress?
#' @return An object of class `activity_reproducibility`: a list with a
#'   one-row-per-arm `summary`, the per-pattern results, and the patterns of
#'   each group.
#' @seealso [activity_geometry()], [activity_axes()]
#' @export
activity_reproducibility <- function(geometry, group, variance, projector, k = 10L, n_run = 30L,
                                     seed = 1L, method = c("hclust", "kmeans"), max_iter = 300L,
                                     match_r = 0.6, min_units = NULL, null = TRUE,
                                     threads = cnmf_threads(), verbose = TRUE) {
  method <- match.arg(method)
  if (!inherits(geometry, "activity_geometry")) stop("`geometry` must come from activity_geometry()", call. = FALSE)
  if (!inherits(projector, "activity_projector")) stop("`projector` must come from activity_projector()", call. = FALSE)
  match_r <- check_number(match_r, "match_r")
  group <- as.character(group)
  if (length(group) != ncol(geometry$z)) stop("`group` must have one value per unit", call. = FALSE)
  if (is.null(min_units)) min_units <- 5L * geometry$q
  min_units <- check_count(min_units, "min_units")
  tab <- sort(table(group), decreasing = TRUE)
  use <- names(tab)[tab >= min_units]
  say(verbose, length(use), " of ", length(tab), " groups have at least ", min_units, " units")
  if (length(use) < 2L)
    stop("fewer than 2 groups reach ", min_units, " units; keep fewer directions with `q`, ",
         "lower `min_units`, or add data", call. = FALSE)

  fit <- function(zl, lab, sd) {
    out <- lapply(use, function(g) {
      say(verbose, lab, " (seed ", sd, "): ", g, " (", sum(group == g), " units)")
      try(activity_patterns(zl[, group == g, drop = FALSE], k = k, n_run = n_run, seed = sd,
                            method = method, max_iter = max_iter, threads = threads, verbose = FALSE)$w,
          silent = TRUE)
    })
    names(out) <- use
    out[!vapply(out, function(o) inherits(o, "try-error"), NA)]
  }
  if (!is.numeric(seed) || !length(seed) || anyNA(seed))
    stop("`seed` must be one or more numbers", call. = FALSE)
  v <- if (null) match_variance(variance, geometry$genes) else NULL

  once <- function(sd) {
    arms <- list(observed = fit(geometry$z, "observed", sd))
    if (length(arms$observed) < 2L)
      stop("patterns could be fitted in fewer than 2 groups", call. = FALSE)
    if (null) {
      e <- matrix(stats::rnorm(length(v) * ncol(geometry$z), sd = sqrt(v)), length(v))
      rownames(e) <- geometry$genes
      arms$null <- fit(geometry$map %*% e, "geometry null", sd)
    }
    per <- do.call(rbind, lapply(names(arms), function(a) {
      x <- cross_match(arms[[a]], match_r)
      if (nrow(x)) {
        x$arm <- a
        x$seed <- sd
      }
      x
    }))
    list(arms = arms, per = per)
  }
  runs <- lapply(seed, once)
  per <- do.call(rbind, lapply(runs, `[[`, "per"))
  arm_names <- names(runs[[1L]]$arms)
  summary <- do.call(rbind, lapply(arm_names, function(a) {
    byseed <- do.call(rbind, lapply(seed, function(sd) {
      x <- per[per$arm == a & per$seed == sd, , drop = FALSE]
      data.frame(median_r = stats::median(x$median_r),
                 matched_all = 100 * mean(x$n_matched == x$n_tested))
    }))
    data.frame(arm = a, seeds = length(seed), groups = length(runs[[1L]]$arms[[a]]),
               patterns = sum(per$arm == a) / length(seed),
               median_r = stats::median(byseed$median_r),
               min_r = min(byseed$median_r), max_r = max(byseed$median_r),
               matched_all = stats::median(byseed$matched_all))
  }))
  if (null && nrow(summary) == 2L)
    summary$margin <- c(summary$median_r[1] - summary$median_r[2], NA_real_)
  structure(list(summary = summary, per_pattern = per, patterns = runs[[1L]]$arms,
                 groups = use, min_units = min_units, match_r = match_r, seed = seed),
            class = "activity_reproducibility")
}

# Best absolute correlation of each pattern of one group against every other
cross_match <- function(wl, match_r) {
  if (length(wl) < 2L) return(data.frame())
  do.call(rbind, lapply(names(wl), function(a) {
    other <- setdiff(names(wl), a)
    do.call(rbind, lapply(seq_len(ncol(wl[[a]])), function(i) {
      r <- vapply(other, function(b) max(abs(stats::cor(wl[[a]][, i], wl[[b]]))), 0)
      data.frame(group = a, pattern = paste0(a, "|P", i), median_r = stats::median(r),
                 n_matched = sum(r >= match_r), n_tested = length(r))
    }))
  }))
}

#' @export
print.activity_reproducibility <- function(x, ...) {
  cat("activity reproducibility over", length(x$groups), "groups,", length(x$seed),
      "seed(s), match at r >=", x$match_r, "\n")
  s <- x$summary
  for (i in seq_len(nrow(s)))
    cat(sprintf("  %-14s median best r %.3f%s, %2.0f%% matched in every other group\n",
                s$arm[i], s$median_r[i],
                if (s$seeds[i] > 1L) sprintf(" (%.3f to %.3f)", s$min_r[i], s$max_r[i]) else "",
                s$matched_all[i]))
  if ("margin" %in% names(s) && !is.na(s$margin[1]))
    cat(sprintf("  margin over the geometry null: %.3f\n", s$margin[1]))
  invisible(x)
}


#' Turn patterns into axes that can be read and reused
#'
#' Gives each pattern its loadings over the panel features, drops the mirror of
#' any pair that describes the two sides of one contrast, screens for an
#' artefact that de-geometry does not remove, and builds the map that scores
#' the axes straight from counts in other data.
#'
#' Two patterns that are strongly anti-correlated are the two sides of the same
#' contrast and are not independent findings; the one whose unit scores vary
#' more is kept. Standard deviations tied within a relative tolerance of
#' 1e-8 favor the earlier pattern in the input order. This matters when
#' centering and RMS normalization give all patterns the same spread.
#'
#' Removing the covariance that the panel induces does not remove every
#' consequence of its features having different lengths, because a long feature
#' produces a large loading for the same change in expression. Each axis is
#' therefore screened by where its leading features rank by length, rank 1
#' being the longest. Over four cancer types, axes that held up had median
#' ranks between 463 and 997 of 1170 with at most two features in the top 50,
#' while one axis led by pancreatic enzymes in brain tissue had a median rank
#' of 63 with five in the top 50.
#'
#' @param patterns An [activity_patterns()] object.
#' @param geometry The [activity_geometry()] the patterns were fitted in.
#' @param panel The [activity_panel()] used, for the feature lengths. Taken
#'   from `projector` when that is given instead.
#' @param projector Optional [activity_projector()], an alternative to `panel`.
#' @param mirror Collapse pairs of patterns correlated at or below this.
#'   `NA` keeps them all.
#' @param n_top Leading features per axis used for the artefact screen and
#'   reported in `top`.
#' @param flag_quantile,flag_top An axis is flagged when the median rank of its
#'   leading features falls in the shortest `flag_quantile` of the panel by
#'   rank, or at least `flag_top` of them are among that same longest fraction.
#'   The defaults sit between what held up over four cancer types and the one
#'   axis that did not.
#' @param verbose Print progress?
#' @return An object of class `activity_axes`: a list with the loadings over
#'   the features (`loading`), the unit scores (`score`), the map from genes to
#'   axes (`map`), the artefact screen (`length_rank`), the leading features
#'   (`top`) and the mirrored pairs that were collapsed (`mirrors`).
#' @seealso [activity_patterns()], [predict.activity_axes()]
#' @export
activity_axes <- function(patterns, geometry, panel = NULL, projector = NULL, mirror = -0.5,
                          n_top = 12L, flag_quantile = 0.15, flag_top = 3L, verbose = TRUE) {
  if (!inherits(patterns, "activity_patterns")) stop("`patterns` must come from activity_patterns()", call. = FALSE)
  if (!inherits(geometry, "activity_geometry")) stop("`geometry` must come from activity_geometry()", call. = FALSE)
  if (nrow(patterns$w) != geometry$q)
    stop("`patterns` has ", nrow(patterns$w), " directions but `geometry` has ", geometry$q, call. = FALSE)
  if (is.null(panel) && inherits(projector, "activity_projector")) panel <- projector$panel
  n_top <- check_count(n_top, "n_top", 1L)

  loading <- geometry$loading %*% patterns$w
  score <- patterns$h
  mirrors <- NULL
  if (!is.na(mirror)) {
    r <- stats::cor(loading)
    spread <- apply(score, 1L, stats::sd)
    drop <- character(0)
    pairs <- which(r <= mirror & upper.tri(r), arr.ind = TRUE)
    if (nrow(pairs)) {
      pairs <- pairs[order(r[pairs]), , drop = FALSE]
      for (i in seq_len(nrow(pairs))) {
        a <- colnames(loading)[pairs[i, 1]]
        b <- colnames(loading)[pairs[i, 2]]
        if (a %in% drop || b %in% drop) next
        # Centered, RMS-normalized scores have equal SD up to roundoff.
        tol <- 1e-8 * max(spread[a], spread[b])
        lose <- if (spread[a] >= spread[b] - tol) b else a
        drop <- c(drop, lose)
        mirrors <- rbind(mirrors, data.frame(kept = setdiff(c(a, b), lose), dropped = lose,
                                             r = r[pairs[i, 1], pairs[i, 2]]))
      }
    }
    if (length(drop)) {
      say(verbose, "collapsed ", length(drop), " mirrored pattern(s): ", paste(drop, collapse = ", "))
      keep <- setdiff(colnames(loading), drop)
      loading <- loading[, keep, drop = FALSE]
      score <- score[keep, , drop = FALSE]
      patterns$w <- patterns$w[, keep, drop = FALSE]
    }
  }

  top <- lapply(colnames(loading), function(a) {
    o <- order(abs(loading[, a]), decreasing = TRUE)[seq_len(min(n_top, nrow(loading)))]
    data.frame(axis = a, feature = rownames(loading)[o], loading = loading[o, a])
  })
  names(top) <- colnames(loading)

  rank_tab <- NULL
  if (!is.null(panel)) {
    if (!inherits(panel, "activity_panel")) panel <- as_activity_panel(panel)
    len <- panel$length
    if (!all(rownames(loading) %in% names(len))) {
      warning("the panel does not hold every feature of the axes; the length screen was skipped", call. = FALSE)
    } else {
      flag_quantile <- check_number(flag_quantile, "flag_quantile")
      rk <- rank(-len, ties.method = "min")
      nf <- length(len)
      cut <- max(1L, ceiling(flag_quantile * nf / 3))  # the longest third of the flagged band
      rank_tab <- do.call(rbind, lapply(colnames(loading), function(a) {
        r <- rk[top[[a]]$feature]
        med <- stats::median(r)
        data.frame(axis = a, median_rank = med, median_quantile = med / nf,
                   in_longest = sum(r <= cut), longest_n = cut,
                   flagged = med / nf < flag_quantile || sum(r <= cut) >= flag_top)
      }))
      if (any(rank_tab$flagged))
        warning("axis ", paste(rank_tab$axis[rank_tab$flagged], collapse = ", "),
                " is led by unusually long panel features and may be an artefact rather than biology; ",
                "see the `length_rank` table", call. = FALSE)
    }
  }
  sc <- sqrt(rowSums(crossprod(patterns$w, geometry$z)^2) / ncol(geometry$z))
  structure(list(loading = loading, score = score, w = patterns$w, scale = sc,
                 map = crossprod(patterns$w, geometry$map) / sc, length_rank = rank_tab,
                 top = top, mirrors = mirrors, axes = colnames(loading)),
            class = "activity_axes")
}

#' Score axes in other data
#'
#' An axis is a fixed linear map from gene space, so it can be scored in any
#' data on any unit, including single spots in data whose tiles it was found
#' in. The map runs straight from the reference ratio to the axis, so the panel
#' and the geometry do not have to be carried along, and it is on the same scale
#' as the `score` of [activity_axes()].
#'
#' It is only the map. Covariates are not removed, because a new unit has no
#' design to remove them with; on single spots in particular the depth and
#' quality of each spot still sit in the score. Where that matters, remove them
#' from the axis scores afterwards with [activity_residuals()], or build the
#' covariates of the new units with [activity_covariates()] and control for
#' them in whatever is asked of the scores.
#'
#' @param object An [activity_axes()] object.
#' @param x Reference ratios from [activity_ratio()], genes x units, or raw
#'   counts when `reference` is given.
#' @param reference An [activity_reference()] object, when `x` holds counts.
#' @param group Passed to [activity_ratio()].
#' @param verbose Print progress?
#' @param ... Ignored.
#' @return A matrix of axes x units.
#' @export
predict.activity_axes <- function(object, x, reference = NULL, group = NULL, verbose = TRUE, ...) {
  if (!is.null(reference)) x <- activity_ratio(x, reference, group = group, verbose = verbose)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.numeric(x) || is.null(rownames(x)))
    stop("`x` must be a numeric matrix with gene names as row names", call. = FALSE)
  a <- object$map
  have <- intersect(colnames(a), rownames(x))
  if (!length(have)) stop("`x` shares no genes with the axes", call. = FALSE)
  if (length(have) < ncol(a) / 2)
    warning("fewer than half of the genes behind the axes are in `x`", call. = FALSE)
  say(verbose, "scoring ", nrow(a), " axes over ", ncol(x), " units from ", length(have), " genes")
  a[, have, drop = FALSE] %*% x[have, , drop = FALSE]
}

#' @export
print.activity_axes <- function(x, ...) {
  cat(sprintf("activity axes: %d axes over %d features and %d units\n",
              length(x$axes), nrow(x$loading), ncol(x$score)))
  if (!is.null(x$mirrors)) cat("  collapsed mirrors:", nrow(x$mirrors), "\n")
  if (!is.null(x$length_rank) && any(x$length_rank$flagged))
    cat("  flagged as possible artefacts:", paste(x$length_rank$axis[x$length_rank$flagged], collapse = ", "), "\n")
  for (a in utils::head(x$axes, 5L))
    cat("  ", a, ": ", paste(utils::head(x$top[[a]]$feature, 6L), collapse = ", "), "\n", sep = "")
  if (length(x$axes) > 5L) cat("  ...\n")
  invisible(x)
}

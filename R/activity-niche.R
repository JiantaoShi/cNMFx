#' A niche defined by a marker panel, and what else lies inside it
#'
#' Marks the places where a set of marker genes is densest, grows them into
#' foci, and asks which other panels read higher inside those foci than
#' outside them.
#'
#' The arithmetic is a mean difference, and marking a region by a marker score
#' and testing what else is enriched in it has been standard in spatial
#' transcriptomics for years. What this function adds is the bookkeeping that
#' such a reading needs before it can carry a claim, because each of the five
#' checks below has, on real data, turned a published-looking result into an
#' artefact of the reading:
#'
#' \describe{
#'   \item{Held-out panels}{A gene that helps define the mask cannot also be
#'     read out of it, or the contrast partly measures its own threshold. Any
#'     overlap is an error unless `allow_shared` is set, and the shared genes
#'     are named either way.}
#'   \item{A positive control}{A reading that has never been shown to detect
#'     the thing it reports is not evidence of absence. Pass `positive` to run
#'     the identical code path, null included, on a tissue whose answer is
#'     known. The control has to clear the same null at `alpha`, since the
#'     largest of several single-focus differences is positive more often than
#'     not by construction and a positive number alone proves nothing. Without
#'     a control the result records `power$checked = FALSE` and says so when
#'     printed.}
#'   \item{What kind of mask it is}{Selecting on the abundance of a lineage
#'     finds where that lineage is densest, which need not be where its
#'     interesting substructure sits. `reference` builds a second mask the same
#'     way and reports how much of it falls inside the first, against what the
#'     first mask's own size would give by chance. A ratio near or below one
#'     means the mask is not selecting that compartment, whatever its markers
#'     say.}
#'   \item{Both arms of the composition control}{Residualising the scores on
#'     compartment shares answers a different question: activity per unit of
#'     composition, not amount. Where a compartment saturates a share, the
#'     control subtracts the signal along with it, and the two arms can differ
#'     in sign. Both are always reported, and neither is interpretable alone.}
#'   \item{A per-focus statistic}{An existence claim is not answered by a mean
#'     over every focus. One reacting focus among twenty contributes a
#'     twentieth of a pooled mean, so the test statistic is the largest
#'     single-focus difference, and the pooled mean is reported beside it.}
#' }
#'
#' The null is a surrogate of the mask-defining score with the same marginal
#' distribution and the same spatial correlation, thresholded and grown into
#' foci by the same rule, so the replicate has foci of comparable size and
#' shape somewhere else. A rigid shift of the mask will not do, for the reason
#' given in [activity_field()]: on a Visium lattice half of all offsets match
#' no point at all.
#'
#' @param x Features by points: a matrix or sparse `Matrix` of values to read,
#'   log-normalised expression or programme activity, with feature names.
#' @param mask Features whose mean score defines the niche, or a logical
#'   vector of points giving a mask that is already built.
#' @param panels Named list of feature sets to read out of the niche. A single
#'   character vector is taken as one panel.
#' @param coords Two columns of coordinates, one row per point.
#' @param covariates Points by covariates, usually from
#'   [activity_covariates()]. Given, the scores are also read with those held
#'   fixed, and both arms are returned.
#' @param reference Named list of feature sets, each defining a compartment the
#'   mask is diagnosed against; see the third check above.
#' @param positive A tissue whose answer is known, as a list with `x`,
#'   `coords`, optionally `covariates`, and `expect`, the name of the panel
#'   that must be detected there. `mask` and `panels` are reused, so the
#'   control goes through the identical code path, and it is tested against
#'   the same null, which costs another `replicates` surrogates.
#' @param alpha The level the positive control has to clear.
#' @param quantile Quantile of the mask score above which a point is in.
#' @param adjacency Radius within which two points are neighbours, for growing
#'   foci. `NULL` takes the first ring of the lattice, as [activity_gradient()]
#'   does.
#' @param min_focus Smallest focus to keep, in points.
#' @param replicates Surrogates of the mask score for the null. `0` skips the
#'   test and returns the differences alone.
#' @param allow_shared Allow genes that define the mask to be read out of it.
#' @param seed Seed for the surrogates. `NULL` leaves the stream alone.
#' @param verbose Print progress?
#' @return An object of class `activity_niche`. Its `panels` table gives, per
#'   panel, the pooled difference `diff`, the largest single-focus difference
#'   `focus_best` with the focus `focus` that carries it, how many foci read
#'   positive at all in `focus_inward`, and a p from the surrogate null for
#'   each of the two statistics, since they answer different claims; with
#'   `covariates`, the same differences again with composition held fixed.
#' @seealso [activity_field()], [activity_covariates()]
#' @examples
#' set.seed(1)
#' g <- expand.grid(x = 1:30, y = 1:30)
#' hot <- with(g, (x - 10)^2 + (y - 10)^2 < 16 | (x - 22)^2 + (y - 22)^2 < 16)
#' m <- matrix(rnorm(6 * nrow(g)), nrow = 6,
#'             dimnames = list(c("M1", "M2", "P1", "P2", "Q1", "Q2"), NULL))
#' m[1:2, hot] <- m[1:2, hot] + 3      # the markers that define the niche
#' m[3:4, hot] <- m[3:4, hot] + 1      # a panel that is really in it
#' niche <- activity_niche(m, mask = c("M1", "M2"),
#'                         panels = list(inside = c("P1", "P2"),
#'                                       elsewhere = c("Q1", "Q2")),
#'                         coords = g, replicates = 20, min_focus = 5)
#' niche
#' @export
activity_niche <- function(x, mask, panels, coords, covariates = NULL,
                           reference = NULL, positive = NULL,
                           quantile = 0.9, adjacency = NULL, min_focus = 10L,
                           replicates = 200L, alpha = 0.05, allow_shared = FALSE,
                           seed = 1L, verbose = TRUE) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.null(rownames(x))) stop("`x` needs feature names as row names", call. = FALSE)
  xy <- as_coords(coords)
  n <- ncol(x)
  if (nrow(xy) != n) stop("`coords` must have one row per column of `x`", call. = FALSE)
  if (is.character(panels)) panels <- list(panel = panels)
  if (!is.list(panels) || !length(panels)) stop("`panels` must be a non-empty list", call. = FALSE)
  if (is.null(names(panels)) || any(!nzchar(names(panels))))
    stop("every panel needs a name", call. = FALSE)
  quantile <- check_number(quantile, "quantile")
  if (quantile <= 0 || quantile >= 1) stop("`quantile` must lie in (0, 1)", call. = FALSE)
  min_focus <- check_count(min_focus, "min_focus")
  replicates <- check_count(replicates, "replicates", min = 0L)
  alpha <- check_number(alpha, "alpha")
  if (!is.null(seed)) set.seed(seed)
  say <- function(...) if (verbose) message(...)

  # Check one: a gene that sets the threshold cannot be read against it.
  shared <- character(0)
  if (is.character(mask)) {
    shared <- intersect(mask, unique(unlist(panels, use.names = FALSE)))
    if (length(shared) && !allow_shared)
      stop("these features both define the mask and are read out of it: ",
           paste(shared, collapse = ", "),
           ". Drop them from the panels, or set `allow_shared = TRUE` to keep them.",
           call. = FALSE)
  }

  if (is.null(adjacency)) adjacency <- ring_distance(xy, NULL)
  adj <- .Call(C_field_neighbours, xy[, 1L], xy[, 2L], as.numeric(adjacency), 1L)
  if (adj[[1L]][n + 1L] == 0L)
    stop("no point has a neighbour within ", format(adjacency, digits = 3),
         "; is `adjacency` in the unit of `coords`?", call. = FALSE)
  graph <- niche_graph(adj)

  score <- if (is.character(mask)) niche_score(x, mask, "mask") else NULL
  lab <- if (is.null(score)) niche_label_given(mask, adj, min_focus, n)
         else niche_label(score, adj, quantile, min_focus)
  if (max(lab) == 0L)
    stop("the mask has no focus of ", min_focus, " points or more; lower `min_focus` ",
         "or `quantile`", call. = FALSE)
  say("mask: ", sum(lab > 0L), " of ", n, " points in ", max(lab), " foci")

  S <- niche_matrix(x, panels)
  arms <- niche_arms(S$score, covariates, n)
  obs <- lapply(arms, function(A) niche_stat(lab, A))

  # Check five: the null moves foci of the same size and shape elsewhere. Both
  # statistics get their own p, because they answer different claims: the
  # pooled mean asks whether the niche as a whole reads higher, the largest
  # single focus asks whether any one of them does.
  np <- ncol(S$score)
  p_pooled <- p_focus <- rep(NA_real_, np)
  if (replicates > 0L && !is.null(score)) {
    tgt <- niche_pair_cor(graph, score)
    hit_p <- hit_f <- integer(np)
    A <- arms[[1L]]
    for (r in seq_len(replicates)) {
      sl <- niche_label(niche_surrogate(graph, score, tgt), adj, quantile, min_focus)
      if (max(sl) == 0L) next
      nl <- niche_stat(sl, A)
      hit_p <- hit_p + (nl$pooled >= obs[[1L]]$pooled)
      hit_f <- hit_f + (nl$focus_best >= obs[[1L]]$focus_best)
    }
    p_pooled <- (1 + hit_p) / (1 + replicates)
    p_focus <- (1 + hit_f) / (1 + replicates)
    say("null: ", replicates, " surrogates of the mask score")
  }

  DF <- data.frame(panel = colnames(S$score), features = S$n,
                   diff = obs[[1L]]$pooled, p_diff = p_pooled,
                   focus_best = obs[[1L]]$focus_best, focus = obs[[1L]]$which,
                   focus_inward = obs[[1L]]$inward, p_focus = p_focus,
                   stringsAsFactors = FALSE)
  if (length(arms) > 1L) {
    DF$diff_controlled <- obs[[2L]]$pooled
    DF$focus_best_controlled <- obs[[2L]]$focus_best
    DF$focus_inward_controlled <- obs[[2L]]$inward
  }
  DF <- DF[order(-abs(DF$focus_best)), , drop = FALSE]
  rownames(DF) <- NULL

  # Check three: is this mask selecting the compartment it is supposed to?
  DIAG <- data.frame()
  if (!is.null(reference)) {
    if (is.character(reference)) reference <- list(reference = reference)
    DIAG <- do.call(rbind, lapply(names(reference), function(nm) {
      rs <- niche_score(x, reference[[nm]], nm)
      if (is.null(rs)) return(NULL)
      rl <- niche_label(rs, adj, quantile, min_focus)
      if (max(rl) == 0L) return(NULL)
      share <- mean((rl > 0L) & (lab > 0L)) / mean(rl > 0L)
      expected <- mean(lab > 0L)
      data.frame(reference = nm, points = sum(rl > 0L), share = share,
                 expected = expected, ratio = share / expected,
                 stringsAsFactors = FALSE)
    }))
    if (is.null(DIAG)) DIAG <- data.frame()
  }

  # Check two: the identical reading, on a tissue whose answer is known.
  POW <- list(checked = FALSE)
  if (!is.null(positive)) POW <- niche_power(positive, mask, panels, quantile,
                                             adjacency, min_focus, replicates, alpha,
                                             allow_shared, verbose)

  structure(list(
    panels = DF, diagnostic = DIAG, power = POW, shared = shared,
    mask = lab > 0L, focus = lab, n_foci = max(lab),
    n_points = n, mask_points = sum(lab > 0L),
    quantile = quantile, adjacency = adjacency, min_focus = min_focus,
    replicates = if (is.null(score)) 0L else replicates, alpha = alpha,
    controlled = length(arms) > 1L),
    class = "activity_niche")
}

#' @export
print.activity_niche <- function(x, ...) {
  cat("<activity_niche>", x$mask_points, "of", x$n_points, "points in",
      x$n_foci, "foci\n")
  d <- x$panels
  cat("  panels:", nrow(d), "; largest single focus",
      format(max(d$focus_best), digits = 3))
  if (any(is.finite(d$p_focus)))
    cat(" at p", format(min(d$p_focus, na.rm = TRUE), digits = 2))
  cat("\n")
  if (x$controlled)
    cat("  with composition held fixed:", sum(d$focus_best_controlled > 0), "of",
        nrow(d), "panels stay positive\n")
  else
    cat("  no composition control: these are amounts, not activity per unit of composition\n")
  if (nrow(x$diagnostic)) {
    y <- x$diagnostic
    cat("  mask against a reference compartment:\n")
    for (i in seq_len(nrow(y)))
      cat(sprintf("    %-18s %.3f of it inside, %.3f by size, ratio %.2f%s\n",
                  y$reference[i], y$share[i], y$expected[i], y$ratio[i],
                  if (y$ratio[i] < 1) "  (the mask avoids it)" else ""))
  }
  if (isTRUE(x$power$checked)) {
    cat("  positive control:", x$power$panel, "reads",
        format(x$power$diff, digits = 3))
    if (is.finite(x$power$p)) cat(" at p", format(x$power$p, digits = 2))
    cat(" where the answer is known;\n    ")
    cat(if (isTRUE(x$power$pass)) "the reading detects it\n"
        else if (is.na(x$power$pass))
          "NOT TESTED against a null, so this says nothing about the power\n"
        else "THE READING DOES NOT DETECT IT, so a negative here means nothing\n")
  } else
    cat("  no positive control: a panel that reads nothing here has not been shown",
        "to read anything anywhere\n")
  if (length(x$shared))
    cat("  warning: read out of their own mask:", paste(x$shared, collapse = ", "), "\n")
  invisible(x)
}

# ---- internals ----

# Mean of the features a set contributes, over every point.
niche_score <- function(x, genes, what) {
  g <- intersect(genes, rownames(x))
  if (!length(g)) {
    warning("none of the ", what, " features are in `x`", call. = FALSE)
    return(NULL)
  }
  v <- colMeans(as.matrix(x[g, , drop = FALSE]))
  v[!is.finite(v)] <- NA_real_
  v
}

# Points above the quantile, grown into foci over the adjacency graph, and
# relabelled 1..k so that a focus index means the same thing in every replicate.
niche_label <- function(score, adj, quantile, min_focus) {
  thr <- stats::quantile(score, quantile, na.rm = TRUE)
  inset <- is.finite(score) & score >= thr
  niche_components(inset, adj, min_focus)
}

niche_label_given <- function(mask, adj, min_focus, n) {
  if (length(mask) != n) stop("a logical `mask` must have one entry per point", call. = FALSE)
  inset <- as.logical(mask)
  inset[is.na(inset)] <- FALSE
  niche_components(inset, adj, min_focus)
}

niche_components <- function(inset, adj, min_focus) {
  lab <- .Call(C_field_components, adj[[1L]], adj[[2L]], inset)
  sz <- tabulate(lab[lab > 0L])
  keep <- which(sz >= min_focus)
  lab[!(lab %in% keep)] <- 0L
  if (length(keep)) lab[lab > 0L] <- match(lab[lab > 0L], keep)
  lab
}

# Every panel's score, as points by panels, with the features each one found.
niche_matrix <- function(x, panels) {
  sc <- lapply(names(panels), function(nm) niche_score(x, panels[[nm]], nm))
  nf <- vapply(names(panels), function(nm) length(intersect(panels[[nm]], rownames(x))), 0L)
  ok <- !vapply(sc, is.null, TRUE)
  if (!any(ok)) stop("none of the panels share a feature with `x`", call. = FALSE)
  m <- do.call(cbind, sc[ok])
  colnames(m) <- names(panels)[ok]
  list(score = m, n = unname(nf[ok]))
}

# One arm per reading: the scores as they are, and with the covariates held
# fixed. Both are standardised, so the two are on one scale and comparable.
niche_arms <- function(S, covariates, n) {
  z <- function(m) {
    m <- scale(m)
    m[!is.finite(m)] <- 0
    m
  }
  out <- list(raw = z(S))
  if (!is.null(covariates)) {
    C <- as.matrix(covariates)
    if (nrow(C) != n) stop("`covariates` must have one row per point", call. = FALSE)
    C <- C[, apply(C, 2L, function(v) stats::sd(v) > 0), drop = FALSE]
    if (!ncol(C)) stop("`covariates` has no column that varies", call. = FALSE)
    out$controlled <- z(qr.resid(qr(cbind(1, C)), S))
  }
  out
}

# Inside minus outside, pooled over the mask and at its best single focus.
niche_stat <- function(lab, S) {
  out <- lab == 0L
  k <- max(lab)
  if (!any(out) || k == 0L)
    return(list(pooled = rep(NA_real_, ncol(S)), focus_best = rep(NA_real_, ncol(S)),
                inward = rep(NA_integer_, ncol(S)), which = rep(NA_integer_, ncol(S))))
  mo <- colMeans(S[out, , drop = FALSE])
  best <- rep(-Inf, ncol(S))
  which_f <- integer(ncol(S))
  inward <- integer(ncol(S))
  for (f in seq_len(k)) {
    d <- colMeans(S[lab == f, , drop = FALSE]) - mo
    take <- d > best
    which_f[take] <- f
    best <- pmax(best, d)
    inward <- inward + (d > 0)
  }
  list(pooled = colMeans(S[!out, , drop = FALSE]) - mo, focus_best = best,
       inward = inward, which = which_f)
}

# The neighbour pairs of an adjacency graph, as the surrogate needs them.
niche_graph <- function(adj) {
  i <- rep(seq_len(length(adj[[1L]]) - 1L), diff(adj[[1L]]))
  j <- adj[[2L]] + 1L
  k <- i < j
  list(i = i, j = j, pi = i[k], pj = j[k], deg = diff(adj[[1L]]))
}

niche_pair_cor <- function(graph, v) {
  if (length(graph$pi) < 10L) return(0)
  r <- suppressWarnings(stats::cor(v[graph$pi], v[graph$pj], use = "complete.obs"))
  if (is.finite(r)) r else 0
}

# White noise smoothed over the graph until it carries the score's own spatial
# correlation, then the score's values put back by rank: foci of comparable
# size and shape, somewhere else. See field_surrogate() on why a rigid shift
# of a Visium lattice will not serve.
niche_surrogate <- function(graph, v, target, max_steps = 50L) {
  n <- length(v)
  z <- stats::rnorm(n)
  for (s in seq_len(max_steps)) {
    if (niche_pair_cor(graph, z) >= target) break
    nb <- numeric(n)
    sm <- rowsum(z[graph$j], graph$i, reorder = TRUE)
    nb[as.integer(rownames(sm))] <- sm[, 1L]
    nb <- nb / graph$deg
    nb[graph$deg == 0] <- z[graph$deg == 0]
    z <- (z + nb) / 2
  }
  sort(v)[rank(z, ties.method = "first")]
}

# The same reading on a tissue whose answer is known, through this same code.
niche_power <- function(positive, mask, panels, quantile, adjacency, min_focus,
                        replicates, alpha, allow_shared, verbose) {
  need <- c("x", "coords", "expect")
  if (!is.list(positive) || !all(need %in% names(positive)))
    stop("`positive` must be a list with ", paste(need, collapse = ", "), call. = FALSE)
  if (!positive$expect %in% names(panels))
    stop("`positive$expect` must name one of `panels`", call. = FALSE)
  if (verbose) message("positive control: expecting ", positive$expect, " to read positive")
  ctl <- activity_niche(positive$x, mask = mask, panels = panels,
                        coords = positive$coords, covariates = positive$covariates,
                        quantile = quantile, adjacency = adjacency,
                        min_focus = min_focus, replicates = replicates,
                        allow_shared = allow_shared, seed = NULL, verbose = FALSE)
  row <- ctl$panels[ctl$panels$panel == positive$expect, , drop = FALSE]
  if (!nrow(row)) return(list(checked = FALSE))
  pv <- row$p_focus[1L]
  list(checked = TRUE, panel = positive$expect, diff = row$focus_best[1L], p = pv,
       pass = if (!is.finite(pv)) NA else isTRUE(row$focus_best[1L] > 0 && pv <= alpha),
       niche = ctl)
}

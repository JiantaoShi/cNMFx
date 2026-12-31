# Local direction fields: at a given place, which way does an axis increase?

#' Local gradient operators for points in the plane
#'
#' Builds the kernel weighted plane fit at every point once, so that the
#' gradient of any score over those points is one pass over a stored sparsity
#' pattern rather than a fit per score.
#'
#' At each point the neighbours within `radius` are fitted by weighted least
#' squares of the score on `1`, `dx` and `dy`, with Gaussian weights of
#' bandwidth `bandwidth`. The two rows of the solve that give the slopes
#' depend on the coordinates alone, so they are computed once and reused: for
#' a score `z`, the gradient at point `i` is the dot product of those rows
#' with `z` over the neighbours of `i`. A point with fewer than
#' `min_neighbours` usable neighbours, or a singular fit, is left unfitted.
#'
#' `use` is what makes a held-out test possible. When it is given, only those
#' points contribute values, so a field built through the operators is a
#' function of that half of the data whatever score it is applied to, and the
#' other half is untouched and available to test against.
#'
#' The returned object also carries `variance`, the factor by which
#' independent unit noise on the scores inflates the variance of each slope.
#' A weighted mean of gradients with weights `a` then has slope variance
#' `sum(a^2) * variance`, which is what [activity_field()] uses for its
#' signal-to-noise ratio.
#'
#' @param coords Two columns of coordinates in the same unit, one row per
#'   point; a matrix or a data frame.
#' @param radius Neighbourhood radius, in the unit of `coords`.
#' @param bandwidth Gaussian kernel bandwidth. Half the radius by default.
#' @param use Logical vector marking the points that may contribute values.
#'   `NULL` uses all of them.
#' @param min_neighbours A point with fewer usable neighbours is not fitted.
#' @param adjacency Radius for the adjacency used to grow regions in
#'   [activity_field()], smaller than `radius`. `NULL` takes the median
#'   distance to the sixth nearest point and adds 5%, which is the first ring
#'   of a hexagonal or a square lattice and the six nearest cells of an
#'   irregular layout. The smallest distance between two points will not do:
#'   on the hexagonal lattice of a Visium slide it connects a spot to its two
#'   horizontal neighbours only, and regions come out as rows one spot thick.
#' @param threads Threads to use. `NULL` asks [cnmf_threads()].
#' @return An object of class `activity_gradient`.
#' @seealso [activity_field()]
#' @examples
#' g <- expand.grid(x = 1:20, y = 1:20)
#' op <- activity_gradient(g, radius = 3)
#' z <- 0.5 * g$x + rnorm(nrow(g), sd = 0.05)
#' grad <- activity_gradient_apply(op, z)
#' summary(grad$x[op$fitted])   # near 0.5
#' @export
activity_gradient <- function(coords, radius, bandwidth = radius / 2, use = NULL,
                              min_neighbours = 4L, adjacency = NULL, threads = NULL) {
  xy <- as_coords(coords)
  n <- nrow(xy)
  radius <- check_number(radius, "radius")
  bandwidth <- check_number(bandwidth, "bandwidth")
  if (radius <= 0 || bandwidth <= 0) stop("`radius` and `bandwidth` must be positive", call. = FALSE)
  if (!is.null(use)) {
    if (length(use) != n) stop("`use` must have one entry per point", call. = FALSE)
    use <- as.logical(use)
    if (anyNA(use)) stop("`use` must not be NA", call. = FALSE)
  }
  th <- as.integer(if (is.null(threads)) cnmf_threads() else threads)
  nb <- .Call(C_field_neighbours, xy[, 1L], xy[, 2L], radius, th)
  if (nb[[1L]][n + 1L] == 0L)
    stop("no point has a neighbour within ", radius, "; is `radius` in the unit of `coords`?", call. = FALSE)
  op <- .Call(C_field_operators, xy[, 1L], xy[, 2L], nb[[1L]], nb[[2L]],
              bandwidth, use, as.integer(min_neighbours), th)
  if (is.null(adjacency)) adjacency <- ring_distance(xy, nb)
  adj <- if (adjacency >= radius) nb else
    .Call(C_field_neighbours, xy[, 1L], xy[, 2L], as.numeric(adjacency), th)
  structure(list(coords = xy, ptr = nb[[1L]], idx = nb[[2L]], cx = op[[1L]], cy = op[[2L]],
                 variance = op[[3L]], fitted = op[[4L]], adj_ptr = adj[[1L]], adj_idx = adj[[2L]],
                 radius = radius, bandwidth = bandwidth, adjacency = adjacency,
                 used = if (is.null(use)) rep(TRUE, n) else use, threads = th),
            class = "activity_gradient")
}

#' Gradient of one or more scores
#'
#' @param gradient An [activity_gradient()].
#' @param z A numeric vector of one value per point, or a matrix with the
#'   points in rows.
#' @return A list with `x` and `y`, each shaped like `z`.
#' @seealso [activity_gradient()]
#' @export
activity_gradient_apply <- function(gradient, z) {
  if (!inherits(gradient, "activity_gradient"))
    stop("`gradient` must come from activity_gradient()", call. = FALSE)
  n <- nrow(gradient$coords)
  z <- if (is.null(dim(z))) matrix(as.numeric(z), n) else as.matrix(z)
  if (nrow(z) != n) stop("`z` must have one row per point", call. = FALSE)
  storage.mode(z) <- "double"
  g <- .Call(C_field_gradient, gradient$ptr, gradient$idx, gradient$cx, gradient$cy,
             z, gradient$threads)
  list(x = g[[1L]], y = g[[2L]])
}

#' @export
print.activity_gradient <- function(x, ...) {
  cat("<activity_gradient>", nrow(x$coords), "points, radius", x$radius,
      "bandwidth", x$bandwidth, "\n")
  cat("  fitted:", sum(x$fitted), "points;",
      format(mean(diff(x$ptr)), digits = 3), "neighbours each on average\n")
  if (!all(x$used)) cat("  values taken from", sum(x$used), "points\n")
  invisible(x)
}

#' Local direction field of an axis
#'
#' Asks which way an axis increases at a given place, and whether that
#' direction holds on tissue the field was not fitted on.
#'
#' Everything an axis analysis reports is otherwise scalar: where the axis is
#' high, whether two axes sit together. This adds the vector statement. The
#' members of an axis are the features that reach `member_frac` of its squared
#' loading, clamped to `member_range`, each multiplied by the sign of its own
#' loading. Signed members matter: an axis carries features on both sides, and
#' with non-negative members the two sides become two fields pointing opposite
#' ways instead of one.
#'
#' The field is the loading-weighted mean of the member gradients. Because the
#' gradient is linear, that equals the gradient of the single weighted member
#' score, so the field itself costs one pass however many members there are;
#' the per member gradients are computed only for the coherence statistic and
#' the member condition. A region is a connected set of at least `min_region`
#' points, on the adjacency of `gradient`, where the field's signal-to-noise
#' ratio reaches `snr_min`.
#'
#' The test is the part that makes a local direction credible. Points are split
#' into a discovery and a held-out half by nearest-neighbour pairing, so that
#' both halves cover the whole area at about half its density; the field is
#' built from the discovery half alone and frozen; and the frozen field is then
#' tested once on the held-out pairs inside each region, by regressing the
#' observed difference in score on the difference the field predicts. Pass
#' `gradient` built with `use` yourself to control the split, or leave it out
#' and the split is made here. The row scale of `x`, of `score` and of
#' `covariates` is fitted on the discovery half and applied to both, so no
#' held-out point takes part in its own standardisation. Before version 0.7.1
#' it was fitted on every point, which leaked the held-out half into the
#' discovery scores; it moves the held-out accuracy by about 0.001 in median
#' over a dozen Visium sections, but the half was then not strictly held out.
#'
#' Three nulls answer three different questions and are not interchangeable.
#' `surrogate_members` replaces each member's map by a surrogate of itself: its
#' own values, laid out so that the surrogate carries the member's own
#' correlation over the neighbour graph. Every member keeps its spatial
#' structure and only the agreement between them goes, which is the null for a
#' shared direction existing at all. A rigid shift of each member was used
#' before version 0.5.1 and is wrong on a Visium lattice, where only points
#' whose row and column share a parity exist: half of all offsets match no
#' point at all and the rest have to be filled, so the surrogate field is
#' flattened and finds no region whatever the data say. `shift_score` keeps the region and the field and runs the
#' held-out test against a permuted score: that is the null for the held-out
#' slope. `covariates`, when given, are differentiated by the same operators
#' and the angle between the field and their leading gradient is reported
#' against the same permutation; note that two unrelated directions in a plane
#' already have a mean absolute cosine of `2 / pi`, about 0.637, so that
#' baseline has to be quoted with the angle or a null result reads as a strong
#' alignment.
#'
#' @param x Feature scores, features x points, on the same points as
#'   `gradient` and already residualised on whatever covariates apply.
#' @param loading Loadings of the axes over the features: a matrix of
#'   features x axes, or an [activity_axes()] object.
#' @param gradient An [activity_gradient()] on the points of `x`. Built here
#'   from `coords` when not given.
#' @param coords Coordinates, used only when `gradient` is not given.
#' @param radius,bandwidth Passed to [activity_gradient()] when it is built here.
#' @param score Axis scores, axes x points. Taken as the loading-weighted sum
#'   of `x` when not given.
#' @param covariates Covariates to compare the field against, covariates x
#'   points, typically the compartment shares the scores were residualised on.
#' @param member_frac,member_range Members are the features reaching this
#'   share of the squared loading, clamped to this range.
#' @param snr_min Signal-to-noise ratio a point needs to join a region.
#' @param min_region Points a region needs.
#' @param min_slope Smallest `|slope|`, in score units per `slope_unit`, for a
#'   region to pass.
#' @param slope_unit Distance the slope is quoted per, in the unit of the
#'   coordinates.
#' @param min_pairs Held-out pairs a region needs to be tested.
#' @param pair_radius How far apart the two points of a held-out pair may be.
#'   `NULL` uses the radius of `gradient`, so that the test spans the same
#'   neighbourhood the field was fitted over. The adjacency, which is much
#'   smaller, grows the regions and is not used here.
#' @param nulls Which nulls to run: any of `"surrogate_members"`, `"shift_score"`
#'   and `"covariates"`, or `"none"`.
#' @param replicates Permutations per null.
#' @param coherence How a member is compared with the field it belongs to.
#'   `"leave_one_out"` rebuilds the field without that member first, which is
#'   the honest comparison; `"included"` compares with the whole field, as a
#'   member's own contribution then counts twice and the value is inflated,
#'   by more the fewer members there are.
#' @param seed Seed for the split and the permutations. `NULL` leaves the
#'   stream alone.
#' @param verbose Print progress?
#' @return An object of class `activity_field`: a list with one row per axis in
#'   `summary`, one row per region in `regions`, the per point fields in
#'   `field`, and the settings.
#' @seealso [activity_gradient()], [activity_axes()]
#' @export
activity_field <- function(x, loading, gradient = NULL, coords = NULL,
                           radius = NULL, bandwidth = NULL, score = NULL,
                           covariates = NULL, member_frac = 0.5,
                           member_range = c(5L, 25L), snr_min = 2,
                           min_region = 60L, min_slope = 0.05, slope_unit = 100,
                           min_pairs = 100L, pair_radius = NULL,
                           nulls = c("surrogate_members", "shift_score", "covariates"),
                           replicates = 10L, coherence = c("leave_one_out", "included"),
                           seed = 1L, verbose = TRUE) {
  coherence <- match.arg(coherence)
  if (inherits(loading, "activity_axes")) loading <- loading$loading
  loading <- as.matrix(loading)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.numeric(x) || is.null(dim(x))) stop("`x` must be a numeric matrix of features x points", call. = FALSE)
  if (is.null(rownames(x)) || is.null(rownames(loading)))
    stop("`x` and `loading` both need feature names", call. = FALSE)
  keep <- intersect(rownames(loading), rownames(x))
  if (length(keep) < member_range[1L])
    stop("only ", length(keep), " features are shared by `x` and `loading`", call. = FALSE)
  n <- ncol(x)
  nulls <- if (identical(nulls, "none")) character(0) else
    match.arg(nulls, c("surrogate_members", "shift_score", "covariates"), several.ok = TRUE)
  if (!is.null(seed)) set.seed(seed)

  if (is.null(gradient)) {
    if (is.null(coords)) stop("give `gradient`, or `coords` to build one from", call. = FALSE)
    xy <- as_coords(coords)
    if (nrow(xy) != n) stop("`coords` must have one row per point of `x`", call. = FALSE)
    if (is.null(radius)) radius <- 5 * nearest_distance(xy, NULL)
    if (is.null(bandwidth)) bandwidth <- radius / 2
    use <- field_split(xy, radius)   # nearest-neighbour pairing, half density each
    gradient <- activity_gradient(xy, radius = radius, bandwidth = bandwidth, use = use)
  } else if (!inherits(gradient, "activity_gradient")) {
    stop("`gradient` must come from activity_gradient()", call. = FALSE)
  }
  if (nrow(gradient$coords) != n)
    stop("`gradient` has ", nrow(gradient$coords), " points but `x` has ", n, call. = FALSE)
  D <- gradient$used
  H <- !D
  if (!any(H)) stop("`gradient` used every point, so nothing is held out; build it with `use`", call. = FALSE)

  if (is.null(score)) score <- crossprod(loading[keep, , drop = FALSE], x[keep, , drop = FALSE])
  score <- as.matrix(score)
  if (ncol(score) != n) stop("`score` must have one column per point", call. = FALSE)
  axes <- intersect(colnames(loading), rownames(score))
  if (!length(axes)) stop("`score` and `loading` name no axis in common", call. = FALSE)

  xs <- t(unit_rms(x[keep, , drop = FALSE], D))  # points x features, for the gradient
  sc <- unit_rms(score[axes, , drop = FALSE], D)

  pairs <- field_pairs(gradient, H, pair_radius)
  if (nrow(pairs) < min_pairs)
    stop("only ", nrow(pairs), " held-out pairs; the split or `pair_radius` is too tight", call. = FALSE)
  dxy <- cbind(gradient$coords[pairs[, 2L], 1L] - gradient$coords[pairs[, 1L], 1L],
               gradient$coords[pairs[, 2L], 2L] - gradient$coords[pairs[, 1L], 2L]) / slope_unit

  comp <- NULL
  if (!is.null(covariates) && "covariates" %in% nulls) {
    covariates <- as.matrix(covariates)
    if (ncol(covariates) != n) stop("`covariates` must have one column per point", call. = FALSE)
    covariates <- covariates[apply(covariates, 1L, stats::sd) > 0, , drop = FALSE]
    comp <- if (nrow(covariates)) field_leading(gradient, t(unit_rms(covariates, D))) else NULL
  }

  out <- lapply(axes, function(a) {
    field_one(a, loading[keep, a], xs, sc[a, ], gradient, pairs, dxy, comp, D, H,
              member_frac, member_range, snr_min, min_region, min_slope,
              min_pairs, nulls, replicates, coherence == "leave_one_out", verbose)
  })
  ok <- !vapply(out, is.null, TRUE)
  if (!any(ok)) {
    warning("no axis gave a testable region on these points; the result is empty", call. = FALSE)
    empty <- data.frame()
  }
  out <- out[ok]
  structure(list(
    summary = if (length(out)) do.call(rbind, lapply(out, `[[`, "summary")) else data.frame(),
    regions = if (length(out)) do.call(rbind, lapply(out, `[[`, "regions")) else data.frame(),
    field = stats::setNames(lapply(out, `[[`, "field"), vapply(out, function(z) z$summary$axis, "")),
    gradient = gradient, axes = vapply(out, function(z) z$summary$axis, ""),
    chance_cos = 2 / pi, slope_unit = slope_unit, nulls = nulls, replicates = replicates,
    n_points = n, n_discovery = sum(D), n_heldout = sum(H), n_pairs = nrow(pairs)),
    class = "activity_field")
}

#' @export
print.activity_field <- function(x, ...) {
  s <- x$summary
  if (!length(x$axes)) {
    cat("<activity_field> no axis gave a testable region on", x$n_points, "points\n")
    return(invisible(x))
  }
  cat("<activity_field>", length(x$axes), "axes on", x$n_points, "points (",
      x$n_discovery, "discovery,", x$n_heldout, "held out,", x$n_pairs, "adjacent pairs )\n")
  cat("  regions:", sum(s$regions), "; median coverage",
      format(stats::median(s$coverage), digits = 2), "\n")
  cat("  held-out accuracy: median", format(stats::median(s$agree), digits = 3))
  if ("agree_null" %in% names(s) && any(is.finite(s$agree_null)))
    cat(" against", format(stats::median(s$agree_null, na.rm = TRUE), digits = 3), "when the score is permuted")
  cat("\n  passing all three conditions:", sum(s$pass), "of", nrow(s), "axes\n")
  if ("cos_covariate" %in% names(s) && any(is.finite(s$cos_covariate)))
    cat("  |cos| with the covariate gradient:",
        format(stats::median(s$cos_covariate, na.rm = TRUE), digits = 3), "against",
        format(stats::median(s$cos_null, na.rm = TRUE), digits = 3), "permuted and",
        format(2 / pi, digits = 3), "by chance\n")
  invisible(x)
}

# ---- internals -------------------------------------------------------------

as_coords <- function(coords) {
  if (is.data.frame(coords)) coords <- as.matrix(coords)
  if (!is.numeric(coords) || is.null(dim(coords)) || ncol(coords) < 2L)
    stop("`coords` must be a numeric matrix or data frame with two columns", call. = FALSE)
  xy <- matrix(as.double(coords[, 1:2]), ncol = 2L)
  if (anyNA(xy)) stop("`coords` must not be NA", call. = FALSE)
  xy
}

# Distances from each of a sample of points to its neighbours, sorted.
point_distances <- function(xy, nb, sample_n = 400L) {
  n <- nrow(xy)
  k <- if (n > sample_n) sample.int(n, sample_n) else seq_len(n)
  if (!is.null(nb)) {
    p <- nb[[1L]]; j <- nb[[2L]]
    return(lapply(k, function(i) {
      q <- j[seq_len(p[i + 1L] - p[i]) + p[i]] + 1L
      sort(sqrt((xy[q, 1L] - xy[i, 1L])^2 + (xy[q, 2L] - xy[i, 2L])^2))
    }))
  }
  d <- as.matrix(stats::dist(xy[k, , drop = FALSE]))
  diag(d) <- Inf
  lapply(seq_along(k), function(i) sort(d[, i]))
}

# Smallest distance between two points.
nearest_distance <- function(xy, nb) {
  d <- unlist(lapply(point_distances(xy, nb), function(v) if (length(v)) v[1L] else NA_real_))
  min(d, na.rm = TRUE)
}

# Radius of the first ring: the median distance to the kth nearest point, plus
# a margin. On a hexagonal lattice the nearest distance alone connects a point
# to two of its six neighbours, which makes regions one row thick.
ring_distance <- function(xy, nb, k = 6L, margin = 1.05) {
  d <- vapply(point_distances(xy, nb), function(v) {
    if (!length(v)) NA_real_ else v[min(k, length(v))]
  }, 0)
  r <- stats::median(d, na.rm = TRUE)
  if (!is.finite(r) || r <= 0) r <- nearest_distance(xy, nb)
  r * margin
}

# Nearest-neighbour pairing: each unassigned point takes an unassigned
# neighbour and the pair is split, so both halves cover the whole area.
field_split <- function(xy, radius, adjacency = NULL) {
  n <- nrow(xy)
  if (is.null(adjacency)) adjacency <- ring_distance(xy, NULL)
  nb <- .Call(C_field_neighbours, xy[, 1L], xy[, 2L], as.numeric(adjacency), 1L)
  p <- nb[[1L]]; j <- nb[[2L]] + 1L
  assigned <- rep(NA, n)
  for (s in sample.int(n)) {
    if (!is.na(assigned[s])) next
    cand <- j[seq_len(p[s + 1L] - p[s]) + p[s]]
    cand <- cand[is.na(assigned[cand])]
    f <- sample(c(TRUE, FALSE))
    assigned[s] <- f[1L]
    if (length(cand)) assigned[cand[1L]] <- f[2L]
  }
  assigned
}

# Pairs of held-out points within `radius` of one another, as two columns.
# The default radius is the one the field was fitted over, not the much
# smaller adjacency that grows the regions.
field_pairs <- function(gradient, H, radius = NULL) {
  if (is.null(radius) || isTRUE(all.equal(radius, gradient$radius))) {
    p <- gradient$ptr; j <- gradient$idx + 1L
  } else {
    nb <- .Call(C_field_neighbours, gradient$coords[, 1L], gradient$coords[, 2L],
                as.numeric(radius), gradient$threads)
    p <- nb[[1L]]; j <- nb[[2L]] + 1L
  }
  i <- rep(seq_len(length(p) - 1L), diff(p))
  k <- H[i] & H[j] & i < j
  cbind(i[k], j[k])
}

mean_or_na <- function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)

# Rows scaled to unit root mean square. `use` is what keeps the held-out half
# out of its own standardisation: the scale is fitted on those points alone and
# applied to all of them, so a held-out point contributes nothing to the number
# it is later divided by. Fitting on every point leaks the held-out half into
# the discovery scores. It moves the held-out accuracy little, by about 0.001
# in median over a dozen Visium sections, but the half is then not strictly
# held out, which is the whole claim the test rests on.
unit_rms <- function(m, use = NULL) {
  f <- if (is.null(use)) m else m[, use, drop = FALSE]
  s <- sqrt(rowMeans(f^2))
  s[!is.finite(s) | s == 0] <- 1
  m / s
}

# The covariate with the largest squared gradient at each point.
field_leading <- function(gradient, z) {
  g <- activity_gradient_apply(gradient, z)
  pick <- max.col(g$x^2 + g$y^2, ties.method = "first")
  k <- cbind(seq_len(nrow(z)), pick)
  cbind(g$x[k], g$y[k])
}

# The correlation of a map over the neighbour pairs, which is what a surrogate
# of it has to reproduce.
field_pair_cor <- function(graph, v) {
  if (length(graph$pi) < 10L) return(0)
  r <- suppressWarnings(stats::cor(v[graph$pi], v[graph$pj]))
  if (is.finite(r)) r else 0
}

# A surrogate of a member's map: the member's own values, laid out so that the
# surrogate carries the member's own spatial correlation and every point still
# has a value. White noise is smoothed over the neighbour graph until it
# reaches the member's correlation, then the member's values are put back by
# rank. A rigid shift cannot serve here. On a Visium lattice only points whose
# row and column share a parity exist, so half of all offsets match nothing at
# all, an offset that does match carries a large part of the section off the
# tissue, and filling those positions with zeros flattens the surrogate field
# until it finds no region by construction, which inflates the comparison
# instead of testing it.
field_surrogate <- function(graph, v, target, max_steps = 50L) {
  n <- length(v)
  z <- stats::rnorm(n)
  for (s in seq_len(max_steps)) {
    if (field_pair_cor(graph, z) >= target) break
    nb <- numeric(n)
    sm <- rowsum(z[graph$j], graph$i, reorder = TRUE)
    nb[as.integer(rownames(sm))] <- sm[, 1L]
    nb <- nb / graph$deg
    nb[graph$deg == 0] <- z[graph$deg == 0]
    z <- (z + nb) / 2
  }
  sort(v)[rank(z, ties.method = "first")]
}

# The neighbour pairs of a gradient, as the surrogate needs them.
field_graph <- function(gradient) {
  i <- rep(seq_len(length(gradient$ptr) - 1L), diff(gradient$ptr))
  j <- gradient$idx + 1L
  k <- i < j
  list(i = i, j = j, pi = i[k], pj = j[k], deg = diff(gradient$ptr))
}

# A permutation of the point values that keeps each one's spatial structure:
# a rigid shift of the coordinates with wraparound, as a permutation index.
field_shift <- function(xy) {
  r <- apply(xy, 2L, function(v) {
    u <- sort(unique(v))
    if (length(u) < 3L) return(rep(1L, length(v)))
    match(v, u)
  })
  nr <- apply(r, 2L, max)
  if (any(nr < 3L)) return(sample.int(nrow(xy)))
  key <- (r[, 1L] - 1L) * (nr[2L] + 1L) + (r[, 2L] - 1L)
  # On a lattice where only some combinations of row and column exist, a
  # Visium slide among them, many offsets match almost no point and the
  # replicate is then wasted. Draw until enough of the points find a partner.
  best <- NULL; bestn <- -1L
  for (try in seq_len(20L)) {
    d <- vapply(nr, function(m) sample.int(max(2L, m %/% 2L), 1L) * sample(c(-1L, 1L), 1L), 1L)
    shifted <- (((r[, 1L] - 1L + d[1L]) %% nr[1L])) * (nr[2L] + 1L) +
               (((r[, 2L] - 1L + d[2L]) %% nr[2L]))
    pm <- match(shifted, key)
    hit <- sum(!is.na(pm))
    if (hit > bestn) { best <- pm; bestn <- hit }
    if (hit >= 0.25 * nrow(xy)) return(pm)
  }
  best
}

field_one <- function(axis, w, xs, z, gradient, pairs, dxy, comp, D, H,
                      member_frac, member_range, snr_min, min_region, min_slope,
                      min_pairs, nulls, replicates, loo, verbose) {
  sh2 <- w^2 / sum(w^2)
  o <- order(-sh2)
  nc <- which(cumsum(sh2[o]) >= member_frac)[1L]
  if (is.na(nc)) nc <- member_range[2L]
  mem <- o[seq_len(max(member_range[1L], min(member_range[2L], nc)))]
  if (length(mem) < member_range[1L]) return(NULL)
  aw <- abs(w[mem]) / sum(abs(w[mem]))
  S <- sweep(xs[, mem, drop = FALSE], 2L, sign(w[mem]), `*`)   # points x members

  fl <- field_build(gradient, S, aw, loo)
  rg <- field_regions(gradient, fl, snr_min, min_region)
  if (!length(rg$keep)) return(NULL)
  inR <- rg$label %in% rg$keep

  ho <- field_test(fl, inR, z, S, pairs, dxy, min_pairs)
  if (is.null(ho)) return(NULL)
  cosc <- if (!is.null(comp)) field_cos(fl, inR, comp) else NA_real_

  nreg_null <- coh_null <- agree_null <- cos_null <- NA_real_
  if ("surrogate_members" %in% nulls) {
    # each member is replaced by a surrogate of itself: every member keeps its
    # own values and its own spatial correlation, and only the agreement
    # between members goes
    graph <- field_graph(gradient)
    tgt <- apply(S, 2L, function(v) field_pair_cor(graph, v))
    v <- vapply(seq_len(replicates), function(r) {
      Sr <- S
      for (q in seq_len(ncol(Sr))) Sr[, q] <- field_surrogate(graph, S[, q], tgt[q])
      f2 <- field_build(gradient, Sr, aw, loo)
      r2 <- field_regions(gradient, f2, snr_min, min_region)
      in2 <- r2$label %in% r2$keep
      c(length(r2$keep), if (any(in2)) mean(f2$coherence[in2], na.rm = TRUE) else NA_real_)
    }, numeric(2))
    nreg_null <- mean(v[1L, ])
    coh_null <- if (all(is.na(v[2L, ]))) NA_real_ else mean(v[2L, ], na.rm = TRUE)
  }
  if ("shift_score" %in% nulls) {
    agree_null <- mean_or_na(vapply(seq_len(replicates), function(r) {
      pm <- field_shift(gradient$coords)
      t2 <- field_test(fl, inR, z[pm], S[pm, , drop = FALSE], pairs, dxy, min_pairs,
                       valid = !is.na(pm))
      if (is.null(t2)) NA_real_ else t2$agree
    }, 0))
  }
  if (!is.null(comp) && "covariates" %in% nulls) {
    cos_null <- mean_or_na(vapply(seq_len(replicates), function(r) {
      pm <- field_shift(gradient$coords)
      field_cos(fl, inR & !is.na(pm), comp[pm, , drop = FALSE])
    }, 0))
  }

  sz <- tabulate(rg$label[rg$label > 0])
  reg <- data.frame(axis = axis, region = rg$keep, spots = sz[rg$keep],
                    coherence = vapply(rg$keep, function(k)
                      mean(fl$coherence[rg$label == k], na.rm = TRUE), 0),
                    stringsAsFactors = FALSE)
  smry <- data.frame(
    axis = axis, members = length(mem), regions = length(rg$keep),
    spots = sum(inR), coverage = mean(inR), pairs = ho$pairs,
    slope = ho$slope, t = ho$t, agree = ho$agree, member_major = ho$member_major,
    coherence = mean(fl$coherence[inR], na.rm = TRUE),
    regions_null = nreg_null, coherence_null = coh_null, agree_null = agree_null,
    cos_covariate = cosc, cos_null = cos_null,
    pass = abs(ho$slope) >= min_slope && ho$agree > 0.5 && ho$member_major > 0.5,
    stringsAsFactors = FALSE)
  list(summary = smry, regions = reg,
       field = data.frame(ux = fl$ux, uy = fl$uy, snr = fl$snr, region = rg$label,
                          in_region = inR))
}

# The field is the loading-weighted mean of the member gradients, which by
# linearity is the gradient of the weighted member score: one pass, not one
# per member. The member gradients themselves are needed only for coherence.
field_build <- function(gradient, S, aw, loo = TRUE) {
  g <- activity_gradient_apply(gradient, cbind(as.numeric(S %*% aw)))
  vx <- g$x[, 1L]; vy <- g$y[, 1L]
  nv <- sqrt(vx^2 + vy^2)
  nz <- nv; nz[nz == 0] <- NA_real_
  ux <- vx / nz; uy <- vy / nz
  gm <- activity_gradient_apply(gradient, S)
  # A member is part of the field, so comparing it with the whole field counts
  # its own contribution twice. Leaving it out is the honest comparison.
  if (loo) {
    rx <- outer(vx, rep(1, ncol(S))) - sweep(gm$x, 2L, aw, `*`)
    ry <- outer(vy, rep(1, ncol(S))) - sweep(gm$y, 2L, aw, `*`)
  } else {
    rx <- ux; ry <- uy
  }
  cosm <- (gm$x * rx + gm$y * ry) /
    pmax(sqrt(gm$x^2 + gm$y^2) * if (loo) sqrt(rx^2 + ry^2) else 1, 1e-12)
  list(ux = ux, uy = uy,
       snr = nv / sqrt(pmax(sum(aw^2) * gradient$variance, .Machine$double.eps)),
       coherence = rowMeans(cosm > 0, na.rm = TRUE))
}

field_regions <- function(gradient, fl, snr_min, min_region) {
  inset <- fl$snr >= snr_min & gradient$fitted & is.finite(fl$ux)
  inset[is.na(inset)] <- FALSE
  if (sum(inset) < min_region) return(list(label = integer(length(inset)), keep = integer(0)))
  lab <- .Call(C_field_components, gradient$adj_ptr, gradient$adj_idx, inset)
  sz <- tabulate(lab[lab > 0])
  list(label = lab, keep = which(sz >= min_region))
}

field_test <- function(fl, inR, z, S, pairs, dxy, min_pairs, valid = NULL) {
  k <- inR[pairs[, 1L]] & inR[pairs[, 2L]]
  if (!is.null(valid)) k <- k & valid[pairs[, 1L]] & valid[pairs[, 2L]]
  if (sum(k, na.rm = TRUE) < min_pairs) return(NULL)
  k[is.na(k)] <- FALSE
  u <- pairs[k, 1L]; v <- pairs[k, 2L]
  vx <- (fl$ux[u] + fl$ux[v]) / 2
  vy <- (fl$uy[u] + fl$uy[v]) / 2
  nn <- sqrt(vx^2 + vy^2)
  ok <- is.finite(nn) & nn > 0
  if (sum(ok) < min_pairs) return(NULL)
  u <- u[ok]; v <- v[ok]
  proj <- (vx[ok] / nn[ok]) * dxy[k, 1L][ok] + (vy[ok] / nn[ok]) * dxy[k, 2L][ok]
  if (stats::sd(proj) == 0) return(NULL)
  dz <- z[v] - z[u]
  fit <- stats::lm(dz ~ proj + 0)
  mm <- mean(vapply(seq_len(ncol(S)), function(q)
    mean(sign(S[v, q] - S[u, q]) == sign(proj), na.rm = TRUE) > 0.5, TRUE))
  list(pairs = length(u), slope = unname(stats::coef(fit)[1L]),
       t = unname(summary(fit)$coefficients[1L, 3L]),
       agree = mean(sign(dz) == sign(proj), na.rm = TRUE), member_major = mm)
}

field_cos <- function(fl, sel, comp) {
  nr <- sqrt(comp[, 1L]^2 + comp[, 2L]^2)
  nr[nr == 0] <- NA_real_
  mean(abs(fl$ux[sel] * (comp[sel, 1L] / nr[sel]) + fl$uy[sel] * (comp[sel, 2L] / nr[sel])),
       na.rm = TRUE)
}

# A second workflow: score a fixed panel of programs or signatures in data
# that is too shallow to fit usages, and separate what the panel's own
# geometry would produce from what the data adds.

#' Build a panel of programs or signatures
#'
#' Brings the matrices that [activity_score()] projects onto into one form:
#' genes in rows, panel features in columns. Several sources, such as the
#' consensus programs of different lineages, are combined into one panel.
#'
#' The transformation matters more than any later choice. A panel whose
#' loadings are all non-negative, such as cNMF spectra in their own units, has
#' no contrast: every feature score then mostly measures the same thing, the
#' overall departure from the reference. On the consensus programs of nine
#' lineages this left an effective 2 independent readings out of 1045 features,
#' against 9 for the signed `spectra_score` form of the same programs. Use a
#' signed panel, or `transform = "center"`, unless you have checked otherwise
#' with [activity_projector()].
#'
#' `transform` is applied to each source on its own, before the sources are
#' combined, because a gene that one source never measured is then filled at
#' that source's own centre rather than at an arbitrary value.
#'
#' @param x The panel. A numeric matrix or data frame, the path of a
#'   tab-separated file, an object from [cnmf_merge()] or [cnmf_consensus()],
#'   or a named list of any of these, which are combined into one panel.
#' @param transform `"none"` to use the loadings as they are, `"center"` to
#'   subtract each gene's mean across the features of its source, or `"clr"`
#'   for the centred log-ratio, which is the matching centring when the
#'   loadings are compositional, as expression spectra are.
#' @param scale Scale every feature to unit length? Loadings are then
#'   comparable between features. The original lengths are kept, because
#'   [activity_axes()] uses them to recognise an artefact.
#' @param orientation Where the genes are in `x`: `"genes"` for genes in rows,
#'   `"features"` for features in rows, or `"auto"`, which takes the longer
#'   side to be the genes.
#' @param use For an object from [cnmf_merge()] or [cnmf_consensus()], which
#'   matrix to take: `"spectra_score"` (signed, the recommended one),
#'   `"starcat"` or `"spectra_tpm"`.
#' @param offset Added before the logarithm of `transform = "clr"`.
#' @param prefix Optional names put in front of the feature names, one per
#'   source. Taken from the names of `x` when it is a named list.
#' @param verbose Print progress?
#' @return An object of class `activity_panel`: a list with the matrix (`w`,
#'   genes x features), the feature lengths before scaling (`length`), and the
#'   choices made.
#' @seealso [activity_projector()], [activity_score()]
#' @examples
#' w <- matrix(rnorm(60), 20, 3,
#'             dimnames = list(paste0("g", 1:20), c("A", "B", "C")))
#' activity_panel(w, verbose = FALSE)
#' @export
activity_panel <- function(x, transform = c("none", "center", "clr"), scale = TRUE,
                           orientation = c("auto", "genes", "features"),
                           use = c("spectra_score", "starcat", "spectra_tpm"),
                           offset = 1e-4, prefix = NULL, verbose = TRUE) {
  transform <- match.arg(transform)
  orientation <- match.arg(orientation)
  use <- match.arg(use)
  offset <- check_number(offset, "offset")
  src <- panel_sources(x, prefix)
  if (!length(src)) stop("`x` holds no panel", call. = FALSE)

  parts <- lapply(seq_along(src), function(i) {
    m <- panel_matrix(src[[i]], orientation, use, names(src)[i])
    if (transform == "center") {
      m <- m - rowMeans(m)
    } else if (transform == "clr") {
      if (min(m) < 0) stop("`transform = \"clr\"` needs non-negative loadings, but source '", names(src)[i],
                           "' has negative ones", call. = FALSE)
      if (mean(m > 0 & m < offset) > 0.5)
        warning("more than half of the positive loadings of '", names(src)[i], "' are below `offset`; ",
                "the log-ratio will mostly reflect `offset`", call. = FALSE)
      m <- log(m + offset)
      m <- m - rowMeans(m)
    }
    m
  })
  names(parts) <- names(src)

  w <- if (length(parts) == 1L) parts[[1L]] else panel_bind(parts)
  if (anyDuplicated(colnames(w)))
    stop("duplicated feature names; give `prefix`, or name the elements of `x`", call. = FALSE)
  keep <- rowSums(abs(w)) > 0
  if (!all(keep)) {
    say(verbose, "dropped ", sum(!keep), " genes with no loading in any feature")
    w <- w[keep, , drop = FALSE]
  }
  if (!nrow(w)) stop("no gene has a loading in any feature", call. = FALSE)

  len <- sqrt(colSums(w^2))
  if (any(len == 0)) stop(sum(len == 0), " features have no loadings, e.g. ",
                          paste(utils::head(colnames(w)[len == 0], 3), collapse = ", "), call. = FALSE)
  if (scale) w <- w / rep(len, each = nrow(w))
  signed <- min(w) < 0
  if (!signed)
    warning("the panel has no negative loadings, so the features cannot contrast one gene against another ",
            "and their scores will largely repeat one another; use a signed panel, such as the spectra_score ",
            "of starCAT, or `transform = \"center\"`. Check with activity_projector().", call. = FALSE)
  say(verbose, "panel: ", ncol(w), " features over ", nrow(w), " genes, ",
      if (signed) "signed" else "non-negative", ", transform = ", transform)
  structure(list(w = w, length = len, transform = transform, scaled = scale,
                 signed = signed, sources = names(parts), n_sources = length(parts)),
            class = "activity_panel")
}

# A named list of sources, whatever form the user gave
panel_sources <- function(x, prefix) {
  one <- is.character(x) && length(x) == 1L
  if (is.list(x) && !is.data.frame(x) && !inherits(x, c("cnmfx_consensus", "cnmfx_reference"))) {
    parts <- x
  } else {
    parts <- list(x)
  }
  if (!is.null(prefix)) {
    if (length(prefix) != length(parts))
      stop("`prefix` must have one name per source (", length(parts), ")", call. = FALSE)
    names(parts) <- prefix
  } else if (is.null(names(parts)) || !all(nzchar(names(parts)))) {
    names(parts) <- if (length(parts) == 1L) "" else {
      if (one) "" else paste0("S", seq_along(parts))
    }
  }
  parts
}

panel_matrix <- function(x, orientation, use, nm) {
  if (inherits(x, c("cnmfx_consensus", "cnmfx_reference"))) {
    m <- x[[use]]
    if (is.null(m)) stop("the object has no '", use, "' matrix", call. = FALSE)
    m <- as.matrix(m)
  } else {
    if (is.character(x)) {
      if (length(x) != 1L) stop("a file source must be a single path", call. = FALSE)
      m <- t(read_spectra(x)) # read_spectra transposes, so this is the file as written
    } else if (is.data.frame(x) || is.matrix(x) || is(x, "Matrix")) {
      m <- as.matrix(x)
    } else {
      stop("cannot use a panel source of class ", paste(class(x), collapse = "/"), call. = FALSE)
    }
    flip <- switch(orientation, genes = FALSE, features = TRUE, auto = nrow(m) < ncol(m))
    if (flip) m <- t(m)
  }
  storage.mode(m) <- "double"
  if (is.null(rownames(m)) || is.null(colnames(m)))
    stop("a panel source needs gene names and feature names", call. = FALSE)
  bad <- !is.finite(m)
  if (any(bad)) {
    warning(sum(bad), " non-finite loadings in '", nm, "' were set to zero", call. = FALSE)
    m[bad] <- 0
  }
  if (anyDuplicated(rownames(m))) {
    warning("duplicated gene names in '", nm, "' were summed", call. = FALSE)
    m <- rowsum(m, rownames(m))
  }
  if (nzchar(nm)) colnames(m) <- paste0(nm, "|", colnames(m))
  m
}

# Union of genes, with a source's missing genes left at its own centre (zero)
panel_bind <- function(parts) {
  genes <- sort(Reduce(union, lapply(parts, rownames)), method = "radix")
  out <- matrix(0, length(genes), sum(vapply(parts, ncol, 0L)),
                dimnames = list(genes, unlist(lapply(parts, colnames), use.names = FALSE)))
  at <- 0L
  for (m in parts) {
    out[rownames(m), at + seq_len(ncol(m))] <- m
    at <- at + ncol(m)
  }
  out
}

#' @export
print.activity_panel <- function(x, ...) {
  cat(sprintf("activity panel: %d features over %d genes%s\n", ncol(x$w), nrow(x$w),
              if (x$n_sources > 1L) sprintf(" from %d sources", x$n_sources) else ""))
  cat("  ", if (x$signed) "signed" else "non-negative, which activity_projector() will show to be a problem",
      ", transform = ", x$transform, if (x$scaled) ", scaled to unit length" else "", "\n", sep = "")
  invisible(x)
}


#' Build the projection used to score a panel
#'
#' Makes the ridge operator `M = (W'W + lambda I)^-1 W'` of a panel `W`, which
#' [activity_score()] applies to reference ratios.
#'
#' `lambda` decides what the operator is, and the two ends behave very
#' differently. As `lambda` falls to zero the operator approaches the
#' least-squares fit of the panel to the data, which is what inferring usages
#' does; the gram matrix of a panel of programs is close to singular, so at the
#' depth of a spatial spot or a small tile that fit is dominated by noise. As
#' `lambda` rises above every eigenvalue of `W'W` the operator becomes a
#' weighted score, `M` proportional to `W'`, whose variance is bounded and which
#' is therefore stable at any depth. The price is that features sharing genes
#' score together, which is what [activity_geometry()] exists to undo.
#'
#' The printed diagnostics say where you are. `cor_panel` near 1 means the
#' regularisation has taken over and no deconvolution is happening. When
#' `variance` is given, `participation` is the effective number of independent
#' readings the panel can give per unit, which is the number that decides
#' whether the panel is usable at all.
#'
#' Pass several values of `lambda` to compare them; a table is returned instead
#' of an operator.
#'
#' @param panel An [activity_panel()] object, or a matrix of genes x features.
#' @param lambda The ridge penalty. One value, or several to compare.
#'   The default follows SecAct.
#' @param genes Restrict the panel to these genes first. Quality control drops
#'   genes, and the operator has to be built on the genes that are left, so this
#'   is usually `keep_genes` of the [activity_variance()] it is given.
#' @param variance Optional named vector of gene variances, from
#'   [activity_variance()]. Needed for `participation`.
#' @param verbose Print progress?
#' @return For one `lambda`, an object of class `activity_projector`: a list
#'   with the operator (`m`, features x genes), the panel, and `diagnostics`.
#'   For several, a data frame with one row per `lambda`.
#' @seealso [activity_panel()], [activity_score()], [activity_geometry()]
#' @examples
#' w <- matrix(rnorm(200), 50, 4,
#'             dimnames = list(paste0("g", 1:50), paste0("P", 1:4)))
#' activity_projector(activity_panel(w, verbose = FALSE), lambda = 10, verbose = FALSE)
#' @export
activity_projector <- function(panel, lambda = 5e5, variance = NULL, genes = NULL, verbose = TRUE) {
  p <- as_activity_panel(panel)
  if (!is.null(genes)) p <- panel_subset(p, genes, verbose)
  w <- p$w
  if (!is.numeric(lambda) || !length(lambda) || anyNA(lambda) || any(lambda < 0))
    stop("`lambda` must be one or more numbers >= 0", call. = FALSE)
  g <- crossprod(w)
  scan <- length(lambda) > 1L && all(is.finite(lambda)) && all(lambda > 0)
  eg <- eigen(g, symmetric = TRUE, only.values = !scan)
  ev <- eg$values
  v <- NULL
  if (!is.null(variance)) v <- match_variance(variance, rownames(w))
  one <- function(lam) {
    m <- solve(g + lam * diag(ncol(w)), t(w))
    pr <- NA_real_
    if (!is.null(v)) pr <- participation(m %*% (v * t(m)))
    list(m = m, d = data.frame(lambda = lam, features = ncol(w), genes = nrow(w),
                               eigen_max = max(ev), eigen_min = min(ev),
                               cor_panel = stats::cor(as.vector(m), as.vector(t(w))),
                               participation = pr))
  }
  if (length(lambda) > 1L) {
    if (scan && min(ev) + min(lambda) > 1e-6 * (max(ev) + min(lambda))) {
      tab <- ridge_grid(w, eg, lambda, v)
      if (!is.null(tab)) return(tab)
    }
    tab <- do.call(rbind, lapply(lambda, function(l) one(l)$d))
    rownames(tab) <- NULL
    return(tab)
  }
  r <- one(lambda)
  if (lambda > max(ev))
    say(verbose, "lambda is above every eigenvalue of W'W (largest ", signif(max(ev), 4),
        "), so this is a weighted panel score and not a deconvolution")
  say(verbose, "projector: cor(M, W') = ", signif(r$d$cor_panel, 4),
      if (!is.na(r$d$participation)) paste0(", ", signif(r$d$participation, 3),
                                            " independent readings of ", ncol(w)) else "")
  structure(list(m = r$m, panel = p, lambda = lambda, diagnostics = r$d), class = "activity_projector")
}

# For a grid, diagnostics alone are returned. In the eigenbasis of W'W,
# M = U diag(h) U' W' and the null covariance is similar to diag(h) B diag(h).
# Both Pearson correlation and participation follow from scalar products.
ridge_grid <- function(w, eg, lambda, v) {
  u <- eg$vectors
  d <- pmax(eg$values, 0)
  n <- length(w)
  sw <- sum(w)
  ww <- sum(d) - sw^2 / n
  if (!is.finite(ww) || ww <= 1e-6 * sum(d)) return(NULL)
  ab <- colSums(u) * as.vector(crossprod(u, colSums(w)))
  if (!is.null(v)) {
    b <- crossprod(sqrt(v) * (w %*% u))
    bdiag <- diag(b)
    b2 <- b^2
  }
  cr <- pr <- rep(NA_real_, length(lambda))
  for (i in seq_along(lambda)) {
    # A common positive factor in h cancels in both diagnostics.
    h <- (min(d) + lambda[i]) / (d + lambda[i])
    hh <- h^2
    sm <- sum(ab * h)
    mm <- sum(d * hh) - sm^2 / n
    if (!is.finite(mm) || mm <= 1e-6 * sum(d * hh)) return(NULL)
    cr[i] <- (sum(d * h) - sm * sw / n) / sqrt(mm) / sqrt(ww)
    if (!is.null(v)) {
      tr <- sum(bdiag * hh)
      if (tr > 0) pr[i] <- tr^2 / sum(hh * (b2 %*% hh))
    }
  }
  data.frame(lambda = unname(lambda), features = ncol(w), genes = nrow(w),
             eigen_max = max(eg$values), eigen_min = min(eg$values),
             cor_panel = pmin(1, pmax(-1, cr)), participation = pr)
}

panel_subset <- function(p, genes, verbose = TRUE) {
  keep <- intersect(rownames(p$w), as.character(genes))
  if (!length(keep)) stop("`genes` and the panel have no gene in common", call. = FALSE)
  w <- p$w[keep, , drop = FALSE]
  len <- sqrt(colSums(w^2))
  if (any(len == 0))
    stop(sum(len == 0), " features have no loading left on `genes`, e.g. ",
         paste(utils::head(colnames(w)[len == 0], 3), collapse = ", "),
         "; drop them from the panel", call. = FALSE)
  say(verbose, "panel restricted to ", length(keep), " of ", nrow(p$w), " genes")
  if (p$scaled) w <- w / rep(len, each = nrow(w))
  p$w <- w
  p$length <- if (p$scaled) p$length * len else len
  p
}

as_activity_panel <- function(x) {
  if (inherits(x, "activity_panel")) return(x)
  if (is.matrix(x) || is.data.frame(x) || is(x, "Matrix")) return(activity_panel(x, verbose = FALSE))
  stop("`panel` must come from activity_panel(), or be a genes x features matrix", call. = FALSE)
}

match_variance <- function(variance, genes) {
  if (inherits(variance, "activity_variance")) variance <- variance$variance
  if (!is.numeric(variance) || is.null(names(variance)))
    stop("`variance` must be a named numeric vector, or come from activity_variance()", call. = FALSE)
  miss <- setdiff(genes, names(variance))
  if (length(miss))
    stop(length(miss), " of ", length(genes), " panel genes have no variance, e.g. ",
         paste(utils::head(miss, 3), collapse = ", "),
         ". Quality control dropped them, so build the operator without them: ",
         "activity_projector(panel, genes = <the variance>$keep_genes)", call. = FALSE)
  v <- variance[genes]
  if (anyNA(v) || any(v < 0)) stop("`variance` holds missing or negative values", call. = FALSE)
  v
}

# Effective number of independent directions of a covariance matrix
participation <- function(s) {
  e <- pmax(eigen(s, symmetric = TRUE, only.values = TRUE)$values, 0)
  if (sum(e) <= 0) return(NA_real_)
  sum(e)^2 / sum(e^2)
}

#' @export
print.activity_projector <- function(x, ...) {
  d <- x$diagnostics
  cat(sprintf("activity projector: %d features, %d genes, lambda = %g\n", d$features, d$genes, d$lambda))
  cat(sprintf("  eigenvalues of W'W: %.4g to %.4g\n", d$eigen_min, d$eigen_max))
  cat(sprintf("  cor(M, W') = %.4f%s\n", d$cor_panel,
              if (d$lambda > d$eigen_max) "  (a weighted score, not a deconvolution)" else ""))
  if (!is.na(d$participation))
    cat(sprintf("  %.3g independent readings of %d features\n", d$participation, d$features))
  invisible(x)
}


#' Score a panel in new data
#'
#' Applies the operator of [activity_projector()] to reference ratios, giving
#' one score per panel feature and unit.
#'
#' The ratio, and therefore the score, is linear in the counts apart from the
#' normalisation of each unit, so pooling counts over a set of spots and
#' scoring the pool is exactly the RNA-weighted mean of the scores of those
#' spots. Spatial units can be built by summing counts with [activity_pool()]
#' without any approximation. See [activity_ratio()].
#'
#' @param projector An [activity_projector()] object.
#' @param x Either reference ratios from [activity_ratio()], genes x units, or
#'   raw counts, genes x units, when `reference` is given.
#' @param reference An [activity_reference()] object, when `x` holds counts.
#' @param group Passed to [activity_ratio()] when `x` holds counts.
#' @param chunk Score this many units at a time, to bound memory. `NULL` scores
#'   them all at once.
#' @param verbose Print progress?
#' @return A matrix of panel features x units.
#' @seealso [activity_ratio()], [activity_geometry()]
#' @export
activity_score <- function(projector, x, reference = NULL, group = NULL, chunk = NULL, verbose = TRUE) {
  if (!inherits(projector, "activity_projector"))
    stop("`projector` must come from activity_projector()", call. = FALSE)
  if (!is.null(reference)) x <- activity_ratio(x, reference, group = group, verbose = verbose)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.numeric(x) || is.null(rownames(x)))
    stop("`x` must be a numeric matrix with gene names as row names", call. = FALSE)
  m <- projector$m
  genes <- colnames(m)
  have <- intersect(genes, rownames(x))
  if (!length(have)) stop("`x` shares no genes with the panel", call. = FALSE)
  if (length(have) < length(genes)) {
    say(verbose, length(genes) - length(have), " of ", length(genes),
        " panel genes are missing from `x` and are taken to sit at the reference")
    if (length(have) < length(genes) / 2)
      warning("fewer than half of the panel genes are in `x`; the scores may not be comparable with others",
              call. = FALSE)
  }
  if (!identical(genes, have)) m <- m[, have, drop = FALSE]
  if (!identical(rownames(x), have)) x <- x[have, , drop = FALSE]
  if (is.null(chunk)) return(m %*% x)
  chunk <- check_count(chunk, "chunk")
  out <- matrix(0, nrow(m), ncol(x), dimnames = list(rownames(m), colnames(x)))
  for (i in seq(1L, ncol(x), by = chunk)) {
    j <- i:min(i + chunk - 1L, ncol(x))
    out[, j] <- m %*% x[, j, drop = FALSE]
  }
  out
}

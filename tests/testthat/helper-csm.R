# The csm functions as first written in R, before the simulation moved to C. They
# are slow but short, and serve as the reference that the C code is tested with.

ref_classify <- function(object, x) {
  if (object$method == "markers") x <- detected(x)
  s <- as.matrix(Matrix::crossprod(x, object$weights[rownames(x), , drop = FALSE]))
  best <- max.col(s, ties.method = "first")
  top <- s[cbind(seq_len(nrow(s)), best)]
  out <- object$types[best]
  # Fractions such as 3 * (1/12) and 2 * (1/8) can differ in the last bit
  out[rowSums(s >= top - 1e-9 * abs(top)) > 1L | Matrix::colSums(x) == 0 |
        (object$method == "markers" & top <= 0)] <- NA
  stats::setNames(out, colnames(x))
}

ref_overlap_weights <- function(d, altered = d$altered, times = NULL) {
  if (is.null(times)) times <- rep(1, length(d$use))
  w <- numeric(length(d$use))
  i <- which(d$use & times > 0)
  g <- d$group[i]
  size <- function(v) {
    s <- rowsum(v, g)
    replace(numeric(max(d$group)), as.integer(rownames(s)), s)
  }
  n <- size(times[i])
  n1 <- size(times[i] * altered[i])
  w[i] <- times[i] * ifelse(altered[i], n[g] - n1[g], n1[g]) / n[g]
  w
}

ref_gene_shift <- function(x, d, measure, min_cells, altered = d$altered, times = NULL) {
  t <- shift_types(d, altered, min_cells)
  if (!length(t$change)) stop("no cell type has ", min_cells, " cells in both conditions", call. = FALSE)
  w <- ref_overlap_weights(d, altered, times)
  value <- function(side) {
    v <- w * (d$use & side)
    size <- if (measure == "detection") v else v * d$total
    den <- vapply(t$change, function(k) sum(size[which(d$type == k)]), 0)
    m <- as.matrix(x %*% indicator(d$type, t$change, v))
    m / rep(den, each = nrow(m))
  }
  from <- value(!altered)
  to <- value(altered)
  # A type without any stratum that holds both conditions cannot be compared
  void <- colSums(is.finite(from)) == 0 | colSums(is.finite(to)) == 0
  structure(list(engine = "gene", measure = measure, from = from[, !void, drop = FALSE], to = to[, !void, drop = FALSE],
                 unchanged = c(t$keep, t$change[void]), paired = d$paired), class = "csm_shift")
}

ref_weighted_steps <- function(v, w) {
  x <- sort(unique(v))
  m <- as.vector(rowsum(w, match(v, x), reorder = TRUE))
  up <- cumsum(m) / sum(m)
  list(x = x, below = c(0, up[-length(up)]), upto = up)
}

ref_map_ranks <- function(v, map) {
  f <- map$from
  j <- pmax(findInterval(v, f$x), 1L)
  r <- f$below[j] + stats::runif(length(v)) * (f$upto[j] - f$below[j])
  map$to$x[pmin(findInterval(r, map$to$upto, left.open = TRUE) + 1L, length(map$to$x))]
}

ref_program_shift <- function(usage, d, p, features, min_cells, altered = d$altered, times = NULL) {
  t <- shift_types(d, altered, min_cells)
  if (!length(t$change)) stop("no cell type has ", min_cells, " cells in both conditions", call. = FALSE)
  w <- ref_overlap_weights(d, altered, times)
  k <- if (is.null(features)) colnames(p$share) else features
  maps <- lapply(stats::setNames(nm = t$change), function(type) {
    i <- which(d$type == type & w > 0)
    a <- i[!altered[i]]
    b <- i[altered[i]]
    if (!length(a) || !length(b)) return(NULL)
    lapply(stats::setNames(nm = k), function(j)
      list(from = ref_weighted_steps(usage[a, j], w[a]), to = ref_weighted_steps(usage[b, j], w[b])))
  })
  void <- vapply(maps, is.null, NA)
  p$level <- as.vector(p$share %*% colSums(usage[d$use, , drop = FALSE])) / sum(d$use)
  structure(list(engine = "program", programs = p, usage = usage, maps = maps[!void],
                 unchanged = c(t$keep, t$change[void]), paired = d$paired), class = "csm_shift")
}

ref_simulate_genes <- function(x, type, shift, scale = 1, coupling = 0, features = NULL,
                           total = as.vector(Matrix::colSums(x))) {
  genes <- intersect(if (is.null(features)) rownames(shift$from) else features, rownames(x))
  row <- match(genes, rownames(x))
  p <- shift$from[genes, , drop = FALSE]
  q <- shift$to[genes, , drop = FALSE]
  binary <- shift$measure == "detection"
  if (scale != 1) {
    if (binary) {
      new <- stats::plogis(stats::qlogis(p) + scale * (stats::qlogis(q) - stats::qlogis(p)))
      # A rate of 0 or 1 has no finite logit: move on the scale of rates instead
      odd <- !is.finite(stats::qlogis(p)) | !is.finite(stats::qlogis(q))
      new[odd] <- pmin(pmax(p + scale * (q - p), 0), 1)[odd]
    } else {
      new <- p * (q / p)^scale
      odd <- p == 0 | q == 0
      new[odd] <- pmax(p + scale * (q - p), 0)[odd]
    }
    q <- new
  }
  # Zero in types that are not changed
  pad <- function(m) cbind(m, 0)
  keep <- pad(1 - ifelse(p > 0 & q < p, 1 - q / p, 0))
  keep[, ncol(keep)] <- 1
  gain <- pad(ifelse(q > p, if (binary) (q - p) / (1 - p) else q - p, 0))
  col <- match(type, colnames(p), nomatch = ncol(p) + 1L)
  cell <- if (coupling > 0) stats::rnorm(ncol(x)) else NULL
  pick <- function(j) { # uniform numbers, correlated within a cell
    if (is.null(cell)) return(stats::runif(length(j)))
    stats::pnorm(sqrt(coupling) * cell[j] + sqrt(1 - coupling) * stats::rnorm(length(j)))
  }

  # Losses touch only the counts that are there
  g <- match(x@i + 1L, row)
  j <- rep.int(seq_len(ncol(x)), diff(x@p))
  e <- which(!is.na(g))
  k <- keep[cbind(g[e], col[j[e]])]
  e <- e[k < 1]
  k <- k[k < 1]
  y <- x
  y@x[e] <- if (binary) x@x[e] * (pick(j[e]) < k) else stats::rbinom(length(e), round(x@x[e]), k)

  # Gains need the zeros as well. They are drawn in blocks of genes.
  grow <- which(rowSums(gain) > 0)
  who <- which(col <= ncol(p))
  add <- lapply(split(grow, ceiling(seq_along(grow) / 500)), function(b) {
    pr <- gain[b, col[who], drop = FALSE]
    if (binary) {
      old <- as.matrix(x[row[b], who, drop = FALSE])
      at <- which(old == 0 & pr > 0)
      at <- at[pick(who[(at - 1L) %/% length(b) + 1L]) > 1 - pr[at]]
      n <- rep(1, length(at))
    } else {
      at <- which(pr > 0)
      n <- stats::rpois(length(at), (pr * rep(total[who], each = length(b)))[at])
      at <- at[n > 0]
      n <- n[n > 0]
    }
    list(i = row[b][(at - 1L) %% length(b) + 1L], j = who[(at - 1L) %/% length(b) + 1L], x = n)
  })
  part <- function(f) unlist(lapply(add, `[[`, f), use.names = FALSE)
  if (length(part("i")))
    y <- y + Matrix::sparseMatrix(part("i"), part("j"), x = part("x"), dims = dim(x), dimnames = dimnames(x))
  Matrix::drop0(as(y, "CsparseMatrix"))
}

ref_simulate_programs <- function(x, type, shift, usage, scale = 1, features = NULL, total = NULL) {
  p <- shift$programs
  if (is.null(total)) total <- as.vector(Matrix::colSums(x[p$genes, , drop = FALSE]))
  here <- p$genes %in% rownames(x)
  if (!any(here)) return(x) # nothing that the programs describe
  p <- list(genes = p$genes[here], share = p$share[here, , drop = FALSE], level = p$level[here])
  k <- if (is.null(features)) names(shift$maps[[1]]) else features
  new <- usage
  attr(new, "sd") <- NULL
  for (t in intersect(names(shift$maps), type)) {
    i <- which(type == t)
    for (a in k) {
      u <- usage[i, a]
      new[i, a] <- pmax(u + scale * (ref_map_ranks(u, shift$maps[[t]][[a]]) - u), 0)
    }
  }
  new <- unit_rows(new)
  who <- which(type %in% names(shift$maps) & rowSums(new) > 0 & rowSums(usage) > 0)
  if (!length(who)) return(x)
  row <- match(p$genes, rownames(x))
  # Shares far below the usual level of a gene are not told apart from zero
  floor <- 0.05 * p$level + 1e-9
  out <- lapply(split(who, ceiling(seq_along(who) / 1000)), function(j) {
    before <- p$share %*% t(usage[j, , drop = FALSE])
    after <- p$share %*% t(new[j, , drop = FALSE])
    old <- as.matrix(x[row, j, drop = FALSE])
    fold <- (after + floor) / (before + floor)
    down <- which(fold < 1 & old > 0)
    up <- which(fold > 1)
    old[down] <- stats::rbinom(length(down), round(old[down]), fold[down])
    old[up] <- old[up] + stats::rpois(length(up), ((fold - 1) * before * rep(total[j], each = length(row)))[up])
    at <- which(old > 0)
    list(i = row[(at - 1L) %% length(row) + 1L], j = j[(at - 1L) %/% length(row) + 1L], x = old[at])
  })
  part <- function(f) unlist(lapply(out, `[[`, f), use.names = FALSE)
  # Keep everything that belongs to other genes or to cells that do not change
  g <- rep(TRUE, nrow(x))
  g[row] <- FALSE
  s <- rep(TRUE, ncol(x))
  s[who] <- FALSE
  j <- rep.int(seq_len(ncol(x)), diff(x@p))
  rest <- g[x@i + 1L] | s[j]
  y <- Matrix::sparseMatrix(c(x@i[rest] + 1L, part("i")), c(j[rest], part("j")), x = c(x@x[rest], part("x")),
                            dims = dim(x), dimnames = dimnames(x))
  Matrix::drop0(y)
}

ref_scale <- function(x, sd = NULL) {
  total <- Matrix::colSums(x)
  x@x <- x@x / rep(pmax(total, 1), diff(x@p))
  if (is.null(sd)) {
    sd <- sqrt(gene_moments(x)$var)
    sd[sd == 0] <- Inf
  }
  list(unname(x@x / sd[x@i + 1L]), unname(sd))
}

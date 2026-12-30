# Counterfactual simulation of cell states: changing the expression of cells
# whose identity is kept, and following where a classifier then puts them.

#' Change the expression of cells but not their identity
#'
#' Applies the change found by [csm_shift()] to cells of the reference
#' condition. No cell is added, removed or given another type, so whatever a
#' classifier reports differently afterwards comes from the change of expression.
#'
#' With `engine = "gene"` and `measure = "detection"`, a gene detected in a
#' fraction `p` of the cells of a type and in a fraction `q` after the change is
#' set to zero in a cell that has it with probability `1 - q / p`, or set to one
#' count in a cell that lacks it with probability `(q - p) / (1 - p)`. With
#' `measure = "mean"`, counts are thinned, or Poisson counts are added.
#'
#' The detection rates of single genes do not say *which* cells change.
#' `coupling = 0` lets every gene pick its cells independently: all cells of a
#' type change a little. With `coupling = 1` the same cells change in all genes:
#' some change completely and others not at all. The detection rates after the
#' change are the same in both cases, but the labels can be very different. The
#' default is 1, because a cell that changes its state usually loses many markers
#' at once; genes that change independently hardly move any cell across the border
#' between two classes. If all cells of a type change a little, 1 can be too much,
#' and 0 gives the other end of the range. With `engine = "program"` the data
#' decide, because the genes of a program change together.
#'
#' The random numbers are started from the generator of R, so [set.seed()] makes
#' a simulation repeatable.
#'
#' @param counts Raw counts of the cells to change.
#' @param type The cell type of each cell. Types without an estimated change
#'   are left as they are.
#' @param shift The result of [csm_shift()].
#' @param scale How much of the change to apply: 0 is none, 1 the estimated one,
#'   and 2 twice as much (on the logit scale for detection rates, the log scale
#'   for means, and the usage scale for programs).
#' @param coupling Between 0 and 1, see above. Only changes of detection rates can
#'   be coupled. By default 1 for these and 0 for means and programs. Before
#'   version 0.6.0 the default was always 0.
#' @param features Genes or programs that change; all of `shift` by default.
#' @param threads Number of threads for fitting usages.
#' @return Counts of the same genes and cells, as a sparse matrix.
#' @seealso [csm()]
#' @export
csm_simulate <- function(counts, type, shift, scale = 1, coupling = NULL, features = NULL, threads = cnmf_threads()) {
  check_class_of(shift, "csm_shift", "shift")
  counts <- as_counts(counts)
  type <- cell_vector(type, "type", ncol(counts))
  scale <- check_number(scale, "scale")
  coupling <- check_coupling(coupling, shift$engine, shift$measure)
  if (shift$engine == "gene") {
    if (!is.null(features)) features <- check_features(features, rownames(shift$from))
    if (!any(rownames(shift$from) %in% rownames(counts))) stop("`counts` has none of the genes of `shift`", call. = FALSE)
    return(simulate_genes(counts, type, shift, scale, coupling, features))
  }
  if (!is.null(features)) features <- check_features(features, names(shift$maps[[1]]))
  if (!all(shift$programs$genes %in% rownames(counts))) stop("`counts` lacks genes of the programs", call. = FALSE)
  if (all(colnames(counts) %in% rownames(shift$usage))) {
    usage <- shift$usage[colnames(counts), , drop = FALSE]
  } else {
    usage <- program_usage(counts, shift$programs, threads, attr(shift$usage, "sd"))
  }
  simulate_programs(counts, type, shift, usage, scale, features,
                    total = as.vector(Matrix::colSums(counts[shift$programs$genes, , drop = FALSE])))
}

# Only changes of detection rates can be coupled, and they are unless told otherwise
check_coupling <- function(coupling, engine, measure) {
  can <- engine == "gene" && identical(measure, "detection")
  if (is.null(coupling)) return(as.numeric(can))
  coupling <- check_number(coupling, "coupling")
  if (coupling > 1) stop("`coupling` must not exceed 1", call. = FALSE)
  if (coupling > 0 && !can) stop("`coupling` needs a shift of detection rates", call. = FALSE)
  coupling
}

check_class_of <- function(x, class, name) {
  if (!inherits(x, class)) stop("`", name, "` must come from ", class, "()", call. = FALSE)
}

# Both functions return the changed counts or, given a scorer() with the genes of
# x, the label that each changed cell gets, as a number.
scorer <- function(classifier, genes)
  list(weights = t(classifier$weights[genes, , drop = FALSE]), binary = classifier$method == "markers")

simulated <- function(out, x, score) {
  if (!is.null(score)) return(out)
  new("dgCMatrix", p = out[[1]], i = out[[2]], x = out[[3]], Dim = x@Dim, Dimnames = x@Dimnames)
}

# `total` is the depth of the cells, for when x holds only some of the genes
simulate_genes <- function(x, type, shift, scale = 1, coupling = 0, features = NULL,
                           total = as.vector(Matrix::colSums(x)), score = NULL) {
  genes <- intersect(if (is.null(features)) rownames(shift$from) else features, rownames(x))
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
  # Other genes and types stay as they are
  row <- match(genes, rownames(x))
  fill <- function(v, rest) {
    m <- matrix(rest, nrow(x), ncol(p))
    m[row, ] <- v
    m
  }
  keep <- fill(ifelse(p > 0 & q < p, q / p, 1), 1)
  gain <- fill(ifelse(q > p, if (binary) (q - p) / (1 - p) else q - p, 0), 0)
  simulated(.Call(C_csm_genes, x@p, x@i, x@x, match(type, colnames(p), 0L) - 1L, keep, gain, if (!binary) as.numeric(total),
                  coupling, score$weights, score$binary), x, score)
}

# The expected share of every gene in a cell is the mixture of its programs.
# Counts are thinned or added by the ratio of the mixtures after and before.
# `total` is the number of counts of each cell in all genes of the programs. csm()
# prepares `sorted` and `before` once for all draws.
simulate_programs <- function(x, type, shift, usage, scale = 1, features = NULL, total, score = NULL,
                              sorted = usage_order(usage), before = t(usage)) {
  p <- shift$programs
  if (length(shift$maps) && !identical(names(shift$maps[[1]][[1]]$from), c("x", "upto")))
    stop("`shift` comes from an older version of cNMFx; please run csm_shift() again", call. = FALSE)
  known <- names(shift$maps[[1]])
  move <- match(colnames(usage), if (is.null(features)) known else intersect(known, features), 0L)
  move[move > 0L] <- match(colnames(usage)[move > 0L], known)
  after <- .Call(C_csm_move, usage, sorted, match(type, names(shift$maps), 0L) - 1L, shift$maps, move, scale)
  # Genes without programs have no share and stay as they are
  at <- match(rownames(x), p$genes)
  share <- unname(p$share[at, , drop = FALSE])
  share[is.na(at), ] <- 0
  # Shares far below the usual level of a gene are not told apart from zero
  floor <- ifelse(is.na(at), 1, 0.05 * p$level[at] + 1e-9)
  simulated(.Call(C_csm_programs, x@p, x@i, x@x, share, before, after, floor, as.numeric(total), score$weights,
                  score$binary), x, score)
}

#' Follow cells from one classification to another
#'
#' Counts how many cells of each class end up in each class. A net change of
#' zero can hide large movements in both directions, which is why the flows
#' matter and not only the proportions.
#'
#' @param before,after The labels of the same cells before and after. `NA`
#'   counts as `"unassigned"`.
#' @param sample Optional sample of each cell, for one table per sample.
#' @param weights Optional weight of each cell.
#' @return A list of class `csm_transition`: `table` (rows are the classes
#'   before, columns after), `flow` (a data frame with the number of cells
#'   before, after, staying, leaving and arriving, and the net change), and
#'   `by_sample` (classes x classes x samples), if samples are given.
#' @seealso [csm()]
#' @export
csm_transition <- function(before, after, sample = NULL, weights = NULL) {
  n <- length(before)
  if (length(after) != n) stop("`before` and `after` must describe the same cells", call. = FALSE)
  if (is.null(weights)) weights <- rep(1, n)
  if (!is.numeric(weights) || length(weights) != n) stop("`weights` must be one number per cell", call. = FALSE)
  known <- sort(unique(c(as.character(before), as.character(after))))
  fill <- function(x) replace(as.character(x), is.na(x), "unassigned")
  before <- fill(before)
  after <- fill(after)
  lev <- c(setdiff(known, "unassigned"), if ("unassigned" %in% c(before, after)) "unassigned")
  count <- function(i) {
    m <- matrix(0, length(lev), length(lev), dimnames = list(before = lev, after = lev))
    s <- rowsum(weights[i], (match(after[i], lev) - 1L) * length(lev) + match(before[i], lev))
    m[as.integer(rownames(s))] <- s
    m
  }
  m <- count(seq_len(n))
  stay <- diag(m)
  flow <- data.frame(class = lev, before = rowSums(m), after = colSums(m), stay = stay, leave = rowSums(m) - stay,
                     arrive = colSums(m) - stay, net = colSums(m) - rowSums(m), row.names = NULL)
  by <- NULL
  if (!is.null(sample)) {
    sample <- cell_vector(sample, "sample", n)
    by <- vapply(split(seq_len(n), sample), count, m)
    names(dimnames(by)) <- c("before", "after", "sample")
  }
  structure(list(table = m, flow = flow, by_sample = by), class = "csm_transition")
}

#' @export
print.csm_transition <- function(x, digits = 1, ...) {
  cat("cells by class before (rows) and after (columns), % of the row\n")
  print(round(100 * x$table / pmax(rowSums(x$table), 1e-300), digits))
  f <- x$flow
  f[-1] <- lapply(f[-1], round, digits)
  print(f, row.names = FALSE)
  invisible(x)
}


#' Split a difference in abundance into composition and state
#'
#' When cells of both conditions have a type that does not depend on the
#' classifier, no simulation is needed to see why the classifier reports another
#' abundance. The share of a class is the sum over types of (share of the type)
#' x (fraction of its cells put into the class). The difference between two
#' conditions then splits exactly into three parts (Kitagawa-Oaxaca-Blinder):
#' `composition`, the types change their share and are classified as in the
#' reference; `state`, the types keep their share but are classified
#' differently; and `interaction`, what needs both.
#'
#' The `state` part is what [csm()] predicts by simulation, so the two can be
#' compared. The split is only as good as the types: if they were derived from
#' expression, a change of state is partly counted as composition.
#'
#' @param type The type of each cell.
#' @param assigned The class the classifier gave to each cell. Cells with `NA` in
#'   either are left out.
#' @param condition,reference,sample As in [csm_shift()].
#' @param weights Optional weight of each cell. By default all samples of a
#'   condition count the same if `sample` is given, and all cells otherwise.
#' @return A data frame with the share of each class in both conditions, the
#'   difference and its three parts, all in percentage points. The attributes
#'   `from` and `to` hold the classification tables (types x classes).
#' @seealso [csm()]
#' @export
csm_decompose <- function(type, assigned, condition, reference, sample = NULL, weights = NULL) {
  n <- length(type)
  type <- as.character(type)
  assigned <- cell_vector(assigned, "assigned", n)
  condition <- cell_vector(condition, "condition", n)
  lev <- unique(condition[!is.na(condition)])
  if (length(lev) != 2L || !reference %in% lev)
    stop("`condition` must hold exactly 2 conditions, one of them `reference`", call. = FALSE)
  use <- !is.na(type) & !is.na(assigned) & !is.na(condition)
  if (!is.null(sample)) use <- use & !is.na(cell_vector(sample, "sample", n))
  if (is.null(weights)) {
    weights <- if (is.null(sample)) rep(1, n) else sample_weights(sample, condition, use)
  } else if (length(weights) != n) stop("`weights` must have one value per cell", call. = FALSE)
  types <- sort(unique(type[use]))
  classes <- sort(unique(assigned[use]))
  tab <- function(i) class_table(match(type[i], types), match(assigned[i], classes), weights[i], types, classes)
  split_difference(tab(use & condition == reference), tab(use & condition != reference))
}

# Every sample of a condition gets a total weight of one
sample_weights <- function(sample, condition, use) {
  g <- paste(condition, sample, sep = "\r")
  size <- table(g[use])
  ifelse(use, 1 / as.vector(size[g]), 0)
}

# Joint shares of type and class, given as positions in `types` and `classes`
class_table <- function(type, class, w, types, classes) {
  m <- matrix(0, length(types), length(classes), dimnames = list(types, classes))
  m[] <- sum_by(w, (class - 1L) * length(types) + type, length(m))
  m / sum(m)
}

split_difference <- function(a, b) {
  share <- list(rowSums(a), rowSums(b))
  # A type missing from one condition is classified as in the other
  rows <- function(m, other) {
    r <- m / rowSums(m)
    alt <- other / rowSums(other)
    void <- rowSums(m) == 0
    r[void, ] <- alt[void, ]
    r[!is.finite(r)] <- 0
    r
  }
  from <- rows(a, b)
  to <- rows(b, a)
  pp <- function(x) 100 * as.vector(x)
  out <- data.frame(class = colnames(a), reference = pp(colSums(a)), altered = pp(colSums(b)),
                    difference = pp(colSums(b) - colSums(a)),
                    composition = pp((share[[2]] - share[[1]]) %*% from),
                    state = pp(share[[1]] %*% (to - from)),
                    interaction = pp((share[[2]] - share[[1]]) %*% (to - from)))
  structure(out, from = from, to = to)
}

# Counterfactual simulation of cell states: marker sets, the classifiers whose
# abundance estimates are put to the test, and the change of expression within
# each cell type between two conditions.

#' Marker sets of cell types
#'
#' Finds the genes that a type detects more often than all other cells do, and
#' control genes that all types detect about equally often. Use the cells of the
#' reference condition only: markers chosen with cells of the altered condition
#' would already contain the change that is to be studied.
#'
#' @param counts Raw counts with genes in rows and cells in columns, in any form
#'   that [cnmf_prepare()] accepts.
#' @param type The cell type of each cell.
#' @param n Keep at most this many markers per type, the most specific first.
#' @param min_rate,min_diff,min_ratio A marker is detected in at least `min_rate`
#'   of the cells of its type, and exceeds the detection rate of all other cells
#'   by `min_diff` and by a factor of `min_ratio`.
#' @param min_markers Types with fewer markers are left out, with a warning.
#' @param exclude Genes that must not become markers or controls, such as those
#'   the annotation itself was based on.
#' @param n_controls,control_rate The controls are the `n_controls` genes whose
#'   detection rate differs least between types, among those that every type
#'   detects in at least `control_rate` of its cells.
#' @return A list of class `csm_markers`: `markers` (a named list of gene names,
#'   by decreasing specificity), `controls`, `available` (how many genes
#'   qualified for each type) and `rate` (detection rates, genes x types).
#' @seealso [csm_classifier()], [csm()]
#' @export
csm_markers <- function(counts, type, n = 24L, min_rate = 0.15, min_diff = 0.1, min_ratio = 1.5,
                        min_markers = 4L, exclude = NULL, n_controls = 12L, control_rate = 0.3) {
  counts <- as_counts(counts)
  type <- cell_vector(type, "type", ncol(counts))
  n <- check_count(n, "n")
  min_markers <- check_count(min_markers, "min_markers")
  n_controls <- check_count(n_controls, "n_controls", 0L)
  size <- table(type)
  if (length(size) < 2L) stop("`type` must hold at least 2 cell types", call. = FALSE)
  size <- stats::setNames(as.vector(size), names(size))
  hit <- as.matrix(detected(counts) %*% indicator(type, names(size)))
  rate <- hit / rep(size, each = nrow(hit))
  rest <- (rowSums(hit) - hit) / rep(sum(size) - size, each = nrow(hit))
  free <- !rownames(rate) %in% exclude
  ok <- free & rate >= min_rate & rate - rest >= min_diff & rate >= min_ratio * rest
  sets <- lapply(names(size), function(t) {
    g <- which(ok[, t])
    rownames(rate)[g[order(rest[g, t] - rate[g, t])]]
  })
  names(sets) <- names(size)
  available <- lengths(sets)
  few <- available < min_markers
  if (any(few)) warning("left out types with fewer than ", min_markers, " markers: ",
                        paste(names(sets)[few], collapse = ", "), call. = FALSE)
  if (sum(!few) < 2L) stop("fewer than 2 types have enough markers", call. = FALSE)
  low <- apply(rate, 1, min)
  spread <- apply(rate, 1, max) - low
  even <- which(free & low >= control_rate & !rownames(rate) %in% unlist(sets))
  controls <- rownames(rate)[even[order(spread[even])]]
  structure(list(markers = lapply(sets[!few], utils::head, n), controls = utils::head(controls, n_controls),
                 available = available, rate = rate), class = "csm_markers")
}

#' @export
print.csm_markers <- function(x, ...) {
  cat("markers of", length(x$markers), "cell types\n")
  for (t in names(x$markers))
    cat(sprintf("  %s: %d of %d (%s)\n", t, length(x$markers[[t]]), x$available[[t]],
                paste(utils::head(x$markers[[t]], 5), collapse = ", ")))
  cat("  controls:", paste(utils::head(x$controls, 8), collapse = ", "), "\n")
  invisible(x)
}

#' Classify cells by expression
#'
#' Builds a simple classifier from annotated cells of the reference condition.
#' [csm()] asks what this classifier reports when the cells stay the same and
#' only their expression changes. Any other annotation workflow can be tested in
#' its place, as a function that takes counts and returns one label per cell.
#'
#' `"markers"` gives a cell to the type with the largest fraction of its markers
#' detected. Cells without any marker, and ties, stay unassigned (`NA`).
#' `"profile"` gives it to the type whose mean expression profile makes its
#' counts most likely (multinomial model, all types equally likely beforehand).
#'
#' @param counts,type Raw counts and cell types of the reference condition.
#' @param method `"markers"` or `"profile"`, see above.
#' @param markers The result of [csm_markers()], or a named list of gene names.
#'   With `"profile"`, only these genes are used; `NULL` uses all of them.
#' @param half `"A"` and `"B"` use every other marker, starting with the first
#'   and the second. The two halves share no gene, unless a gene marks two types,
#'   and so give two readings of the same cells.
#' @param pseudocount Added to each gene and type, in counts per 10,000, so that
#'   a gene never seen in a type does not rule it out.
#' @return An object of class `csm_classifier` for `predict()`, which returns one
#'   label per cell, or `NA`.
#' @seealso [csm()]
#' @export
csm_classifier <- function(counts, type, method = c("markers", "profile"), markers = NULL,
                           half = c("all", "A", "B"), pseudocount = 0.1) {
  method <- match.arg(method)
  half <- match.arg(half)
  counts <- as_counts(counts)
  type <- cell_vector(type, "type", ncol(counts))
  if (is.null(markers) && (method == "markers" || half != "all")) markers <- csm_markers(counts, type)
  sets <- if (inherits(markers, "csm_markers")) markers$markers else markers
  if (!is.null(sets)) {
    if (!is.list(sets) || is.null(names(sets)) || length(sets) < 2L)
      stop("`markers` must be a named list with the genes of at least 2 types", call. = FALSE)
    if (half != "all") sets <- lapply(sets, function(g) g[seq_along(g) %% 2L == (half == "A")])
    sets <- lapply(sets, intersect, rownames(counts))
    if (any(lengths(sets) == 0L)) stop("no markers left for ", paste(names(sets)[lengths(sets) == 0L], collapse = ", "),
                                       call. = FALSE)
  }
  genes <- if (is.null(sets)) rownames(counts) else unique(unlist(sets, use.names = FALSE))
  if (method == "markers") {
    w <- vapply(sets, function(g) (genes %in% g) / length(g), numeric(length(genes)))
  } else {
    pseudocount <- check_number(pseudocount, "pseudocount", .Machine$double.eps)
    lev <- if (is.null(sets)) sort(unique(type[!is.na(type)])) else names(sets)
    miss <- setdiff(lev, type)
    if (length(miss)) stop("no cells of type ", paste(miss, collapse = ", "), call. = FALSE)
    total <- as.matrix(counts %*% indicator(type, lev))
    share <- total[genes, , drop = FALSE] / rep(colSums(total), each = length(genes)) * 1e4 + pseudocount
    w <- log(share / rep(colSums(share), each = length(genes)))
  }
  dimnames(w) <- list(genes, colnames(w))
  structure(list(method = method, weights = w, genes = genes, types = colnames(w), half = half),
            class = "csm_classifier")
}

#' @export
predict.csm_classifier <- function(object, newdata, ...) {
  newdata <- as_counts(newdata, "newdata")
  g <- intersect(object$genes, rownames(newdata))
  if (length(g) < length(object$genes))
    warning(length(object$genes) - length(g), " of ", length(object$genes), " genes of the classifier are missing",
            call. = FALSE)
  if (!length(g)) stop("the data shares no genes with the classifier", call. = FALSE)
  classify(object, newdata[g, , drop = FALSE])
}

# As predict(), for a dgCMatrix that is known to hold the genes
classify <- function(object, x) {
  k <- .Call(C_csm_classify, x@p, x@i, x@x, t(object$weights[rownames(x), , drop = FALSE]), object$method == "markers")
  stats::setNames(object$types[k], colnames(x))
}

#' @export
print.csm_classifier <- function(x, ...) {
  cat(sprintf("cell classifier (%s): %d types, %d genes%s\n", x$method, length(x$types), length(x$genes),
              if (x$half == "all") "" else paste0(", marker half ", x$half)))
  invisible(x)
}


#' Change of expression within cell types
#'
#' Estimates how expression differs between two conditions within each cell
#' type. [csm_simulate()] then applies this change to cells of the reference
#' condition.
#'
#' Cells are compared within strata of similar depth and, if samples were
#' measured in both conditions, within the same sample. Strata are combined with
#' Mantel-Haenszel weights, so a patient who contributes many cells to one
#' condition only does not pass for a change of expression.
#'
#' `engine = "gene"` describes every gene on its own, by its detection rate or
#' its share of the counts. `engine = "program"` describes the usages of gene
#' expression programs: the distribution of each usage within a type is mapped
#' onto the one of the altered condition, rank by rank. Genes of a program then
#' change together, and cells keep their differences.
#'
#' The change is measured within the given labels. If the labels of the altered
#' condition were themselves derived from expression, cells that changed enough
#' to be labelled as another type are missing from their own type and mixed into
#' the other. The estimate is then usually too small. See `dose` in [csm()].
#'
#' @param counts Raw counts of all cells of both conditions.
#' @param type The cell type of each cell. The labels should not come from the
#'   classifier that is tested.
#' @param condition The condition of each cell; exactly two are used. Cells with
#'   `NA` are ignored.
#' @param reference Which value of `condition` is the reference.
#' @param sample Optional sample or patient of each cell.
#' @param engine `"gene"` or `"program"`, see above.
#' @param measure For `"gene"`: `"detection"`, the fraction of cells with at
#'   least one count, or `"mean"`, the share of the counts. Detection says nothing
#'   about genes that are always detected.
#' @param programs For `"program"`: a [cnmf_consensus()] result, or a matrix of
#'   genes x programs in units of expression (such as TPM, not z-scores).
#' @param features Genes or programs that change. All others are left as they
#'   are, which shows what a few of them do alone.
#' @param depth Depth of each cell, used for the strata; total counts by default.
#' @param bins Number of depth strata.
#' @param min_cells Types with fewer cells than this in one of the conditions are
#'   not changed.
#' @param threads Number of threads for fitting usages.
#' @return An object of class `csm_shift`. For `"gene"` it holds `from` and `to`,
#'   the values in the reference and the altered condition (genes x types).
#' @seealso [csm_simulate()], [csm()]
#' @export
csm_shift <- function(counts, type, condition, reference, sample = NULL, engine = c("gene", "program"),
                      measure = c("detection", "mean"), programs = NULL, features = NULL, depth = NULL,
                      bins = 4L, min_cells = 80L, threads = cnmf_threads()) {
  engine <- match.arg(engine)
  measure <- match.arg(measure)
  counts <- as_counts(counts)
  d <- csm_design(counts, type, condition, reference, sample, depth, bins)
  min_cells <- check_count(min_cells, "min_cells")
  if (engine == "gene") {
    genes <- if (is.null(features)) rownames(counts) else check_features(features, rownames(counts))
    return(gene_shift(counts[genes, , drop = FALSE], d, measure, min_cells))
  }
  p <- as_programs(programs, rownames(counts))
  if (!is.null(features)) features <- check_features(features, colnames(p$share))
  usage <- program_usage(counts, p, threads)
  program_shift(usage, d, usual_shares(p, usage, d$use), features, min_cells)
}

#' @export
print.csm_shift <- function(x, ...) {
  if (x$engine == "gene") {
    r <- abs(log2((x$to + 1e-6) / (x$from + 1e-6)))
    cat(sprintf("change within %d cell types, %d genes (%s)\n", ncol(x$from), nrow(x$from), x$measure))
    cat(sprintf("  median |log2 ratio|: %s\n",
                paste(sprintf("%s %.2f", colnames(r), apply(r, 2, median)), collapse = ", ")))
  } else {
    cat(sprintf("change within %d cell types, %d programs, %d genes\n", length(x$maps),
                ncol(x$programs$share), nrow(x$programs$share)))
  }
  if (length(x$unchanged)) cat("  too few cells, not changed:", paste(x$unchanged, collapse = ", "), "\n")
  cat(if (x$paired) "  compared within samples and depth strata\n" else "  compared within depth strata\n")
  invisible(x)
}

# ---- internals --------------------------------------------------------------

cell_vector <- function(x, name, n) {
  if (length(x) != n) stop("`", name, "` must have one value per cell", call. = FALSE)
  as.character(x)
}

check_features <- function(features, known) {
  miss <- setdiff(features, known)
  if (length(miss)) stop("unknown `features`: ", paste(utils::head(miss, 3), collapse = ", "), call. = FALSE)
  unique(features)
}

detected <- function(x) {
  x@x <- rep(1, length(x@x))
  x
}

# cells x levels, with the weight of each cell; other cells get empty rows
indicator <- function(f, levels, w = 1) {
  j <- match(f, levels)
  ok <- !is.na(j) & rep_len(w, length(f)) > 0
  Matrix::sparseMatrix(which(ok), j[ok], x = rep_len(w, length(f))[ok], dims = c(length(f), length(levels)),
                       dimnames = list(NULL, levels))
}

# What is known about each cell, and the stratum in which it is compared
csm_design <- function(counts, type, condition, reference, sample, depth = NULL, bins = 4L) {
  n <- ncol(counts)
  type <- cell_vector(type, "type", n)
  condition <- cell_vector(condition, "condition", n)
  lev <- unique(condition[!is.na(condition)])
  if (length(reference) != 1L || !reference %in% lev) stop("`reference` must be one of the values of `condition`",
                                                           call. = FALSE)
  if (length(lev) != 2L) stop("`condition` must hold exactly 2 conditions; set the others to NA", call. = FALSE)
  altered <- condition != reference
  has_sample <- !is.null(sample)
  sample <- if (has_sample) cell_vector(sample, "sample", n) else rep("all", n)
  total <- as.vector(Matrix::colSums(counts))
  if (is.null(depth)) depth <- total
  if (!is.numeric(depth) || length(depth) != n || anyNA(depth))
    stop("`depth` must be one number per cell", call. = FALSE)
  bins <- check_count(bins, "bins")
  use <- !is.na(altered) & !is.na(type) & !is.na(sample)
  cut <- unique(quantile(depth[use], seq_len(bins - 1L) / bins, names = FALSE))
  bin <- findInterval(depth, cut)
  both <- intersect(sample[use & altered], sample[use & !altered])
  paired <- has_sample && length(both) > 0L
  cell <- paste(type, if (paired) sample, bin, sep = "\r")
  group <- match(cell, unique(cell))
  types <- sort(unique(type[use]))
  list(type = type, altered = altered, sample = sample, has_sample = has_sample, use = use, total = total,
       types = types, type_id = replace(match(type, types), !use, NA), group = group, n_group = max(group),
       paired = paired, both = both, reference = reference, altered_name = setdiff(lev, reference))
}

# Mantel-Haenszel weights of the cells within strata. `times` is how often each
# cell was drawn in a bootstrap.
overlap_weights <- function(d, altered = d$altered, times = NULL)
  .Call(C_csm_overlap, d$group, altered, if (is.null(times)) as.numeric(d$use) else as.numeric(d$use * times), d$n_group)

# Sums of w by groups that are numbered from one
sum_by <- function(w, group, n) .Call(C_sum_by, group, as.numeric(w), n)

shift_types <- function(d, altered, min_cells) {
  k <- length(d$types)
  n <- matrix(tabulate(d$type_id[d$use] + k * altered[d$use], 2L * k), k)
  ok <- pmin(n[, 1], n[, 2]) >= min_cells
  if (!any(ok)) stop("no cell type has ", min_cells, " cells in both conditions", call. = FALSE)
  list(change = d$types[ok], keep = d$types[!ok], id = match(d$type_id, which(ok)))
}

gene_shift <- function(x, d, measure, min_cells, altered = d$altered, times = NULL) {
  t <- shift_types(d, altered, min_cells)
  w <- overlap_weights(d, altered, times)
  k <- length(t$change)
  detection <- measure == "detection"
  m <- .Call(C_csm_rates, x@p, x@i, if (!detection) x@x, nrow(x), t$id + k * altered, w,
             if (detection) w else w * d$total, 2L * k)
  side <- function(j) matrix(m[, j], nrow(x), dimnames = list(rownames(x), t$change))
  from <- side(seq_len(k))
  to <- side(k + seq_len(k))
  # A type without any stratum that holds both conditions cannot be compared
  void <- colSums(is.finite(from)) == 0 | colSums(is.finite(to)) == 0
  structure(list(engine = "gene", measure = measure, from = from[, !void, drop = FALSE], to = to[, !void, drop = FALSE],
                 unchanged = c(t$keep, t$change[void]), paired = d$paired), class = "csm_shift")
}

# Programs as shares of the counts, and the gene scales used to fit usages
as_programs <- function(x, genes) {
  if (is.null(x)) stop("`programs` is needed for engine = \"program\"", call. = FALSE)
  if (inherits(x, "cnmfx_consensus")) x <- x$spectra_tpm
  if (is.data.frame(x) || is(x, "Matrix")) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x) || is.null(rownames(x)))
    stop("`programs` must be a cnmf_consensus() result or a matrix with gene names as row names", call. = FALSE)
  if (is.null(colnames(x))) colnames(x) <- paste0("P", seq_len(ncol(x)))
  if (anyNA(x) || min(x) < 0) stop("`programs` must hold non-negative values, such as TPM", call. = FALSE)
  g <- intersect(rownames(x), genes)
  if (length(g) < 2L) stop("the data shares no genes with `programs`", call. = FALSE)
  if (length(g) < nrow(x) / 2)
    warning("less than half of the genes of `programs` are in the data", call. = FALSE)
  x <- x[g, , drop = FALSE]
  if (any(colSums(x) == 0)) stop("some `programs` have no genes in the data", call. = FALSE)
  list(share = x / rep(colSums(x), each = nrow(x)), genes = g)
}

# Usages that sum to one, fitted to shares scaled by the variation of each gene.
# `sd` comes from the data unless given, so new cells use the same scales.
program_usage <- function(counts, p, threads, sd = NULL) {
  x <- if (identical(p$genes, rownames(counts))) counts else counts[p$genes, , drop = FALSE]
  scaled <- .Call(C_csm_scale, x@p, x@i, x@x, nrow(x), sd)
  x@x <- scaled[[1]]
  sd <- scaled[[2]]
  u <- unit_rows(fit_usage(x, p$share / sd, 0, threads))
  dimnames(u) <- list(colnames(counts), colnames(p$share))
  structure(u, sd = sd)
}

# The mean share of every gene that the programs explain
usual_shares <- function(p, usage, use) {
  p$level <- as.vector(p$share %*% colSums(usage[use, , drop = FALSE])) / sum(use)
  p
}

# For each program, the cells by increasing usage
usage_order <- function(usage) {
  o <- vapply(seq_len(ncol(usage)), function(k) order(usage[, k]), integer(nrow(usage)))
  matrix(o, nrow(usage))
}

# `sorted` is usage_order(usage), which does not depend on the weights
program_shift <- function(usage, d, p, features, min_cells, altered = d$altered, times = NULL, sorted = usage_order(usage)) {
  t <- shift_types(d, altered, min_cells)
  w <- overlap_weights(d, altered, times)
  k <- if (is.null(features)) seq_len(ncol(usage)) else match(features, colnames(usage))
  part <- function(m) if (is.null(features)) m else m[, k, drop = FALSE]
  group <- 2L * (t$id - 1L) + altered
  maps <- .Call(C_csm_steps, part(usage), part(sorted), replace(group, is.na(group), -1L), w, length(t$change))
  names(maps) <- t$change
  void <- vapply(maps, is.null, NA)
  structure(list(engine = "program", programs = p, usage = usage, maps = lapply(maps[!void], stats::setNames, colnames(usage)[k]),
                 unchanged = c(t$keep, t$change[void]), paired = d$paired), class = "csm_shift")
}

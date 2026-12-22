# Reference, ratio, spatial pooling, covariates and the gene variance that the
# null of activity_geometry() is built from.

#' Build an expression reference
#'
#' Averages the samples of an atlas into the level each gene sits at, which
#' [activity_ratio()] divides by. The average is weighted by the counts of each
#' sample, so it equals the scaled expression of all samples pooled.
#'
#' With `group`, one reference is also built per group with that group's own
#' samples left out. Scoring a sample against the reference of its own study
#' would let its idiosyncrasies cancel, which flatters any later measure of
#' reproducibility; [activity_ratio()] picks the leave-one-out reference
#' automatically when it is given a `group`.
#'
#' @param x Summed counts per sample: genes x samples, or a named list of named
#'   count vectors. Sparse matrices are accepted.
#' @param group Optional grouping of the samples, such as the study each came
#'   from, as a vector along the columns of `x`.
#' @param weights Total counts of each sample. Taken as the column sums of `x`,
#'   which is right when `x` holds raw counts.
#' @param scale Counts are scaled to this total per sample before averaging.
#' @param min_present Keep genes seen in at least this fraction of samples.
#' @param verbose Print progress?
#' @return An object of class `activity_reference`: a list with the reference
#'   (`reference`), one reference per left-out group (`leave_out`, genes x
#'   groups, or `NULL`), the genes kept and the settings.
#' @seealso [activity_ratio()]
#' @examples
#' counts <- matrix(rpois(300, 20), 30,
#'                  dimnames = list(paste0("g", 1:30), paste0("s", 1:10)))
#' activity_reference(counts, group = rep(c("A", "B"), each = 5), verbose = FALSE)
#' @export
activity_reference <- function(x, group = NULL, weights = NULL, scale = 1e5,
                               min_present = 0.95, verbose = TRUE) {
  scale <- check_number(scale, "scale", .Machine$double.eps)
  if (!is.numeric(min_present) || length(min_present) != 1L || is.na(min_present) ||
      min_present < 0 || min_present > 1)
    stop("`min_present` must be a single number between 0 and 1", call. = FALSE)
  x <- as_sample_matrix(x)
  if (ncol(x) < 2L) stop("a reference needs at least 2 samples", call. = FALSE)
  if (is.null(weights)) weights <- as.vector(Matrix::colSums(x))
  if (!is.numeric(weights) || length(weights) != ncol(x) || anyNA(weights) || any(weights <= 0))
    stop("`weights` must be one positive number per sample", call. = FALSE)

  present <- as.vector(Matrix::rowSums(x > 0)) / ncol(x)
  keep <- present >= min_present
  if (!any(keep)) stop("no gene is present in ", min_present, " of the samples", call. = FALSE)
  say(verbose, sum(keep), " of ", nrow(x), " genes are present in at least ",
      round(100 * min_present), "% of ", ncol(x), " samples")
  x <- as.matrix(x[keep, , drop = FALSE])
  e <- x / rep(weights, each = nrow(x)) * scale

  num <- as.vector(e %*% weights)
  den <- sum(weights)
  ref <- num / den
  names(ref) <- rownames(x)

  out <- NULL
  if (!is.null(group)) {
    group <- as.character(group)
    if (length(group) != ncol(x)) stop("`group` must have one value per sample", call. = FALSE)
    lev <- sort(unique(group))
    if (length(lev) < 2L) stop("`group` must name at least 2 groups for a leave-one-out reference", call. = FALSE)
    out <- vapply(lev, function(g) {
      i <- group == g
      left <- den - sum(weights[i])
      if (left <= 0) stop("group '", g, "' holds every sample, so nothing is left to build its reference from",
                          call. = FALSE)
      (num - as.vector(e[, i, drop = FALSE] %*% weights[i])) / left
    }, numeric(nrow(x)))
    rownames(out) <- rownames(x)
    say(verbose, "one reference per left-out group, for ", length(lev), " groups")
  }
  structure(list(reference = ref, leave_out = out, genes = rownames(x), scale = scale,
                 n_samples = ncol(x), weights = weights, group = group,
                 min_present = min_present), class = "activity_reference")
}

as_sample_matrix <- function(x) {
  if (is.list(x) && !is.data.frame(x) && !is(x, "Matrix")) {
    if (!length(x) || !all(vapply(x, is.numeric, NA)))
      stop("a list of samples must hold named numeric vectors", call. = FALSE)
    if (any(vapply(x, function(v) is.null(names(v)), NA)))
      stop("every sample vector needs gene names", call. = FALSE)
    genes <- sort(Reduce(union, lapply(x, names)), method = "radix")
    nm <- names(x)
    if (is.null(nm) || !all(nzchar(nm))) nm <- paste0("s", seq_along(x))
    m <- matrix(0, length(genes), length(x), dimnames = list(genes, nm))
    for (i in seq_along(x)) m[names(x[[i]]), i] <- x[[i]]
    return(m)
  }
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) && !is(x, "Matrix")) stop("`x` must be a matrix or a list of named vectors", call. = FALSE)
  if (is.null(rownames(x))) stop("`x` needs gene names as row names", call. = FALSE)
  if (is.null(colnames(x))) colnames(x) <- paste0("s", seq_len(ncol(x)))
  x
}

#' @export
print.activity_reference <- function(x, ...) {
  cat(sprintf("activity reference: %d genes from %d samples, scaled to %g\n",
              length(x$genes), x$n_samples, x$scale))
  if (!is.null(x$leave_out))
    cat("  with one reference per left-out group, for", ncol(x$leave_out), "groups\n")
  q <- stats::quantile(x$reference, c(0, 0.5, 1), names = FALSE)
  cat(sprintf("  levels: min %.3g, median %.3g, max %.3g\n", q[1], q[2], q[3]))
  invisible(x)
}


#' Sum counts into spatial units
#'
#' Adds up the counts of the spots of each unit, such as a square tile or a
#' disc around a spot. Pooling counts is exact rather than approximate: because
#' [activity_ratio()] and [activity_score()] are linear in the counts apart
#' from the per-unit normalisation, the score of a pool equals the mean of the
#' scores of its spots weighted by their share of the RNA.
#'
#' @param counts Raw counts, genes x spots.
#' @param by One unit label per spot, or a list of spot indices per unit. Units
#'   come back in the order the labels first appear, or in the level order of a
#'   factor, not sorted as text.
#' @param min_spots Drop units with fewer spots than this.
#' @return A matrix of genes x units, with the number of spots and the total
#'   counts of each unit in the attributes `n_spots` and `total`.
#' @seealso [activity_ratio()]
#' @examples
#' counts <- matrix(rpois(200, 5), 20, 10, dimnames = list(paste0("g", 1:20), NULL))
#' dim(activity_pool(counts, rep(c("t1", "t2"), each = 5), min_spots = 2))
#' @export
activity_pool <- function(counts, by, min_spots = 1L) {
  min_spots <- check_count(min_spots, "min_spots", 1L)
  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!is.matrix(counts) && !is(counts, "Matrix"))
    stop("`counts` must be a matrix or a sparse Matrix", call. = FALSE)
  if (is.null(rownames(counts))) stop("`counts` needs gene names as row names", call. = FALSE)
  if (is.list(by)) {
    if (is.null(names(by))) names(by) <- paste0("u", seq_along(by))
    idx <- by
  } else {
    if (length(by) != ncol(counts)) stop("`by` must have one value per spot", call. = FALSE)
    # Keep the order the labels appear in, not the text order split() would give,
    # so that numeric labels do not come back as 1, 10, 100, 2
    f <- if (is.factor(by)) droplevels(by) else factor(as.character(by), levels = unique(as.character(by)))
    idx <- split(seq_len(ncol(counts)), f)
  }
  n <- lengths(idx)
  idx <- idx[n >= min_spots]
  if (!length(idx)) stop("no unit has ", min_spots, " spots or more", call. = FALSE)
  # Support arbitrary R subscripts on the general path.
  plain <- all(vapply(idx, function(j)
    is.integer(j) && !is.object(j) && is.null(dim(j)) && !anyNA(j) &&
      all(j >= 1L & j <= ncol(counts)), logical(1)))
  if (plain && is(counts, "dgCMatrix")) {
    out <- .Call(C_pool_sparse, counts@p, counts@i, counts@x, nrow(counts), idx)
  } else if (plain && is.matrix(counts) && is.numeric(counts)) {
    storage.mode(counts) <- "double"
    out <- .Call(C_pool_dense, counts, idx)
  } else {
    out <- vapply(idx, function(j) as.vector(Matrix::rowSums(counts[, j, drop = FALSE])), numeric(nrow(counts)))
  }
  dimnames(out) <- list(rownames(counts), names(idx))
  structure(out, n_spots = lengths(idx), total = colSums(out))
}


#' Express counts relative to a reference
#'
#' Scales each unit to a fixed total and divides by the reference level of each
#' gene, giving the fold change minus one. A unit at the reference scores zero,
#' which is why a gene that the data does not carry can be left at zero without
#' biasing the result.
#'
#' @param counts Raw counts, genes x units. Sparse matrices are accepted.
#' @param reference An [activity_reference()] object, or a named vector of
#'   reference levels.
#' @param group The group of each unit, used to pick the reference that leaves
#'   that group out. One value, or one per unit. Ignored when the reference has
#'   no groups.
#' @param total Total counts of each unit. Taken as the column sums of `counts`,
#'   which is right only when `counts` still holds every gene; pass it
#'   explicitly when `counts` has been restricted.
#' @param floor Reference levels below this are raised to it, guarding against
#'   division by a level near zero.
#' @param verbose Print progress?
#' @return A matrix of genes x units, over the genes of the reference.
#' @seealso [activity_reference()], [activity_score()]
#' @export
activity_ratio <- function(counts, reference, group = NULL, total = NULL, floor = 1e-3, verbose = TRUE) {
  floor <- check_number(floor, "floor")
  if (is.numeric(reference) && !is.null(names(reference)) && is.null(dim(reference)))
    reference <- structure(list(reference = reference, leave_out = NULL, genes = names(reference),
                                scale = 1e5), class = "activity_reference")
  if (!inherits(reference, "activity_reference"))
    stop("`reference` must come from activity_reference(), or be a named vector", call. = FALSE)
  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!is.matrix(counts) && !is(counts, "Matrix"))
    stop("`counts` must be a matrix or a sparse Matrix", call. = FALSE)
  if (is.null(rownames(counts))) stop("`counts` needs gene names as row names", call. = FALSE)
  if (is.null(colnames(counts))) colnames(counts) <- paste0("u", seq_len(ncol(counts)))
  if (is.null(total)) total <- as.vector(Matrix::colSums(counts))
  if (!is.numeric(total) || length(total) != ncol(counts)) stop("`total` must be one number per unit", call. = FALSE)
  if (any(total <= 0)) stop(sum(total <= 0), " units have no counts; drop them first", call. = FALSE)

  genes <- reference$genes
  rn <- rownames(counts)
  first <- !duplicated(rn)
  if (!all(first)) warning("duplicated gene names in `counts`; the first of each was used", call. = FALSE)
  map <- match(rn, genes) - 1L
  map[is.na(map) | !first] <- -1L
  say(verbose, sum(map >= 0), " of ", length(genes), " reference genes are in the data")
  if (!any(map >= 0)) stop("the data shares no genes with the reference", call. = FALSE)

  if (!is.null(group) && !is.null(reference$leave_out)) {
    group <- as.character(group)
    if (length(group) == 1L) group <- rep(group, ncol(counts))
    if (length(group) != ncol(counts)) stop("`group` must be one value, or one per unit", call. = FALSE)
    miss <- setdiff(unique(group), colnames(reference$leave_out))
    if (length(miss)) stop("the reference has no left-out version for group(s) ",
                           paste(utils::head(miss, 3), collapse = ", "), call. = FALSE)
    den <- pmax(reference$leave_out[genes, , drop = FALSE], floor)
    grp <- match(group, colnames(reference$leave_out)) - 1L
  } else {
    if (!is.null(group)) say(verbose, "the reference has no groups, so `group` was ignored")
    den <- matrix(pmax(reference$reference[genes], floor), ncol = 1L)
    grp <- integer(ncol(counts))
  }
  storage.mode(den) <- "double"
  sfac <- reference$scale / total

  # One pass in C: the vectorized form allocates the result five times over
  if (is(counts, "Matrix") || inherits(counts, "sparseMatrix")) {
    x <- as(as(as(counts, "dMatrix"), "generalMatrix"), "CsparseMatrix")
    out <- .Call(C_ratio_sparse, x@p, x@i, x@x, map, sfac, den, grp, length(genes))
  } else {
    storage.mode(counts) <- "double"
    out <- .Call(C_ratio_dense, counts, map, sfac, den, grp, length(genes))
  }
  dimnames(out) <- list(genes, colnames(counts))
  out
}


#' Marker sets for composition and transcript quality
#'
#' The gene sets used by [activity_covariates()]: eight conserved lineage
#' markers, whose RNA shares stand in for cellular composition where no
#' annotation is available, and the spliceosome and nuclear speckle transcripts
#' whose share tracks the nuclear to cytoplasmic balance of a unit.
#'
#' @param what `"lineage"` or `"quality"`.
#' @return A named list of character vectors.
#' @examples
#' names(activity_markers())
#' @export
activity_markers <- function(what = c("lineage", "quality")) {
  what <- match.arg(what)
  if (what == "quality") return(list(splice = SPLICE_GENES))
  LINEAGE_MARKERS
}

LINEAGE_MARKERS <- list(
  fibroblast  = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP", "PDGFRB", "THY1", "POSTN", "FN1"),
  endothelial = c("PECAM1", "VWF", "CDH5", "CLDN5", "EGFL7", "PLVAP", "RAMP2", "AQP1"),
  tnk         = c("CD3D", "CD3E", "CD2", "TRBC2", "IL7R", "NKG7", "GZMA", "CD8A", "CCL5", "TRAC"),
  bplasma     = c("MS4A1", "CD79A", "CD79B", "IGHM", "MZB1", "JCHAIN", "IGHG1", "DERL3"),
  myeloid     = c("CD68", "CD14", "AIF1", "LYZ", "TYROBP", "FCER1G", "C1QA", "C1QB", "C1QC", "ITGAX"),
  epithelial  = c("EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "KRT7", "CLDN4", "CLDN7"),
  muscle      = c("ACTA2", "MYH11", "DES", "TAGLN", "CNN1"),
  cycling     = c("MKI67", "TOP2A", "PCNA", "CCNB1", "UBE2C")
)

SPLICE_GENES <- c("MALAT1", "NEAT1", "ARGLU1", "SRRT", "LUC7L", "LUC7L2", "LUC7L3", "CCNL1", "CCNL2",
                  "SON", "PNISR", "RBM25", "RBM39", "PRPF38B", "ZC3H13", "SCAF4", "SCAF8", "SFPQ", "NONO",
                  paste0("SRSF", 1:12), "TRA2A", "TRA2B", "DDX5", "DDX17",
                  "HNRNPA1", "HNRNPC", "HNRNPU", "HNRNPH1", "HNRNPK", "HNRNPM")

#' Composition and transcript quality of each unit
#'
#' Builds the covariates that [activity_residuals()] removes: the RNA share of
#' each lineage marker set, the sequencing depth, and four shares that track
#' transcript quality, being spliceosome and nuclear speckle transcripts,
#' ribosomal protein genes, mitochondrial genes and haemoglobin genes.
#'
#' Give the whole count matrix, not one restricted to the panel genes: the
#' quality genes are rarely in a panel, and the lineage shares must be taken
#' against all of the RNA.
#'
#' Shares sit on the unit interval and are strongly skewed, so they are passed
#' through a logit by default. The number of distinct genes a unit detects is
#' added for pooled units, where it is the other half of the same quality axis;
#' at the depth of a single spot it is not comparable and should be left out.
#'
#' @param counts Raw counts, genes x units, whole transcriptome.
#' @param markers Lineage marker sets. See [activity_markers()].
#' @param n_spots Spots per unit, from [activity_pool()]. Depth is then the
#'   mean counts per spot rather than the total.
#' @param logit Pass the four quality shares through a logit?
#' @param n_genes Add the log of the number of distinct genes detected?
#' @param clip Shares are held inside `[clip, 1 - clip]` before the logit.
#' @return A data frame with one row per unit.
#' @seealso [activity_residuals()]
#' @export
activity_covariates <- function(counts, markers = activity_markers(), n_spots = NULL,
                                logit = TRUE, n_genes = TRUE, clip = 1e-6) {
  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!is.matrix(counts) && !is(counts, "Matrix"))
    stop("`counts` must be a matrix or a sparse Matrix", call. = FALSE)
  if (is.null(rownames(counts))) stop("`counts` needs gene names as row names", call. = FALSE)
  clip <- check_number(clip, "clip")
  if (is.null(n_spots)) n_spots <- attr(counts, "n_spots")
  gn <- rownames(counts)
  total <- as.vector(Matrix::colSums(counts))
  if (any(total <= 0)) stop(sum(total <= 0), " units have no counts; drop them first", call. = FALSE)

  share <- function(sel) {
    if (!any(sel)) return(rep(0, ncol(counts)))
    as.vector(Matrix::colSums(counts[sel, , drop = FALSE])) / total
  }
  if (!is.list(markers) || is.null(names(markers)))
    stop("`markers` must be a named list of gene vectors", call. = FALSE)
  comp <- lapply(markers, function(gs) share(gn %in% gs))
  empty <- names(markers)[vapply(markers, function(gs) !any(gn %in% gs), NA)]
  if (length(empty))
    warning("no gene of marker set(s) ", paste(empty, collapse = ", "), " is in `counts`", call. = FALSE)

  qc <- list(splice = share(gn %in% SPLICE_GENES),
             ribo   = share(grepl("^RP[LS]", gn)),
             mito   = share(grepl("^MT-", gn)),
             hb     = share(grepl("^HB[ABDGQZ][0-9]?$", gn)))
  if (logit) qc <- lapply(qc, function(z) {
    z <- pmin(pmax(z, clip), 1 - clip)
    log(z / (1 - z))
  })

  depth <- if (is.null(n_spots)) log10(total) else {
    if (length(n_spots) != ncol(counts)) stop("`n_spots` must be one number per unit", call. = FALSE)
    log10(total / pmax(n_spots, 1))
  }
  out <- c(comp, list(depth = depth), qc)
  if (n_genes) {
    nz <- if (is(counts, "Matrix")) Matrix::colSums(counts > 0) else colSums(counts > 0)
    out$log_ngene <- log10(pmax(as.vector(nz), 1))
  }
  data.frame(out, row.names = colnames(counts), check.names = FALSE)
}


#' Gene variance within samples, and the samples that distort it
#'
#' Measures how much each gene's reference ratio varies between the units of
#' one sample, pooled over samples. [activity_geometry()] builds its null from
#' this: it is the variance that independent gene noise would carry into the
#' panel scores.
#'
#' A handful of slides can hold most of the variance of a whole atlas, and a
#' single gene can hold most of the variance of a slide. Both are reported, and
#' `keep_samples` and `keep_genes` give the filters: a sample whose mean
#' per-gene variance is more than `fold` times the median of all samples, and,
#' once those are gone, a gene for which one surviving sample still holds more
#' than `max_share` of the variance.
#'
#' @param ratio Reference ratios from [activity_ratio()], genes x units.
#' @param sample The sample each unit belongs to.
#' @param fold A sample above this multiple of the median is flagged.
#' @param max_share A gene with one sample above this share is flagged.
#' @param verbose Print progress?
#' @return An object of class `activity_variance`: a list with the pooled
#'   within-sample variance of the genes that pass (`variance`), per-sample and
#'   per-gene tables, the two filters, and the degrees of freedom.
#' @seealso [activity_geometry()]
#' @export
activity_variance <- function(ratio, sample, fold = 10, max_share = 0.25, verbose = TRUE) {
  fold <- check_number(fold, "fold", 1)
  max_share <- check_number(max_share, "max_share")
  if (is.data.frame(ratio)) ratio <- as.matrix(ratio)
  if (!is.numeric(ratio) || is.null(rownames(ratio)))
    stop("`ratio` must be a numeric matrix with gene names as row names", call. = FALSE)
  sample <- as.character(sample)
  if (length(sample) != ncol(ratio)) stop("`sample` must have one value per unit", call. = FALSE)
  idx <- split(seq_len(ncol(ratio)), sample)
  if (any(lengths(idx) < 2L))
    stop(sum(lengths(idx) < 2L), " samples have a single unit, so their variance is undefined; drop them",
         call. = FALSE)

  ss <- vapply(idx, function(j) {
    m <- ratio[, j, drop = FALSE]
    rowSums((m - rowMeans(m))^2)
  }, numeric(nrow(ratio)))
  rownames(ss) <- rownames(ratio)

  mean_ss <- colMeans(ss)
  med <- stats::median(mean_ss)
  samples <- data.frame(sample = colnames(ss), mean_ss = mean_ss,
                        fold = if (med > 0) mean_ss / med else NA_real_, row.names = NULL)
  keep_s <- samples$sample[is.na(samples$fold) | samples$fold <= fold]
  say(verbose, length(keep_s), " of ", ncol(ss), " samples kept; the dropped ones hold ",
      round(100 * (1 - sum(ss[, keep_s, drop = FALSE]) / sum(ss))), "% of all ratio variance")
  if (!length(keep_s)) stop("every sample was flagged; raise `fold`", call. = FALSE)

  ss2 <- ss[, keep_s, drop = FALSE]
  tot <- rowSums(ss2)
  top <- if (ncol(ss2) == 1L) tot else apply(ss2, 1L, max)
  genes <- data.frame(gene = rownames(ss2), sum_sq = tot,
                      max_share = ifelse(tot > 0, top / tot, NA_real_), row.names = NULL)
  keep_g <- genes$gene[tot > 0 & !is.na(genes$max_share) & genes$max_share <= max_share]
  say(verbose, length(keep_g), " of ", nrow(ss2), " genes kept")
  if (!length(keep_g)) stop("every gene was flagged; raise `max_share`", call. = FALSE)

  dof <- sum(lengths(idx[keep_s])) - length(keep_s)
  if (dof < 1L) stop("no degrees of freedom are left after the sample filter", call. = FALSE)
  v <- tot[keep_g] / dof
  structure(list(variance = v, samples = samples, genes = genes, keep_samples = keep_s,
                 keep_genes = keep_g, dof = dof, fold = fold, max_share = max_share),
            class = "activity_variance")
}

#' @export
print.activity_variance <- function(x, ...) {
  cat(sprintf("activity variance: %d genes, %d samples kept of %d, %d degrees of freedom\n",
              length(x$variance), length(x$keep_samples), nrow(x$samples), x$dof))
  f <- sort(x$samples$fold, decreasing = TRUE)
  cat(sprintf("  per-sample variance over the median: largest %.0fx, %d above %gx\n",
              f[1], sum(f > x$fold), x$fold))
  cat(sprintf("  genes dropped for one sample holding over %g of their variance: %d\n",
              x$max_share, nrow(x$genes) - length(x$keep_genes)))
  invisible(x)
}


#' Remove covariates from panel scores
#'
#' Fits each feature's scores on a design by least squares and keeps the
#' residual. Sample identity belongs in the design whenever several samples are
#' pooled, otherwise differences between slides dominate everything downstream.
#'
#' @param x Panel scores from [activity_score()], features x units.
#' @param formula A one-sided formula over the columns of `data`, such as
#'   `~ sample + depth`.
#' @param data A data frame with one row per unit, in the order of the columns
#'   of `x`.
#' @param verbose Print progress?
#' @return A matrix of the same shape as `x`, with the rank of the design in
#'   the attribute `rank`.
#' @seealso [activity_covariates()], [activity_geometry()]
#' @export
activity_residuals <- function(x, formula, data, verbose = TRUE) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.numeric(x) || is.null(dim(x))) stop("`x` must be a numeric matrix", call. = FALSE)
  if (!inherits(formula, "formula") || length(formula) != 2L)
    stop("`formula` must be one-sided, such as ~ sample + depth", call. = FALSE)
  if (!is.data.frame(data)) data <- as.data.frame(data)
  if (nrow(data) != ncol(x)) stop("`data` must have one row per unit (", ncol(x), ")", call. = FALSE)
  vars <- all.vars(formula)
  miss <- setdiff(vars, names(data))
  if (length(miss)) stop("`data` has no column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  bad <- vapply(data[vars], function(z) sum(is.na(z)), 0L)
  if (any(bad > 0)) stop("missing values in ", paste(names(bad)[bad > 0], collapse = ", "),
                         "; drop those units or fill the covariates", call. = FALSE)
  d <- stats::model.matrix(formula, data = data)
  keep <- apply(d, 2L, function(z) stats::sd(z) > 0)
  keep[1L] <- TRUE
  d <- d[, keep, drop = FALSE]
  q <- qr(d)
  if (q$rank < ncol(d))
    say(verbose, "the design has rank ", q$rank, " of ", ncol(d), " columns; the extra ones add nothing")
  say(verbose, "removing ", q$rank, " degrees of freedom from ", nrow(x), " features over ", ncol(x), " units")
  r <- t(qr.resid(q, t(x)))
  dimnames(r) <- dimnames(x)
  structure(r, rank = q$rank)
}

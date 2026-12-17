#' Infer program usages in new data
#'
#' Fits the usages of known programs to a query dataset, as starCAT (*CAT) does.
#' The programs stay fixed, so usages of different datasets can be compared, and
#' programs that are too rare to be found in the query alone can still be seen.
#'
#' The counts of the genes shared with the reference are divided by their
#' standard deviation *in the query*, and the usages are the non-negative
#' weights of the programs that fit each cell best. Because of this scaling the
#' query should hold the mixture of cells you want to compare. Do not run
#' different groups of cells separately.
#'
#' `method = "mu"`, the default, repeats the multiplicative updates of the Python
#' starCAT and gives the same usages. They stop early, usually after 20 to 60
#' iterations, when the error of the whole query hardly improves compared with
#' the error at the start. This smooths the usages, so they agree better between
#' two halves of the same counts than the exact solution does. But a program with
#' very large values, such as one left over from antibody tags, inflates the error
#' at the start, and the updates then stop too early for all programs. Remove such
#' programs from the reference first.
#'
#' `method = "nnls"` solves the least squares problem exactly. Every cell is
#' solved on its own, and the scale of a program does not affect the others. Most
#' usages become 0, and they are noisier, above all with many similar programs.
#' The thresholds and labels of published scores were set for `"mu"`; with
#' `"nnls"` there is a warning when such scores are returned.
#'
#' @param query Raw counts with **genes in rows and cells in columns**, in any
#'   form that [cnmf_prepare()] accepts. Do not normalize or select genes.
#' @param reference The programs: an object from [cnmf_merge()] or
#'   [cnmf_consensus()], an object from [starcat_reference()], a matrix with genes
#'   in rows and programs in columns, the path of a starCAT reference file (`.tsv`
#'   or `.txt`, programs in rows), or the name of a published reference such as
#'   `"TCAT.V1"`.
#' @param method `"mu"` or `"nnls"`, see above.
#' @param scores Optional path of a starCAT `.scores.yaml` file. Published
#'   references bring their own.
#' @param threads Number of threads.
#' @param verbose Print progress?
#' @return A list of class `starcat`:
#'   \describe{
#'     \item{usage}{cells x programs}
#'     \item{usage_norm}{the same, scaled to sum to one in each cell}
#'     \item{scores}{data frame with the scores of the reference, or `NULL`}
#'     \item{genes}{the genes used}
#'     \item{method, iterations}{the method used, and the iterations of `"mu"`}
#'   }
#' @references Kotliar D, et al. Reproducible single-cell annotation of programs
#'   underlying T cell subsets, activation states and functions. Nature Methods
#'   2025;22:1964-1980. \doi{10.1038/s41592-025-02793-1}
#' @export
starcat <- function(query, reference, method = c("mu", "nnls"), scores = NULL, threads = cnmf_threads(),
                    verbose = TRUE) {
  method <- match.arg(method)
  threads <- check_count(threads, "threads")
  ref <- as_reference(reference, scores)
  query <- as_counts(query, "query")
  if (ncol(query) < 2L) stop("`query` needs at least 2 cells, because genes are scaled by their variation",
                             call. = FALSE)
  if (any(query@x != round(query@x)))
    warning("`query` does not hold whole numbers; raw counts are expected", call. = FALSE)
  H <- ref$spectra
  genes <- sort(intersect(rownames(H), rownames(query)), method = "radix")
  say(verbose, length(genes), " of ", nrow(H), " reference genes are in the query")
  if (!length(genes)) stop("the query shares no genes with the reference, whose genes look like ",
                           paste(utils::head(rownames(H), 3), collapse = ", "), call. = FALSE)
  if (length(genes) < nrow(H) / 2)
    warning("less than half of the reference genes are in the query; usages may be unreliable", call. = FALSE)
  H <- H[genes, , drop = FALSE]
  if (any(colSums(H) == 0)) warning("no genes left for program ", paste(colnames(H)[colSums(H) == 0], collapse = ", "),
                                    call. = FALSE)
  X <- query[genes, , drop = FALSE]
  s <- sqrt(gene_moments(X)$var)
  s[s == 0] <- 1
  X@x <- X@x / s[X@i + 1L]
  empty <- sum(diff(X@p) == 0)
  if (empty) warning(empty, " cells have no counts for the reference genes; their usages are 0", call. = FALSE)

  if (method == "nnls") {
    usage <- fit_usage(X, H, 0, threads)
    iterations <- NA_integer_
  } else {
    B <- .Call(C_gather, t(H), X@p, X@i, X@x, threads)
    fit <- .Call(C_mu, crossprod(H), B, sqrt(sum(X@x) / length(X) / ncol(H)), sum(X@x^2), 1e-4, 1000L, threads)
    iterations <- fit[[2]]
    if (iterations >= 1000L) warning("the updates did not converge in 1000 iterations", call. = FALSE)
    usage <- t(fit[[1]])
    rownames(usage) <- colnames(X)
  }
  colnames(usage) <- colnames(H)
  norm <- unit_rows(usage)
  scores <- compute_scores(ref, usage, norm, verbose)
  # Yes/no scores and labels rest on cut-offs that were chosen for "mu"
  cut <- names(scores)[!vapply(scores, is.numeric, NA)]
  if (method == "nnls" && length(cut))
    warning("the cut-offs of ", paste(cut, collapse = ", "), " were set for the usages of the Python starCAT; ",
            "use method = \"mu\" for these scores", call. = FALSE)
  structure(list(usage = usage, usage_norm = norm, scores = scores,
                 genes = genes, method = method, iterations = iterations), class = "starcat")
}

# Published references; see https://github.com/immunogenomics/starCAT
published <- c(
  TCAT.V1 = "https://zenodo.org/records/13370076/files/TCAT.V1.tar.gz",
  MYELOID.GLIOMA.V1 = "https://zenodo.org/records/13370110/files/MYELOID.GLIOMA.V1.tar.gz",
  BONEMARROW.CD34POS.HSPC.V1 = "https://zenodo.org/records/13921981/files/BONEMARROW.CD34POS.HSPC.V1.tar.gz"
)

#' Load a starCAT reference
#'
#' Reads a reference file, or downloads one of the references published with
#' starCAT and keeps it in a cache directory.
#'
#' @param reference Path of a reference file (`.tsv` or `.txt`, programs in
#'   rows and genes in columns), or one of `"TCAT.V1"` (T cells),
#'   `"MYELOID.GLIOMA.V1"` and `"BONEMARROW.CD34POS.HSPC.V1"`.
#' @param scores Optional path of a `.scores.yaml` file. Needs the package yaml.
#' @param cache Directory for downloads. A reference that is already there, as
#'   `cache/<name>/<name>.reference.tsv`, is not downloaded again; the cache of
#'   the Python version works too.
#' @return A list of class `starcat_reference` for [starcat()], with `spectra`
#'   (genes x programs) and the definitions of the `scores`.
#' @export
starcat_reference <- function(reference, scores = NULL, cache = tools::R_user_dir("cNMFx", "cache")) {
  if (!is.character(reference) || length(reference) != 1L) stop("`reference` must be a path or a name", call. = FALSE)
  file <- reference
  if (reference %in% names(published)) {
    home <- file.path(cache, reference)
    file <- file.path(home, paste0(reference, ".reference.tsv"))
    if (!file.exists(file)) fetch_reference(published[[reference]], cache, file)
    if (is.null(scores)) {
      scores <- file.path(home, paste0(reference, ".scores.yaml"))
      if (!file.exists(scores)) scores <- NULL
    }
  } else if (!file.exists(file)) {
    stop("'", reference, "' is neither a file nor one of ", paste(names(published), collapse = ", "), call. = FALSE)
  }
  as_reference(structure(list(spectra = read_spectra(file), scores = read_scores(scores)), class = "starcat_reference"))
}

fetch_reference <- function(url, cache, file) {
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  tar <- tempfile(fileext = ".tar.gz")
  on.exit(unlink(tar))
  old <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  message("downloading ", url, " to ", cache)
  if (utils::download.file(url, tar, mode = "wb", quiet = TRUE) != 0) stop("download failed: ", url, call. = FALSE)
  utils::untar(tar, exdir = cache)
  if (!file.exists(file)) stop("the archive did not contain ", basename(file), call. = FALSE)
}

# Bring every accepted reference into one form: genes x programs without NA
as_reference <- function(x, scores = NULL) {
  if (is.character(x)) x <- starcat_reference(x, scores)
  if (inherits(x, c("cnmfx_reference", "cnmfx_consensus"))) {
    if (is.null(x$starcat)) stop("the reference has no starCAT spectra", call. = FALSE)
    x <- list(spectra = x$starcat)
  } else if (is.data.frame(x) || is.matrix(x) || is(x, "Matrix")) {
    x <- list(spectra = as.matrix(x))
  } else if (!inherits(x, "starcat_reference")) {
    stop("cannot use this `reference`", call. = FALSE)
  }
  if (!is.null(scores)) x$scores <- read_scores(scores)
  H <- x$spectra
  if (!is.numeric(H) || is.null(rownames(H)) || is.null(colnames(H)))
    stop("the reference must be numeric, with gene names as row names and program names as column names", call. = FALSE)
  na <- rowSums(is.na(H)) > 0
  if (any(na)) {
    warning("left out ", sum(na), " of ", length(na), " reference genes with missing values", call. = FALSE)
    H <- H[!na, , drop = FALSE]
  }
  if (!nrow(H) || min(H) < 0) stop("the reference must hold non-negative values", call. = FALSE)
  if (anyDuplicated(rownames(H)) || anyDuplicated(colnames(H)))
    stop("the reference has duplicated gene or program names", call. = FALSE)
  x$spectra <- H
  x
}

# ---- scores -----------------------------------------------------------------

read_scores <- function(file) {
  if (is.null(file)) return(NULL)
  need("yaml")
  if (!file.exists(file)) stop("file not found: ", file, call. = FALSE)
  def <- yaml::yaml.load(paste(readLines(file, warn = FALSE), collapse = "\n"))$scores
  if (is.null(def)) stop("no scores defined in ", file, call. = FALSE)
  def
}

# Sums of usages, optionally compared with a threshold. Scores defined by
# Python code cannot be run; the one of TCAT.V1 is built in.
compute_scores <- function(ref, usage, norm, verbose) {
  out <- list()
  for (type in names(ref$scores)) for (s in ref$scores[[type]]) {
    U <- if (identical(s$normalization, "normalized")) norm else usage
    if (!is.null(s$file)) {
      if (s$file == "multinomial_lineage_classifier.py") out[[s$name]] <- lineage_label(U)
      if (is.null(out[[s$name]])) say(verbose, "score '", s$name, "' is Python code and was skipped")
      next
    }
    need_col <- unlist(s$columns)
    if (!all(need_col %in% colnames(U))) {
      say(verbose, "score '", s$name, "' needs programs that the reference lacks and was skipped")
      next
    }
    w <- if (is.null(s$weights)) rep(1, length(need_col)) else as.numeric(unlist(s$weights))
    v <- as.vector(U[, need_col, drop = FALSE] %*% w)
    out[[s$name]] <- if (type == "continuous") v else v > as.numeric(s$threshold)
  }
  if (length(out)) data.frame(out, row.names = rownames(usage), check.names = FALSE) else NULL
}

# T-cell lineage of TCAT.V1: multinomial regression on standardized usages
lineage_label <- function(U) {
  m <- utils::read.delim(system.file("extdata", "TCAT.V1.lineage.tsv", package = "cNMFx"), row.names = 1,
                         check.names = FALSE)
  if (!setequal(rownames(m), c("(Intercept)", colnames(U)))) return(NULL)
  Z <- U - rep(colMeans(U), each = nrow(U))
  s <- sqrt(colMeans(Z^2))
  s[s == 0] <- 1
  Z <- Z / rep(s, each = nrow(Z))
  eta <- Z %*% as.matrix(m[colnames(U), ]) + rep(unlist(m["(Intercept)", ]), each = nrow(Z))
  colnames(m)[max.col(eta, "first")]
}

#' @export
print.starcat <- function(x, ...) {
  cat(sprintf("starCAT usages: %d cells, %d programs, %d genes (%s)\n", nrow(x$usage), ncol(x$usage), length(x$genes),
              x$method))
  m <- sort(colMeans(x$usage_norm), decreasing = TRUE)
  m <- utils::head(m, 10)
  cat("  highest mean usage:", paste0(names(m), " ", sprintf("%.1f%%", 100 * m), collapse = ", "), "\n")
  if (!is.null(x$scores)) cat("  scores:", paste(names(x$scores), collapse = ", "), "\n")
  invisible(x)
}

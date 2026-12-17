#' Run the replicate factorizations
#'
#' Factorizes the scaled counts many times from different random starts, for
#' one or more numbers of programs.
#'
#' The solver is coordinate descent with the stopping rule of scikit-learn: it
#' stops when the projected gradient has dropped to `tol` times its first
#' value. With `sweeps = 1` every iteration is the same as in scikit-learn, so
#' the same `seed`, `k` and `n_iter` give the same spectra as the Python cNMF up
#' to rounding. With more sweeps the small non-negative least squares problems
#' are solved more fully after each pass over the data. This needs fewer, but
#' slower, iterations and was not faster overall in our tests. It ends in an
#' equally good, but not identical, set of solutions.
#'
#' Do not loosen `tol` without checking the result. Replicates that stopped
#' early are scattered more widely, and a strict `density_threshold` in
#' [cnmf_consensus()] then discards them, which can lose whole programs.
#'
#' @param x Object from [cnmf_prepare()].
#' @param k Number of programs; a vector runs several values.
#' @param n_iter Number of replicates for each `k`.
#' @param seed Seed for the replicate seeds.
#' @param sweeps Coordinate-descent sweeps after each pass over the data; leave
#'   at 1 to get the replicates of the Python version.
#' @param tol Stopping tolerance.
#' @param max_iter Largest number of passes over the data.
#' @param alpha_usage,alpha_spectra Ridge penalties on usages and spectra, as
#'   in cNMF.
#' @param threads Number of threads. Each thread runs one replicate at a time,
#'   and all share one copy of the data.
#' @param verbose Print progress?
#' @return `x` with the results added to `x$runs`, replacing earlier runs with
#'   the same `k`.
#' @export
cnmf_factorize <- function(x, k, n_iter = 100, seed = 1, sweeps = 1, tol = 1e-4, max_iter = 1000,
                           alpha_usage = 0, alpha_spectra = 0, threads = cnmf_threads(), verbose = TRUE) {
  check_class(x)
  if (!is.numeric(k) || !length(k) || anyNA(k) || any(k != round(k)) || any(k < 2))
    stop("`k` must hold whole numbers >= 2", call. = FALSE)
  if (max(k) > min(dim(x$norm))) stop("`k` is larger than the number of genes or cells", call. = FALSE)
  k <- sort(unique(as.integer(k)))
  n_iter <- check_count(n_iter, "n_iter")
  threads <- check_count(threads, "threads")
  seeds <- matrix(.Call(C_seeds, check_count(seed, "seed", 0L), n_iter * length(k)), n_iter)
  for (j in seq_along(k)) {
    say(verbose, "k = ", k[j], ": ", n_iter, " replicates on ", min(threads, n_iter), " threads (", cnmf_simd(), ")")
    r <- run_nmf(x$norm, k[j], seeds[, j], sweeps, tol, max_iter, alpha_usage, alpha_spectra, FALSE, threads, verbose)
    S <- r$H
    dim(S) <- c(nrow(S), k[j] * n_iter)
    dimnames(S) <- list(rownames(x$norm), paste0("iter", rep(seq_len(n_iter) - 1L, each = k[j]), "_topic", seq_len(k[j])))
    stats <- data.frame(seed = seeds[, j], iterations = r$iter, converged = r$converged, error = r$error)
    if (!all(stats$converged)) say(verbose, sum(!stats$converged), " replicates stopped at max_iter = ", max_iter)
    x$runs[[as.character(k[j])]] <- list(k = k[j], spectra = S, stats = stats,
      params = list(n_iter = n_iter, seed = seed, sweeps = sweeps, tol = tol, max_iter = max_iter,
                    alpha_usage = alpha_usage, alpha_spectra = alpha_spectra))
  }
  x$runs <- x$runs[order(as.integer(names(x$runs)))]
  x
}

run_nmf <- function(X, k, seeds, sweeps, tol, max_iter, alpha_w, alpha_h, keep_w, threads, verbose) {
  # The solver stores row numbers in 16 bits
  if (nrow(X) > 65536) stop("at most 65536 genes (rows) can be factorized", call. = FALSE)
  l2 <- c(check_number(alpha_w, "alpha_usage") * nrow(X), check_number(alpha_h, "alpha_spectra") * ncol(X))
  .Call(C_nmf, X@p, X@i, X@x, X@Dim, k, seeds, check_count(sweeps, "sweeps"), check_number(tol, "tol"),
        check_count(max_iter, "max_iter"), l2, keep_w, threads, verbose)
}

check_class <- function(x) {
  if (!inherits(x, "cnmfx")) stop("`x` must come from cnmf_prepare()", call. = FALSE)
}

get_run <- function(x, k) {
  check_class(x)
  k <- check_count(k, "k", 2L)
  r <- x$runs[[as.character(k)]]
  if (is.null(r)) stop("no factorization for k = ", k, "; run cnmf_factorize() first", call. = FALSE)
  r
}

#' Non-negative matrix factorization
#'
#' The solver behind [cnmf_factorize()], for a single matrix and a single start.
#' Finds non-negative `W` and `H` that minimize the squared error of
#' `A` against `W %*% t(H)`.
#'
#' @param A Non-negative matrix or sparse matrix, for example genes x cells.
#' @param k Rank.
#' @inheritParams cnmf_factorize
#' @param penalty_w,penalty_h Ridge penalties added to the squared error of
#'   each row of `W` and `H`.
#' @param seed Seed of the random start.
#' @return A list with `W` (rows of `A` x k), `H` (columns of `A` x k), the
#'   number of `iterations`, whether it `converged`, and the relative `error`.
#' @examples
#' A <- matrix(rpois(2000, 3), 50)
#' fit <- nmf_cd(A, 3)
#' fit$error
#' @export
nmf_cd <- function(A, k, seed = 1, sweeps = 1, tol = 1e-4, max_iter = 1000, penalty_w = 0, penalty_h = 0) {
  if (!is(A, "Matrix")) A <- as.matrix(A)
  X <- as(as(as(A, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  if (length(X@x) == 0L || !all(is.finite(X@x)) || min(X@x) < 0)
    stop("`A` must hold finite, non-negative values and not be all zero", call. = FALSE)
  k <- check_count(k, "k")
  r <- run_nmf(X, k, check_count(seed, "seed", 0L), sweeps, tol, max_iter,
               penalty_h / nrow(X), penalty_w / ncol(X), TRUE, 1L, FALSE)
  nm <- paste0("k", seq_len(k))
  list(W = matrix(r$H, nrow(X), k, dimnames = list(rownames(X), nm)),
       H = matrix(r$W, ncol(X), k, dimnames = list(colnames(X), nm)),
       iterations = r$iter, converged = r$converged, error = r$error)
}

# min ||B - t(X) D|| for X >= 0, from G = D'D and B (k x N); returns k x N
nnls_gram <- function(G, B, penalty = 0, threads = 1L) {
  storage.mode(G) <- storage.mode(B) <- "double"
  diag(G) <- diag(G) + penalty
  .Call(C_nnls, G, B, 1e-14, 20000L, threads)
}

#' Consensus programs and usages
#'
#' Combines the replicate factorizations for one `k`. Spectra that lie far from
#' their nearest neighbours are dropped, the rest are grouped into `k` clusters
#' with k-means, and the median of each cluster becomes a consensus program.
#' Usages, TPM-scale spectra and gene scores are then refitted as in cNMF.
#'
#' Two steps differ from the Python version in how, not what, they compute. The
#' refits solve the non-negative least squares problems to high precision
#' instead of stopping at a tolerance. And k-means tries 200 starts instead of
#' 10: with many programs, 10 starts often end in different clusterings for
#' different seeds, which changes one or two programs.
#'
#' @param x Object from [cnmf_factorize()].
#' @param k Number of programs; must have been factorized.
#' @param density_threshold Spectra whose mean distance to their nearest
#'   neighbours is at least this large are dropped. 2 keeps everything.
#' @param local_neighborhood_size Number of neighbours as a fraction of the
#'   number of replicates.
#' @param refit_usage Refit the usages a last time against the scaled TPM values?
#' @param normalize_tpm_spectra Rescale each TPM spectrum to sum to one million?
#' @param n_init Number of k-means starts. Too few make the result depend on
#'   `seed` when `k` is large.
#' @param seed Seed for k-means.
#' @param threads Number of threads.
#' @param verbose Print progress?
#' @return A list of class `cnmfx_consensus`, with programs ordered by total
#'   usage and stored in columns:
#'   \describe{
#'     \item{usage}{cells x programs}
#'     \item{usage_norm}{the same, scaled to sum to one in each cell}
#'     \item{spectra}{consensus spectra, selected genes x programs}
#'     \item{spectra_tpm}{contribution of each gene in TPM, all genes x programs}
#'     \item{spectra_score}{z-score regression coefficients, all genes x
#'       programs; use these to find marker genes}
#'     \item{starcat}{reference spectra for starCAT, selected genes x programs}
#'     \item{density, cluster}{local density and cluster of every replicate
#'       spectrum; `cluster` is `NA` for dropped spectra}
#'     \item{silhouette}{mean silhouette width of the kept spectra}
#'     \item{genes, tpm_stats}{the selected genes, and the mean and standard
#'       deviation of all genes in TPM; used by [cnmf_merge()]}
#'   }
#' @export
cnmf_consensus <- function(x, k, density_threshold = 0.5, local_neighborhood_size = 0.3, refit_usage = TRUE,
                           normalize_tpm_spectra = FALSE, n_init = 200, seed = 1, threads = cnmf_threads(),
                           verbose = TRUE) {
  run <- get_run(x, k)
  k <- run$k
  density_threshold <- check_number(density_threshold, "density_threshold")
  threads <- check_count(threads, "threads")
  S <- unit_columns(run$spectra)
  nn <- as.integer(local_neighborhood_size * ncol(S) / k)
  if (is.na(nn) || nn < 1L || nn >= ncol(S))
    stop("`local_neighborhood_size` gives ", nn, " neighbours; use more replicates or a larger value", call. = FALSE)

  density <- .Call(C_knn_density, S, nn, threads)
  density[colSums(S) == 0] <- Inf # programs that died out
  names(density) <- colnames(S)
  keep <- density < density_threshold
  say(verbose, "kept ", sum(keep), " of ", length(keep), " spectra (", round(100 * mean(keep)), "%) at density_threshold = ",
      density_threshold)
  if (sum(keep) <= k)
    stop("only ", sum(keep), " spectra passed density_threshold = ", density_threshold, " for ", k,
         " programs; use a larger threshold or more replicates", call. = FALSE)
  cl <- cluster_spectra(S[, keep, drop = FALSE], k, n_init, seed, threads)
  med <- cl$median

  usage <- fit_usage(x$norm, med, run$params$alpha_usage, threads)
  o <- order(colSums(unit_rows(usage)), decreasing = TRUE)
  usage <- usage[, o, drop = FALSE]
  med <- med[, o, drop = FALSE]
  colnames(usage) <- colnames(med) <- seq_len(k)

  say(verbose, "refitting spectra for ", nrow(x$tpm), " genes")
  un <- unit_rows(usage)
  # Usage fixed, TPM as data: one small least squares problem per gene
  tpm_spectra <- t(nnls_gram(crossprod(un), as.matrix(t(x$tpm %*% un)), ncol(x$tpm) * run$params$alpha_usage, threads))
  if (normalize_tpm_spectra) tpm_spectra <- sweep(tpm_spectra, 2, colSums(tpm_spectra), "/") * 1e6
  score <- ols_scores(usage, x$tpm, x$tpm_stats)
  dimnames(tpm_spectra) <- dimnames(score) <- list(rownames(x$tpm), seq_len(k))

  if (refit_usage) {
    sdv <- x$tpm_stats[x$genes, "sd"]
    usage <- fit_usage(scale_rows(x$tpm[x$genes, , drop = FALSE]), divide(tpm_spectra[x$genes, , drop = FALSE], sdv),
                       run$params$alpha_usage, threads)
    colnames(usage) <- seq_len(k)
  }
  ref <- divide(sweep(tpm_spectra, 2, colSums(tpm_spectra), "/") * 1e6, x$tpm_stats$sd)[x$genes, , drop = FALSE]
  colnames(ref) <- paste0("GEP", seq_len(k))

  cluster <- rep(NA_integer_, length(keep))
  cluster[keep] <- match(cl$cluster, o)
  names(cluster) <- colnames(S)
  near <- crossprod(unit_columns(med))
  twins <- which(near > 0.99 & upper.tri(near), arr.ind = TRUE)
  if (nrow(twins))
    warning("nearly identical programs: ", paste(sprintf("%d and %d", twins[, 1], twins[, 2]), collapse = ", "),
            ". Clusters were lost; try a larger `density_threshold` or a smaller `k`", call. = FALSE)

  structure(list(usage = usage, usage_norm = unit_rows(usage), spectra = med, spectra_tpm = tpm_spectra,
                 spectra_score = score, starcat = ref, density = density, cluster = cluster,
                 silhouette = mean(.Call(C_silhouette, S[, keep, drop = FALSE], cl$cluster - 1L, k, threads)),
                 k = k, density_threshold = density_threshold, genes = x$genes, tpm_stats = x$tpm_stats[c("mean", "sd")],
                 n_cells = nrow(usage)), class = "cnmfx_consensus")
}

unit_columns <- function(x) {
  s <- sqrt(colSums(x^2))
  s[s == 0] <- 1
  x / rep(s, each = nrow(x))
}

unit_rows <- function(x) {
  s <- rowSums(x)
  s[s == 0] <- 1
  x / s
}

# Divide rows by their standard deviation; genes without variation give 0
divide <- function(x, s) {
  x <- x / s
  x[s == 0, ] <- 0
  x
}

cluster_spectra <- function(S, k, n_init, seed, threads) {
  km <- .Call(C_kmeans, S, k, check_count(n_init, "n_init"), 300L, check_count(seed, "seed", 0L), threads)
  med <- .Call(C_medians, S, km$cluster, k)
  med <- med / rep(colSums(med), each = nrow(med))
  rownames(med) <- rownames(S)
  list(cluster = km$cluster, median = med)
}

# Usages for fixed spectra H (genes x programs); returns cells x programs
fit_usage <- function(X, H, alpha, threads) {
  U <- t(nnls_gram(crossprod(H), .Call(C_gather, t(H), X@p, X@i, X@x, threads), nrow(X) * alpha, threads))
  rownames(U) <- colnames(X)
  U
}

# Regress z-scored TPM on usage for every gene. Centering and scaling are done
# on the cross-products, so the TPM matrix stays sparse.
ols_scores <- function(usage, tpm, stats) {
  UY <- as.matrix(tpm %*% usage) - outer(stats$mean, colSums(usage))
  UY <- UY / sqrt(pmax(stats$sd^2, 1e-12))
  s <- svd(crossprod(usage))
  ok <- s$d > ncol(usage) * .Machine$double.eps * s$d[1]
  UY %*% s$u[, ok, drop = FALSE] %*% (t(s$v[, ok, drop = FALSE]) / s$d[ok])
}

#' @export
print.cnmfx_consensus <- function(x, ...) {
  cat(sprintf("cNMFx consensus: k = %d, density_threshold = %g\n", x$k, x$density_threshold))
  cat(sprintf("  %s cells, %d genes", format(count_cells(x)), nrow(x$spectra_score)))
  if (!is.null(x$cluster))
    cat(sprintf("; %d%% of replicate spectra kept; silhouette %.3f", round(100 * mean(!is.na(x$cluster))), x$silhouette))
  cat("\n")
  top <- cnmf_top_genes(x, 5)
  for (i in seq_len(min(x$k, 10))) cat(sprintf("  %2d: %s\n", i, paste(top[, i], collapse = ", ")))
  if (x$k > 10) cat("  ...\n")
  invisible(x)
}

#' Marker genes of each program
#'
#' Ranks genes by their score. For merged programs, the score of a gene is an
#' average over the datasets that measured it, so a gene found in a single
#' dataset could lead the list; `min_fraction` prevents this.
#'
#' @param res Object from [cnmf_consensus()] or [cnmf_merge()].
#' @param n Number of genes per program.
#' @param min_fraction For merged programs: use only genes that were measured in
#'   at least this fraction of the datasets that contribute to the program.
#' @return A character matrix with one program per column, best gene first.
#' @export
cnmf_top_genes <- function(res, n = 100, min_fraction = 0.5) {
  if (!inherits(res, c("cnmfx_consensus", "cnmfx_reference")))
    stop("`res` must come from cnmf_consensus() or cnmf_merge()", call. = FALSE)
  score <- res$spectra_score
  n <- min(check_count(n, "n"), nrow(score))
  if (inherits(res, "cnmfx_reference")) {
    member <- !is.na(t(res$members[colnames(score), , drop = FALSE]))
    score[res$measured %*% member < min_fraction * rep(colSums(member), each = nrow(score))] <- NA
  }
  out <- apply(score, 2, function(v) rownames(score)[order(v, decreasing = TRUE, na.last = NA)[seq_len(n)]])
  matrix(out, n, dimnames = list(NULL, colnames(score)))
}

#' Stability and error for choosing the number of programs
#'
#' Clusters all replicate spectra for each `k` without density filtering. A good
#' `k` is usually the largest one that still has a high silhouette.
#'
#' @inheritParams cnmf_consensus
#' @return A data frame with one row per `k`: the mean `silhouette` width and
#'   the squared `prediction_error` of the consensus model.
#' @export
cnmf_k_selection <- function(x, n_init = 200, seed = 1, threads = cnmf_threads(), verbose = TRUE) {
  check_class(x)
  if (!length(x$runs)) stop("run cnmf_factorize() first", call. = FALSE)
  xx <- sum(x$norm@x^2)
  out <- lapply(x$runs, function(run) {
    say(verbose, "k = ", run$k)
    S <- unit_columns(run$spectra)
    cl <- cluster_spectra(S, run$k, n_init, seed, threads)
    U <- fit_usage(x$norm, cl$median, run$params$alpha_usage, threads)
    err <- xx - 2 * sum(as.matrix(x$norm %*% U) * cl$median) + sum(crossprod(U) * crossprod(cl$median))
    data.frame(k = run$k, silhouette = mean(.Call(C_silhouette, S, cl$cluster - 1L, run$k, threads)),
               prediction_error = err)
  })
  do.call(rbind, unname(out))
}

#' Run the whole workflow for one number of programs
#'
#' Calls [cnmf_prepare()], [cnmf_factorize()] and [cnmf_consensus()].
#'
#' @inheritParams cnmf_prepare
#' @param k Number of programs, a single value.
#' @inheritParams cnmf_factorize
#' @inheritParams cnmf_consensus
#' @param ... Further arguments for [cnmf_factorize()].
#' @return The result of [cnmf_consensus()].
#' @examples
#' set.seed(1)
#' programs <- matrix(rgamma(300 * 3, 0.3), 300)
#' usage <- matrix(rgamma(3 * 80, 0.3), 3)
#' counts <- matrix(rpois(300 * 80, 20 * programs %*% usage + 0.1), 300,
#'                  dimnames = list(paste0("gene", 1:300), paste0("cell", 1:80)))
#' res <- cnmf(counts, k = 3, n_genes = 200, n_iter = 20, threads = 1)
#' res
#' @export
cnmf <- function(counts, k, n_genes = 2000, n_iter = 100, density_threshold = 0.5, seed = 1,
                 threads = cnmf_threads(), verbose = TRUE, ...) {
  k <- check_count(k, "k", 2L)
  x <- cnmf_prepare(counts, n_genes = n_genes, verbose = verbose)
  x <- cnmf_factorize(x, k, n_iter = n_iter, seed = seed, threads = threads, verbose = verbose, ...)
  cnmf_consensus(x, k, density_threshold = density_threshold, threads = threads, verbose = verbose)
}

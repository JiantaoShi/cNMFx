#' Prepare counts for consensus NMF
#'
#' Scales every cell to one million counts (TPM), picks the most over-dispersed
#' genes from the TPM values, and divides the raw counts of those genes by
#' their standard deviation. This is the `prepare` step of cNMF.
#'
#' @param counts Raw counts with **genes in rows and cells in columns**: a
#'   matrix, a sparse matrix, a Seurat object or a SingleCellExperiment. Cells
#'   and genes should already be filtered.
#' @param n_genes Number of over-dispersed genes to use.
#' @param genes Optional character vector of genes to use instead.
#' @param tpm Optional normalized expression with the same genes and cells, for
#'   example after batch correction. Computed from `counts` by default.
#' @param verbose Print progress?
#' @return An object of class `cnmfx`: a list with the scaled counts (`norm`),
#'   the TPM values (`tpm`), their mean and standard deviation (`tpm_stats`),
#'   the genes used (`genes`) and an empty list of factorizations (`runs`).
#' @export
cnmf_prepare <- function(counts, n_genes = 2000, genes = NULL, tpm = NULL, verbose = TRUE) {
  counts <- as_counts(counts)
  total <- colSums(counts)
  if (any(total == 0)) stop(sum(total == 0), " cells have no counts; filter them first", call. = FALSE)
  if (is.null(tpm)) {
    tpm <- scale_columns(counts, 1e6 / total)
  } else {
    tpm <- as_counts(tpm, "tpm")
    if (!identical(dimnames(tpm), dimnames(counts)))
      stop("`tpm` and `counts` must have the same genes and cells in the same order", call. = FALSE)
  }
  mv <- gene_moments(tpm)
  stats <- data.frame(mean = mv$mean, sd = sqrt(mv$var), row.names = rownames(tpm))

  if (is.null(genes)) {
    n_genes <- check_count(n_genes, "n_genes", 2L)
    stats <- cbind(stats, overdispersion(mv$mean, mv$var, n_genes))
    genes <- rownames(stats)[stats$high_var]
  } else {
    genes <- unique(as.character(genes))
    miss <- setdiff(genes, rownames(counts))
    if (length(miss)) stop(length(miss), " of the given genes are not in `counts`, e.g. ",
                           paste(utils::head(miss, 3), collapse = ", "), call. = FALSE)
  }
  norm <- scale_rows(counts[genes, , drop = FALSE])
  zero <- colSums(norm) == 0
  if (any(zero)) stop(sum(zero), " cells have no counts for the selected genes, e.g. ",
                      paste(utils::head(colnames(norm)[zero], 4), collapse = ", "),
                      "; filter them or use more genes", call. = FALSE)
  say(verbose, "prepared ", ncol(norm), " cells and ", nrow(norm), " genes (",
      format(100 * length(norm@x) / length(norm), digits = 3), "% non-zero)")
  structure(list(norm = norm, tpm = tpm, tpm_stats = stats, genes = genes, runs = list()), class = "cnmfx")
}

scale_columns <- function(x, f) {
  x@x <- x@x * rep.int(f, diff(x@p))
  x
}

# Divide each gene by its sample standard deviation, without centering
scale_rows <- function(x) {
  n <- ncol(x)
  s <- sqrt(gene_moments(x)$var * n / (n - 1))
  s[s == 0] <- 1
  x@x <- x@x / s[x@i + 1L]
  x
}

# Mean and population variance of each row
gene_moments <- function(x) {
  n <- ncol(x)
  m <- rowSums(x) / n
  x@x <- (x@x - m[x@i + 1L])^2
  nz <- tabulate(x@i + 1L, nrow(x))
  list(mean = m, var = (rowSums(x) + (n - nz) * m^2) / n)
}

# Over-dispersion relative to the fitted Fano factor line, as in cNMF
overdispersion <- function(mean, var, n_genes) {
  fano <- var / mean
  top <- order(mean, decreasing = TRUE)[seq_len(min(20L, length(mean)))]
  A <- min((sqrt(var) / mean)[top], na.rm = TRUE)
  qm <- quantile(mean, c(0.1, 0.9), na.rm = TRUE, names = FALSE)
  qf <- quantile(fano, c(0.1, 0.9), na.rm = TRUE, names = FALSE)
  box <- which(fano > qf[1] & fano < qf[2] & mean > qm[1] & mean < qm[2])
  expected <- A^2 * mean + (if (length(box)) median(fano[box]) else 1)
  ratio <- fano / expected
  pick <- order(ratio, decreasing = TRUE, na.last = NA)
  data.frame(fano = fano, expected_fano = expected, fano_ratio = ratio,
             high_var = seq_along(mean) %in% pick[seq_len(min(n_genes, length(pick)))])
}

#' @export
print.cnmfx <- function(x, ...) {
  cat("cNMFx object:", ncol(x$norm), "cells,", nrow(x$tpm), "genes,", nrow(x$norm), "used for factorization\n")
  if (!length(x$runs)) cat("No factorizations yet; see cnmf_factorize()\n")
  for (r in x$runs)
    cat(sprintf("  k = %d: %d replicates, median %g iterations, %d not converged\n",
                r$k, nrow(r$stats), median(r$stats$iterations), sum(!r$stats$converged)))
  invisible(x)
}

#' Write results in the file format of cNMF
#'
#' Writes the same tab-separated files, with the same names and layout, as the
#' `consensus` step of the Python cNMF, so that tools such as starCAT can read
#' them. Existing files with these names are overwritten.
#'
#' @param res Object from [cnmf_consensus()].
#' @param dir Output directory; created if needed.
#' @param name Name of the analysis. Files go to `dir/name/`.
#' @return The paths of the files, invisibly.
#' @export
cnmf_write <- function(res, dir, name) {
  if (!inherits(res, "cnmfx_consensus")) stop("`res` must come from cnmf_consensus()", call. = FALSE)
  out <- file.path(dir, name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out)) stop("cannot create ", out, call. = FALSE)
  # Python writes 0.1 as "0_1" and 2.0 as "2_0"
  dt <- format(res$density_threshold, digits = 15, trim = TRUE)
  if (!grepl(".", dt, fixed = TRUE)) dt <- paste0(dt, ".0")
  tag <- sprintf("k_%d.dt_%s", res$k, gsub(".", "_", dt, fixed = TRUE))
  path <- function(what) file.path(out, paste0(name, ".", what, ".txt"))
  files <- c(usages = path(paste0("usages.", tag, ".consensus")),
             spectra = path(paste0("spectra.", tag, ".consensus")),
             gene_spectra_score = path(paste0("gene_spectra_score.", tag)),
             gene_spectra_tpm = path(paste0("gene_spectra_tpm.", tag)),
             starcat_spectra = path(paste0("starcat_spectra.", tag)),
             genes = path("overdispersed_genes"))
  put <- function(m, f) utils::write.table(m, f, sep = "\t", quote = FALSE, col.names = NA)
  put(res$usage, files[["usages"]])
  put(t(res$spectra), files[["spectra"]])
  put(t(res$spectra_score), files[["gene_spectra_score"]])
  put(t(res$spectra_tpm), files[["gene_spectra_tpm"]])
  put(t(res$starcat), files[["starcat_spectra"]])
  writeLines(rownames(res$spectra), files[["genes"]])
  invisible(files)
}

#' Plot stability and error against the number of programs
#'
#' @param stats Data frame from [cnmf_k_selection()].
#' @return `stats`, invisibly.
#' @export
plot_k_selection <- function(stats) {
  old <- graphics::par(mar = c(4.5, 4.5, 1, 4.5))
  on.exit(graphics::par(old))
  plot(stats$k, stats$silhouette, type = "b", pch = 19, col = "#1f5fa8", xlab = "Number of programs (k)",
       ylab = "Stability (silhouette)", col.lab = "#1f5fa8", xaxt = "n")
  graphics::axis(1, stats$k)
  graphics::par(new = TRUE)
  plot(stats$k, stats$prediction_error, type = "b", pch = 17, col = "#b8432f", axes = FALSE, xlab = "", ylab = "")
  graphics::axis(4)
  graphics::mtext("Prediction error", 4, line = 3, col = "#b8432f")
  invisible(stats)
}

#' Plot the distances between replicate spectra
#'
#' Shows the distance matrix of the kept spectra, grouped by consensus program,
#' next to the distribution of local densities. Clean blocks on the diagonal
#' mean that the programs were found again in most replicates.
#'
#' @param x Object from [cnmf_factorize()].
#' @param res Object from [cnmf_consensus()] for the same `x`.
#' @param max_spectra Largest number of spectra to draw; evenly thinned above it.
#' @param threads Number of threads.
#' @return The order in which the kept spectra are drawn, invisibly.
#' @export
plot_clustergram <- function(x, res, max_spectra = 2000, threads = cnmf_threads()) {
  run <- get_run(x, res$k)
  if (!identical(names(res$cluster), colnames(run$spectra)))
    stop("`res` was not computed from this object", call. = FALSE)
  keep <- which(!is.na(res$cluster))
  D <- .Call(C_dist, unit_columns(run$spectra[, keep, drop = FALSE]), threads)
  cl <- res$cluster[keep]
  o <- unlist(lapply(seq_len(res$k), function(r) {
    i <- which(cl == r)
    if (length(i) > 2) i[stats::hclust(stats::as.dist(D[i, i]), "average")$order] else i
  }))
  show <- o[unique(round(seq(1, length(o), length.out = min(length(o), max_spectra))))]
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old))
  graphics::layout(matrix(c(1, 1, 2, 3), 2), widths = c(2.2, 1), heights = c(2.2, 1))
  n <- length(show)
  pal <- grDevices::hcl.colors(256, "viridis")
  top <- max(D)
  graphics::par(mar = c(1.5, 2.5, 3.5, 1))
  graphics::image(seq_len(n), seq_len(n), D[show, rev(show)], col = pal, zlim = c(0, top), axes = FALSE,
                  xlab = "", ylab = "", useRaster = TRUE)
  graphics::title(sprintf("k = %d", res$k), line = 1.6)
  mid <- tapply(seq_len(n), cl[show], mean)
  graphics::axis(3, mid, names(mid), tick = FALSE, line = -0.9, cex.axis = 0.7)
  graphics::axis(2, n + 1 - mid, names(mid), tick = FALSE, line = -0.9, cex.axis = 0.7, las = 1)
  graphics::par(mar = c(4.5, 4, 2.5, 1))
  fin <- res$density[is.finite(res$density)]
  graphics::hist(fin, breaks = 50, col = "grey70", border = NA, main = "Local density",
                 xlab = "Mean distance to nearest spectra", ylab = "Spectra")
  graphics::abline(v = res$density_threshold, lty = 2)
  graphics::par(mar = c(4.5, 4, 1, 1))
  graphics::image(seq(0, top, length.out = 256), 1, matrix(seq(0, top, length.out = 256)), col = pal, yaxt = "n",
                  xlab = "Euclidean distance", ylab = "")
  invisible(names(res$cluster)[keep][o])
}

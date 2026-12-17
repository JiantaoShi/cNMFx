#' Write results in the file formats of cNMF and starCAT
#'
#' Writes tab-separated files with the same names and layout as the Python
#' versions: those of the `consensus` step of cNMF, of the consensus reference of
#' starCAT, or of a starCAT run. Existing files with these names are overwritten.
#'
#' For a cNMF result, `name.tpm_stats.txt` is written in addition, which
#' [cnmf_read()] needs. For merged programs, the files with `filtered` in their
#' name hold the cGEPs found in more than one dataset; the unfiltered spectra
#' exist only with `cnmf_merge(singletons = TRUE)`.
#'
#' @param x Object from [cnmf_consensus()], [cnmf_merge()] or [starcat()].
#' @param dir Output directory; created if needed.
#' @param name Name of the analysis. Files go to `dir/name/` for a cNMF result,
#'   and to `dir/name.*` otherwise.
#' @return The paths of the files, invisibly.
#' @export
cnmf_write <- function(x, dir, name) UseMethod("cnmf_write")

#' @export
cnmf_write.default <- function(x, dir, name)
  stop("`x` must come from cnmf_consensus(), cnmf_merge() or starcat()", call. = FALSE)

#' @export
cnmf_write.cnmfx_consensus <- function(x, dir, name) {
  out <- make_dir(file.path(dir, name))
  tag <- sprintf("k_%d.dt_%s", x$k, threshold_tag(x$density_threshold))
  path <- function(what) file.path(out, paste0(name, ".", what, ".txt"))
  files <- c(usages = path(paste0("usages.", tag, ".consensus")),
             spectra = path(paste0("spectra.", tag, ".consensus")),
             gene_spectra_score = path(paste0("gene_spectra_score.", tag)),
             gene_spectra_tpm = path(paste0("gene_spectra_tpm.", tag)),
             starcat_spectra = path(paste0("starcat_spectra.", tag)),
             genes = path("overdispersed_genes"), tpm_stats = path("tpm_stats"))
  put_table(x$usage, files[["usages"]])
  put_table(t(x$spectra), files[["spectra"]])
  put_table(t(x$spectra_score), files[["gene_spectra_score"]])
  put_table(t(x$spectra_tpm), files[["gene_spectra_tpm"]])
  put_table(t(x$starcat), files[["starcat_spectra"]])
  writeLines(x$genes, files[["genes"]])
  put_table(as.matrix(x$tpm_stats[c("mean", "sd")]), files[["tpm_stats"]])
  invisible(files)
}

#' @export
cnmf_write.cnmfx_reference <- function(x, dir, name) {
  make_dir(dir)
  path <- function(what) file.path(dir, paste0(name, ".", what, ".txt"))
  multi <- rowSums(!is.na(x$members)) > 1
  files <- c(members = path("starcat_consensus_clustering"),
             members_filtered = path("starcat_consensus_clustering.filtered"),
             genes = path("starcat_overdispersed_genes_union"), support = path("cgep_support"))
  put_table(x$members, files[["members"]])
  put_table(x$members[multi, , drop = FALSE], files[["members_filtered"]])
  writeLines(rownames(x$starcat), files[["genes"]])
  put_table(x$support, files[["support"]])
  what <- c(starcat = "starcat_consensus_spectra_normalized", starcat_all = "starcat_consensus_spectra_normalized_allgenes",
            spectra_score = "starcat_consensus_spectra_score")
  for (w in names(what)) {
    m <- t(x[[w]])
    two <- rownames(m) %in% rownames(x$members)[multi]
    files[[paste0(w, "_filtered")]] <- path(paste0(what[[w]], ".filtered"))
    put_table(m[two, , drop = FALSE], files[[paste0(w, "_filtered")]])
    if (all(two)) next
    files[[w]] <- path(what[[w]])
    put_table(m, files[[w]])
  }
  invisible(files)
}

#' @export
cnmf_write.starcat <- function(x, dir, name) {
  make_dir(dir)
  files <- c(usage_norm = file.path(dir, paste0(name, ".rf_usage_normalized.txt")))
  put_table(x$usage_norm, files[["usage_norm"]])
  if (!is.null(x$scores)) {
    s <- x$scores
    flag <- vapply(s, is.logical, NA)
    s[flag] <- lapply(s[flag], function(v) ifelse(v, "True", "False")) # as Python writes them
    files[["scores"]] <- file.path(dir, paste0(name, ".scores.txt"))
    put_table(s, files[["scores"]])
  }
  invisible(files)
}

make_dir <- function(dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(dir)) stop("cannot create ", dir, call. = FALSE)
  dir
}

put_table <- function(m, file) utils::write.table(m, file, sep = "\t", quote = FALSE, col.names = NA, na = "")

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

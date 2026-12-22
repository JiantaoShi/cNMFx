#' Read cNMF results from disk
#'
#' Reads the consensus programs written by [cnmf_write()] or by the Python cNMF,
#' for example to combine them with [cnmf_merge()].
#'
#' @param dir Directory of one cNMF run, including the name of the analysis:
#'   `output_dir/name`.
#' @param k,density_threshold Which result to read. Needed only when the
#'   directory holds more than one.
#' @param usage Also read the usages? They are not needed for merging and can be
#'   large.
#' @return An object of class `cnmfx_consensus` as returned by
#'   [cnmf_consensus()], without the fields that are not stored on disk.
#' @export
cnmf_read <- function(dir, k = NULL, density_threshold = NULL, usage = FALSE) {
  dir <- normalizePath(dir, mustWork = FALSE)
  name <- basename(dir)
  if (!dir.exists(dir)) stop("directory not found: ", dir, call. = FALSE)
  pre <- paste0(name, ".gene_spectra_tpm.")
  tags <- list.files(dir)
  tags <- tags[startsWith(tags, pre) & endsWith(tags, ".txt")]
  tags <- substr(tags, nchar(pre) + 1L, nchar(tags) - 4L)
  if (!is.null(k)) tags <- tags[startsWith(tags, sprintf("k_%d.", check_count(k, "k", 2L)))]
  if (!is.null(density_threshold)) tags <- tags[endsWith(tags, paste0("dt_", threshold_tag(density_threshold)))]
  if (length(tags) != 1L)
    stop(if (length(tags)) "several results" else "no matching result", " in ", dir,
         if (length(tags)) paste0(": ", paste(tags, collapse = ", "), "; set `k` and `density_threshold`"), call. = FALSE)
  path <- function(what, tail = "") file.path(dir, paste0(name, ".", what, tail, ".txt"))
  tagged <- function(what, tail = "") path(paste0(what, ".", tags), tail)

  tpm <- read_spectra(tagged("gene_spectra_tpm"))
  score <- read_spectra(tagged("gene_spectra_score"))
  if (!identical(dimnames(score), dimnames(tpm)))
    stop("the score and TPM spectra in ", dir, " have different genes or programs", call. = FALSE)
  genes <- readLines(path("overdispersed_genes"), warn = FALSE)
  genes <- genes[nzchar(genes)]
  num <- regmatches(tags, regexec("^k_([0-9]+)\\.dt_(.+)$", tags))[[1]]
  res <- list(spectra_tpm = tpm, spectra_score = score, genes = genes, k = as.integer(num[2]),
              density_threshold = as.numeric(sub("_", ".", num[3], fixed = TRUE)))
  if (file.exists(f <- tagged("spectra", ".consensus"))) res$spectra <- read_spectra(f)
  if (file.exists(f <- tagged("starcat_spectra"))) res$starcat <- read_spectra(f)
  res$tpm_stats <- read_tpm_stats(dir, name, rownames(tpm), res$starcat, tpm)
  f <- tagged("usages", ".consensus")
  if (usage) {
    res$usage <- t(read_spectra(f))
    res$usage_norm <- unit_rows(res$usage)
  }
  res$n_cells <- if (usage) nrow(res$usage) else if (file.exists(f)) count_lines(f) - 1 else NA
  structure(res, class = "cnmfx_consensus")
}

# 0.1 becomes "0_1" and 2 becomes "2_0", as in Python
threshold_tag <- function(x) {
  x <- format(x, digits = 15, trim = TRUE)
  if (!grepl(".", x, fixed = TRUE)) x <- paste0(x, ".0")
  gsub(".", "_", x, fixed = TRUE)
}

# Tab-separated table with programs in rows; returned with programs in columns
read_spectra <- function(file) {
  if (!file.exists(file)) stop("file not found: ", file, call. = FALSE)
  l <- strsplit(readLines(file, warn = FALSE), "\t", fixed = TRUE)
  l <- l[lengths(l) > 0]
  if (length(l) < 2L) stop("no data in ", file, call. = FALSE)
  # The header may or may not have an empty cell above the row names
  head <- l[[1]]
  width <- max(lengths(l[-1]))
  if (length(head) == width) head <- head[-1]
  n <- length(head)
  if (n == 0L || n < width - 1L) stop("cannot read ", file, ": the header does not match the rows", call. = FALSE)
  m <- vapply(l[-1], function(v) suppressWarnings(as.numeric(v[-1]))[seq_len(n)], numeric(n))
  dim(m) <- c(n, length(l) - 1L)
  dimnames(m) <- list(head, vapply(l[-1], `[`, "", 1L))
  m
}

count_lines <- function(file) {
  con <- file(file, "rb")
  on.exit(close(con))
  n <- 0
  while (length(b <- readBin(con, "raw", 1e7))) n <- n + sum(b == as.raw(10))
  n
}

# Mean and sd of each gene: a text file from cNMFx, or the npz file of Python.
read_tpm_stats <- function(dir, name, genes, starcat, tpm) {
  txt <- file.path(dir, paste0(name, ".tpm_stats.txt"))
  npz <- file.path(dir, "cnmf_tmp", paste0(name, ".tpm_stats.df.npz"))
  if (file.exists(txt)) {
    m <- read_spectra(txt) # one row per statistic, one column per gene
    if (!all(genes %in% colnames(m))) stop(txt, " lacks some genes", call. = FALSE)
    return(data.frame(mean = m["mean", genes], sd = m["sd", genes], row.names = genes))
  }
  if (!file.exists(npz)) stop("gene statistics not found: neither ", txt, " nor ", npz, call. = FALSE)
  m <- read_npy(npz, "data.npy")
  if (!identical(dim(m), c(length(genes), 2L)))
    stop(npz, " does not hold the mean and sd of the ", length(genes), " genes", call. = FALSE)
  # The gene names in this file are a Python pickle. The order is that of the
  # spectra; check it against the starCAT spectra, which are TPM / sd.
  if (!is.null(starcat)) {
    g <- match(rownames(starcat), genes)
    want <- divide(tpm / rep(colSums(tpm), each = nrow(tpm)) * 1e6, m[, 2])[g, , drop = FALSE]
    if (anyNA(g) || max(abs(want - starcat)) > 1e-3 * max(starcat))
      stop("the gene statistics in ", npz, " do not fit the spectra", call. = FALSE)
  }
  data.frame(mean = m[, 1], sd = m[, 2], row.names = genes)
}

# One numeric array from a zipped numpy archive
read_npy <- function(file, member) {
  con <- unz(file, member, "rb")
  on.exit(close(con))
  bad <- function(why) stop("cannot read ", member, " in ", file, ": ", why, call. = FALSE)
  magic <- readBin(con, "raw", 8)
  if (length(magic) < 8 || !identical(magic[2:6], charToRaw("NUMPY"))) bad("not a numpy array")
  size <- if (magic[7] == as.raw(1)) readBin(con, "integer", 1, 2, signed = FALSE, endian = "little")
          else readBin(con, "integer", 1, 4, endian = "little")
  head <- rawToChar(readBin(con, "raw", size))
  if (!grepl("'descr': '<f8'", head, fixed = TRUE)) bad("not double precision")
  d <- as.integer(strsplit(gsub("[^0-9,]", "", sub(".*'shape': \\(([^)]*)\\).*", "\\1", head)), ",")[[1]])
  if (length(d) != 2L) bad("not a matrix")
  v <- readBin(con, "double", prod(d), endian = "little")
  if (length(v) != prod(d)) bad("file ends early")
  matrix(v, d[1], d[2], byrow = grepl("'fortran_order': False", head, fixed = TRUE))
}

#' Combine the programs of several datasets
#'
#' Finds the programs that occur in more than one dataset and averages them into
#' consensus gene expression programs (cGEPs), as `BuildConsensusReference` of
#' starCAT does. The result can be used as reference in [starcat()].
#'
#' Programs of different datasets are compared by the Pearson correlation of
#' their variance-scaled TPM spectra, over the genes selected in either dataset
#' and measured in both. Each program is linked to its best match in every other
#' dataset. Going through the links from the strongest to the weakest, programs
#' are grouped when more than `pct_threshold` of the possible links between the
#' two groups exist. A cGEP holds at most one program of each dataset.
#'
#' The spectra of a cGEP are averages over its programs, restricted to the genes
#' measured in *all* datasets. One dataset with few genes, or with gene names of
#' another species, therefore shrinks the reference; use `min_genes` or leave it
#' out. A gene without any counts in a dataset is treated as not measured there.
#'
#' @param x Named list with one result per dataset: objects from
#'   [cnmf_consensus()], [cnmf()] or [cnmf_read()], or directories that
#'   [cnmf_read()] can read. A character vector of directories also works.
#' @param corr_threshold Smallest correlation that links two programs.
#' @param pct_threshold Fraction of possible links needed to join two groups.
#' @param order_threshold Only the programs with this rank or better among all
#'   programs of the other datasets can be linked. Default: number of datasets.
#' @param min_cells,min_genes Leave out datasets with fewer cells or genes.
#' @param singletons Keep the programs found in one dataset only as cGEPs of
#'   their own? They are listed in `cluster` and `members` in any case.
#' @param verbose Print progress?
#' @return A list of class `cnmfx_reference`, with cGEPs in columns:
#'   \describe{
#'     \item{starcat}{reference spectra for [starcat()]: scaled expression of
#'       the genes selected in any dataset and measured in all}
#'     \item{starcat_all}{the same for all genes measured in all datasets}
#'     \item{spectra_score}{mean gene scores over the datasets that measured the
#'       gene; `NA` if none of them did}
#'     \item{support}{number of datasets and cells behind each cGEP, and the share
#'       of its expression that lies on the genes measured in all datasets
#'       (`share_common`). The cells are `NA` if a dataset was read from a
#'       directory without usage file}
#'     \item{members}{cGEPs x datasets: the program that each dataset
#'       contributes}
#'     \item{cluster}{cGEP number of every program}
#'     \item{correlation}{correlations between all programs}
#'     \item{measured}{genes x datasets: was the gene measured?}
#'     \item{dropped}{datasets left out}
#'   }
#' @examples
#' set.seed(1)
#' programs <- matrix(rgamma(300 * 3, 0.3), 300)
#' counts <- function() {
#'   usage <- matrix(rgamma(3 * 80, 0.3), 3)
#'   matrix(rpois(300 * 80, 20 * programs %*% usage + 0.1), 300,
#'          dimnames = list(paste0("gene", 1:300), paste0("cell", 1:80)))
#' }
#' runs <- lapply(list(first = counts(), second = counts()), cnmf, k = 3,
#'                n_genes = 200, n_iter = 20, threads = 1, verbose = FALSE)
#' ref <- cnmf_merge(runs)
#' ref
#' # Use the combined programs on new data
#' fit <- starcat(counts(), ref, threads = 1)
#' head(fit$usage_norm)
#' @export
cnmf_merge <- function(x, corr_threshold = 0.5, pct_threshold = 0.666, order_threshold = NULL, min_cells = 0,
                       min_genes = 0, singletons = FALSE, verbose = TRUE) {
  corr_threshold <- check_number(corr_threshold, "corr_threshold")
  pct_threshold <- check_number(pct_threshold, "pct_threshold")
  if (inherits(x, "cnmfx_consensus")) stop("`x` must be a list with one result per dataset", call. = FALSE)
  if (is.character(x) && is.null(names(x))) names(x) <- basename(normalizePath(x, mustWork = FALSE))
  x <- as.list(x)
  if (length(x) < 2L) stop("at least 2 datasets are needed", call. = FALSE)
  if (is.null(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))
    stop("`x` needs a unique name for every dataset", call. = FALSE)
  # Read and check everything before the work starts
  sets <- lapply(names(x), function(n) tryCatch(merge_input(x[[n]]), error = function(e) conditionMessage(e)))
  names(sets) <- names(x)
  bad <- vapply(sets, is.character, NA)
  if (any(bad)) stop("cannot use ", sum(bad), " of ", length(sets), " datasets:\n",
                     paste0("  ", names(sets)[bad], ": ", unlist(sets[bad]), collapse = "\n"), call. = FALSE)
  cells <- vapply(sets, function(s) as.numeric(s$n_cells), 0)
  ngene <- vapply(sets, function(s) length(s$sd), 0L)
  if (min_cells > 0 && anyNA(cells))
    stop("number of cells unknown for ", paste(names(sets)[is.na(cells)], collapse = ", "),
         "; `min_cells` cannot be applied", call. = FALSE)
  dropped <- c(sprintf("%d genes < min_genes", ngene), sprintf("%.0f cells < min_cells", cells))
  low <- c(ngene < min_genes, if (min_cells > 0) cells < min_cells else logical(length(sets)))
  dropped <- stats::setNames(dropped, rep(names(sets), 2))[low]
  dropped <- dropped[!duplicated(names(dropped))]
  for (d in names(dropped)) say(verbose, "left out ", d, ": ", dropped[[d]])
  sets <- sets[setdiff(names(sets), names(dropped))]
  if (length(sets) < 2L) stop("fewer than 2 datasets are left", call. = FALSE)
  cells <- cells[names(sets)]

  n <- length(sets)
  order_threshold <- if (is.null(order_threshold)) n else check_count(order_threshold, "order_threshold")
  genes <- sort(unique(unlist(lapply(sets, function(s) names(s$sd)), use.names = FALSE)), method = "radix")
  measured <- vapply(sets, function(s) genes %in% names(s$sd), logical(length(genes)))
  rownames(measured) <- genes
  common <- genes[rowSums(measured) == n]
  k <- vapply(sets, function(s) ncol(s$tpm), 0L)
  say(verbose, n, " datasets with ", sum(k), " programs; ", length(common), " genes measured in all")
  warn_gene_space(measured, length(common))

  set <- rep(seq_len(n), k)
  id <- paste0(rep(names(sets), k), ":", unlist(lapply(sets, function(s) colnames(s$tpm)), use.names = FALSE))
  R <- correlate_programs(sets, measured, set)
  dimnames(R) <- list(id, id)
  cluster <- cluster_programs(R, set, order_threshold, corr_threshold, pct_threshold)
  names(cluster) <- id

  size <- tabulate(cluster)
  members <- matrix(NA_character_, length(size), n, dimnames = list(paste0("cGEP", seq_along(size)), names(sets)))
  members[cbind(cluster, set)] <- id
  say(verbose, length(size), " cGEPs, ", sum(size > 1), " of them found in more than one dataset")
  keep <- if (singletons) seq_along(size) else which(size > 1)
  if (!length(keep)) stop("no program was found in more than one dataset; `corr_threshold` may be too strict",
                          call. = FALSE)

  # Averages over the members of each cGEP
  label <- rownames(members)[keep]
  Z <- matrix(0, length(common), length(keep), dimnames = list(common, label))
  S <- N <- matrix(0, length(genes), length(keep), dimnames = list(genes, label))
  share <- nz <- numeric(length(keep)) # expression on the common genes
  for (d in seq_len(n)) {
    s <- sets[[d]]
    to <- match(cluster[set == d], keep)
    use <- which(!is.na(to))
    to <- to[use]
    if (!length(use)) next
    tpm <- s$tpm[common, use, drop = FALSE]
    total <- colSums(tpm)
    share[to] <- share[to] + total / colSums(s$tpm[, use, drop = FALSE])
    # A program without any expression on the common genes cannot contribute
    nz[to] <- nz[to] + (total > 0)
    Z[, to] <- Z[, to] + tpm / rep(ifelse(total > 0, total, 1), each = nrow(tpm)) * 1e6 / s$sd[common]
    g <- match(names(s$sd), genes)
    S[g, to] <- S[g, to] + s$score[names(s$sd), use]
    N[g, to] <- N[g, to] + 1
  }
  Z <- Z / rep(pmax(nz, 1), each = nrow(Z))
  share <- share / size[keep]
  if (any(share < 0.1))
    warning("less than 10% of the expression of ", paste(label[share < 0.1], collapse = ", "),
            " lies on genes measured in all datasets, so their reference spectra are unreliable; ",
            "check cnmf_top_genes() for features such as antibody tags", call. = FALSE)
  S <- S / N
  S[N == 0] <- NA
  selected <- unique(unlist(lapply(sets, `[[`, "hvg"), use.names = FALSE))

  present <- !is.na(members[keep, , drop = FALSE])
  support <- data.frame(n_datasets = size[keep], n_cells = apply(present, 1, function(p) sum(cells[p])),
                        smallest_dataset = apply(present, 1, function(p) min(cells[p])), share_common = share,
                        datasets = apply(present, 1, function(p) paste(names(sets)[p], collapse = ",")),
                        row.names = label)
  structure(list(starcat = Z[common %in% selected, , drop = FALSE], starcat_all = Z, spectra_score = S,
                 support = support, members = members, cluster = cluster, correlation = R, measured = measured,
                 dropped = dropped, corr_threshold = corr_threshold, pct_threshold = pct_threshold,
                 order_threshold = order_threshold), class = "cnmfx_reference")
}

# What merging needs from one result; genes that were never seen are removed
merge_input <- function(r) {
  if (is.character(r)) r <- cnmf_read(r)
  if (!inherits(r, "cnmfx_consensus")) stop("not a result of cnmf_consensus() or cnmf_read()", call. = FALSE)
  if (is.null(r$tpm_stats)) stop("made by cNMFx before 0.2.0; run cnmf_consensus() again", call. = FALSE)
  sd <- stats::setNames(r$tpm_stats$sd, rownames(r$tpm_stats))
  sd <- sd[sd > 0]
  if (anyNA(r$spectra_tpm) || any(colSums(r$spectra_tpm[names(sd), , drop = FALSE]) <= 0))
    stop("the TPM spectra have missing values or empty programs", call. = FALSE)
  list(tpm = r$spectra_tpm, score = r$spectra_score, sd = sd, n_cells = count_cells(r),
       hvg = intersect(if (is.null(r$genes)) rownames(r$spectra) else r$genes, names(sd)))
}

count_cells <- function(r) if (is.null(r$usage)) r$n_cells else nrow(r$usage)

# Few shared genes? Then name the datasets that lack the most
warn_gene_space <- function(measured, n_common) {
  wide <- rowSums(measured) >= ncol(measured) / 2
  if (n_common >= min(1000, sum(wide) / 2)) return(invisible())
  lacks <- sort(colSums(!measured[wide, , drop = FALSE]), decreasing = TRUE)
  lacks <- utils::head(lacks[lacks > 0], 5)
  msg <- paste0("only ", n_common, " genes are measured in all datasets",
                if (length(lacks)) paste0(". Of ", sum(wide), " genes found in at least half of them, these lack the most: ",
                                          paste0(names(lacks), " (", lacks, ")", collapse = ", ")))
  if (n_common < 2L) stop(msg, call. = FALSE)
  warning(msg, call. = FALSE)
}

correlate_programs <- function(sets, measured, set) {
  genes <- rownames(measured)
  selected <- vapply(sets, function(s) genes %in% s$hvg, logical(length(genes)))
  any_sel <- rowSums(selected) > 0
  genes <- genes[any_sel]
  selected <- selected[any_sel, , drop = FALSE]
  measured <- measured[any_sel, , drop = FALSE]
  # Scaled spectra over the same genes for all datasets
  Z <- lapply(sets, function(s) {
    z <- matrix(0, length(genes), ncol(s$tpm))
    g <- which(genes %in% names(s$sd))
    z[g, ] <- s$tpm[genes[g], ] / s$sd[genes[g]]
    z
  })
  # Avoid repeatedly slicing two logical matrices inside the pair loop.
  ix <- lapply(seq_along(sets), function(i) which(set == i))
  R <- matrix(0, length(set), length(set))
  for (i in seq_along(sets)) for (j in i:length(sets)) {
    g <- .Call(C_pair_genes, selected, measured, i, j)
    if (length(g) < 2L) next
    a <- .Call(C_pair_unit, Z[[i]], g)
    b <- if (i == j) a else .Call(C_pair_unit, Z[[j]], g)
    r <- crossprod(a, b)
    r[!is.finite(r)] <- 0
    R[ix[[i]], ix[[j]]] <- r
    R[ix[[j]], ix[[i]]] <- t(r)
  }
  R
}

# Greedy grouping of starCAT. `set` is the dataset of each program. Groups are
# numbered in the order of their strongest link; single programs come last. The
# groups are those of the Python version, but not their numbers: there, ties in
# an unstable sort decide which number a joined group keeps.
cluster_programs <- function(R, set, top, corr_threshold, pct_threshold) {
  n <- length(set)
  linked <- matrix(FALSE, n, n)
  for (i in seq_len(n)) {
    j <- which(set != set[i])
    j <- utils::head(j[order(R[j, i], decreasing = TRUE)], top)
    j <- j[R[j, i] > corr_threshold]
    linked[i, j[!duplicated(set[j])]] <- TRUE
  }
  e <- which(linked)
  e <- e[order(R[e], decreasing = TRUE)]
  a <- (e - 1L) %/% n + 1L
  b <- (e - 1L) %% n + 1L
  links <- linked + t(linked) # 0, 1 or 2 for every pair

  cl <- integer(n)
  for (q in seq_along(e)) {
    ca <- cl[a[q]]
    cb <- cl[b[q]]
    if (ca == 0L && cb == 0L) {
      cl[c(a[q], b[q])] <- max(cl) + 1L
    } else if (ca != cb) {
      A <- if (ca) which(cl == ca) else a[q]
      B <- if (cb) which(cl == cb) else b[q]
      if (any(set[A] %in% set[B])) next
      possible <- 2 * length(A) * length(B)
      if (1 - (possible - sum(links[A, B])) / possible > pct_threshold)
        cl[c(A, B)] <- if (ca && cb) min(ca, cb) else max(ca, cb)
    }
  }
  out <- match(cl, sort(unique(cl[cl > 0L])))
  out[cl == 0L] <- length(unique(cl[cl > 0L])) + seq_len(sum(cl == 0L))
  out
}

#' @export
print.cnmfx_reference <- function(x, ...) {
  cat(sprintf("cNMFx reference: %d cGEPs from %d programs in %d datasets\n", ncol(x$starcat), length(x$cluster),
              ncol(x$members)))
  cat(sprintf("  %d genes for projection, %d measured in all datasets\n", nrow(x$starcat), nrow(x$starcat_all)))
  show <- utils::head(order(-x$support$n_datasets), 10)
  top <- cnmf_top_genes(x, 5)
  for (i in show) cat(sprintf("  %-8s %3d datasets: %s\n", colnames(top)[i], x$support$n_datasets[i],
                              paste(stats::na.omit(top[, i]), collapse = ", ")))
  if (ncol(top) > length(show)) cat("  ...\n")
  invisible(x)
}

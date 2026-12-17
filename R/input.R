# Turn the accepted inputs into a genes x cells dgCMatrix with unique names.
as_counts <- function(x, what = "counts") {
  if (inherits(x, "Seurat")) {
    need("SeuratObject")
    x <- SeuratObject::LayerData(x, layer = "counts")
  } else if (inherits(x, "SummarizedExperiment")) {
    need("SummarizedExperiment")
    x <- SummarizedExperiment::assay(x, "counts")
  }
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) && !is(x, "Matrix"))
    stop("`", what, "` must be a matrix, a sparse Matrix, a Seurat object or a SingleCellExperiment", call. = FALSE)
  x <- as(as(as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  if (is.null(rownames(x)) || is.null(colnames(x)))
    stop("`", what, "` needs gene names as row names and cell names as column names", call. = FALSE)
  if (length(x@x) && (anyNA(x@x) || min(x@x) < 0 || max(x@x) == Inf))
    stop("`", what, "` must hold finite, non-negative values", call. = FALSE)
  for (side in 1:2) if (anyDuplicated(x@Dimnames[[side]])) {
    warning("duplicated ", c("gene", "cell")[side], " names in `", what, "` were made unique", call. = FALSE)
    x@Dimnames[[side]] <- make.unique(x@Dimnames[[side]])
  }
  names(x@Dimnames) <- NULL
  Matrix::drop0(x)
}

need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("package '", pkg, "' is needed for this input; please install it", call. = FALSE)
}

#' Read a count matrix from an h5ad file
#'
#' Reads the expression matrix and the cell and gene names of an AnnData file,
#' the input format of the Python cNMF. Needs the Bioconductor package rhdf5.
#'
#' @param file Path to the `.h5ad` file.
#' @param layer Where the counts are: `"X"`, `"raw/X"` or `"layers/<name>"`.
#' @return A sparse matrix with genes in rows and cells in columns.
#' @export
read_h5ad <- function(file, layer = "X") {
  need("rhdf5")
  if (!file.exists(file)) stop("file not found: ", file, call. = FALSE)
  h5 <- rhdf5::H5Fopen(file, flags = "H5F_ACC_RDONLY")
  on.exit(rhdf5::H5Fclose(h5))
  if (!rhdf5::H5Lexists(h5, layer)) stop("'", layer, "' not found in ", file, call. = FALSE)
  get <- function(path) rhdf5::h5read(h5, path, bit64conversion = "double", drop = TRUE)
  index <- function(group) {
    key <- rhdf5::h5readAttributes(h5, group)[["_index"]]
    as.character(get(paste0(group, "/", if (is.null(key)) "_index" else key)))
  }
  cells <- index("obs")
  genes <- index(if (startsWith(layer, "raw/")) "raw/var" else "var")
  att <- rhdf5::h5readAttributes(h5, layer)
  type <- att[["encoding-type"]]
  if (is.null(type) || type == "array") {
    x <- get(layer) # HDF5 stores rows last, so this is already genes x cells
    dim(x) <- c(length(genes), length(cells))
    x <- as(as(as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  } else {
    csr <- type == "csr_matrix"
    if (!csr && type != "csc_matrix") stop("unsupported encoding '", type, "' in ", file, call. = FALSE)
    part <- function(n) as.vector(get(paste0(layer, "/", n)))
    i <- as.integer(part("indices"))
    p <- as.integer(part("indptr"))
    v <- as.double(part("data"))
    # Files written by Python may have unsorted indices, which Matrix rejects
    col <- rep.int(seq_len(length(p) - 1L), diff(p))
    if (is.unsorted(col * (max(i, 0) + 1) + i)) {
      o <- order(col, i)
      i <- i[o]
      v <- v[o]
    }
    d <- c(length(genes), length(cells))
    x <- new("dgCMatrix", i = i, p = p, x = v, Dim = if (csr) d else rev(d))
    if (!csr) x <- Matrix::t(x)
  }
  dimnames(x) <- list(genes, cells)
  x
}

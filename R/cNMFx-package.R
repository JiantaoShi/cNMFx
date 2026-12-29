#' cNMFx: fast consensus NMF for single-cell data
#'
#' To find programs in one dataset, call [cnmf_prepare()], [cnmf_factorize()],
#' [cnmf_k_selection()] when several numbers of programs were run, and
#' [cnmf_consensus()]. [cnmf()] runs them all for one `k`.
#'
#' [cnmf_merge()] combines the programs of several datasets into consensus
#' programs (cGEPs), and [starcat()] infers the usages of known programs in new
#' data. [cnmf_write()] and [cnmf_read()] exchange results with the Python
#' versions.
#'
#' [csm()] asks how much of a difference in cell type abundance a change of
#' expression alone could produce, by changing the expression of cells whose
#' identity is kept and classifying them again.
#'
#' @references Kotliar D, et al. Identifying gene expression programs of
#'   cell-type identity and cellular activity with single-cell RNA-Seq.
#'   eLife 2019;8:e43803. \doi{10.7554/eLife.43803}
#'
#'   Kotliar D, et al. Reproducible single-cell annotation of programs underlying
#'   T cell subsets, activation states and functions. Nature Methods
#'   2025;22:1964-1980. \doi{10.1038/s41592-025-02793-1}
#' @keywords internal
#' @useDynLib cNMFx, .registration = TRUE
#' @importFrom methods as is new
#' @importFrom Matrix crossprod t colSums rowSums
#' @importFrom stats median quantile sd
"_PACKAGE"

#' Number of threads used by default
#'
#' Uses the option `cNMFx.threads` if set, then the number of cores given to a
#' Slurm job, and otherwise half of the cores of the machine.
#'
#' @return An integer.
#' @export
cnmf_threads <- function() {
  n <- getOption("cNMFx.threads")
  if (is.null(n)) n <- Sys.getenv("SLURM_CPUS_ON_NODE", NA)
  n <- suppressWarnings(as.integer(n))
  if (is.na(n)) n <- parallel_cores() %/% 2L
  max(1L, n)
}

parallel_cores <- function() {
  n <- parallel::detectCores()
  if (is.na(n)) 1L else n
}

#' Vector instructions used by the solver
#'
#' The fastest instruction set the processor supports is chosen when the
#' package is first used. Results differ only by rounding.
#'
#' @param set Optional: `"avx512"`, `"avx2"`, `"base"`, or `"auto"` to go back
#'   to the automatic choice. Mainly for testing.
#' @return The name of the instruction set in use.
#' @export
cnmf_simd <- function(set = NULL) {
  if (is.null(set)) return(.Call(C_simd, NULL, FALSE))
  set <- match.arg(set, c("auto", "avx512", "avx2", "base"))
  .Call(C_simd, if (set == "auto") NULL else set, TRUE)
}

# ---- argument checks -------------------------------------------------------

check_count <- function(x, name, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x != round(x) || x < min || x > .Machine$integer.max)
    stop("`", name, "` must be a single whole number >= ", min, call. = FALSE)
  as.integer(x)
}

check_number <- function(x, name, min = 0) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < min)
    stop("`", name, "` must be a single number >= ", min, call. = FALSE)
  as.double(x)
}

say <- function(verbose, ...) if (verbose) message("[", format(Sys.time(), "%H:%M:%S"), "] ", ...)

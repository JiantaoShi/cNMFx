#' cNMFx: fast consensus NMF for single-cell data
#'
#' The usual order of calls is [cnmf_prepare()], [cnmf_factorize()],
#' [cnmf_k_selection()] when several numbers of programs were run,
#' [cnmf_consensus()] and [cnmf_write()]. [cnmf()] runs them all for one `k`.
#'
#' @references Kotliar D, et al. Identifying gene expression programs of
#'   cell-type identity and cellular activity with single-cell RNA-Seq.
#'   eLife 2019;8:e43803.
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

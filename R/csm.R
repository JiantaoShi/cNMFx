# Counterfactual simulation of cell states: the whole analysis in one call.

#' How much of a difference in abundance could a change of state produce?
#'
#' Single-cell studies classify cells by expression and then compare how many
#' cells each class has in two conditions. If a disease changes the genes that
#' the classification relies on, a class can shrink or grow although no cell was
#' lost or gained. `csm()` measures how sensitive a given classifier is to this:
#' it takes the cells of the reference condition, keeps every cell and its type,
#' changes expression within each type by as much as was observed between the
#' conditions, classifies the cells again, and compares the simulated change of
#' each class with the observed one.
#'
#' **What the result means.** `ratio` is the simulated change divided by the
#' observed one. It says how much of the observed change this model of a change
#' of state is *able* to produce. It is not the fraction of cells that were
#' misclassified, and it does not exclude that cells were lost or gained: both
#' can happen at once, and a ratio near one is compatible with either. Independent
#' evidence of cell identity is needed to tell them apart.
#'
#' **Where `type` comes from matters.** The change is estimated within each type.
#' If the types were themselves derived from expression, by clustering or label
#' transfer, cells that changed a lot already carry another label, and those left
#' in the type seem to have changed little. `predicted` is then usually too small:
#' in simulations with known identities it reached 70-110% of the true error of
#' the classifier with the true types, but only 30-70% with such labels. The
#' composition is kept as in the reference; if it changed as well, the error can
#' be larger or smaller than `predicted`.
#'
#' **Checks.**
#' - `summary$state` is the same quantity taken directly from the cells of the
#'   altered condition with [csm_decompose()]. If it disagrees with `predicted`,
#'   the simulation does not describe the change of these cells well. `check`
#'   shows this for each type.
#' - `nulls` repeats the simulation with changes that carry no information about
#'   the condition. `"permuted"` estimates the change after permuting the
#'   condition of the cells within type, sample and depth, and so shows what noise in the
#'   estimate does. `"matched"` gives each gene the relative change of a randomly
#'   chosen control gene, and `"shuffled"` that of another gene and type.
#' - `dose` applies more or less than the estimated change. The dose at which the
#'   simulated change reaches the observed one (`tipping`) says how wrong the
#'   estimate would have to be for a change of state to be sufficient.
#'
#' Confidence intervals come from drawing samples (patients) with replacement.
#' The change is estimated again in every draw; the classifier is kept. Without
#' `sample`, cells are drawn, which ignores the variation between patients.
#'
#' @inheritParams csm_shift
#' @param classifier The classifier to test: a [csm_classifier()], or a function
#'   that takes a sparse matrix of raw counts (genes x cells) and returns one label
#'   per cell. It is called for the cells of each condition and for every
#'   simulated version on its own. By default, marker sets are derived from the
#'   reference cells with [csm_markers()].
#' @param shift The change to apply, from [csm_shift()], for instance one
#'   estimated in other patients. By default it is estimated from `counts`.
#' @param coupling Do the same cells change in all genes (1), or does each gene
#'   pick its cells independently (0)? See [csm_simulate()]. By default 1 for
#'   changes of detection rates, and 0 for means and programs, which cannot be
#'   coupled. Before version 0.6.0 the default was always 0.
#' @param dose Optional multiples of the change to try as well.
#' @param n_sim Number of simulations, also for each null and each dose.
#' @param n_boot Number of bootstrap draws; 0 for none.
#' @param nulls Which nulls to run, see above. Only `"permuted"` is available for
#'   programs, and none if `shift` is given.
#' @param controls Control genes for `"matched"`; by default those of
#'   [csm_markers()].
#' @param weight `"sample"` averages the shares of samples, so that each patient
#'   counts the same; `"cell"` pools all cells.
#' @param min_sample Samples need this many classified cells in a condition (in
#'   both, if samples were measured in both) to count for `weight = "sample"`.
#' @param min_change `ratio` is only given for classes whose observed change is at
#'   least this many percentage points. The ratio of two small numbers is noise.
#' @param seed Seed of the random numbers.
#' @param threads Number of processes.
#' @param verbose Print progress?
#' @return A list of class `csm`:
#'   \describe{
#'     \item{summary}{one row per class, in percentage points: the share in the
#'       `reference`, the `altered` and the `simulated` cells; the `observed` and
#'       the `predicted` change with 95% intervals; their `ratio`; and the parts
#'       of [csm_decompose()]}
#'     \item{transition}{[csm_transition()] of the reference cells, mean of all
#'       simulations, from the original to the simulated class}
#'     \item{from_type}{the number of reference cells of each type in each class,
#'       `before` and `after` the simulated change (mean of all simulations), and
#'       the `gain`. It shows which types the new cells of a class come from.}
#'     \item{by_sample}{the shares in each sample}
#'     \item{check}{for each type, the distance (total variation) between how its
#'       cells are classified in the altered and the reference condition
#'       (`moved`), and between the simulated and the altered ones (`missed`)}
#'     \item{nulls, dose}{the changes in the nulls and at other doses}
#'     \item{unassigned}{share of cells without a class. They are left out
#'       elsewhere.}
#'     \item{shift, classifier}{what was used}
#'   }
#' @seealso [csm_shift()], [csm_simulate()], [csm_classifier()]
#' @export
csm <- function(counts, type, condition, reference, sample = NULL, classifier = NULL, shift = NULL,
                engine = c("gene", "program"), measure = c("detection", "mean"), programs = NULL, features = NULL,
                coupling = NULL, dose = NULL, n_sim = 20L, n_boot = 200L, nulls = c("permuted", "matched", "shuffled"),
                controls = NULL, weight = c("sample", "cell"), depth = NULL, bins = 4L, min_cells = 80L,
                min_sample = 20L, min_change = 1, seed = 14L, threads = cnmf_threads(), verbose = TRUE) {
  engine <- if (is.null(shift)) match.arg(engine) else shift$engine
  measure <- if (is.null(shift)) match.arg(measure) else shift$measure
  weight <- match.arg(weight)
  n_sim <- check_count(n_sim, "n_sim", 2L)
  n_boot <- check_count(n_boot, "n_boot", 0L)
  min_cells <- check_count(min_cells, "min_cells")
  min_sample <- check_count(min_sample, "min_sample")
  min_change <- check_number(min_change, "min_change")
  threads <- check_count(threads, "threads")
  coupling <- check_coupling(coupling, engine, measure)
  if (!is.null(dose)) dose <- sort(unique(vapply(dose, check_number, 0, name = "dose")))
  counts <- as_counts(counts)
  d <- csm_design(counts, type, condition, reference, sample, depth, bins)
  ref <- which(d$use & !d$altered)
  alt <- which(d$use & d$altered)
  if (!length(ref) || !length(alt)) stop("no usable cells in one of the conditions", call. = FALSE)
  # Leave the random numbers of the session as they were
  state <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
  on.exit(if (is.null(state)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", state, envir = globalenv()), add = TRUE)
  set.seed(check_count(seed, "seed", 0L))

  if (is.null(shift)) nulls <- unique(match.arg(nulls, several.ok = TRUE)) else {
    check_class_of(shift, "csm_shift", "shift")
    nulls <- character()
  }
  if (engine == "program") nulls <- intersect(nulls, "permuted")
  if (is.null(classifier) || ("matched" %in% nulls && is.null(controls))) {
    mk <- csm_markers(counts[, ref, drop = FALSE], d$type[ref])
    if (is.null(controls)) controls <- mk$controls
    if (is.null(classifier)) classifier <- csm_classifier(counts[, ref, drop = FALSE], d$type[ref], markers = mk)
  }
  if ("matched" %in% nulls && !length(controls)) {
    warning("no control genes, so the null \"matched\" was left out", call. = FALSE)
    nulls <- setdiff(nulls, "matched")
  }
  own <- inherits(classifier, "csm_classifier")
  if (!own && !is.function(classifier)) stop("`classifier` must be a csm_classifier() or a function", call. = FALSE)

  # Only the genes the classifier looks at can matter
  genes <- rownames(counts)
  if (own) {
    if (length(setdiff(classifier$genes, genes))) stop("`counts` lacks genes of the classifier", call. = FALSE)
    genes <- classifier$genes
  }
  if (!is.null(features) && engine == "gene") features <- check_features(features, rownames(counts))
  part <- counts[if (engine == "gene") union(genes, controls) else genes, , drop = FALSE]
  put <- function(x) {
    if (own) return(unname(classify(classifier, x[genes, , drop = FALSE])))
    a <- as.character(classifier(x))
    if (length(a) != ncol(x)) stop("the classifier must return one label per cell", call. = FALSE)
    a
  }

  # How the change is estimated, with permuted conditions or resampled cells
  if (engine == "gene") {
    moving <- if (is.null(features)) genes else intersect(genes, features)
    if (!length(moving)) stop("none of the `features` is used by the classifier", call. = FALSE)
    x <- part[moving, , drop = FALSE]
    estimate <- function(altered = d$altered, times = NULL) gene_shift(x, d, measure, min_cells, altered, times)
  } else if (is.null(shift)) {
    p <- as_programs(programs, rownames(counts))
    if (!is.null(features)) features <- check_features(features, colnames(p$share))
    say(verbose, "fitting the usages of ", ncol(p$share), " programs")
    usage <- program_usage(counts, p, threads)
    p <- usual_shares(p, usage, d$use)
    sorted <- usage_order(usage)
    estimate <- function(altered = d$altered, times = NULL)
      program_shift(usage, d, p, features, min_cells, altered, times, sorted)
  }
  given <- !is.null(shift)
  if (!given) shift <- estimate()
  if (length(shift$unchanged)) say(verbose, "too few cells to estimate a change: ", paste(shift$unchanged, collapse = ", "))

  base <- part[genes, ref, drop = FALSE]
  base_type <- d$type[ref]
  if (engine == "program") {
    if (!all(shift$programs$genes %in% rownames(counts))) stop("`counts` lacks genes of the programs", call. = FALSE)
    here <- if (given) program_usage(counts[, ref, drop = FALSE], shift$programs, threads, attr(shift$usage, "sd"))
            else usage[ref, , drop = FALSE]
    here_sorted <- usage_order(here)
    before <- t(here)
    total <- as.vector(Matrix::colSums(counts[shift$programs$genes, ref, drop = FALSE]))
    if (own && !any(genes %in% shift$programs$genes))
      stop("the programs have none of the genes of the classifier", call. = FALSE)
  }
  run <- function(n, f) {
    seeds <- sample.int(.Machine$integer.max, n)
    # One process runs f() here and would move the generator on; a fork would not
    now <- get(".Random.seed", globalenv())
    on.exit(assign(".Random.seed", now, envir = globalenv()))
    out <- parallel::mclapply(seq_len(n), function(i) {
      set.seed(seeds[i])
      f(i)
    }, mc.cores = if (.Platform$OS.type == "windows") 1L else min(threads, n), mc.preschedule = TRUE)
    bad <- vapply(out, function(o) is.null(o) || inherits(o, "try-error"), NA)
    if (any(bad)) stop("a simulation failed: ", as.character(out[bad][[1]]), call. = FALSE)
    out
  }

  a <- rep(NA_character_, ncol(counts))
  a[ref] <- put(part[, ref, drop = FALSE])
  a[alt] <- put(part[, alt, drop = FALSE])

  # Which samples count, and with which weight
  key <- paste(ifelse(d$altered, "alt", "ref"), d$sample, sep = "\r")
  size <- table(key[d$use & !is.na(a)])
  size <- stats::setNames(as.vector(size), names(size))
  if (weight == "sample" && d$has_sample) {
    enough <- names(size)[size >= min_sample]
    id <- sub("^(alt|ref)\r", "", enough)
    if (d$paired) enough <- enough[id %in% id[duplicated(id)]]
    fine <- d$use & key %in% enough
    if (!any(fine[ref]) || !any(fine[alt]))
      stop("no sample has ", min_sample, " classified cells", if (d$paired) " in both conditions", call. = FALSE)
  } else {
    fine <- d$use
    if (weight == "sample") weight <- "cell"
  }
  n_samples <- if (d$has_sample) c(reference = length(unique(d$sample[fine & !d$altered])),
                                   altered = length(unique(d$sample[fine & d$altered]))) else NULL
  if (d$has_sample) say(verbose, sum(fine[ref]), " reference and ", sum(fine[alt]), " altered cells from ",
                        if (d$paired) paste(n_samples[1], "samples with both conditions") else
                          paste(n_samples[1], "and", n_samples[2], "samples"))

  known <- sort(unique(c(if (own) classifier$types, a[!is.na(a)])))
  types <- sort(unique(d$type[d$use]))
  # From here on, labels are positions in `known`, which are quick to count
  score <- if (own) scorer(classifier, genes)
  place <- if (own) match(classifier$types, known)
  one <- function(s, scale = 1) {
    y <- if (engine == "gene") {
      simulate_genes(base, base_type, s, scale, coupling, NULL, d$total[ref], score)
    } else simulate_programs(base, base_type, s, here, scale, features, total, score, here_sorted, before)
    if (own) return(place[y])
    y <- put(y)
    k <- match(y, known)
    new <- y[is.na(k) & !is.na(y) & fine[ref]]
    if (length(new)) stop("the classifier returned a class that it did not use before: ", new[1], call. = FALSE)
    k
  }
  id <- match(key, unique(key))
  side <- function(i) list(i = i, type = match(d$type[i], types), fine = fine[i], id = id[i])
  ref_side <- side(ref)
  alt_side <- side(alt)
  # Joint shares of type and class, for the labels of all cells of one side
  joint <- function(k, side, times = NULL) {
    ok <- !is.na(k) & side$fine
    w <- if (is.null(times)) as.numeric(ok) else ok * times[side$i]
    if (weight == "sample") w <- w / pmax(sum_by(ok, side$id, max(id))[side$id], 1)
    class_table(side$type, k, w, types, known)
  }
  share <- function(...) colSums(joint(...))
  k0 <- match(a[ref], known)
  k1 <- match(a[alt], known)
  t0 <- joint(k0, ref_side)
  t1 <- joint(k1, alt_side)
  s0 <- colSums(t0)
  s1 <- colSums(t1)

  say(verbose, n_sim, " simulations")
  sims <- run(n_sim, function(i) one(shift))
  t2 <- Reduce(`+`, lapply(sims, joint, ref_side)) / n_sim
  s2 <- colSums(t2)
  parts <- split_difference(t0, t1)
  out <- data.frame(class = known, reference = 100 * s0, altered = 100 * s1, simulated = 100 * s2,
                    observed = 100 * (s1 - s0), predicted = 100 * (s2 - s0), row.names = NULL)
  out$ratio <- ifelse(abs(out$observed) >= min_change, out$predicted / out$observed, NA)
  out <- cbind(out, parts[c("composition", "state", "interaction")])

  if (n_boot > 0L) {
    say(verbose, n_boot, " bootstrap draws of ", if (d$has_sample) "samples" else "cells")
    unit <- if (d$has_sample) (if (d$paired) d$sample else key) else as.character(seq_along(d$use))
    # Draw within conditions unless samples are in both of them
    pools <- lapply(split(unit[d$use], if (d$paired) rep("all", sum(d$use)) else c("ref", "alt")[d$altered[d$use] + 1L]), unique)
    first <- cumsum(lengths(pools)) - lengths(pools)
    unit <- match(unit, unlist(pools, use.names = FALSE))
    boot <- run(n_boot, function(i) {
      drawn <- Map(function(u, b) b + sample.int(length(u), replace = TRUE), pools, first)
      times <- tabulate(unlist(drawn), sum(lengths(pools)))[unit]
      times[is.na(times)] <- 0L
      s <- if (given) shift else estimate(times = times)
      b0 <- share(k0, ref_side, times)
      100 * cbind(share(k1, alt_side, times) - b0, share(one(s), ref_side, times) - b0)
    })
    q <- function(k) apply(vapply(boot, function(b) b[, k], numeric(length(known))), 1, quantile, c(0.025, 0.975),
                           na.rm = TRUE, names = FALSE)
    lim <- list(observed = q(1L), predicted = q(2L))
    for (v in names(lim)) {
      out[[paste0(v, "_lo")]] <- lim[[v]][1, ]
      out[[paste0(v, "_hi")]] <- lim[[v]][2, ]
    }
    out <- out[c("class", "reference", "altered", "simulated", "observed", "observed_lo", "observed_hi", "predicted",
                 "predicted_lo", "predicted_hi", "ratio", "composition", "state", "interaction")]
  }

  change <- function(labs) {
    m <- vapply(labs, function(k) 100 * (share(k, ref_side) - s0), numeric(length(known)))
    data.frame(class = known, mean = rowMeans(m), sd = apply(m, 1, sd),
               lo = apply(m, 1, quantile, 0.025, names = FALSE), hi = apply(m, 1, quantile, 0.975, names = FALSE))
  }
  null <- lapply(stats::setNames(nm = nulls), function(kind) {
    say(verbose, "null: ", kind)
    if (kind == "permuted") {
      cells <- split(which(d$use), d$group[d$use])
      return(change(run(n_sim, function(i) {
        z <- d$altered
        for (k in cells) if (length(k) > 1L) z[k] <- z[k][sample.int(length(k))]
        one(estimate(altered = z))
      })))
    }
    fold <- if (kind == "matched") {
      k <- gene_shift(part[intersect(controls, rownames(part)), , drop = FALSE], d, measure, min_cells)
      k$to / k$from
    } else shift$to / shift$from
    fold[!is.finite(fold)] <- NA
    change(run(n_sim, function(i) {
      s <- shift
      f <- if (kind == "matched") apply(fold[, colnames(s$from), drop = FALSE], 2, function(v)
        sample(rep(v[!is.na(v)], 2L), nrow(s$from), replace = TRUE)) else sample(fold[!is.na(fold)], length(s$from), TRUE)
      s$to <- s$from * as.vector(f)
      if (measure == "detection") s$to <- pmin(s$to, 1)
      one(s)
    }))
  })
  null <- if (length(null)) cbind(null = rep(names(null), each = length(known)), do.call(rbind, unname(null)), row.names = NULL)

  doses <- NULL
  if (length(dose)) {
    say(verbose, "doses: ", paste(dose, collapse = ", "))
    doses <- do.call(rbind, lapply(dose, function(v) cbind(dose = v, change(run(n_sim, function(i) one(shift, v))))))
    out$tipping <- vapply(seq_along(known), function(k) {
      if (abs(out$observed[k]) < min_change) return(NA_real_)
      v <- c(0, dose)
      r <- c(0, doses$mean[doses$class == known[k]]) / out$observed[k]
      hit <- which(r >= 1)
      if (!length(hit)) return(Inf)
      j <- hit[1]
      v[j - 1L] + (1 - r[j - 1L]) / (r[j] - r[j - 1L]) * (v[j] - v[j - 1L])
    }, 0)
  }

  # Flows and samples, as the mean over the simulations
  sims <- lapply(sims, function(k) known[k])
  i <- which(fine[ref])
  mean_flow <- function(from) {
    f <- lapply(sims, function(l) csm_transition(factor(from[i]), l[i]))
    lev <- unique(unlist(lapply(f, function(z) rownames(z$table))))
    lev <- c(sort(setdiff(lev, "unassigned")), intersect("unassigned", lev))
    m <- matrix(0, length(lev), length(lev), dimnames = list(before = lev, after = lev))
    for (z in f) m[rownames(z$table), colnames(z$table)] <- m[rownames(z$table), colnames(z$table)] + z$table / n_sim
    flow <- data.frame(class = lev, before = rowSums(m), after = colSums(m), stay = diag(m), leave = rowSums(m) - diag(m),
                       arrive = colSums(m) - diag(m), net = colSums(m) - rowSums(m), row.names = NULL)
    structure(list(table = m, flow = flow, by_sample = NULL), class = "csm_transition")
  }
  every <- c(known, "unassigned")
  count <- function(l) as.vector(table(factor(d$type[ref][i], types), factor(ifelse(is.na(l), "unassigned", l)[i], every)))
  from_type <- data.frame(expand.grid(type = types, class = every, stringsAsFactors = FALSE), before = count(a[ref]),
                          after = rowMeans(vapply(sims, count, numeric(length(types) * length(every)))))
  from_type$gain <- from_type$after - from_type$before
  by_sample <- NULL
  if (d$has_sample) {
    each <- function(lab, j) {
      m <- table(factor(d$sample[j]), factor(lab, known))
      m <- m / rowSums(m)
      stats::setNames(data.frame(m, stringsAsFactors = FALSE), c("sample", "class", "share"))
    }
    j <- ref[fine[ref]]
    r <- each(a[j], j)
    r$simulated <- rowMeans(vapply(sims, function(l) each(l[i], j)$share, r$share))
    h <- each(a[alt[fine[alt]]], alt[fine[alt]])
    by_sample <- merge(r, h, by = c("sample", "class"), all = TRUE, suffixes = c("_reference", "_altered"))
    by_sample <- data.frame(by_sample[c("sample", "class")], reference = 100 * by_sample$share_reference,
                            altered = 100 * by_sample$share_altered, simulated = 100 * by_sample$simulated)
  }
  row_share <- function(m) m / rowSums(m)
  m0 <- row_share(t0)
  m1 <- row_share(t1)
  m2 <- row_share(t2)
  check <- data.frame(type = types, cells_reference = as.vector(table(factor(d$type[ref][i], types))),
                      cells_altered = as.vector(table(factor(d$type[alt][fine[alt]], types))),
                      moved = 50 * rowSums(abs(m1 - m0)), simulated = 50 * rowSums(abs(m2 - m0)),
                      missed = 50 * rowSums(abs(m2 - m1)), row.names = NULL)
  structure(list(summary = out, transition = mean_flow(a[ref]), from_type = from_type, by_sample = by_sample,
                 check = check, nulls = null, dose = doses,
                 unassigned = 100 * c(reference = mean(is.na(a[ref][i])), altered = mean(is.na(a[alt[fine[alt]]])),
                                      simulated = mean(vapply(sims, function(l) mean(is.na(l[i])), 0))),
                 assigned = stats::setNames(a, colnames(counts)), shift = shift, classifier = classifier,
                 settings = list(reference = d$reference, altered = d$altered_name, engine = engine, measure = measure,
                                 coupling = coupling, weight = weight, paired = d$paired, n_samples = n_samples,
                                 n_sim = n_sim, n_boot = n_boot, min_change = min_change)), class = "csm")
}

#' @export
print.csm <- function(x, digits = 1, ...) {
  s <- x$settings
  cat(sprintf("counterfactual change of state: %s -> %s\n", s$reference, s$altered))
  cat(sprintf("  engine %s%s; %s\n", s$engine, if (s$engine == "gene") sprintf(" (%s, coupling %g)", s$measure, s$coupling) else "",
              if (is.null(s$n_samples)) "no samples given" else if (s$paired) paste(s$n_samples[1], "paired samples") else
                sprintf("%d and %d samples", s$n_samples[1], s$n_samples[2])))
  o <- x$summary
  num <- function(v) sprintf("%+.*f", digits, round(v, digits) + 0) # + 0 turns -0 into 0
  ci <- function(v) if (is.null(o[[paste0(v, "_lo")]])) num(o[[v]]) else
    sprintf("%s [%s, %s]", num(o[[v]]), num(o[[paste0(v, "_lo")]]), num(o[[paste0(v, "_hi")]]))
  t <- data.frame(class = o$class, `share %` = sprintf("%.*f", digits, o$reference), observed = ci("observed"),
                  predicted = ci("predicted"), ratio = ifelse(is.na(o$ratio), "-", sprintf("%.2f", o$ratio)),
                  state = num(o$state), check.names = FALSE)
  if (!is.null(o$tipping)) t$tipping <- ifelse(is.na(o$tipping), "-", ifelse(is.finite(o$tipping),
                                                                             sprintf("%.1fx", o$tipping), "none"))
  print(t, row.names = FALSE)
  cat("  changes in percentage points; ratio = predicted / observed, not a rate of misclassification\n")
  invisible(x)
}

# The C code against the reference in helper-csm.R: equal where no random numbers
# are drawn, and equal in distribution where they are.
d <- simulate_states(drift = 0.35)
design <- csm_design(d$counts, d$type, d$condition, "ref", d$sample)
ref <- which(d$condition == "ref")
x <- d$counts[, ref]
type <- d$type[ref]
draw <- function(d) { # a bootstrap draw of samples
  u <- unique(d$sample)
  tabulate(sample.int(length(u), replace = TRUE), length(u))[match(d$sample, u)]
}
# Largest difference of two sets of repeated measurements, in standard errors
apart <- function(a, b) {
  se <- sqrt(apply(a, 1, var) / ncol(a) + apply(b, 1, var) / ncol(b))
  gap <- abs(rowMeans(a) - rowMeans(b))
  max(gap[se > 0] / se[se > 0], if (any(gap[se == 0] > 1e-12)) Inf)
}
repeated <- function(n, f) {
  set.seed(1)
  replicate(n, f())
}

test_that("labels are the same as in R", {
  y <- x
  y[, 1:3] <- 0
  y <- Matrix::drop0(y)
  for (m in c("markers", "profile")) {
    k <- csm_classifier(x, type, m)
    z <- y[k$genes, ]
    expect_identical(classify(k, z), ref_classify(k, z))
  }
  expect_true(anyNA(classify(k, z)))
  # Few markers give many ties
  k <- csm_classifier(x, type, markers = lapply(csm_markers(x, type)$markers, utils::head, 2))
  expect_identical(classify(k, x[k$genes, ]), ref_classify(k, x[k$genes, ]))
  expect_gt(mean(is.na(classify(k, x[k$genes, ]))), 0.02)
})

test_that("counts are scaled as in R", {
  y <- as_counts(rbind(x, same = 0, few = c(1, 1, numeric(ncol(x) - 2))))
  f <- function(sd) .Call(C_csm_scale, y@p, y@i, y@x, nrow(y), sd)
  expect_equal(f(NULL), ref_scale(y))
  expect_equal(f(NULL)[[2]][nrow(x) + 1], Inf)
  sd <- runif(nrow(y))
  expect_equal(f(sd), ref_scale(y, sd))
})

test_that("the change within types is the same as in R", {
  set.seed(1)
  bare <- csm_design(d$counts, d$type, replace(d$condition, 1:50, NA), "ref", NULL)
  odd <- csm_design(d$counts, replace(d$type, d$type == "C" & d$condition == "alt", "D"), d$condition, "ref", d$sample)
  usage <- program_usage(d$counts, as_programs(d$programs, rownames(d$counts)), 1)
  for (e in list(design, bare, odd)) for (times in list(NULL, draw(e), draw(e))) {
    expect_equal(overlap_weights(e, times = times), ref_overlap_weights(e, times = times))
    expect_equal(gene_shift(d$counts, e, "detection", 80, times = times),
                 ref_gene_shift(detected(d$counts), e, "detection", 80, times = times))
    expect_equal(gene_shift(d$counts, e, "mean", 80, times = times), ref_gene_shift(d$counts, e, "mean", 80, times = times))
    p <- usual_shares(as_programs(d$programs, rownames(d$counts)), usage, e$use)
    for (f in list(NULL, c("C", "A"))) {
      a <- program_shift(usage, e, p, f, 80, times = times)
      b <- ref_program_shift(usage, e, p, f, 80, times = times)
      b$maps <- lapply(b$maps, lapply, lapply, function(s) s[c("x", "upto")])
      expect_equal(a, b)
    }
  }
  expect_error(gene_shift(d$counts, design, "mean", 1e4), "no cell type")
  # A type whose strata never hold both conditions
  alone <- csm_design(d$counts, d$type, d$condition, "ref", d$sample)
  i <- which(alone$type == "A")
  alone$group[i] <- alone$n_group + 1L + alone$altered[i]
  alone$n_group <- alone$n_group + 2L
  expect_equal(colnames(gene_shift(d$counts, alone, "mean", 80)$from), c("B", "C"))
  expect_equal(names(program_shift(usage, alone, p, NULL, 80)$maps), c("B", "C"))
})

test_that("genes change as in R", {
  few <- csm_markers(x, type)
  g <- unlist(few$markers)
  y <- x[g, ]
  total <- Matrix::colSums(x)
  a <- type == "A"
  # Means of the genes, how much cells differ, and how much genes agree
  look <- function(z) c(Matrix::rowMeans(z[, a]), Matrix::rowMeans(z[, a] > 0), Matrix::rowMeans(z[, a] > 2), sum(z[, !a]),
                        var(Matrix::colSums(z[, a] > 0)), var(Matrix::colSums(z[, a])))
  for (m in c("detection", "mean")) {
    s <- csm_shift(d$counts, d$type, d$condition, "ref", d$sample, measure = m)
    for (cp in if (m == "mean") 0 else c(0, 0.5, 1)) for (scale in c(1, 2))
      expect_lt(apart(repeated(100, function() look(simulate_genes(y, type, s, scale, cp, total = total))),
                      repeated(100, function() look(ref_simulate_genes(y, type, s, scale, cp, total = total)))), 4.5)
  }
})

test_that("usages and the counts of programs change as in R", {
  s <- csm_shift(d$counts, d$type, d$condition, "ref", d$sample, engine = "program", programs = d$programs, threads = 1)
  old <- ref_program_shift(s$usage, design, s$programs, NULL, 80)
  usage <- s$usage[ref, ]
  a <- type == "A"
  total <- Matrix::colSums(x[s$programs$genes, ])
  look <- function(z) c(Matrix::rowMeans(z[1:60, a]), Matrix::rowMeans(z[1:60, a] > 0), sum(z[, !a]), var(Matrix::colSums(z[1:20, a])),
                        var(Matrix::colSums(z[, a])), quantile(Matrix::colSums(z[21:40, a]), 1:9 / 10))
  for (f in list(NULL, "B")) for (scale in c(1, 1.5))
    expect_lt(apart(repeated(100, function() look(simulate_programs(x, type, s, usage, scale, f, total))),
                    repeated(100, function() look(ref_simulate_programs(x, type, old, usage, scale, f)))), 4.5)
  expect_error(simulate_programs(x, type, old, usage, total = total), "older version")
  # Only some of the genes, one of them without a program
  p <- s
  p$programs$genes <- p$programs$genes[-1]
  p$programs$share <- p$programs$share[-1, ]
  p$programs$level <- p$programs$level[-1]
  y <- simulate_programs(x[1:30, ], type, p, usage, total = total)
  expect_equal(y[1, ], x[1, ])
  expect_false(isTRUE(all.equal(y[2, ], x[2, ])))
})

test_that("a simulation gives the labels of the counts it would return", {
  for (m in c("markers", "profile")) {
    k <- csm_classifier(x, type, m)
    z <- x[k$genes, ]
    total <- Matrix::colSums(x)
    both <- function(f) {
      set.seed(3)
      counts <- f(NULL)
      expect_true(methods::validObject(counts))
      set.seed(3)
      expect_identical(k$types[f(scorer(k, k$genes))], unname(ref_classify(k, counts)))
    }
    for (v in c("detection", "mean")) {
      s <- csm_shift(d$counts, d$type, d$condition, "ref", d$sample, measure = v)
      both(function(score) simulate_genes(z, type, s, total = total, score = score))
      if (v == "detection") both(function(score) simulate_genes(z, type, s, coupling = 0.7, total = total, score = score))
    }
    s <- csm_shift(d$counts, d$type, d$condition, "ref", d$sample, engine = "program", programs = d$programs, threads = 1)
    both(function(score) simulate_programs(z, type, s, s$usage[ref, ], total = total, score = score))
  }
})

test_that("all instruction sets give the same simulation", {
  s <- csm_shift(d$counts, d$type, d$condition, "ref", d$sample, engine = "program", programs = d$programs, threads = 1)
  f <- function(set) {
    old <- cnmf_simd(set)
    set.seed(2)
    simulate_programs(x, type, s, s$usage[ref, ], total = Matrix::colSums(x))
  }
  on.exit(cnmf_simd("auto"))
  base <- f("base")
  expect_true(methods::validObject(base))
  for (set in c("avx2", "avx512"))
    if (!inherits(try(cnmf_simd(set), silent = TRUE), "try-error")) expect_equal(f(set), base)
})

test_that("extreme changes are handled", {
  y <- as_counts(matrix(c(0, 3, 1, 0,  0, 0, 0, 0,  2, 0, 60, 1), 4, dimnames = list(paste0("g", 1:4), paste0("c", 1:3))))
  set <- function(from, to, measure = "detection")
    structure(list(engine = "gene", measure = measure, from = cbind(A = from), to = cbind(A = to)) |>
                lapply(function(v) if (is.matrix(v)) `rownames<-`(v, rownames(y)) else v), class = "csm_shift")
  t <- rep("A", 3)
  for (cp in c(0, 0.5, 1)) {
    set.seed(1)
    z <- as.matrix(csm_simulate(y, t, set(rep(0.5, 4), c(1, 0, 0.5, 1)), coupling = cp))
    expect_equal(unname(z), matrix(c(1, 0, 1, 1,  1, 0, 0, 1,  2, 0, 60, 1), 4)) # sure to appear, sure to vanish, kept
  }
  # Many more counts than there were, and none in the cell without counts
  many <- as_counts(cbind(y, matrix(1, 4, 200, dimnames = list(NULL, paste0("n", 1:200)))))
  z <- csm_simulate(many, rep("A", 203), set(rep(0, 4), rep(25, 4), "mean"))
  expect_equal(sum(z[, 4:203]) / 800, 101, tolerance = 0.02)
  expect_equal(sum(z[, 2]), 0)
  # Thinning of large counts
  z <- replicate(300, csm_simulate(y, t, set(rep(0.4, 4), rep(0.1, 4), "mean"))["g3", "c3"])
  expect_equal(c(mean(z), var(z)), c(15, 11.25), tolerance = 0.15)
  # A matrix that has to grow
  wide <- as_counts(matrix(rep(c(1, 0, 0, 0), 5000), 200, dimnames = list(paste0("g", 1:200), paste0("c", 1:100))))
  s <- structure(list(engine = "gene", measure = "detection", from = matrix(0.1, 200, 1, dimnames = list(rownames(wide), "A")),
                      to = matrix(1, 200, 1, dimnames = list(rownames(wide), "A"))), class = "csm_shift")
  z <- csm_simulate(wide, rep("A", 100), s)
  expect_true(all(z == 1) && methods::validObject(z))
  expect_identical(dimnames(z), dimnames(wide))
})

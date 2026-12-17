# fixtures/starcat was made with starCAT 1.0.10, in the file layout of cNMF 1.7.1
fx <- function(...) test_path("fixtures", "starcat", ...)
py_runs <- function() stats::setNames(fx(c("A", "B", "C")), c("A", "B", "C"))
py_table <- function(file) t(cNMFx:::read_spectra(fx(file)))
groups <- function(m) sort(unname(apply(m, 1, function(v) paste(sort(v[!is.na(v)]), collapse = "|"))))

test_that("results of the Python cNMF are read", {
  a <- cnmf_read(fx("A"))
  expect_s3_class(a, "cnmfx_consensus")
  expect_identical(a$k, 4L)
  expect_identical(a$density_threshold, 0.1)
  expect_identical(dim(a$spectra_tpm), c(70L, 4L))
  expect_length(a$genes, 45)
  expect_identical(a$n_cells, 12)
  expect_null(a$usage)
  # The starCAT spectra are TPM / sd, so they confirm the statistics
  tpm <- a$spectra_tpm / rep(colSums(a$spectra_tpm), each = 70) * 1e6
  expect_equal(unname(tpm[a$genes, ] / a$tpm_stats[a$genes, "sd"]), unname(a$starcat[a$genes, ]), tolerance = 1e-6)
  expect_identical(dim(cnmf_read(fx("A"), k = 4, density_threshold = 0.1, usage = TRUE)$usage_norm), c(12L, 4L))
  expect_true(is.na(cnmf_read(fx("B"))$n_cells)) # no usage file
  expect_output(print(a), "12 cells, 70 genes")
  expect_error(cnmf_read(fx("A"), k = 5), "no matching result")
  expect_error(cnmf_read(fx("none")), "not found")
})

test_that("damaged or ambiguous results are refused", {
  dir <- tempfile()
  dir.create(dir)
  file.copy(fx("A"), dir, recursive = TRUE)
  f <- file.path(dir, "A", "A.gene_spectra_tpm.k_4.dt_0_1.txt")
  file.copy(f, sub("k_4", "k_5", f))
  expect_error(cnmf_read(file.path(dir, "A")), "several results")
  l <- readLines(f) # reverse the genes: the statistics no longer fit
  writeLines(vapply(strsplit(l, "\t"), function(v) paste(c(v[1], rev(v[-1])), collapse = "\t"), ""), f)
  s <- sub("tpm", "score", f)
  file.copy(f, s, overwrite = TRUE)
  expect_error(cnmf_read(file.path(dir, "A"), k = 4), "do not fit")
})

test_that("merging gives the programs of starCAT", {
  ref <- cnmf_merge(py_runs(), singletons = TRUE, verbose = FALSE)
  py <- as.matrix(utils::read.delim(fx("py.starcat_consensus_clustering.txt"), row.names = 1, na.strings = "",
                                    colClasses = "character"))
  expect_identical(groups(ref$members), groups(py))
  expect_identical(unname(table(ref$cluster)[ref$cluster["A:2"]]), unname(table(ref$cluster)[ref$cluster["B:3"]]))

  ref <- cnmf_merge(py_runs(), verbose = FALSE)
  multi <- py[rowSums(!is.na(py)) > 1, ]
  o <- match(apply(multi, 1, paste, collapse = " "), apply(ref$members, 1, paste, collapse = " "))
  same <- function(x, file) {
    p <- t(py_table(file))
    expect_identical(rownames(x), rownames(p))
    expect_equal(unname(x[, paste0("cGEP", o)]), unname(p), tolerance = 1e-12)
  }
  same(ref$starcat, "py.starcat_consensus_spectra_normalized.filtered.txt")
  same(ref$spectra_score, "py.starcat_consensus_spectra_score.filtered.txt")
  expect_identical(ref$support$n_datasets, rep(2L, 3))
  expect_true(all(is.na(ref$support$n_cells[grepl("B", ref$support$datasets)])))
  expect_true(all(ref$support$share_common > 0.3 & ref$support$share_common < 1))
  expect_output(print(ref), "3 cGEPs from 11 programs in 3 datasets")
})

test_that("written results can be read and merged again", {
  s <- simulate_counts(k = 5, genes = 400, cells = 700)
  half <- function(i) s$counts[, i]
  runs <- lapply(list(one = half(1:350), two = half(351:700)), cnmf, k = 5, n_genes = 250, n_iter = 15, threads = 2,
                 verbose = FALSE)
  ref <- cnmf_merge(runs, verbose = FALSE)
  expect_identical(ncol(ref$starcat), 5L)
  truth <- s$programs[match(rownames(ref$starcat_all), rownames(s$counts)), ]
  hit <- cor(ref$starcat_all / rowMeans(ref$starcat_all), truth / rowMeans(truth))
  expect_setequal(apply(hit, 1, which.max), 1:5)
  expect_gt(min(apply(hit, 1, max)), 0.95)
  expect_identical(ref$support$n_cells, rep(700, 5))

  dir <- tempfile()
  for (n in names(runs)) cnmf_write(runs[[n]], dir, n)
  again <- cnmf_merge(file.path(dir, names(runs)), verbose = FALSE)
  expect_equal(again$starcat, ref$starcat, tolerance = 1e-10)
  expect_identical(again$members, ref$members)

  f <- cnmf_write(ref, dir, "all")
  expect_true(all(file.exists(f)))
  expect_false("starcat" %in% names(f)) # all cGEPs are in the filtered file
  expect_equal(starcat_reference(f[["starcat_filtered"]])$spectra, ref$starcat, tolerance = 1e-10)
  expect_error(cnmf_write(list(), dir, "x"), "must come from")
})

test_that("datasets can be left out and poor input is explained", {
  runs <- lapply(py_runs(), cnmf_read)
  shallow <- runs$A
  shallow$tpm_stats$sd[1:30] <- 0 # genes never seen in this dataset
  said <- capture_messages(r <- cnmf_merge(c(runs, list(D = shallow)), min_genes = 60))
  expect_match(said, "left out D: 40 genes", all = FALSE)
  expect_identical(names(r$dropped), "D")
  expect_error(cnmf_merge(runs, min_cells = 5), "unknown for B")
  expect_error(cnmf_merge(runs["A"]), "at least 2")
  expect_error(cnmf_merge(unname(runs)), "unique name")
  expect_error(cnmf_merge(runs$A), "list with one result")
  expect_error(cnmf_merge(c(A = "nowhere", B = "nothing")), "cannot use 2 of 2")
  expect_error(cnmf_merge(runs, corr_threshold = 0.99, verbose = FALSE), "too strict")

  other <- runs$B # gene names of another species
  for (f in c("spectra_tpm", "spectra_score", "tpm_stats")) rownames(other[[f]]) <- sub("g", "m", rownames(other[[f]]))
  expect_error(cnmf_merge(c(runs, list(mouse = other)), verbose = FALSE), "lack the most: mouse")

  tags <- runs # a program made of features that one dataset lacks
  for (d in c("A", "B")) {
    g <- setdiff(intersect(rownames(runs$A$spectra_tpm), rownames(runs$B$spectra_tpm)), rownames(runs$C$spectra_tpm))
    p <- if (d == "A") 2 else 3
    tags[[d]]$spectra_tpm[!rownames(tags[[d]]$spectra_tpm) %in% g, p] <- 0
    tags[[d]]$genes <- union(tags[[d]]$genes, g)
  }
  expect_warning(r <- cnmf_merge(tags, verbose = FALSE), "less than 10%")
  expect_false(anyNA(r$starcat))
})

test_that("top genes ignore genes that few contributing datasets measured", {
  ref <- cnmf_merge(py_runs(), verbose = FALSE)
  one <- which(ref$members[colnames(ref$starcat)[1], ] != "")
  g <- rownames(ref$measured)[rowSums(ref$measured[, one]) == 1][1]
  ref$spectra_score[g, 1] <- 100
  expect_identical(cnmf_top_genes(ref, 1)[[1, 1]], g)
  expect_false(g %in% cnmf_top_genes(ref, 80, min_fraction = 1)[, 1])
})

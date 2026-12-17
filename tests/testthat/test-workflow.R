test_that("over-dispersed genes match cNMF", {
  X <- t(fixture("fx_X.txt"))
  dimnames(X) <- list(paste0("g", seq_len(nrow(X))), paste0("c", seq_len(ncol(X))))
  x <- cnmf_prepare(X, n_genes = 15, verbose = FALSE)
  expect_identical(x$genes, paste0("g", c(1, 2, 10, 15, 16, 17, 20, 22, 28, 29, 31, 35, 36, 38, 39)))
  expect_equal(x$tpm_stats$fano_ratio[1:5], c(0.95908681, 1.3767897, 0.50710164, 0.57065639, 0.65016419), tolerance = 1e-6)
  expect_equal(unname(apply(as.matrix(x$norm), 1, sd)), rep(1, 15))
  expect_equal(unname(colSums(as.matrix(x$tpm))), rep(1e6, ncol(X)))
})

test_that("density, silhouette, distance and medians agree with plain R", {
  set.seed(3)
  A <- cNMFx:::unit_columns(matrix(rgamma(37 * 50, 0.5), 37))
  D <- as.matrix(dist(t(A)))
  expect_equal(.Call(cNMFx:::C_dist, A, 2L), unname(D), tolerance = 1e-5)
  expect_equal(.Call(cNMFx:::C_knn_density, A, 7L, 2L), unname(apply(D, 1, function(d) sum(sort(d)[2:8]) / 7)), tolerance = 1e-5)
  lab <- rep(1:5, 10)
  sil <- vapply(seq_along(lab), function(i) {
    a <- mean(D[i, lab == lab[i] & seq_along(lab) != i])
    b <- min(tapply(D[i, lab != lab[i]], lab[lab != lab[i]], mean))
    (b - a) / max(a, b)
  }, 0)
  expect_equal(.Call(cNMFx:::C_silhouette, A, lab - 1L, 5L, 2L), sil, tolerance = 1e-5)
  expect_equal(.Call(cNMFx:::C_medians, A, lab, 5L), vapply(1:5, function(r) apply(A[, lab == r], 1, median), numeric(37)))
})

test_that("gene scores equal a regression on z-scored TPM", {
  s <- simulate_counts()
  x <- cnmf_prepare(s$counts, n_genes = 100, verbose = FALSE)
  U <- s$usage
  Y <- as.matrix(x$tpm)
  Z <- (Y - rowMeans(Y)) / sqrt(rowMeans((Y - rowMeans(Y))^2))
  expect_equal(unname(cNMFx:::ols_scores(U, x$tpm, x$tpm_stats)), unname(t(qr.solve(U, t(Z)))), tolerance = 1e-8)
})

test_that("the workflow recovers simulated programs", {
  s <- simulate_counts(k = 4)
  x <- cnmf_prepare(s$counts, n_genes = 250, verbose = FALSE)
  x <- cnmf_factorize(x, 3:5, n_iter = 20, threads = 2, verbose = FALSE)
  expect_output(print(x), "k = 4: 20 replicates")
  sel <- cnmf_k_selection(x, threads = 2, verbose = FALSE)
  expect_identical(sel$k, 3:5)
  expect_gt(sel$silhouette[2], sel$silhouette[3])
  expect_true(all(diff(sel$prediction_error) < 0))

  res <- cnmf_consensus(x, 4, threads = 2, verbose = FALSE)
  C <- cor(res$spectra_tpm, s$programs)
  j <- apply(C, 1, which.max)
  expect_setequal(j, 1:4)
  expect_gt(min(C[cbind(1:4, j)]), 0.99)
  expect_gt(min(diag(cor(res$usage_norm, s$usage[, j]))), 0.97)
  expect_equal(unname(rowSums(res$usage_norm)), rep(1, nrow(res$usage)))
  expect_false(is.unsorted(rev(colSums(res$usage_norm)), strictly = FALSE))
  expect_identical(dim(cnmf_top_genes(res, 10)), c(10L, 4L))
  expect_output(print(res), "k = 4")

  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  plot_k_selection(sel)
  drawn <- plot_clustergram(x, res, threads = 2)
  grDevices::dev.off()
  expect_length(drawn, sum(!is.na(res$cluster)))
})

test_that("consensus explains what to do when it cannot work", {
  x <- cnmf_prepare(simulate_counts()$counts, n_genes = 100, verbose = FALSE)
  expect_error(cnmf_consensus(x, 4), "cnmf_factorize")
  x <- cnmf_factorize(x, 4, n_iter = 10, threads = 1, verbose = FALSE)
  expect_error(cnmf_consensus(x, 4, density_threshold = 0, verbose = FALSE), "larger threshold")
  expect_error(cnmf_consensus(x, 4, local_neighborhood_size = 0.01, verbose = FALSE), "neighbours")
})

test_that("files have the names and layout of cNMF", {
  s <- simulate_counts()
  res <- cnmf(s$counts, 4, n_genes = 100, n_iter = 10, threads = 1, verbose = FALSE, sweeps = 2)
  dir <- tempfile()
  f <- cnmf_write(res, dir, "run")
  expect_setequal(list.files(file.path(dir, "run")),
                  c("run.usages.k_4.dt_0_5.consensus.txt", "run.spectra.k_4.dt_0_5.consensus.txt",
                    "run.gene_spectra_score.k_4.dt_0_5.txt", "run.gene_spectra_tpm.k_4.dt_0_5.txt",
                    "run.starcat_spectra.k_4.dt_0_5.txt", "run.overdispersed_genes.txt", "run.tpm_stats.txt"))
  back <- function(n) as.matrix(read.delim(f[[n]], row.names = 1, check.names = FALSE))
  expect_equal(back("usages"), res$usage)
  expect_equal(back("gene_spectra_score"), t(res$spectra_score))
  expect_identical(rownames(back("starcat_spectra")), paste0("GEP", 1:4))
  expect_identical(readLines(f[["genes"]]), rownames(res$spectra))
  res$density_threshold <- 2
  expect_match(cnmf_write(res, dir, "run")[["usages"]], "dt_2_0", fixed = TRUE)
})

test_that("inputs are checked and converted", {
  s <- simulate_counts()$counts
  ref <- cnmf_prepare(s, n_genes = 100, verbose = FALSE)
  expect_equal(cnmf_prepare(as(s, "CsparseMatrix"), n_genes = 100, verbose = FALSE), ref)
  expect_identical(cnmf_prepare(s, genes = ref$genes, verbose = FALSE)$norm, ref$norm)
  expect_error(cnmf_prepare(unname(s)), "gene names")
  expect_error(cnmf_prepare(s, genes = "nope"), "not in")
  expect_error(cnmf_prepare(cbind(s, empty = 0)), "no counts")
  expect_error(cnmf_prepare(s, tpm = s[, -1]), "same genes and cells")
  bad <- s
  bad[1] <- NA
  expect_error(cnmf_prepare(bad), "finite")
  dup <- s
  rownames(dup)[2] <- rownames(dup)[1]
  expect_warning(cnmf_prepare(dup, n_genes = 100, verbose = FALSE), "duplicated gene")
})

test_that("Seurat and SingleCellExperiment objects are accepted", {
  s <- as(simulate_counts()$counts, "CsparseMatrix")
  ref <- cnmf_prepare(s, n_genes = 100, verbose = FALSE)
  skip_if_not_installed("SeuratObject")
  expect_equal(cnmf_prepare(SeuratObject::CreateSeuratObject(s), n_genes = 100, verbose = FALSE), ref)
  skip_if_not_installed("SingleCellExperiment")
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = s))
  expect_equal(cnmf_prepare(sce, n_genes = 100, verbose = FALSE), ref)
})

test_that("h5ad files are read in every layout", {
  skip_if_not_installed("rhdf5")
  s <- simulate_counts(genes = 30, cells = 20)$counts
  write_h5ad <- function(type) {
    f <- tempfile(fileext = ".h5ad")
    rhdf5::h5createFile(f)
    for (g in c("obs", "var")) rhdf5::h5createGroup(f, g)
    rhdf5::h5write(colnames(s), f, "obs/cell_id")
    rhdf5::h5write(rownames(s), f, "var/_index")
    h <- rhdf5::H5Fopen(f)
    on.exit(rhdf5::H5Fclose(h))
    tag <- function(path, key, value) {
      o <- rhdf5::H5Oopen(h, path)
      rhdf5::h5writeAttribute(value, o, key)
      rhdf5::H5Oclose(o)
    }
    tag("obs", "_index", "cell_id")
    tag("var", "_index", "_index")
    if (type == "array") {
      rhdf5::h5write(unname(s), h, "X")
    } else {
      m <- as(if (type == "csr_matrix") unname(s) else t(unname(s)), "CsparseMatrix")
      o <- order(rep(seq_len(ncol(m)), diff(m@p)), -m@i) # indices in descending order
      rhdf5::h5createGroup(h, "X")
      rhdf5::h5write(m@x[o], h, "X/data")
      rhdf5::h5write(m@i[o], h, "X/indices")
      rhdf5::h5write(m@p, h, "X/indptr")
    }
    tag("X", "encoding-type", type)
    f
  }
  for (type in c("array", "csr_matrix", "csc_matrix")) expect_equal(as.matrix(read_h5ad(write_h5ad(type))), s)
  expect_error(read_h5ad(write_h5ad("array"), "layers/none"), "not found")
})

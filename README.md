# cNMFx

A fast R implementation of consensus non-negative matrix factorization (cNMF) for single-cell RNA-seq data. One package covers the whole path:

1. find gene expression programs in one dataset (cNMF),
2. combine the programs of several datasets into consensus programs (cGEPs),
3. infer the usage of these programs in new data (starCAT).

The methods are those of the Python packages [cNMF](https://github.com/dylkot/cNMF) (Kotliar et al., eLife 2019) and [starCAT](https://github.com/immunogenomics/starCAT) (Kotliar et al., Nature Methods 2025). The computation is written in C:

- single precision, with AVX-512, AVX2 or NEON instructions chosen at run time
- random starts run in parallel on one shared copy of the data, so memory use hardly grows with the number of threads
- the same random numbers as numpy, so the same seed gives the same replicates as the Python version
- results are read and written in the file formats of both Python packages

## Installation

```r
# install.packages("remotes")
remotes::install_github("JiantaoShi/cNMFx")
```

Add `@v0.2.1` to the name for this release instead of the current state of the repository. A C compiler is needed. Reading `.h5ad` files needs the Bioconductor package `rhdf5`, and starCAT score files need `yaml`.

## Programs of one dataset

```r
library(cNMFx)

# Raw counts, genes in rows and cells in columns: a matrix, a sparse matrix,
# a Seurat object or a SingleCellExperiment. Filter cells and genes beforehand.
counts <- read_h5ad("counts.h5ad")

x <- cnmf_prepare(counts, n_genes = 2000)
x <- cnmf_factorize(x, k = 5:15, n_iter = 100, seed = 14, threads = 16)

# Choose k
stats <- cnmf_k_selection(x)
plot_k_selection(stats)

# Consensus programs
res <- cnmf_consensus(x, k = 10, density_threshold = 0.5)
plot_clustergram(x, res)
cnmf_top_genes(res, 20)

# Same files as the Python version, in out/myrun/
cnmf_write(res, "out", "myrun")
```

`cnmf(counts, k = 10)` does all of this for a single `k`.

`res` holds programs in columns: `usage` and `usage_norm` (cells), `spectra_score` (z-scores, for marker genes), `spectra_tpm`, `spectra` and `starcat`.

## Consensus programs of several datasets

```r
runs <- lapply(list(pbmc = counts1, tumor = counts2, gut = counts3), cnmf, k = 30, n_iter = 150)
ref  <- cnmf_merge(runs)

ref$members               # which program of each dataset belongs to which cGEP
ref$support               # datasets and cells behind each cGEP
cnmf_top_genes(ref, 20)
cnmf_write(ref, "out", "myref")
```

Finished runs, also those of the Python version, can be merged from disk: `cnmf_merge(c("out/pbmc", "out/tumor"))`, or `cnmf_read()` first when a directory holds several results.

- Only cGEPs found in at least two datasets are kept; `singletons = TRUE` keeps all.
- The reference spectra cover the genes measured in **all** datasets. One shallow dataset, or one with mouse gene names, shrinks them. `min_genes` leaves such datasets out, and a warning names the worst ones.
- Remove antibody tags (CITE-seq) and hashtags from the counts first. They form programs of their own that have no place on the common genes. `ref$support$share_common` is close to 0 for these, and there is a warning.

## Usage in new data

```r
fit <- starcat(new_counts, ref)          # cGEPs from cnmf_merge()
fit <- starcat(new_counts, "TCAT.V1")    # published reference, downloaded once
fit <- starcat(new_counts, "ref.tsv")    # starCAT reference file

head(fit$usage_norm)
fit$scores                               # for references with scores
cnmf_write(fit, "out", "query")
```

Give raw counts of all genes, and keep the cells you want to compare in one query: genes are scaled by their variation in the query. The three references published with starCAT are known by name. The T-cell lineage labels of TCAT.V1 are included.

## Settings that matter

| Setting | Default | Note |
|---|---|---|
| `sweeps` | 1 | `1` repeats the solution path of the Python version. Larger values need fewer iterations, but each one costs more, and the solutions differ slightly. In our tests `5` was not faster overall. |
| `tol` | 1e-4 | Same rule as scikit-learn. A looser value is faster, but unconverged replicates are scattered and a strict `density_threshold` then removes them, sometimes with whole programs. |
| `density_threshold` | 0.5 | Spectra farther than this from their neighbours are dropped. Look at `plot_clustergram()` before choosing a stricter value. |
| `method` in `starcat()` | `"mu"` | The updates of the Python version, which stop early. One program with very large values makes them stop too early for all programs (20 instead of 60 iterations with a few programs left over from antibody tags), so remove such programs first. `"nnls"` is the exact solution and not affected, but noisier. Between two halves of the same counts, the sample means of a program correlated with a median r of 0.76 to 0.88 instead of 0.94 to 0.97, in three comparisons with 112 to 219 cGEPs. It predicted the other half hardly better (error 0.9080 instead of 0.9085, T cells, 223 cGEPs). |
| `threads` | half of the cores | Or the cores of the Slurm job, or `options(cNMFx.threads = )`. |

## Differences from the Python versions

- Only the Frobenius loss is available, not Kullback-Leibler or Itakura-Saito.
- k-means uses 200 starts instead of 10. With 40 programs, 10 starts often stop at different clusterings for different seeds, which changes one or two programs.
- The final refits solve the least squares problems to high precision rather than to a tolerance.
- cGEPs have the same members as in starCAT, but their numbers can differ. There, ties in an unstable sort decide which number is kept when two groups are joined.
- Scores defined by Python code in a starCAT reference are skipped, except the lineage labels of TCAT.V1.
- The batch-correction helpers in cNMF's `preprocess.py` are not included. Corrected data can be passed as `counts` and `tpm`.

## Speed and agreement

Measured on one server (AMD EPYC 9754), K = 40, 2,000 genes, 150 replicates, `tol = 1e-4`, against runs of cNMF 1.7.1 with scikit-learn.

Time for one iteration of one replicate, same algorithm and same data:

| Data | Cells | Non-zero | scikit-learn, 1 process | cNMFx, 1 thread | scikit-learn, 25 processes | cNMFx, 25 threads |
|---|---|---|---|---|---|---|
| PBMC 60K | 13,458 | 13.5% | 227 ms | 45 ms | 368 ms | 64 ms |
| T cells | 30,880 | 15.8% | 764 ms | 113 ms | 919 ms | 143 ms |
| Myeloid | 234,113 | 22.5% | 7,685 ms | 1,050 ms | 7,905 ms | 1,121 ms |

This is 5 to 7 times faster per core. All 150 replicates took 61 s (PBMC 60K) and 174 s (T cells) on 64 threads, with peak memory near 2 GB. The gain depends on the processor. On this server AVX2 was as fast as AVX-512, and the plain version was about 1.4 times slower.

Agreement with the stored Python results, starting from the raw counts:

| Data | K | Programs matched one to one |
|---|---|---|
| PBMC 8K | 14 | 14 of 14 |
| T cells | 40 | 40 of 40 |
| PBMC 60K | 40 | 39 of 40; 40 of 40 when the k-means clusters of the Python run are used |

The same genes were selected in every case. Small numerical differences remain because the solver works in single precision.

Merging was compared with starCAT 1.0.10 on eight collections of 11 to 101 datasets, with 3,647 cGEPs in total. All cGEPs have the same members, and the spectra agree to about 1e-15. The largest collection (101 datasets, 2,609 programs) takes 44 s, plus 108 s to read the files.

Projection was compared on 30,880 T cells. The normalized usages differ by at most 1e-5, and all scores and lineage labels of TCAT.V1 are identical. With 223 cGEPs it takes 12 s instead of 38 s on 16 threads; with the 52 programs of TCAT.V1 it takes 6 s instead of 3 s.

From raw counts of five datasets to usages in a sixth one, with this package alone: 188 of 188 programs match the Python runs (r > 0.99), and the usages of the 24 cGEPs correlate with a median r of 0.999.

## Citation

Please cite the original methods:

- Kotliar D, Veres A, Nagy MA, et al. Identifying gene expression programs of cell-type identity and cellular activity with single-cell RNA-Seq. *eLife* 2019;8:e43803.
- For merging and projection: Kotliar D, et al. Reproducible single-cell annotation of programs underlying T cell subsets, activation states and functions. *Nature Methods* 2025;22:1964-1980.

## License

GPL-3, see [LICENSE.md](LICENSE.md). cNMF and starCAT, whose methods are reimplemented here, are distributed under the MIT License. The coefficients of the TCAT.V1 lineage classifier are distributed under CC BY 4.0. Their notices are in [inst/COPYRIGHTS](inst/COPYRIGHTS).

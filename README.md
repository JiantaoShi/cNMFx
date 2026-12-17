# cNMFx

A fast R implementation of consensus non-negative matrix factorization (cNMF) for single-cell RNA-seq data. It finds gene expression programs and how much each cell uses them.

The workflow is that of the Python package [cNMF](https://github.com/dylkot/cNMF) (Kotliar et al., eLife 2019). The factorization is written in C:

- single precision, with AVX-512, AVX2 or NEON instructions chosen at run time
- random starts run in parallel on one shared copy of the data, so memory use hardly grows with the number of threads
- the same random numbers as numpy, so the same seed gives the same replicates as the Python version
- output files with the names and layout of cNMF, readable by starCAT

## Installation

```r
# install.packages("remotes")
remotes::install_github("JiantaoShi/cNMFx")
```

While the repository is private, set a GitHub token first (`Sys.setenv(GITHUB_PAT = "...")`), or clone it and run `R CMD INSTALL cNMFx`. A C compiler is needed. Reading `.h5ad` files needs the Bioconductor package `rhdf5`.

## Usage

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

## Settings that matter

| Setting | Default | Note |
|---|---|---|
| `sweeps` | 1 | `1` repeats the solution path of the Python version. Larger values need fewer iterations, but each one costs more, and the solutions differ slightly. In our tests `5` was not faster overall. |
| `tol` | 1e-4 | Same rule as scikit-learn. A looser value is faster, but unconverged replicates are scattered and a strict `density_threshold` then removes them, sometimes with whole programs. |
| `density_threshold` | 0.5 | Spectra farther than this from their neighbours are dropped. Look at `plot_clustergram()` before choosing a stricter value. |
| `threads` | half of the cores | Or the cores of the Slurm job, or `options(cNMFx.threads = )`. |

## Differences from the Python version

- Only the Frobenius loss is available, not Kullback-Leibler or Itakura-Saito.
- k-means uses 200 starts instead of 10. With 40 programs, 10 starts often stop at different clusterings for different seeds, which changes one or two programs.
- The final refits solve the least squares problems to high precision rather than to a tolerance.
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

## Citation

Please cite the original method: Kotliar D, Veres A, Nagy MA, et al. Identifying gene expression programs of cell-type identity and cellular activity with single-cell RNA-Seq. *eLife* 2019;8:e43803.

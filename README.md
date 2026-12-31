# cNMFx

A fast R implementation of consensus non-negative matrix factorization (cNMF) for single-cell RNA-seq data. One package covers the whole path:

1. find gene expression programs in one dataset (cNMF),
2. combine the programs of several datasets into consensus programs (cGEPs),
3. infer the usage of these programs in new data (starCAT).

It also scores fixed panels of programs in data too shallow to fit usages, and tests by counterfactual simulation whether a change of expression could pass for a change of cell type abundance.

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

Add `@v0.4.0` to the name for this release instead of the current state of the repository. A C compiler is needed. Reading `.h5ad` files needs the Bioconductor package `rhdf5`, and starCAT score files need `yaml`.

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

## Panel scores where usages cannot be fitted

Spatial data is too shallow to fit usages: the gram matrix of a panel of
programs is close to singular, and at the depth of one spot or a small tile the
fit is dominated by noise. The same panel can still be *scored*, which is the
other end of the same ridge regression. `activity_score()` applies
`M = (W'W + lambda I)^-1 W'` with `lambda` above every eigenvalue of `W'W`, so
the operator becomes a weighted score whose variance is bounded. What is given
up is the claim that the numbers are usages; what is gained is that they can be
measured at all.

The price is that features sharing genes score together. With gene variances
`v`, independent gene noise alone produces the score covariance
`Sigma_G = M diag(v) M'`, and that can be concentrated enough to dominate
anything in the scores: on a panel of 1170 secreted protein signatures it held
the equivalent of 6 independent directions out of 1170, and factorizing the raw
scores recovered the panel rather than any biology. `activity_geometry()`
measures the data against that null instead, by solving
`Sigma_O u = mu Sigma_G u` and keeping the directions where the data varies
more than the panel alone would make it.

```r
# A panel: a signature matrix, or the consensus programs of several lineages
panel <- activity_panel(list(T = "T.spectra_score.txt", Mono = "Mono.spectra_score.txt"))

# What each gene sits at across the atlas, leaving each study out in turn
ref <- activity_reference(sample_counts, group = meta$study)

# Spatial units, by summing counts: this is exact, not an approximation
tiles <- activity_pool(spot_counts, tile_id, min_spots = 30)
y <- activity_ratio(tiles, ref, group = tile_study)

# Gene variance within samples, which the null is built from, and its two filters
gv <- activity_variance(y, tile_sample)

proj <- activity_projector(panel, lambda = 5e5, variance = gv, genes = gv$keep_genes)
proj                      # cor(M, W') and the independent readings the panel can give

a <- activity_score(proj, y)
cov <- activity_covariates(tiles, n_spots = attr(tiles, "n_spots"))
r <- activity_residuals(a, ~ sample + depth + splice + ribo + mito + log_ngene,
                        data.frame(meta, cov))

geo <- activity_geometry(r, proj, gv, mu_min = 2)
pat <- activity_patterns(geo, k = 10)
axes <- activity_axes(pat, geo, projector = proj)

axes$top                  # the features that drive each axis
axes$length_rank          # the screen for axes that only long features drive
predict(axes, new_ratio)  # score the axes in other data, or on single spots
```

Two checks decide whether an axis is real, and both are built in.
`activity_reproducibility()` fits patterns inside each group of data on its
own, strictly apart, and compares how well they match one another with the same
measured on the panel's geometry alone. A result has to beat that null, and a
raw score panel does not: on the same tiles the observed match was 0.74 and the
null 0.98. `activity_axes()` then screens for the one artefact that de-geometry
leaves behind, an axis driven only by the longest features of the panel.

| Setting | Default | Note |
|---|---|---|
| `transform` in `activity_panel()` | `"none"` | A panel with no negative loadings cannot contrast one gene against another, and its features then score nearly the same thing: 2 independent readings out of 1045 consensus programs, against 9 for their signed `spectra_score`. Use a signed panel, or `"center"`. |
| `lambda` | 5e5 | Follows SecAct. Check `cor_panel` and `participation` of `activity_projector()`, and pass several values to compare them; the best `lambda` differs between panels. |
| `mu_min` | 2 | Twice the variance that gene noise alone would give a direction. Lower values keep more directions but leave fewer groups with enough units to be fitted on their own. |
| `min_present` | 0.95 | Genes absent from part of the atlas make the reference depend on which samples were measured. |
| `fold`, `max_share` | 10, 0.25 | A few slides can hold most of the variance of an atlas, and one gene most of a slide. Both filters are reported before anything is dropped. |

## Which way does an axis increase here?

Everything above is scalar: where an axis is high, which axes sit together.
`activity_field()` adds the vector statement, on data with coordinates.

```r
op <- activity_gradient(coords, radius = 250)      # the plane fit, once
fld <- activity_field(spot_scores, axes, gradient = op,
                      covariates = compartment_shares)
fld$summary    # per axis: regions, coverage, slope, held-out accuracy, nulls
fld$field$L1   # per point: the unit direction, the signal-to-noise ratio, the region
```

The members of an axis are the features reaching half of its squared loading,
each signed by its loading, and the field is their loading-weighted mean
gradient. Signing them is the point: with non-negative members an axis and its
opposite come out as two fields pointing opposite ways. Because the gradient is
linear, the field is the gradient of the weighted member score, so it costs one
pass however many members there are.

Points are split into a discovery and a held-out half by pairing each with a
neighbour, so both halves cover the whole area at about half its density. The
field is built on the discovery half, frozen, and tested once on adjacent
held-out pairs: a slope, a fraction of pairs ordered correctly, and a majority
of members ordering correctly on their own.

| Null | Question | What it preserves |
|---|---|---|
| `surrogate_members` | Is there a shared direction at all? | each member's own spatial structure |
| `shift_score` | Is the held-out slope this map's? | the frozen region and field |
| `covariates` | Is this the direction the cell mixture runs in? | the field, against shifted covariates |

Read the angle against `chance_cos`, which the result carries: two unrelated
directions in a plane already have a mean absolute cosine of `2 / pi`, about
0.637, so an observed 0.67 is a small excess and not an alignment.

| Setting | Default | Note |
|---|---|---|
| `radius`, `bandwidth` | none, half the radius | The neighbourhood the plane is fitted over. On Visium, 250 um takes in two rings. |
| `adjacency` | the sixth nearest point, plus 5% | Grows the regions. The nearest point alone will not do: on a hexagonal lattice whose rows are closer than its columns it joins a spot to its two horizontal neighbours only, and regions come out one row thick. |
| `snr_min`, `min_region` | 2, 60 | A point joins a region at this signal-to-noise ratio; a region needs this many points. Under pure noise a point still passes 2 with probability `exp(-2)`, so regions form by chance and the held-out test, not the region count, is the claim. |
| `coherence` | `"leave_one_out"` | A member is part of the field, so comparing it with the whole field counts its own contribution twice. |

## What else lies inside a structure a marker panel marks out?

`activity_niche()` marks the places where a set of markers is densest, grows
them into foci, and asks which other panels read higher inside than outside.
The arithmetic is a mean difference and is standard; the function is the
bookkeeping around it, because each of these five checks has turned a
published-looking result into an artefact of the reading.

```r
nz <- activity_niche(log_counts, mask = tls_scaffold,
                     panels = list(germinal_centre = gc_genes, plasma = plasma_genes),
                     coords = coords, covariates = compartment_shares,
                     reference = list(proliferation = cycle_genes),
                     positive = list(x = lymph_node, coords = node_coords,
                                     expect = "germinal_centre"))
nz$panels      # per panel: the pooled difference and the largest single focus, each with a p
nz$diagnostic  # how much of the reference compartment the mask actually holds
nz$power       # whether the reading detected the thing where the answer is known
```

| Check | What it stops |
|---|---|
| Held-out panels | A gene that sets the threshold cannot be read against it; any overlap is an error unless `allow_shared` is set. |
| A positive control | A panel that reads nothing here is not absent until the same code, null included, has detected it where the answer is known. |
| What kind of mask it is | Selecting on a lineage's abundance finds where that lineage is densest, which need not hold its substructure. `reference` reports how much of a compartment the mask holds against what its own size would give by chance; a ratio near one means the mask is not selecting it. |
| Both arms | Residualising on compartment shares answers a different question, activity per unit of composition. Where a compartment saturates a share, the control removes the signal with it and the arms differ in sign, so both are always returned. |
| A per-focus statistic | One reacting focus among twenty is a twentieth of a pooled mean. The pooled mean and the largest single focus each get their own p, because they answer different claims. |

The null is a surrogate of the mask score with the same marginal distribution
and the same spatial correlation, thresholded and grown by the same rule, so a
replicate has foci of comparable size and shape somewhere else. A rigid shift
will not serve, for the reason given above.

| Setting | Default | Note |
|---|---|---|
| `quantile`, `min_focus` | 0.9, 10 | The score quantile a point has to pass, and the smallest focus kept. |
| `adjacency` | the sixth nearest point, plus 5% | Grows the foci, as in `activity_field()`. |
| `replicates`, `alpha` | 200, 0.05 | Surrogates of the mask score, and the level the positive control has to clear. A control costs another `replicates`. |

## Could a change of state explain a change of abundance?

Cells are classified by expression and then counted. If a disease changes the
genes the classification relies on, a class can shrink or grow without any cell
being lost or gained. `csm()` measures how sensitive a classifier is to this. It
takes the cells of the reference condition, keeps every cell and its type,
changes expression within each type by as much as was observed, and classifies
the cells again.

```r
fit <- csm(counts, type = meta$cell_type, condition = meta$region, reference = "mild",
           sample = meta$patient, dose = c(0.5, 1, 1.5, 2, 3))
fit                 # observed and predicted change of each class, with intervals
fit$transition      # which class the cells of a growing class came from
fit$from_type       # and which cell type they are
fit$check           # does the simulation move the cells as the disease did?
fit$nulls           # what noise and unspecific changes would produce

# Genes of a program change together
prog <- cnmf(counts, k = 15)
csm(counts, meta$cell_type, meta$region, "mild", meta$patient, engine = "program", programs = prog)

# Test another classifier, such as your own annotation workflow
csm(counts, meta$cell_type, meta$region, "mild", meta$patient, classifier = function(x) my_labels(x))
```

- `ratio` is the predicted divided by the observed change. It tells how much this
  model of a change of state is *able* to produce. It is not the fraction of
  misclassified cells, and it does not exclude real loss or gain of cells.
- Which cells change matters as much as how much each gene changes, and the rates
  of single genes do not tell. By default the same cells change in all genes
  (`coupling = 1`), as when a cell that changes its state loses many markers at
  once. With `coupling = 0` every gene picks its cells on its own, which usually
  moves too few cells; this was the default before version 0.6.0. Report both if
  the range matters, or use programs.
- `summary$state` is the same quantity measured in the altered cells with their
  given types. A large difference to `predicted` means that the simulation does
  not fit.
- The given types must be better than the classifier under test. If they were
  derived from expression in the altered condition, the change within types is
  usually underestimated. In simulations with known identities the prediction
  reached 70-110% of the true error with the true types, but only 30-70% with
  types from clustering or label transfer. `tipping` tells how much larger the
  change would have to be to produce all of the observed one.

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

`csm()` with 200 bootstrap draws and 40 other simulations, on a server with AVX2:

| Cells | Genes of the classifier | Simulation | 1 thread | 8 threads |
|---|---|---|---|---|
| 17,090 | 126 | independent genes | 4.4 s | 2.2 s |
| 17,090 | 126 | coupled genes | 4.0 s | 2.0 s |
| 17,090 | 126 | 15 programs | 9.8 s | 3.8 s |
| 80,656 | 33 | independent genes | 8.5 s | 3.1 s |
| 80,656 | 33 | 10 programs | 20.6 s | 4.7 s |
| 17,090 | 10,475 | 15 programs | | 43 s |

This is 5 to 11 times faster on one thread than the same method written in R, which the tests keep as a reference. Estimated changes are identical, and simulated ones agree within the noise of the simulation. A classifier of your own takes longer, because it needs the matrix of every simulated version.

## Citation

Please cite the original methods:

- Kotliar D, Veres A, Nagy MA, et al. Identifying gene expression programs of cell-type identity and cellular activity with single-cell RNA-Seq. *eLife* 2019;8:e43803.
- For merging and projection: Kotliar D, et al. Reproducible single-cell annotation of programs underlying T cell subsets, activation states and functions. *Nature Methods* 2025;22:1964-1980.

## License

GPL-3, see [LICENSE.md](LICENSE.md). cNMF and starCAT, whose methods are reimplemented here, are distributed under the MIT License. The coefficients of the TCAT.V1 lineage classifier are distributed under CC BY 4.0. Their notices are in [inst/COPYRIGHTS](inst/COPYRIGHTS).

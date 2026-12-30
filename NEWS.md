# cNMFx 0.6.0

- **The default of `coupling` has changed, so `csm()` and `csm_simulate()` give other results than before unless `coupling` was given.** Changes of detection rates (`engine = "gene"`, `measure = "detection"`, the default engine) are now coupled: the same cells change in all genes. Before, every gene picked its cells on its own, which hardly moves any cell across the border between two classes when a cell that changes its state loses many markers at once.
  - Write `coupling = 0` to get the results of earlier versions. Calls that give `coupling` are not affected, nor are programs and means, which cannot be coupled and stay as they were.
  - `coupling = 1` can be too much if all cells of a type change a little. `coupling = 0` gives the other end of the range.
  - The printed result and `settings$coupling` say which value was used.

# cNMFx 0.5.1

* `activity_field()`: the null for a shared direction existing at all is now a
  surrogate of each member rather than a rigid shift of it, and the option is
  named `surrogate_members`. On a Visium lattice only points whose row and
  column share a parity exist, so half of all offsets matched no point and the
  rest left a large part of the section unmatched; filling those positions
  flattened the surrogate field, which found no region whatever the data said
  and made the comparison look stronger than it was. The surrogate keeps each
  member's own values and reproduces its correlation over the neighbour graph,
  and every point keeps a value. On a colorectal section the member coherence
  of the null moves from 0.23, an artefact of the fill, to 0.50, which is what
  unrelated members should give; the observed value is unchanged.
* `activity_field()`: the shifts behind `shift_score` and `covariates` now draw
  an offset that the lattice can match, so a replicate is no longer wasted half
  the time.

# cNMFx 0.5.0

- `activity_field()` asks which way a combination of programs increases at a given place, which the rest of the `activity_*()` workflow never says: everything else it reports is scalar. The members of an axis are the programs reaching half of its squared loading, each signed by its loading, and the field is their loading-weighted mean gradient. A region is a connected set of points where that field's signal-to-noise ratio clears a threshold.
  - Signed members are the point. With non-negative members, as a field method working on genes must have, an axis and its opposite come out as two fields pointing opposite ways; here they are one.
  - The field is the gradient of the weighted member score, not the weighted mean of the member gradients computed one at a time. They are equal because the gradient is linear, so the field costs one pass however many members there are.
  - Points are split into a discovery and a held-out half by nearest-neighbour pairing, so both halves cover the whole area at about half its density. The field is built on the discovery half, frozen, and tested once on adjacent held-out pairs.
  - Three nulls, which answer different questions and are not interchangeable: `shift_members` moves each member on its own and asks whether a shared direction exists at all, `shift_score` keeps the frozen field and asks whether the held-out slope is the real map's, and `covariates` compares the field with the gradient of covariates such as compartment shares. Two unrelated directions in a plane already have a mean absolute cosine of `2 / pi`, which the object reports as `chance_cos` so that a null result is not read as an alignment.
  - A member is part of the field it is compared with, so `coherence` leaves it out and rebuilds the field without it. `coherence = "included"` gives the inflated version.
- `activity_gradient()` builds the kernel-weighted plane fit at every point once, in C, so the gradient of any score is one pass over a stored sparsity pattern; `activity_gradient_apply()` applies it to one score or to a matrix of them. The neighbour search, the fit and the connected components are all in C and run on the thread pool. The components are a breadth-first search over the adjacency, where doing it in R is quadratic in the frontier.
- A plane fit whose neighbours fall on a line is dropped, by a Cholesky of the normal matrix with a relative tolerance on each pivot. The determinant there is small but not zero, so a determinant test keeps the point and gives it arbitrary slopes; four spots at the ragged edge of a section do this. On one colorectal section it was 3 points in 3,105, and every other point agreed with a dense solve to 2e-14.
- The adjacency that grows regions defaults to the median distance to the sixth nearest point. The smallest distance between two points will not do: on the hexagonal lattice of a Visium slide with rows closer together than columns it connects a spot to its two horizontal neighbours only, and regions come out one row thick.

# cNMFx 0.4.0

- A third workflow, `csm_*()`, asks how much of a difference in cell type abundance a change of expression alone could produce. It changes the expression of cells whose identity is kept, classifies them again, and compares the result with what was observed. See the README.
  - `csm()` runs the whole analysis: simulated and observed change of every class, patient bootstrap, nulls, doses, and flows between classes.
  - `csm_markers()` and `csm_classifier()` build marker sets and simple classifiers; any function that labels cells can be tested instead.
  - `csm_shift()` estimates the change within cell types, stratified by sample and depth, for single genes or for the usages of expression programs. `csm_simulate()` applies it to counts.
  - `csm_transition()` follows cells between classes, and `csm_decompose()` splits a difference in abundance into composition, state and interaction when independent types are known.
  - Simulation, classification and the estimate of the change are written in C. Labels are given to each cell as it is changed, so no matrix is built unless a classifier of your own needs one.

# cNMFx 0.3.0

- A second workflow, `activity_*()`, scores a fixed panel of programs or signatures in data that is too shallow to fit usages, and separates what the panel's own geometry produces from what the data adds. See the README.
  - `activity_panel()`, `activity_projector()` and `activity_score()` build and apply the ridge operator; the projector reports whether `lambda` has left any deconvolution to do, and how many independent readings the panel can give.
  - `activity_reference()`, `activity_pool()` and `activity_ratio()` build an atlas reference, with one version per left-out group, and express counts against it. Pooling counts into spatial units is exact.
  - `activity_covariates()`, `activity_markers()`, `activity_variance()` and `activity_residuals()` build and remove composition, depth and transcript quality, and measure the gene variance the geometry null needs.
  - `activity_geometry()`, `activity_patterns()`, `activity_reproducibility()` and `activity_axes()` find the directions the data adds, factorize them, test them against independent groups and against the geometry null, and turn them into axes that `predict()` scores in other data.
- `activity_geometry()` fixes the sign of every direction, so that its largest loading is positive. An eigenvector is otherwise defined only up to its sign and a different BLAS returns the other one, which changed the rows that `activity_patterns()` factorizes and so the patterns themselves.
- `activity_axes()` treats standard deviations tied within 1e-8 as tied and keeps the earlier pattern. Scores are normalized to unit root mean square and centred, so the two sides of a mirrored pair differed only by rounding.
- Faster, with the same results: `activity_pool()` reads the compressed columns of a sparse matrix in C instead of slicing once per unit (134x on a real section); `activity_ratio()` writes the result in one pass in C instead of allocating it five times over; `activity_patterns()` hands all restarts to the C thread pool at once instead of forking one R process each; `activity_projector()` reuses one decomposition across a vector of `lambda` (3x); the consensus clustering of `cnmf_consensus()` and `cnmf_k_selection()` caches the distances its k-means++ starts share (2.5x); and `cnmf_merge()` selects and normalizes each pair's genes in C (1.5x).
- `activity_reproducibility()` takes several `seed` values and reports the range as well as the median. The statistic moves with the random starts: on 3073 spatial tiles the median best match ran from 0.385 to 0.509 over implementations that differed only in where the starts landed, while the null and the share matched in every other group barely moved.
- `activity_patterns()` now fails if any restart fails, rather than leaving it out.
- `activity_pool()` returns units in the order the labels first appear, not sorted as text, so numeric labels do not come back as 1, 10, 100, 2.

# cNMFx 0.2.1

- `starcat(method = "nnls")` warns when it returns scores with cut-offs or labels, because these were set for `"mu"`.
- The help of `starcat()` explains when to use `"mu"` (the default) and `"nnls"`.

# cNMFx 0.2.0

- `cnmf_merge()` combines the programs of several datasets into consensus programs (cGEPs), as starCAT does.
- `starcat()` infers program usages in new data; `starcat_reference()` loads published references.
- `cnmf_read()` reads results of cNMFx and of the Python cNMF.
- `cnmf_write()` also writes merged programs and starCAT results, and adds `name.tpm_stats.txt` to cNMF results.
- The license is now GPL-3 (0.1.0: MIT).
- Results of `cnmf_consensus()` from version 0.1.0 have to be computed again before they can be merged.

# cNMFx 0.1.0

First version: `prepare`, `factorize`, `consensus`, K selection and starCAT reference of cNMF, with the solver in C.

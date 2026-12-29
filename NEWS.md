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

# cNMFx 0.3.0

- A second workflow, `activity_*()`, scores a fixed panel of programs or signatures in data that is too shallow to fit usages, and separates what the panel's own geometry produces from what the data adds. See the README.
  - `activity_panel()`, `activity_projector()` and `activity_score()` build and apply the ridge operator; the projector reports whether `lambda` has left any deconvolution to do, and how many independent readings the panel can give.
  - `activity_reference()`, `activity_pool()` and `activity_ratio()` build an atlas reference, with one version per left-out group, and express counts against it. Pooling counts into spatial units is exact.
  - `activity_covariates()`, `activity_markers()`, `activity_variance()` and `activity_residuals()` build and remove composition, depth and transcript quality, and measure the gene variance the geometry null needs.
  - `activity_geometry()`, `activity_patterns()`, `activity_reproducibility()` and `activity_axes()` find the directions the data adds, factorize them, test them against independent groups and against the geometry null, and turn them into axes that `predict()` scores in other data.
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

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

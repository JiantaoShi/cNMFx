/* Dense outputs without repeated sparse slices or replicated gene vectors. */
#include <math.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>

/* Column groups are one-based and may overlap or repeat indices. */
SEXP C_pool_sparse(SEXP p, SEXP i, SEXP x, SEXP nr, SEXP groups) {
    const int m = asInteger(nr), n = LENGTH(p) - 1, k = LENGTH(groups);
    const int *ptr = INTEGER(p), *row = INTEGER(i);
    const double *val = REAL(x);
    SEXP ans = PROTECT(allocMatrix(REALSXP, m, k));
    for (int j = 0; j < k; j++) {
        double *out = REAL(ans) + (size_t)m * j;
        memset(out, 0, sizeof(double) * (size_t)m);
        SEXP cols = VECTOR_ELT(groups, j);
        const int *idx = INTEGER(cols);
        for (R_xlen_t l = 0; l < XLENGTH(cols); l++) {
            if (idx[l] < 1 || idx[l] > n) error("invalid spot index");
            const int col = idx[l] - 1;
            for (int q = ptr[col]; q < ptr[col + 1]; q++) out[row[q]] += val[q];
        }
        if (!(j % 64)) R_CheckUserInterrupt();
    }
    UNPROTECT(1);
    return ans;
}

/* Select the pair-specific genes, then center and normalize each program. */
SEXP C_pair_unit(SEXP z, SEXP g) {
    const int n = nrows(z), k = ncols(z), m = LENGTH(g);
    const int *idx = INTEGER(g);
    const double *src = REAL(z);
    for (int i = 0; i < m; i++)
        if (idx[i] < 1 || idx[i] > n) error("invalid gene index");
    SEXP ans = PROTECT(allocMatrix(REALSXP, m, k));
    for (int j = 0; j < k; j++, src += n) {
        double *a = REAL(ans) + (size_t)m * j;
        long double sum = 0, ss = 0;
        for (int i = 0; i < m; i++) {
            a[i] = src[idx[i] - 1];
            sum += a[i];
        }
        const double mean = (double)(sum / m);
        for (int i = 0; i < m; i++) {
            a[i] -= mean;
            const double sq = a[i] * a[i];
            ss += sq;
        }
        const double len = sqrt((double)ss);
        if (len > 0) for (int i = 0; i < m; i++) a[i] /= len;
    }
    UNPROTECT(1);
    return ans;
}

/* Intersect the measured genes with the union of selected genes for this pair. */
SEXP C_pair_genes(SEXP selected, SEXP measured, SEXP i_, SEXP j_) {
    const int m = nrows(selected), n = ncols(selected);
    const int i = asInteger(i_), j = asInteger(j_);
    if (i < 1 || j < 1 || i > n || j > n ||
        nrows(measured) != m || ncols(measured) != n) error("invalid gene mask");
    const size_t a = (size_t)m * (i - 1), b = (size_t)m * (j - 1);
    const int *sel = LOGICAL(selected), *obs = LOGICAL(measured);
    int *buf = (int *)R_alloc(m, sizeof(int)), k = 0;
    for (int g = 0; g < m; g++) {
        buf[k] = g + 1;
        k += (sel[a + g] | sel[b + g]) & obs[a + g] & obs[b + g] & 1;
    }
    SEXP ans = PROTECT(allocVector(INTSXP, k));
    memcpy(INTEGER(ans), buf, sizeof(int) * (size_t)k);
    UNPROTECT(1);
    return ans;
}

/* Reference ratios in one pass. out[g, j] = count * scale / (total[j] *
   den[g, grp[j]]) - 1, and -1 where the gene was not measured, which is what
   a gene absent from the data means. map gives the output row of each input
   row, -1 to drop it. Writing straight into the result avoids the five
   full-size temporaries the vectorized form allocates. */
static void ratio_fill(double *out, R_xlen_t n) {
    for (R_xlen_t t = 0; t < n; t++) out[t] = -1.0;
}

SEXP C_ratio_dense(SEXP x, SEXP map, SEXP sfac, SEXP den, SEXP grp, SEXP nr_out) {
    const int mi = nrows(x), nc = ncols(x), mo = asInteger(nr_out);
    const double *xv = REAL(x), *sf = REAL(sfac), *dn = REAL(den);
    const int *mp = INTEGER(map), *gp = INTEGER(grp);
    SEXP ans = PROTECT(allocMatrix(REALSXP, mo, nc));
    double *out = REAL(ans);
    ratio_fill(out, (R_xlen_t)mo * nc);
    for (int j = 0; j < nc; j++) {
        const double *xc = xv + (size_t)mi * j;
        double *oc = out + (size_t)mo * j;
        const double *dc = dn + (size_t)mo * gp[j];
        const double s = sf[j];
        for (int i = 0; i < mi; i++) {
            const int g = mp[i];
            if (g >= 0) oc[g] = xc[i] * s / dc[g] - 1.0;
        }
        if (!(j % 256)) R_CheckUserInterrupt();
    }
    UNPROTECT(1);
    return ans;
}

SEXP C_ratio_sparse(SEXP p, SEXP i, SEXP x, SEXP map, SEXP sfac, SEXP den, SEXP grp, SEXP nr_out) {
    const int nc = LENGTH(p) - 1, mo = asInteger(nr_out);
    const int *pp = INTEGER(p), *ri = INTEGER(i), *mp = INTEGER(map), *gp = INTEGER(grp);
    const double *xv = REAL(x), *sf = REAL(sfac), *dn = REAL(den);
    SEXP ans = PROTECT(allocMatrix(REALSXP, mo, nc));
    double *out = REAL(ans);
    ratio_fill(out, (R_xlen_t)mo * nc);
    for (int j = 0; j < nc; j++) {
        double *oc = out + (size_t)mo * j;
        const double *dc = dn + (size_t)mo * gp[j];
        const double s = sf[j];
        for (int q = pp[j]; q < pp[j + 1]; q++) {
            const int g = mp[ri[q]];
            if (g >= 0) oc[g] = xv[q] * s / dc[g] - 1.0;
        }
        if (!(j % 256)) R_CheckUserInterrupt();
    }
    UNPROTECT(1);
    return ans;
}

/* The same for a dense matrix, which a plain counts file gives. */
SEXP C_pool_dense(SEXP x, SEXP groups) {
    const int m = nrows(x), n = ncols(x), k = LENGTH(groups);
    const double *xv = REAL(x);
    SEXP ans = PROTECT(allocMatrix(REALSXP, m, k));
    for (int j = 0; j < k; j++) {
        double *out = REAL(ans) + (size_t)m * j;
        memset(out, 0, sizeof(double) * (size_t)m);
        SEXP cols = VECTOR_ELT(groups, j);
        const int *idx = INTEGER(cols);
        for (R_xlen_t l = 0; l < XLENGTH(cols); l++) {
            if (idx[l] < 1 || idx[l] > n) error("invalid spot index");
            const double *xc = xv + (size_t)m * (idx[l] - 1);
            for (int i = 0; i < m; i++) out[i] += xc[i];
        }
        if (!(j % 64)) R_CheckUserInterrupt();
    }
    UNPROTECT(1);
    return ans;
}

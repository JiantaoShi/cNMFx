/* Frobenius-norm NMF by coordinate descent, many random starts in parallel. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include "cnmfx.h"

typedef struct {
    const kernel_t *kn;
    int n, m, k, P;             /* cells, genes, programs, padded programs */
    const int *ptr;             /* non-zero genes of each cell */
    const uint16_t *idx;
    const float *val;
    double xx, avg;             /* sum of squares; scale of the random start */
    double l2w, l2h, tol;
    int sweeps, max_iter;
    const int *seeds;
    double *H, *W, *err;        /* outputs; W may be NULL */
    int *iter, *conv;
    volatile int nomem;
} nmf_ctx;

static void nmf_one(void *vctx, int job, const volatile int *cancel) {
    nmf_ctx *c = (nmf_ctx *)vctx;
    const kernel_t *kn = c->kn;
    const int n = c->n, m = c->m, k = c->k, P = c->P;
    const size_t kk = (size_t)k * k, kP = (size_t)k * P, mP = (size_t)m * P;
    float *W = (float *)al_malloc(sizeof(float) * (size_t)n * P);
    float *H = (float *)al_malloc(sizeof(float) * mP);
    float *f = (float *)al_malloc(sizeof(float) * (2 * kP + mP + 2 * (size_t)P));
    double *d = (double *)al_malloc(sizeof(double) * (mP + 2 * kk));
    if (!W || !H || !f || !d) { c->nomem = 1; goto done; }
    work_t ws = {.G = f, .T = f + kP, .B = f + 2 * kP, .b = f + 2 * kP + mP, .g = f + 2 * kP + mP + P,
                 .Bd = d, .GW = d + mP, .GH = d + mP + kk};
    memset(W, 0, sizeof(float) * (size_t)n * P);
    memset(H, 0, sizeof(float) * mP);

    /* Same start as scikit-learn init="random": H (programs x genes) first */
    np_rng rng;
    np_seed(&rng, (uint32_t)c->seeds[job]);
    for (int r = 0; r < k; r++)
        for (int j = 0; j < m; j++) H[(size_t)j * P + r] = (float)fabs(c->avg * np_gauss(&rng));
    for (int i = 0; i < n; i++)
        for (int r = 0; r < k; r++) W[(size_t)i * P + r] = (float)fabs(c->avg * np_gauss(&rng));

    double v0 = 0.0;
    int it, ok = 0;
    for (it = 1; it <= c->max_iter; it++) {
        const double v = kn->iterate(n, m, k, P, c->ptr, c->idx, c->val, W, H, c->l2w, c->l2h,
                                     c->sweeps, &ws, cancel);
        if (*cancel) goto done;
        if (it == 1) v0 = v;
        if (v0 == 0.0 || v / v0 <= c->tol) { ok = 1; break; }
    }
    c->iter[job] = it > c->max_iter ? c->max_iter : it;
    c->conv[job] = ok;

    /* ||X - WH'||^2 = ||X||^2 - 2 <X, WH'> + <W'W, H'H> */
    kn->gram(m, k, P, H, ws.T, ws.GH);
    double wh = 0.0;
    for (size_t a = 0; a < kk; a++) wh += ws.GW[a] * ws.GH[a];
    c->err[job] = sqrt(fmax(c->xx - 2.0 * ws.xwh + wh, 0.0) / c->xx);

    double *out = c->H + (size_t)job * m * k;
    for (int r = 0; r < k; r++)
        for (int j = 0; j < m; j++) out[(size_t)r * m + j] = H[(size_t)j * P + r];
    if (c->W) {
        out = c->W + (size_t)job * n * k;
        for (int r = 0; r < k; r++)
            for (int i = 0; i < n; i++) out[(size_t)r * n + i] = W[(size_t)i * P + r];
    }
done:
    al_free(W); al_free(H); al_free(f); al_free(d);
}

/* p, i, x: dgCMatrix slots of a genes x cells matrix */
SEXP C_nmf(SEXP p, SEXP i, SEXP x, SEXP dim, SEXP k_, SEXP seeds, SEXP sweeps, SEXP tol,
           SEXP max_iter, SEXP l2, SEXP keep_w, SEXP threads, SEXP verbose) {
    const int m = INTEGER(dim)[0], n = INTEGER(dim)[1], k = asInteger(k_), nr = LENGTH(seeds);
    const int *ptr = INTEGER(p);
    const double *xv = REAL(x);
    const size_t nnz = (size_t)ptr[n];

    const char *nm[] = {"H", "W", "iter", "converged", "error", ""};
    SEXP ans = PROTECT(mkNamed(VECSXP, nm)), d;
    SEXP H = allocVector(REALSXP, (R_xlen_t)m * k * nr);
    SET_VECTOR_ELT(ans, 0, H);
    d = PROTECT(allocVector(INTSXP, 3));
    INTEGER(d)[0] = m; INTEGER(d)[1] = k; INTEGER(d)[2] = nr;
    setAttrib(H, R_DimSymbol, d);
    SEXP W = R_NilValue;
    if (asLogical(keep_w)) {
        W = allocVector(REALSXP, (R_xlen_t)n * k * nr);
        SET_VECTOR_ELT(ans, 1, W);
        d = PROTECT(allocVector(INTSXP, 3));
        INTEGER(d)[0] = n; INTEGER(d)[1] = k; INTEGER(d)[2] = nr;
        setAttrib(W, R_DimSymbol, d);
        UNPROTECT(1);
    }
    SEXP it = allocVector(INTSXP, nr); SET_VECTOR_ELT(ans, 2, it);
    SEXP cv = allocVector(LGLSXP, nr); SET_VECTOR_ELT(ans, 3, cv);
    SEXP er = allocVector(REALSXP, nr); SET_VECTOR_ELT(ans, 4, er);

    nmf_ctx c = {.kn = kernel_get(), .n = n, .m = m, .k = k, .ptr = ptr,
                 .l2w = REAL(l2)[0], .l2h = REAL(l2)[1], .tol = asReal(tol),
                 .sweeps = asInteger(sweeps), .max_iter = asInteger(max_iter),
                 .seeds = INTEGER(seeds), .H = REAL(H), .W = W == R_NilValue ? NULL : REAL(W),
                 .err = REAL(er), .iter = INTEGER(it), .conv = LOGICAL(cv)};
    c.P = (k + c.kn->lanes - 1) / c.kn->lanes * c.kn->lanes;

    /* Compact copy of X, shared by all threads: less to read from memory */
    const int *iv = INTEGER(i);
    float *val = (float *)malloc(sizeof(float) * (nnz + 1));
    uint16_t *idx = (uint16_t *)malloc(sizeof(uint16_t) * (nnz + 1));
    int status = 0;
    if (!val || !idx) {
        c.nomem = 1;
    } else {
        double s = 0.0;
        for (size_t q = 0; q < nnz; q++) {
            val[q] = (float)xv[q];
            idx[q] = (uint16_t)iv[q];
            s += xv[q];
            c.xx += xv[q] * xv[q];
        }
        c.val = val;
        c.idx = idx;
        c.avg = sqrt(s / ((double)n * m) / k);
        status = pool_run(nr, asInteger(threads), nmf_one, &c, asLogical(verbose), "replicates");
    }
    free(val);
    free(idx);
    if (status) error("interrupted by the user");
    if (c.nomem) error("not enough memory; use fewer threads");
    UNPROTECT(2);
    return ans;
}

/* ---- non-negative least squares from the normal equations ---- */
typedef struct {
    int k, N, max_sweeps;
    double tol;
    const double *G, *B;
    double *X;
    volatile int nomem, stalled;
} nnls_ctx;

#define NNLS_CHUNK 256

static void nnls_chunk(void *vctx, int job, const volatile int *cancel) {
    nnls_ctx *c = (nnls_ctx *)vctx;
    const int k = c->k, end = c->N - job * NNLS_CHUNK > NNLS_CHUNK ? (job + 1) * NNLS_CHUNK : c->N;
    double *g = (double *)malloc(sizeof(double) * (size_t)k);
    if (!g) { c->nomem = 1; return; }
    for (int i = job * NNLS_CHUNK; i < end && !*cancel; i++) {
        const double *b = c->B + (size_t)i * k;
        double *x = c->X + (size_t)i * k, v0 = 0.0;
        for (int t = 0; t < k; t++) { x[t] = 0.0; g[t] = -b[t]; }
        int s = 0;
        for (; s < c->max_sweeps; s++) {
            double v = 0.0;
            for (int t = 0; t < k; t++) {
                const double *Gt = c->G + (size_t)t * k, h = Gt[t], d = g[t];
                if (h <= 0.0) continue;
                double z = x[t] - d / h;
                if (!(z > 0.0)) z = 0.0;
                const double dl = z - x[t];
                if (dl != 0.0) {
                    /* expected drop of the objective, scale-free in the units of x */
                    v += dl * dl * h;
                    x[t] = z;
                    for (int r = 0; r < k; r++) g[r] += dl * Gt[r];
                }
            }
            if (s == 0) v0 = v;
            if (v <= c->tol * v0) break;
        }
        if (s == c->max_sweeps) c->stalled = 1;
    }
    free(g);
}

/* G: k x k, B: k x N. Solves min 1/2 x'Gx - b'x, x >= 0, for every column of B */
SEXP C_nnls(SEXP G, SEXP B, SEXP tol, SEXP max_sweeps, SEXP threads) {
    const int k = nrows(B), N = ncols(B);
    SEXP X = PROTECT(allocMatrix(REALSXP, k, N));
    nnls_ctx c = {.k = k, .N = N, .max_sweeps = asInteger(max_sweeps), .tol = asReal(tol),
                  .G = REAL(G), .B = REAL(B), .X = REAL(X)};
    if (pool_run((N + NNLS_CHUNK - 1) / NNLS_CHUNK, asInteger(threads), nnls_chunk, &c, 0, ""))
        error("interrupted by the user");
    if (c.nomem) error("not enough memory");
    if (c.stalled) warning("non-negative least squares reached the sweep limit for some rows");
    UNPROTECT(1);
    return X;
}

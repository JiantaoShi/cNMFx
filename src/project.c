/* Fitting the usages of given programs to many cells. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include "cnmfx.h"

#define CHUNK 256

typedef struct {
    int k, N;
    const int *p, *i;
    const double *x;
    const double *H, *G, *B;
    double *X, *err;
    int steps;
    volatile int nomem;
} proj_ctx;

static int chunk_end(const proj_ctx *c, int job) {
    return c->N - job * CHUNK > CHUNK ? (job + 1) * CHUNK : c->N;
}

static int n_chunks(int N) { return N / CHUNK + (N % CHUNK != 0); }

/* ---- H %*% X for dense H (k x m) and sparse X (m x N) ---- */
static void gather_chunk(void *v, int job, const volatile int *cancel) {
    proj_ctx *c = (proj_ctx *)v;
    const int k = c->k, end = chunk_end(c, job);
    for (int j = job * CHUNK; j < end && !*cancel; j++) {
        double *b = c->X + (size_t)j * k;
        memset(b, 0, sizeof(double) * (size_t)k);
        for (int q = c->p[j]; q < c->p[j + 1]; q++) {
            const double *h = c->H + (size_t)c->i[q] * k, a = c->x[q];
            for (int r = 0; r < k; r++) b[r] += a * h[r];
        }
    }
}

SEXP C_gather(SEXP H, SEXP p, SEXP i, SEXP x, SEXP threads) {
    const int k = nrows(H), N = LENGTH(p) - 1;
    SEXP out = PROTECT(allocMatrix(REALSXP, k, N));
    proj_ctx c = {.k = k, .N = N, .p = INTEGER(p), .i = INTEGER(i), .x = REAL(x), .H = REAL(H), .X = REAL(out)};
    if (pool_run(n_chunks(N), asInteger(threads), gather_chunk, &c, 0, "")) error("interrupted by the user");
    UNPROTECT(1);
    return out;
}

/* ---- multiplicative updates, as in scikit-learn with a fixed H ----
   Every cell is updated on its own; only the stopping rule looks at all cells.
   err is the part of the squared error that depends on the usages. */
static void mu_chunk(void *v, int job, const volatile int *cancel) {
    proj_ctx *c = (proj_ctx *)v;
    const int k = c->k, end = chunk_end(c, job);
    double *d = (double *)malloc(sizeof(double) * (size_t)k), e = 0.0;
    if (!d) { c->nomem = 1; return; }
    for (int j = job * CHUNK; j < end && !*cancel; j++) {
        const double *b = c->B + (size_t)j * k;
        double *w = c->X + (size_t)j * k;
        for (int s = 0; s <= c->steps; s++) {
            memset(d, 0, sizeof(double) * (size_t)k);
            for (int t = 0; t < k; t++) {
                const double a = w[t], *g = c->G + (size_t)t * k;
                if (a == 0.0) continue;
                for (int r = 0; r < k; r++) d[r] += a * g[r];
            }
            if (s == c->steps) break;
            for (int r = 0; r < k; r++) w[r] *= b[r] / (d[r] == 0.0 ? 1.1920929e-07 : d[r]);
        }
        for (int r = 0; r < k; r++) e += w[r] * (d[r] - 2.0 * b[r]);
    }
    c->err[job] = e;
    free(d);
}

static double mu_round(proj_ctx *c, int jobs, int steps, int threads, double xx) {
    c->steps = steps;
    if (pool_run(jobs, threads, mu_chunk, c, 0, "")) error("interrupted by the user");
    if (c->nomem) error("not enough memory");
    double e = xx;
    for (int j = 0; j < jobs; j++) e += c->err[j];
    return sqrt(e > 0.0 ? e : 0.0);
}

/* G: k x k, B: k x N, start: value of all usages at the start, xx: sum of the
   squared data. Returns the usages (k x N) and the number of iterations. */
SEXP C_mu(SEXP G, SEXP B, SEXP start, SEXP xx_, SEXP tol_, SEXP max_iter, SEXP threads) {
    const int k = nrows(B), N = ncols(B), jobs = n_chunks(N), mi = asInteger(max_iter), th = asInteger(threads);
    const double xx = asReal(xx_), tol = asReal(tol_);
    SEXP ans = PROTECT(allocVector(VECSXP, 2)), X = allocMatrix(REALSXP, k, N);
    SET_VECTOR_ELT(ans, 0, X);
    proj_ctx c = {.k = k, .N = N, .G = REAL(G), .B = REAL(B), .X = REAL(X)};
    c.err = (double *)R_alloc((size_t)jobs + 1, sizeof(double));
    for (R_xlen_t q = 0; q < XLENGTH(X); q++) c.X[q] = asReal(start);
    const double e0 = mu_round(&c, jobs, 0, th, xx);
    double last = e0;
    int it = 0;
    while (it < mi) {
        const int steps = mi - it < 10 ? mi - it : 10;
        const double e = mu_round(&c, jobs, steps, th, xx);
        it += steps;
        if (steps == 10 && (last - e) / e0 < tol) break;
        last = e;
    }
    SET_VECTOR_ELT(ans, 1, ScalarInteger(it));
    UNPROTECT(1);
    return ans;
}

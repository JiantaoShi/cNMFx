/* Distances, local density, k-means and silhouettes for replicate spectra.
   Spectra are passed as the columns of a double matrix. */
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include "cnmfx.h"

typedef struct {
    const kernel_t *kn;
    int N, m, K, nn;
    const float *A;
    const int *lab;
    double *out;
    /* k-means */
    double *d2; /* optional cache of squared distances between spectra */
    int max_iter, ninit;
    double tol;
    uint32_t seed;
    double *inertia;
    int *labels;
    volatile int nomem;
} clu_ctx;

static float *to_float(SEXP A) {
    const size_t L = (size_t)XLENGTH(A);
    const double *a = REAL(A);
    float *f = (float *)malloc(sizeof(float) * (L + 1));
    if (f) for (size_t i = 0; i < L; i++) f[i] = (float)a[i];
    return f;
}

static void finish(int status, const clu_ctx *c, float *A) {
    free(A);
    if (status) error("interrupted by the user");
    if (c->nomem) error("not enough memory");
}

#define ROW(c, i) ((c)->A + (size_t)(i) * (c)->m)

/* ---- mean distance to the nn nearest neighbours ---- */
static void knn_job(void *v, int i, const volatile int *cancel) {
    clu_ctx *c = (clu_ctx *)v;
    (void)cancel;
    const int nn = c->nn;
    double *h = (double *)malloc(sizeof(double) * (size_t)nn); /* max-heap of the nn smallest */
    if (!h) { c->nomem = 1; return; }
    int sz = 0;
    for (int j = 0; j < c->N; j++) {
        if (j == i) continue;
        const double d = c->kn->dist2(ROW(c, i), ROW(c, j), c->m);
        int q;
        if (sz < nn) {
            for (q = sz++; q > 0 && h[(q - 1) / 2] < d; q = (q - 1) / 2) h[q] = h[(q - 1) / 2];
        } else if (d < h[0]) {
            for (q = 0;;) {
                int l = 2 * q + 1;
                if (l >= nn) break;
                if (l + 1 < nn && h[l + 1] > h[l]) l++;
                if (h[l] <= d) break;
                h[q] = h[l];
                q = l;
            }
        } else continue;
        h[q] = d;
    }
    double s = 0.0;
    for (int q = 0; q < sz; q++) s += sqrt(h[q]);
    c->out[i] = s / nn;
    free(h);
}

SEXP C_knn_density(SEXP A, SEXP nn, SEXP threads) {
    clu_ctx c = {.kn = kernel_get(), .N = ncols(A), .m = nrows(A), .nn = asInteger(nn)};
    SEXP out = PROTECT(allocVector(REALSXP, c.N));
    float *f = to_float(A);
    c.A = f; c.out = REAL(out); c.nomem = !f;
    finish(f ? pool_run(c.N, asInteger(threads), knn_job, &c, 0, "") : 0, &c, f);
    UNPROTECT(1);
    return out;
}

/* ---- full distance matrix ---- */
static void dist_job(void *v, int i, const volatile int *cancel) {
    clu_ctx *c = (clu_ctx *)v;
    (void)cancel;
    for (int j = 0; j < c->N; j++)
        c->out[(size_t)i * c->N + j] = j == i ? 0.0 : sqrt(c->kn->dist2(ROW(c, i), ROW(c, j), c->m));
}

SEXP C_dist(SEXP A, SEXP threads) {
    clu_ctx c = {.kn = kernel_get(), .N = ncols(A), .m = nrows(A)};
    SEXP out = PROTECT(allocMatrix(REALSXP, c.N, c.N));
    float *f = to_float(A);
    c.A = f; c.out = REAL(out); c.nomem = !f;
    finish(f ? pool_run(c.N, asInteger(threads), dist_job, &c, 0, "") : 0, &c, f);
    UNPROTECT(1);
    return out;
}

/* ---- silhouette widths; labels are 0-based ---- */
static void sil_job(void *v, int i, const volatile int *cancel) {
    clu_ctx *c = (clu_ctx *)v;
    (void)cancel;
    double *s = (double *)calloc((size_t)c->K, sizeof(double));
    int *cnt = (int *)calloc((size_t)c->K, sizeof(int));
    if (!s || !cnt) {
        c->nomem = 1;
    } else {
        const int own = c->lab[i];
        for (int j = 0; j < c->N; j++) {
            if (j == i) continue;
            s[c->lab[j]] += sqrt(c->kn->dist2(ROW(c, i), ROW(c, j), c->m));
            cnt[c->lab[j]]++;
        }
        double b = DBL_MAX;
        for (int r = 0; r < c->K; r++)
            if (r != own && cnt[r] && s[r] / cnt[r] < b) b = s[r] / cnt[r];
        if (cnt[own] == 0 || b == DBL_MAX) {
            c->out[i] = 0.0;
        } else {
            const double a = s[own] / cnt[own], mx = a > b ? a : b;
            c->out[i] = mx > 0.0 ? (b - a) / mx : 0.0;
        }
    }
    free(s); free(cnt);
}

SEXP C_silhouette(SEXP A, SEXP labels, SEXP K, SEXP threads) {
    clu_ctx c = {.kn = kernel_get(), .N = ncols(A), .m = nrows(A), .K = asInteger(K), .lab = INTEGER(labels)};
    SEXP out = PROTECT(allocVector(REALSXP, c.N));
    float *f = to_float(A);
    c.A = f; c.out = REAL(out); c.nomem = !f;
    finish(f ? pool_run(c.N, asInteger(threads), sil_job, &c, 0, "") : 0, &c, f);
    UNPROTECT(1);
    return out;
}

/* ---- k-means: greedy k-means++ starts and Lloyd iterations ---- */
/* Greedy seeding evaluates the same distances across many independent
   starts. Use the existing kernel, including its exact rounding. */
static void cache_job(void *v, int i, const volatile int *cancel) {
    clu_ctx *c = (clu_ctx *)v;
    const size_t n = (size_t)c->N;
    c->d2[i * n + i] = 0;
    for (int j = 0; j < i && !*cancel; j++) {
        double d = c->kn->dist2(ROW(c, i), ROW(c, j), c->m);
        c->d2[i * n + j] = c->d2[j * n + i] = d;
    }
}

static inline double seed_dist(const clu_ctx *c, int i, int q) {
    return c->d2 ? c->d2[(size_t)q * c->N + i] :
                   c->kn->dist2(ROW(c, i), ROW(c, q), c->m);
}

static void km_job(void *v, int job, const volatile int *cancel) {
    clu_ctx *c = (clu_ctx *)v;
    const int N = c->N, m = c->m, K = c->K, trials = 2 + (int)log((double)K);
    float *cen = (float *)malloc(sizeof(float) * (size_t)K * m);
    double *sum = (double *)malloc(sizeof(double) * (size_t)K * m);
    double *near = (double *)malloc(sizeof(double) * 3 * (size_t)N), *cand = near + N, *best = near + 2 * (size_t)N;
    int *cnt = (int *)malloc(sizeof(int) * (size_t)K * 2);
    int *lab = c->labels + (size_t)job * N;
    if (!cen || !sum || !near || !cnt) { c->nomem = 1; goto done; }

    int *initial = cnt + K;
    np_rng rng;
    np_seed(&rng, c->seed + 7919U * (uint32_t)job);
    int pick = (int)(np_double(&rng) * N);
    initial[0] = pick;
    memcpy(cen, ROW(c, pick), sizeof(float) * (size_t)m);
    double pot = 0.0;
    for (int i = 0; i < N; i++) { near[i] = seed_dist(c, i, pick); pot += near[i]; }
    for (int r = 1; r < K && !*cancel; r++) {
        double bpot = DBL_MAX;
        for (int t = 0; t < trials; t++) {
            double u = np_double(&rng) * pot, cum = 0.0;
            int q = 0;
            for (; q < N - 1; q++) { cum += near[q]; if (cum >= u) break; }
            double np = 0.0;
            for (int i = 0; i < N; i++) {
                const double d = seed_dist(c, i, q);
                cand[i] = d < near[i] ? d : near[i];
                np += cand[i];
            }
            if (np < bpot) { bpot = np; pick = q; memcpy(best, cand, sizeof(double) * (size_t)N); }
        }
        initial[r] = pick;
        memcpy(cen + (size_t)r * m, ROW(c, pick), sizeof(float) * (size_t)m);
        memcpy(near, best, sizeof(double) * (size_t)N);
        pot = bpot;
    }

    for (int i = 0; i < N; i++) lab[i] = -1;
    for (int it = 0; it <= c->max_iter && !*cancel; it++) {
        int moved = 0;
        double inertia = 0.0;
        for (int i = 0; i < N; i++) {
            int b = 0;
            double bd = DBL_MAX;
            for (int r = 0; r < K; r++) {
                const double d = it == 0 && c->d2 ? seed_dist(c, i, initial[r]) :
                                 c->kn->dist2(ROW(c, i), cen + (size_t)r * m, m);
                if (d < bd) { bd = d; b = r; }
            }
            if (lab[i] != b) { lab[i] = b; moved = 1; }
            near[i] = bd;
            inertia += bd;
        }
        c->inertia[job] = inertia;
        if (!moved || it == c->max_iter) break;

        memset(sum, 0, sizeof(double) * (size_t)K * m);
        memset(cnt, 0, sizeof(int) * (size_t)K);
        for (int i = 0; i < N; i++) {
            double *s = sum + (size_t)lab[i] * m;
            const float *a = ROW(c, i);
            for (int j = 0; j < m; j++) s[j] += a[j];
            cnt[lab[i]]++;
        }
        double shift = 0.0;
        for (int r = 0; r < K; r++) {
            float *o = cen + (size_t)r * m;
            if (!cnt[r]) { /* empty cluster: restart it at the worst-fitted point */
                int far = 0;
                for (int i = 1; i < N; i++) if (near[i] > near[far]) far = i;
                memcpy(o, ROW(c, far), sizeof(float) * (size_t)m);
                near[far] = 0.0;
                shift = DBL_MAX;
                continue;
            }
            const double *s = sum + (size_t)r * m;
            for (int j = 0; j < m; j++) {
                const float z = (float)(s[j] / cnt[r]);
                const double d = (double)z - o[j];
                if (shift < DBL_MAX) shift += d * d;
                o[j] = z;
            }
        }
        if (shift <= c->tol) it = c->max_iter - 1; /* one last assignment */
    }
done:
    free(cen); free(sum); free(near); free(cnt);
}

SEXP C_kmeans(SEXP A, SEXP K, SEXP ninit, SEXP max_iter, SEXP seed, SEXP threads) {
    clu_ctx c = {.kn = kernel_get(), .N = ncols(A), .m = nrows(A), .K = asInteger(K),
                 .max_iter = asInteger(max_iter), .ninit = asInteger(ninit), .seed = (uint32_t)asInteger(seed)};
    const char *nm[] = {"cluster", "inertia", ""};
    SEXP ans = PROTECT(mkNamed(VECSXP, nm));
    SEXP lab = allocVector(INTSXP, c.N); SET_VECTOR_ELT(ans, 0, lab);
    SEXP in = allocVector(REALSXP, c.ninit); SET_VECTOR_ELT(ans, 1, in);
    c.inertia = REAL(in);

    /* Same tolerance rule as scikit-learn: 1e-4 times the mean gene variance */
    const double *a = REAL(A);
    double tv = 0.0;
    for (int j = 0; j < c.m; j++) {
        double s = 0.0, ss = 0.0;
        for (int i = 0; i < c.N; i++) { const double z = a[(size_t)i * c.m + j]; s += z; ss += z * z; }
        tv += ss / c.N - (s / c.N) * (s / c.N);
    }
    c.tol = 1e-4 * tv / c.m;

    float *f = to_float(A);
    c.labels = (int *)malloc(sizeof(int) * (size_t)c.N * c.ninit);
    c.A = f;
    int status = 0;
    if (!f || !c.labels) c.nomem = 1;
    /* Bounded at 128 MiB. Skip if recomputation is cheaper or memory is tight. */
    const double lookups = c.ninit * (1.0 + c.K + (c.K - 1.0) * (2 + (int)log((double)c.K)));
    if (!c.nomem && c.N <= 4096 && lookups >= c.N) {
        c.d2 = (double *)malloc(sizeof(double) * (size_t)c.N * c.N);
        if (c.d2) status = pool_run(c.N, asInteger(threads), cache_job, &c, 0, "");
    }
    if (!status && !c.nomem) status = pool_run(c.ninit, asInteger(threads), km_job, &c, 0, "");
    free(c.d2);
    if (!status && !c.nomem) {
        int b = 0;
        for (int t = 1; t < c.ninit; t++) if (c.inertia[t] < c.inertia[b]) b = t;
        for (int i = 0; i < c.N; i++) INTEGER(lab)[i] = c.labels[(size_t)b * c.N + i] + 1;
    }
    free(c.labels);
    finish(status, &c, f);
    UNPROTECT(1);
    return ans;
}

/* ---- per-cluster medians; labels are 1-based ---- */
static int cmp_dbl(const void *a, const void *b) {
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

SEXP C_medians(SEXP A, SEXP labels, SEXP K_) {
    const int m = nrows(A), N = ncols(A), K = asInteger(K_), *lab = INTEGER(labels);
    const double *a = REAL(A);
    SEXP out = PROTECT(allocMatrix(REALSXP, m, K));
    double *buf = (double *)R_alloc((size_t)N, sizeof(double));
    int *mem = (int *)R_alloc((size_t)N, sizeof(int));
    for (int r = 0; r < K; r++) {
        int c = 0;
        for (int i = 0; i < N; i++) if (lab[i] == r + 1) mem[c++] = i;
        for (int j = 0; j < m; j++) {
            double v = NA_REAL;
            if (c) {
                for (int i = 0; i < c; i++) buf[i] = a[(size_t)mem[i] * m + j];
                qsort(buf, (size_t)c, sizeof(double), cmp_dbl);
                v = c % 2 ? buf[c / 2] : 0.5 * (buf[c / 2 - 1] + buf[c / 2]);
            }
            REAL(out)[(size_t)r * m + j] = v;
        }
        R_CheckUserInterrupt();
    }
    UNPROTECT(1);
    return out;
}

/* Local direction fields on a set of points in the plane.

   Three pieces the R side cannot do quickly: a radius neighbour search on
   arbitrary coordinates, the per point kernel weighted plane fit that turns
   into the two gradient operators, and connected components on the resulting
   adjacency. Everything is stored as CSR over the neighbour list, so the
   operators share one sparsity pattern and a gradient is one pass over it. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include "cnmfx.h"

/* Points per job: one point is far too little work for a mutex round trip. */
#define FIELD_CHUNK 256
/* Smallest pivot of the plane fit, relative to its own diagonal entry. A
   neighbourhood at kappa above 1e12 carries no usable plane. */
#define FIELD_RANK_TOL 1e-12
#define FIELD_JOBS(n) (((n) + FIELD_CHUNK - 1) / FIELD_CHUNK)
#define FIELD_RANGE(job, n, lo, hi) \
    int lo = (job) * FIELD_CHUNK, hi = lo + FIELD_CHUNK; if (hi > (n)) hi = (n)

/* ---- radius neighbour search over a uniform grid of buckets ---- */

typedef struct {
    const double *x, *y;
    int n;
    double rad, cell, x0, y0;
    int nx, ny;
    const int *start, *item;   /* buckets, CSR over the grid */
    int *cnt;                  /* neighbours of each point, pass one */
    int *ptr;                  /* CSR row starts, pass two */
    int *idx;                  /* CSR column indices, pass two */
} nb_ctx;

/* Visits every point within rad of point i. Pass idx = NULL to count only. */
static int nb_scan(const nb_ctx *c, int i, int *out) {
    const double xi = c->x[i], yi = c->y[i], r2 = c->rad * c->rad;
    int gx = (int)((xi - c->x0) / c->cell), gy = (int)((yi - c->y0) / c->cell);
    int k = 0;
    for (int b = gy - 1; b <= gy + 1; b++) {
        if (b < 0 || b >= c->ny) continue;
        for (int a = gx - 1; a <= gx + 1; a++) {
            if (a < 0 || a >= c->nx) continue;
            const int g = b * c->nx + a;
            for (int p = c->start[g]; p < c->start[g + 1]; p++) {
                const int j = c->item[p];
                if (j == i) continue;
                const double dx = c->x[j] - xi, dy = c->y[j] - yi;
                if (dx * dx + dy * dy > r2) continue;
                if (out) out[k] = j;
                k++;
            }
        }
    }
    return k;
}

static void nb_count_job(void *v, int job, const volatile int *cancel) {
    nb_ctx *c = (nb_ctx *)v;
    (void)cancel;
    FIELD_RANGE(job, c->n, lo, hi);
    for (int i = lo; i < hi; i++) c->cnt[i] = nb_scan(c, i, NULL);
}

static void nb_fill_job(void *v, int job, const volatile int *cancel) {
    nb_ctx *c = (nb_ctx *)v;
    (void)cancel;
    FIELD_RANGE(job, c->n, lo, hi);
    for (int i = lo; i < hi; i++) nb_scan(c, i, c->idx + c->ptr[i]);
}

/* Returns list(ptr, idx): neighbours of each point within `radius`, excluding
   the point itself. Both are 0-based; the R side keeps them that way. */
SEXP C_field_neighbours(SEXP xs, SEXP ys, SEXP radius, SEXP threads) {
    const int n = LENGTH(xs);
    const double *x = REAL(xs), *y = REAL(ys), rad = asReal(radius);
    if (n < 1) error("no points");
    if (!(rad > 0)) error("`radius` must be positive");

    double xmin = x[0], xmax = x[0], ymin = y[0], ymax = y[0];
    for (int i = 1; i < n; i++) {
        if (x[i] < xmin) xmin = x[i];
        if (x[i] > xmax) xmax = x[i];
        if (y[i] < ymin) ymin = y[i];
        if (y[i] > ymax) ymax = y[i];
    }
    /* one bucket per radius, so a scan touches 9 of them */
    nb_ctx c = {.x = x, .y = y, .n = n, .rad = rad, .cell = rad, .x0 = xmin, .y0 = ymin};
    double wx = (xmax - xmin) / c.cell, wy = (ymax - ymin) / c.cell;
    c.nx = (int)wx + 1; c.ny = (int)wy + 1;
    if (c.nx < 1) c.nx = 1;
    if (c.ny < 1) c.ny = 1;
    const size_t ng = (size_t)c.nx * c.ny;

    int *start = (int *)calloc(ng + 1, sizeof(int));
    int *item = (int *)malloc(sizeof(int) * (size_t)n);
    int *at = (int *)malloc(sizeof(int) * (size_t)n);
    if (!start || !item || !at) {
        free(start); free(item); free(at);
        error("out of memory in the neighbour search");
    }
    for (int i = 0; i < n; i++) {
        int gx = (int)((x[i] - xmin) / c.cell), gy = (int)((y[i] - ymin) / c.cell);
        if (gx >= c.nx) gx = c.nx - 1;
        if (gy >= c.ny) gy = c.ny - 1;
        at[i] = gy * c.nx + gx;
        start[at[i] + 1]++;
    }
    for (size_t g = 0; g < ng; g++) start[g + 1] += start[g];
    {
        int *fill = (int *)malloc(sizeof(int) * ng);
        if (!fill) { free(start); free(item); free(at); error("out of memory in the neighbour search"); }
        memcpy(fill, start, sizeof(int) * ng);
        for (int i = 0; i < n; i++) item[fill[at[i]]++] = i;
        free(fill);
    }
    free(at);
    c.start = start; c.item = item;

    SEXP ptr = PROTECT(allocVector(INTSXP, n + 1));
    int *p = INTEGER(ptr);
    int *cnt = (int *)malloc(sizeof(int) * (size_t)n);
    if (!cnt) { free(start); free(item); UNPROTECT(1); error("out of memory in the neighbour search"); }
    c.cnt = cnt;
    int stop = pool_run(FIELD_JOBS(n), asInteger(threads), nb_count_job, &c, 0, "");
    if (stop) { free(start); free(item); free(cnt); UNPROTECT(1); error("interrupted by the user"); }
    p[0] = 0;
    for (int i = 0; i < n; i++) p[i + 1] = p[i] + cnt[i];
    free(cnt);

    SEXP idx = PROTECT(allocVector(INTSXP, p[n]));
    c.ptr = p; c.idx = INTEGER(idx);
    stop = pool_run(FIELD_JOBS(n), asInteger(threads), nb_fill_job, &c, 0, "");
    free(start); free(item);
    if (stop) { UNPROTECT(2); error("interrupted by the user"); }

    SEXP out = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, ptr);
    SET_VECTOR_ELT(out, 1, idx);
    UNPROTECT(3);
    return out;
}

/* ---- the kernel weighted plane fit, as two operators ---- */

typedef struct {
    const double *x, *y;
    const int *ptr, *idx, *use;
    double bw2;
    int min_n, n;
    double *cx, *cy, *w2;
    int *fitted;
} op_ctx;

/* Weighted least squares of z on (1, dx, dy) at point i. The two rows of the
   solve that give the slopes are stored, so that for any z the gradient is a
   dot product over the neighbours. w2 is sum of the squared x row, which is
   the variance factor of each slope under independent unit noise. */
static void op_one(op_ctx *c, int i) {
    const int lo = c->ptr[i], hi = c->ptr[i + 1];
    double s = 0, sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
    int m = 0;
    for (int p = lo; p < hi; p++) {
        const int j = c->idx[p];
        if (c->use && !c->use[j]) continue;
        const double dx = c->x[j] - c->x[i], dy = c->y[j] - c->y[i];
        const double w = exp(-(dx * dx + dy * dy) / (2.0 * c->bw2));
        s += w; sx += w * dx; sy += w * dy;
        sxx += w * dx * dx; sxy += w * dx * dy; syy += w * dy * dy;
        m++;
    }
    if (m < c->min_n) return;
    /* The normal matrix [[s,sx,sy],[sx,sxx,sxy],[sy,sxy,syy]] is a weighted
       Gram matrix, so positive semidefinite, and a Cholesky with a relative
       tolerance on each pivot is a rank test. Neighbours that fall on a line
       leave the plane unidentified: the determinant is then small but not
       zero, and the slopes it gives are arbitrary and large. Four points at
       the ragged edge of a section do this. Drop the point instead. */
    if (!(s > 0) || !(sxx > 0) || !(syy > 0)) return;
    const double p1 = sxx - sx * sx / s;
    if (!(p1 > FIELD_RANK_TOL * sxx)) return;
    const double p2 = syy - sy * sy / s - (sxy - sx * sy / s) * (sxy - sx * sy / s) / p1;
    if (!(p2 > FIELD_RANK_TOL * syy)) return;
    /* inverse of the 3x3 normal matrix */
    const double a00 = sxx * syy - sxy * sxy;
    const double a01 = sy * sxy - sx * syy;
    const double a02 = sx * sxy - sy * sxx;
    const double det = s * a00 + sx * a01 + sy * a02;
    if (!(fabs(det) > 0) || !R_FINITE(det)) return;
    const double a11 = s * syy - sy * sy, a12 = sx * sy - s * sxy;
    const double a22 = s * sxx - sx * sx;
    const double id = 1.0 / det;
    double sum2 = 0;
    for (int p = lo; p < hi; p++) {
        const int j = c->idx[p];
        if (c->use && !c->use[j]) { c->cx[p] = 0; c->cy[p] = 0; continue; }
        const double dx = c->x[j] - c->x[i], dy = c->y[j] - c->y[i];
        const double w = exp(-(dx * dx + dy * dy) / (2.0 * c->bw2));
        const double bx = (a01 + a11 * dx + a12 * dy) * id * w;
        const double by = (a02 + a12 * dx + a22 * dy) * id * w;
        c->cx[p] = bx; c->cy[p] = by;
        sum2 += bx * bx;
    }
    c->w2[i] = sum2;
    c->fitted[i] = 1;
}

static void op_job(void *v, int job, const volatile int *cancel) {
    op_ctx *c = (op_ctx *)v;
    (void)cancel;
    FIELD_RANGE(job, c->n, lo, hi);
    for (int i = lo; i < hi; i++) op_one(c, i);
}

/* Returns list(cx, cy, w2, fitted) over the sparsity of (ptr, idx). */
SEXP C_field_operators(SEXP xs, SEXP ys, SEXP ptr, SEXP idx, SEXP bandwidth,
                       SEXP use, SEXP min_n, SEXP threads) {
    const int n = LENGTH(xs), nnz = LENGTH(idx);
    const double bw = asReal(bandwidth);
    if (!(bw > 0)) error("`bandwidth` must be positive");
    SEXP cx = PROTECT(allocVector(REALSXP, nnz));
    SEXP cy = PROTECT(allocVector(REALSXP, nnz));
    SEXP w2 = PROTECT(allocVector(REALSXP, n));
    SEXP fit = PROTECT(allocVector(LGLSXP, n));
    memset(REAL(cx), 0, sizeof(double) * (size_t)nnz);
    memset(REAL(cy), 0, sizeof(double) * (size_t)nnz);
    memset(REAL(w2), 0, sizeof(double) * (size_t)n);
    memset(LOGICAL(fit), 0, sizeof(int) * (size_t)n);
    op_ctx c = {.x = REAL(xs), .y = REAL(ys), .ptr = INTEGER(ptr), .idx = INTEGER(idx),
                .use = isNull(use) ? NULL : LOGICAL(use), .bw2 = bw * bw,
                .min_n = asInteger(min_n), .cx = REAL(cx), .cy = REAL(cy),
                .w2 = REAL(w2), .fitted = LOGICAL(fit), .n = n};
    if (pool_run(FIELD_JOBS(n), asInteger(threads), op_job, &c, 0, "")) {
        UNPROTECT(4);
        error("interrupted by the user");
    }
    SEXP out = PROTECT(allocVector(VECSXP, 4));
    SET_VECTOR_ELT(out, 0, cx); SET_VECTOR_ELT(out, 1, cy);
    SET_VECTOR_ELT(out, 2, w2); SET_VECTOR_ELT(out, 3, fit);
    UNPROTECT(5);
    return out;
}

/* ---- applying the operators ---- */

typedef struct {
    const int *ptr, *idx;
    const double *cx, *cy, *z;
    int n, m;
    double *gx, *gy;
} ap_ctx;

static void ap_one(ap_ctx *c, int i) {
    const int lo = c->ptr[i], hi = c->ptr[i + 1];
    for (int k = 0; k < c->m; k++) {
        const double *zk = c->z + (size_t)k * c->n;
        double ax = 0, ay = 0;
        for (int p = lo; p < hi; p++) {
            const double zj = zk[c->idx[p]];
            ax += c->cx[p] * zj;
            ay += c->cy[p] * zj;
        }
        c->gx[(size_t)k * c->n + i] = ax;
        c->gy[(size_t)k * c->n + i] = ay;
    }
}

static void ap_job(void *v, int job, const volatile int *cancel) {
    ap_ctx *c = (ap_ctx *)v;
    (void)cancel;
    FIELD_RANGE(job, c->n, lo, hi);
    for (int i = lo; i < hi; i++) ap_one(c, i);
}

/* z is n x m, by column. Returns list(gx, gy), both n x m. */
SEXP C_field_gradient(SEXP ptr, SEXP idx, SEXP cx, SEXP cy, SEXP z, SEXP threads) {
    const int n = LENGTH(ptr) - 1;
    const int m = isMatrix(z) ? ncols(z) : 1;
    if (LENGTH(z) != (double)n * m) error("`z` must have one row per point");
    SEXP gx = PROTECT(allocMatrix(REALSXP, n, m));
    SEXP gy = PROTECT(allocMatrix(REALSXP, n, m));
    ap_ctx c = {.ptr = INTEGER(ptr), .idx = INTEGER(idx), .cx = REAL(cx), .cy = REAL(cy),
                .z = REAL(z), .n = n, .m = m, .gx = REAL(gx), .gy = REAL(gy)};
    if (pool_run(FIELD_JOBS(n), asInteger(threads), ap_job, &c, 0, "")) {
        UNPROTECT(2);
        error("interrupted by the user");
    }
    SEXP out = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, gx); SET_VECTOR_ELT(out, 1, gy);
    UNPROTECT(3);
    return out;
}

/* ---- connected components over the neighbour graph, restricted to `inset` ---- */

/* Breadth first over an explicit queue: linear in the edges, where the R
   version was quadratic in the frontier. Labels are 1-based, 0 means out. */
SEXP C_field_components(SEXP ptr, SEXP idx, SEXP inset) {
    const int n = LENGTH(ptr) - 1;
    const int *p = INTEGER(ptr), *j = INTEGER(idx), *in = LOGICAL(inset);
    SEXP lab = PROTECT(allocVector(INTSXP, n));
    int *l = INTEGER(lab);
    memset(l, 0, sizeof(int) * (size_t)n);
    int *q = (int *)malloc(sizeof(int) * (size_t)n);
    if (!q) { UNPROTECT(1); error("out of memory in the component search"); }
    int cur = 0;
    for (int s = 0; s < n; s++) {
        if (!in[s] || l[s]) continue;
        cur++;
        int head = 0, tail = 0;
        q[tail++] = s; l[s] = cur;
        while (head < tail) {
            const int u = q[head++];
            for (int k = p[u]; k < p[u + 1]; k++) {
                const int v = j[k];
                if (in[v] && !l[v]) { l[v] = cur; q[tail++] = v; }
            }
        }
    }
    free(q);
    UNPROTECT(1);
    return lab;
}

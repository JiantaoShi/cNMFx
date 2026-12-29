/* Counterfactual simulation of cell states. Every function works on one core:
   csm() runs whole simulations side by side.

   Cells are changed one at a time in a buffer that holds one value per gene, and
   are then either written to a sparse matrix or given a label at once, so that
   a simulation whose labels are all that matters never builds a matrix. */
#include <limits.h>
#include <math.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include "cnmfx.h"

/* ---- random numbers: xoshiro256++, started from the generator of R ---- */
typedef struct {
    uint64_t s[4];
    int has_gauss;
    double gauss;
} rng_t;

static void rng_start(rng_t *r) {
    uint64_t z = 0;
    for (int k = 0; k < 4; k++) z = (z << 16) | (uint64_t)(unif_rand() * 65536.0);
    for (int k = 0; k < 4; k++) { /* splitmix64 */
        uint64_t v = (z += 0x9e3779b97f4a7c15ULL);
        v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL;
        v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL;
        r->s[k] = v ^ (v >> 31);
    }
    r->has_gauss = 0;
}

static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

/* Uniform in [0, 1) */
static inline double uniform(rng_t *r) {
    uint64_t *s = r->s;
    const uint64_t out = rotl(s[0] + s[3], 23) + s[0], t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return (double)(out >> 11) * (1.0 / 9007199254740992.0);
}

/* Waiting time to the next event of a process with rate one */
static inline double waiting(rng_t *r) { return -log(1.0 - uniform(r)); }

static double gauss(rng_t *r) {
    if (r->has_gauss) {
        r->has_gauss = 0;
        return r->gauss;
    }
    double x, y, q;
    do {
        x = 2.0 * uniform(r) - 1.0;
        y = 2.0 * uniform(r) - 1.0;
        q = x * x + y * y;
    } while (q >= 1.0 || q == 0.0);
    q = sqrt(-2.0 * log(q) / q);
    r->gauss = y * q;
    r->has_gauss = 1;
    return x * q;
}

/* How many of n counts stay if each stays with probability p. Large counts use
   the generator of R, whose state must be loaded. */
static double thin(rng_t *r, double n, double p) {
    n = nearbyint(n);
    if (n > 50.0) return rbinom(n, p);
    int left = 0;
    for (int k = (int)n; k > 0; k--) left += uniform(r) < p;
    return left;
}

/* ---- classifier: weights as classes x genes ---- */
typedef struct {
    int classes, binary;
    const double *w;
    double *score;
} classifier_t;

static void classifier_set(classifier_t *c, SEXP w, SEXP binary) {
    c->classes = nrows(w);
    c->binary = asLogical(binary);
    c->w = REAL(w);
    c->score = (double *)R_alloc((size_t)c->classes, sizeof(double));
}

/* Class with the highest score, counted from one. NA for a cell without counts,
   for ties, and for a cell without any marker. */
static int classify(const classifier_t *c, const int *gene, const double *value, int n) {
    const int k = c->classes;
    double *s = c->score;
    memset(s, 0, sizeof(double) * (size_t)k);
    for (int e = 0; e < n; e++) {
        const double *w = c->w + (size_t)gene[e] * k, v = c->binary ? 1.0 : value[e];
        for (int j = 0; j < k; j++) s[j] += v * w[j];
    }
    int best = 0, near = 0;
    for (int j = 1; j < k; j++) if (s[j] > s[best]) best = j;
    /* Fractions such as 3 * (1/12) and 2 * (1/8) can differ in the last bit */
    const double top = s[best], limit = top - 1e-9 * fabs(top);
    for (int j = 0; j < k; j++) near += s[j] >= limit;
    return n == 0 || near > 1 || (c->binary && top <= 0.0) ? NA_INTEGER : best + 1;
}

SEXP C_csm_classify(SEXP p, SEXP i, SEXP x, SEXP w, SEXP binary) {
    const int n = LENGTH(p) - 1, *pp = INTEGER(p);
    SEXP out = PROTECT(allocVector(INTSXP, n));
    classifier_t c;
    classifier_set(&c, w, binary);
    for (int j = 0; j < n; j++)
        INTEGER(out)[j] = classify(&c, INTEGER(i) + pp[j], REAL(x) + pp[j], pp[j + 1] - pp[j]);
    UNPROTECT(1);
    return out;
}

/* ---- where the changed cells go ---- */
typedef struct {
    int genes, cells;
    double *y;             /* counts of the current cell, one per gene */
    int *gene;             /* its nonzero genes and their counts */
    double *value;
    int label;             /* labels wanted, or else counts */
    classifier_t c;
    int *out;              /* labels, or column pointers */
    R_xlen_t used, room;
    SEXP I, X;
    PROTECT_INDEX pi, px;
} sink_t;

/* Leaves two objects protected. `w` is NULL if the counts are wanted. */
static SEXP sink_open(sink_t *s, int genes, int cells, R_xlen_t nonzero, SEXP w, SEXP binary) {
    s->genes = genes;
    s->cells = cells;
    s->y = (double *)R_alloc((size_t)genes + 1, sizeof(double));
    memset(s->y, 0, sizeof(double) * (size_t)genes);
    s->gene = (int *)R_alloc((size_t)genes + 1, sizeof(int));
    s->value = (double *)R_alloc((size_t)genes + 1, sizeof(double));
    s->label = !isNull(w);
    s->used = 0;
    s->room = s->label ? 0 : nonzero + nonzero / 4 + genes;
    if (s->label) classifier_set(&s->c, w, binary);
    PROTECT_WITH_INDEX(s->I = allocVector(INTSXP, s->room), &s->pi);
    PROTECT_WITH_INDEX(s->X = allocVector(REALSXP, s->room), &s->px);
    return allocVector(INTSXP, s->label ? cells : cells + 1);
}

static void sink_grow(sink_t *s) {
    const R_xlen_t room = 2 * s->room;
    SEXP a = allocVector(INTSXP, room);
    memcpy(INTEGER(a), INTEGER(s->I), sizeof(int) * (size_t)s->used);
    REPROTECT(s->I = a, s->pi);
    a = allocVector(REALSXP, room);
    memcpy(REAL(a), REAL(s->X), sizeof(double) * (size_t)s->used);
    REPROTECT(s->X = a, s->px);
    s->room = room;
}

/* Takes cell j out of the buffer and clears it */
static void sink_cell(sink_t *s, int j) {
    int n = 0;
    for (int g = 0; g < s->genes; g++) {
        s->gene[n] = g;
        s->value[n] = s->y[g];
        n += s->y[g] > 0.0;
    }
    memset(s->y, 0, sizeof(double) * (size_t)s->genes);
    if (s->label) {
        s->out[j] = classify(&s->c, s->gene, s->value, n);
        return;
    }
    if (s->used + n > s->room) sink_grow(s); /* room >= genes, so once is enough */
    memcpy(INTEGER(s->I) + s->used, s->gene, sizeof(int) * (size_t)n);
    memcpy(REAL(s->X) + s->used, s->value, sizeof(double) * (size_t)n);
    s->used += n;
    if (s->used > INT_MAX) error("the simulated counts have too many nonzero values for a sparse matrix");
    s->out[j + 1] = (int)s->used;
}

/* The labels, or list(p, i, x) */
static SEXP sink_close(sink_t *s, SEXP out) {
    if (s->label) return out;
    SEXP ans = PROTECT(allocVector(VECSXP, 3));
    SET_VECTOR_ELT(ans, 0, out);
    SET_VECTOR_ELT(ans, 1, lengthgets(s->I, s->used));
    SET_VECTOR_ELT(ans, 2, lengthgets(s->X, s->used));
    UNPROTECT(1);
    return ans;
}

/* First of the ascending values in [from, to) that exceeds t, or `to` */
static int first_above(const double *v, int from, int to, double t) {
    while (from < to) {
        const int mid = from + (to - from) / 2;
        if (v[mid] > t) to = mid; else from = mid + 1;
    }
    return from;
}

/* ---- every gene changes on its own ----
   type: column of `keep` and `gain` for each cell, from zero, or -1 if it does
   not change. keep: probability that a count stays. gain: without `depth`, the
   probability that an undetected gene gets one count; with `depth`, the expected
   number of new counts as a share of the depth.

   New counts are events of a Poisson process on a line on which every gene has a
   stretch of length `rate`. The time then depends on the number of events, not
   on the number of genes. */
#define SURE 40.0 /* rate for a probability of one; exp(-40) is never seen */

SEXP C_csm_genes(SEXP p, SEXP i, SEXP x, SEXP type, SEXP keep, SEXP gain, SEXP depth, SEXP coupling,
                 SEXP w, SEXP binary) {
    const int n = LENGTH(p) - 1, G = nrows(keep), T = ncols(keep), detect = isNull(depth);
    const int *pp = INTEGER(p), *pi = INTEGER(i), *ty = INTEGER(type);
    const double *px = REAL(x), *K = REAL(keep), *A = REAL(gain), *D = detect ? NULL : REAL(depth);
    const double c = asReal(coupling), a = sqrt(c), b = sqrt(1.0 - c);
    const size_t GT = (size_t)G * (size_t)T;

    /* Genes that can gain, by type, and the ends of their stretches. With coupled
       genes, `end` and `stay` are limits for the normal variable of the gene. */
    int *gene = (int *)R_alloc(GT + 1, sizeof(int)), *size = (int *)R_alloc((size_t)T + 1, sizeof(int));
    double *end = (double *)R_alloc(GT + 1, sizeof(double)), *stay = NULL;
    for (int t = 0; t < T; t++) {
        const size_t o = (size_t)t * G;
        int m = 0;
        double sum = 0.0;
        for (int g = 0; g < G; g++) {
            const double v = A[o + g];
            if (!(v > 0.0)) continue;
            if (c > 0.0) end[o + m] = qnorm(v, 0.0, 1.0, 0, 0);
            else end[o + m] = sum += !detect ? v : v < 1.0 ? fmin2(-log1p(-v), SURE) : SURE;
            gene[o + m++] = g;
        }
        size[t] = m;
    }
    if (c > 0.0) {
        stay = (double *)R_alloc(GT + 1, sizeof(double));
        for (size_t q = 0; q < GT; q++) stay[q] = qnorm(K[q], 0.0, 1.0, 1, 0);
    }

    sink_t s;
    SEXP out = PROTECT(sink_open(&s, G, n, pp[n], w, binary));
    s.out = INTEGER(out);
    if (!s.label) s.out[0] = 0;
    GetRNGstate();
    rng_t r;
    rng_start(&r);
    double *y = s.y;
    for (int j = 0; j < n; j++) {
        for (int e = pp[j]; e < pp[j + 1]; e++) y[pi[e]] = px[e];
        if (ty[j] >= 0) {
            const size_t o = (size_t)ty[j] * G;
            const int m = size[ty[j]], *gn = gene + o;
            const double *en = end + o, *k = K + o;
            if (c > 0.0) {
                const double z = a * gauss(&r);
                for (int q = 0; q < m; q++)
                    if (y[gn[q]] == 0.0 && z + (b > 0.0 ? b * gauss(&r) : 0.0) > en[q]) y[gn[q]] = 1.0;
                for (int e = pp[j]; e < pp[j + 1]; e++)
                    if (k[pi[e]] < 1.0 && z + (b > 0.0 ? b * gauss(&r) : 0.0) >= stay[o + pi[e]]) y[pi[e]] = 0.0;
            } else {
                const double step = detect ? 1.0 : 1.0 / D[j]; /* no events in a cell without counts */
                double at = 0.0;
                for (int q = 0; q < m;) {
                    at += step * waiting(&r);
                    q = first_above(en, q, m, at);
                    if (q == m) break;
                    if (!detect) y[gn[q]] += 1.0;
                    else {
                        /* One event is enough; go on behind this gene */
                        if (y[gn[q]] == 0.0) y[gn[q]] = 1.0;
                        at = en[q++];
                    }
                }
                for (int e = pp[j]; e < pp[j + 1]; e++) {
                    const double stays = k[pi[e]];
                    if (stays < 1.0) y[pi[e]] = !detect ? thin(&r, px[e], stays) : uniform(&r) < stays ? px[e] : 0.0;
                }
            }
        }
        sink_cell(&s, j);
    }
    PutRNGstate();
    out = sink_close(&s, out);
    UNPROTECT(3);
    return out;
}

/* ---- cells change their usage of programs ----
   share: genes x programs, zero for genes without programs. before, after:
   usages as programs x cells; where they are equal, a cell does not change.
   total: counts of each cell. level: usual share of each gene, added to both
   sides so that shares far below it are not told apart from zero. */
SEXP C_csm_programs(SEXP p, SEXP i, SEXP x, SEXP share, SEXP before, SEXP after, SEXP level, SEXP total,
                    SEXP w, SEXP binary) {
    const int n = LENGTH(p) - 1, G = nrows(share), K = ncols(share), panels = G / PANEL + (G % PANEL != 0);
    const int *pp = INTEGER(p), *pi = INTEGER(i);
    const double *px = REAL(x), *N = REAL(total);
    const kernel_t *kn = kernel_get();
    const size_t P = (size_t)panels * PANEL;
    double *S = (double *)R_alloc(P * (size_t)K + 1, sizeof(double)), *L = (double *)R_alloc(P + 1, sizeof(double));
    double *change = (double *)R_alloc(P + 1, sizeof(double)), *more = (double *)R_alloc(P + 1, sizeof(double));
    double *d = (double *)R_alloc((size_t)K + 1, sizeof(double));
    int *on = (int *)R_alloc((size_t)K + 1, sizeof(int));
    memset(S, 0, sizeof(double) * P * (size_t)K);
    for (int g = 0; g < G; g++)
        for (int k = 0; k < K; k++)
            S[((size_t)(g / PANEL) * K + k) * PANEL + g % PANEL] = REAL(share)[g + (size_t)k * G];
    for (size_t g = 0; g < P; g++) L[g] = g < (size_t)G ? REAL(level)[g] : 1.0;

    sink_t s;
    SEXP out = PROTECT(sink_open(&s, G, n, pp[n], w, binary));
    s.out = INTEGER(out);
    if (!s.label) s.out[0] = 0;
    GetRNGstate();
    rng_t r;
    rng_start(&r);
    double *y = s.y;
    for (int j = 0; j < n; j++) {
        const double *u = REAL(before) + (size_t)j * K, *v = REAL(after) + (size_t)j * K;
        int m = 0, moves = 0;
        for (int k = 0; k < K; k++) {
            d[k] = v[k] - u[k];
            moves |= d[k] != 0.0;
            on[m] = k;
            m += u[k] != 0.0 || d[k] != 0.0;
        }
        for (int e = pp[j]; e < pp[j + 1]; e++) y[pi[e]] = px[e];
        if (moves) {
            kn->mix(panels, K, S, m, on, u, d, L, N[j], change, more);
            /* As above, new counts are events on a line made of the genes */
            double wait = waiting(&r);
            for (int g = 0; g < G; g++) {
                wait -= more[g];
                while (wait < 0.0) {
                    y[g] += 1.0;
                    wait += waiting(&r);
                }
            }
            /* Rounding can give a gene that does not change either sign. It must not
               draw random numbers, or the results would depend on the processor. */
            for (int e = pp[j]; e < pp[j + 1]; e++)
                if (change[pi[e]] < -1e-9) y[pi[e]] = thin(&r, px[e], 1.0 + change[pi[e]]);
        }
        sink_cell(&s, j);
    }
    PutRNGstate();
    out = sink_close(&s, out);
    UNPROTECT(3);
    return out;
}

/* Counts as shares of the cell, divided by the standard deviation of the gene,
   which is `sd` or, if that is NULL, the one of the shares over all cells.
   Returns the values of the sparse matrix and the standard deviations; genes
   that do not vary give 0 and have an infinite one. */
SEXP C_csm_scale(SEXP p, SEXP i, SEXP x, SEXP genes, SEXP sd) {
    const int n = LENGTH(p) - 1, G = asInteger(genes), *pp = INTEGER(p), *pi = INTEGER(i);
    const double *px = REAL(x);
    SEXP out = PROTECT(allocVector(VECSXP, 2)), X = allocVector(REALSXP, XLENGTH(x));
    SET_VECTOR_ELT(out, 0, X);
    double *y = REAL(X);
    for (int j = 0; j < n; j++) {
        double sum = 0.0;
        for (int e = pp[j]; e < pp[j + 1]; e++) sum += px[e];
        if (sum < 1.0) sum = 1.0;
        for (int e = pp[j]; e < pp[j + 1]; e++) y[e] = px[e] / sum;
    }
    if (isNull(sd)) {
        SET_VECTOR_ELT(out, 1, sd = allocVector(REALSXP, G));
        double *s = REAL(sd), *mean = (double *)R_alloc((size_t)G + 1, sizeof(double));
        int *zeros = (int *)R_alloc((size_t)G + 1, sizeof(int));
        for (int g = 0; g < G; g++) {
            s[g] = mean[g] = 0.0;
            zeros[g] = n;
        }
        for (int e = 0; e < pp[n]; e++) {
            mean[pi[e]] += y[e];
            zeros[pi[e]]--;
        }
        for (int g = 0; g < G; g++) mean[g] /= n;
        for (int e = 0; e < pp[n]; e++) {
            const double a = y[e] - mean[pi[e]];
            s[pi[e]] += a * a;
        }
        for (int g = 0; g < G; g++) {
            s[g] = sqrt((s[g] + zeros[g] * mean[g] * mean[g]) / n);
            if (s[g] == 0.0) s[g] = R_PosInf;
        }
    } else SET_VECTOR_ELT(out, 1, sd);
    const double *s = REAL(sd);
    for (int e = 0; e < pp[n]; e++) y[e] /= s[pi[e]];
    UNPROTECT(1);
    return out;
}

/* ---- distributions of usages ---- */
static SEXP pair(const char *a, SEXP x, const char *b, SEXP y) {
    PROTECT(x);
    PROTECT(y);
    SEXP out = PROTECT(allocVector(VECSXP, 2)), names = allocVector(STRSXP, 2);
    setAttrib(out, R_NamesSymbol, names);
    SET_STRING_ELT(names, 0, mkChar(a));
    SET_STRING_ELT(names, 1, mkChar(b));
    SET_VECTOR_ELT(out, 0, x);
    SET_VECTOR_ELT(out, 1, y);
    UNPROTECT(3);
    return out;
}

/* usage: cells x programs. order: for each program, the cells by increasing
   usage, from one. group: 2 * type + altered, or -1 for cells to leave out.
   For every type and program, and in both conditions: the distinct values x, and
   the share of the weight up to each of them. NULL for a type without cells in
   one of the conditions. */
SEXP C_csm_steps(SEXP usage, SEXP order, SEXP group, SEXP weight, SEXP types) {
    const int n = nrows(usage), K = ncols(usage), T = asInteger(types), *gr = INTEGER(group);
    const double *w = REAL(weight);
    int *start = (int *)R_alloc((size_t)2 * T + 1, sizeof(int)), *len = (int *)R_alloc((size_t)2 * T + 1, sizeof(int));
    double *val = (double *)R_alloc((size_t)n + 1, sizeof(double)), *cum = (double *)R_alloc((size_t)n + 1, sizeof(double));
    memset(start, 0, sizeof(int) * ((size_t)2 * T + 1));
    for (int j = 0; j < n; j++) if (gr[j] >= 0 && w[j] > 0.0) start[gr[j] + 1]++;
    for (int q = 0; q < 2 * T; q++) start[q + 1] += start[q];

    SEXP out = PROTECT(allocVector(VECSXP, T));
    for (int t = 0; t < T; t++)
        if (start[2 * t + 1] > start[2 * t] && start[2 * t + 2] > start[2 * t + 1])
            SET_VECTOR_ELT(out, t, allocVector(VECSXP, K));
    for (int k = 0; k < K; k++) {
        const double *u = REAL(usage) + (size_t)k * n;
        const int *o = INTEGER(order) + (size_t)k * n;
        memset(len, 0, sizeof(int) * ((size_t)2 * T));
        for (int q = 0; q < n; q++) {
            const int j = o[q] - 1, g = gr[j];
            if (g < 0 || !(w[j] > 0.0)) continue;
            const int at = start[g] + len[g];
            if (len[g] && val[at - 1] == u[j]) cum[at - 1] += w[j];
            else {
                val[at] = u[j];
                cum[at] = w[j] + (len[g] ? cum[at - 1] : 0.0);
                len[g]++;
            }
        }
        for (int t = 0; t < T; t++) {
            if (isNull(VECTOR_ELT(out, t))) continue;
            SEXP side[2];
            for (int h = 0; h < 2; h++) {
                const int g = 2 * t + h, m = len[g];
                SEXP a = PROTECT(allocVector(REALSXP, m)), b = PROTECT(allocVector(REALSXP, m));
                memcpy(REAL(a), val + start[g], sizeof(double) * (size_t)m);
                const double all = cum[start[g] + m - 1];
                for (int q = 0; q < m; q++) REAL(b)[q] = cum[start[g] + q] / all;
                side[h] = PROTECT(pair("x", a, "upto", b));
            }
            SET_VECTOR_ELT(VECTOR_ELT(out, t), k, pair("from", side[0], "to", side[1]));
            UNPROTECT(6);
        }
    }
    UNPROTECT(1);
    return out;
}

/* Moves usages to the same rank of the altered distribution. Equal values, above
   all the many zeros, are spread at random over the ranks that they share.
   type: element of `maps` for each cell, from zero, or -1. program: where the
   steps of each program are in an element of `maps`, or 0 if it does not move. Returns programs x cells, with a sum of one per
   cell. Cells without any usage before or after do not change. */
SEXP C_csm_move(SEXP usage, SEXP order, SEXP type, SEXP maps, SEXP program, SEXP scale_) {
    const int n = nrows(usage), K = ncols(usage), T = LENGTH(maps), *ty = INTEGER(type);
    const double *U = REAL(usage), scale = asReal(scale_);
    typedef struct {
        const double *fx, *fu, *tx, *tu;
        int nf, nt, at, *guide;
    } map_t;
    map_t *map = (map_t *)R_alloc((size_t)T + 1, sizeof(map_t));
    SEXP out = PROTECT(allocMatrix(REALSXP, K, n));
    double *V = REAL(out);
    GetRNGstate();
    rng_t r;
    rng_start(&r);
    for (int k = 0; k < K; k++) {
        const double *u = U + (size_t)k * n;
        const int which = INTEGER(program)[k];
        if (!which) {
            for (int j = 0; j < n; j++) V[k + (size_t)j * K] = u[j];
            continue;
        }
        const void *top = vmaxget();
        for (int t = 0; t < T; t++) {
            SEXP m = VECTOR_ELT(VECTOR_ELT(maps, t), which - 1), f = VECTOR_ELT(m, 0), g = VECTOR_ELT(m, 1);
            map_t *a = map + t;
            *a = (map_t){REAL(VECTOR_ELT(f, 0)), REAL(VECTOR_ELT(f, 1)), REAL(VECTOR_ELT(g, 0)), REAL(VECTOR_ELT(g, 1)),
                         LENGTH(VECTOR_ELT(f, 0)), LENGTH(VECTOR_ELT(g, 0)), 0, NULL};
            /* guide[q]: first step that reaches the rank q / nt */
            a->guide = (int *)R_alloc((size_t)a->nt + 1, sizeof(int));
            for (int q = 0, e = 0; q <= a->nt; q++) {
                while (e < a->nt - 1 && a->tu[e] < (double)q / a->nt) e++;
                a->guide[q] = e;
            }
        }
        const int *o = INTEGER(order) + (size_t)k * n;
        for (int q = 0; q < n; q++) { /* by increasing usage, so `at` only moves up */
            const int j = o[q] - 1;
            double v = u[j];
            if (ty[j] >= 0) {
                map_t *a = map + ty[j];
                while (a->at < a->nf - 1 && a->fx[a->at + 1] <= v) a->at++;
                const double lo = a->at ? a->fu[a->at - 1] : 0.0, rank = lo + uniform(&r) * (a->fu[a->at] - lo);
                int e = a->guide[(int)(rank * a->nt)];
                while (e < a->nt - 1 && a->tu[e] < rank) e++;
                v = fmax2(v + scale * (a->tx[e] - v), 0.0);
            }
            V[k + (size_t)j * K] = v;
        }
        vmaxset(top);
    }
    PutRNGstate();
    for (int j = 0; j < n; j++) {
        double *v = V + (size_t)j * K, a = 0.0, b = 0.0;
        for (int k = 0; k < K; k++) {
            a += U[j + (size_t)k * n];
            b += v[k];
        }
        if (ty[j] < 0 || a <= 0.0 || b <= 0.0) for (int k = 0; k < K; k++) v[k] = U[j + (size_t)k * n];
        else for (int k = 0; k < K; k++) v[k] /= b;
    }
    UNPROTECT(1);
    return out;
}

/* ---- the change within types ---- */

/* Mantel-Haenszel weights as weights of cells: n_other / (n_reference + n_altered)
   in the stratum. times: how often each cell counts; altered is not read where
   this is zero. */
SEXP C_csm_overlap(SEXP group, SEXP altered, SEXP times, SEXP groups) {
    const int n = LENGTH(group), m = asInteger(groups), *g = INTEGER(group), *a = LOGICAL(altered);
    const double *t = REAL(times);
    SEXP out = PROTECT(allocVector(REALSXP, n));
    double *w = REAL(out), *size = (double *)R_alloc((size_t)2 * m + 1, sizeof(double));
    memset(size, 0, sizeof(double) * 2 * (size_t)m);
    for (int j = 0; j < n; j++) if (t[j] > 0.0) size[2 * (g[j] - 1) + (a[j] != 0)] += t[j];
    for (int j = 0; j < n; j++) {
        const double *s = size + 2 * (g[j] - 1);
        w[j] = t[j] > 0.0 ? t[j] * s[a[j] == 0] / (s[0] + s[1]) : 0.0;
    }
    UNPROTECT(1);
    return out;
}

/* Weighted mean of every gene in groups of cells. group: from one, or NA. x may be
   NULL, for detection. size: what a cell adds to the denominator. */
SEXP C_csm_rates(SEXP p, SEXP i, SEXP x, SEXP genes, SEXP group, SEXP weight, SEXP size, SEXP groups) {
    const int n = LENGTH(p) - 1, G = asInteger(genes), m = asInteger(groups);
    const int *pp = INTEGER(p), *pi = INTEGER(i), *g = INTEGER(group);
    const double *px = isNull(x) ? NULL : REAL(x), *w = REAL(weight), *sz = REAL(size);
    SEXP out = PROTECT(allocMatrix(REALSXP, G, m));
    double *sum = (double *)R_alloc((size_t)m + 1, sizeof(double));
    memset(sum, 0, sizeof(double) * (size_t)m);
    memset(REAL(out), 0, sizeof(double) * (size_t)G * (size_t)m);
    for (int j = 0; j < n; j++) {
        if (g[j] == NA_INTEGER || !(w[j] > 0.0)) continue;
        double *o = REAL(out) + (size_t)(g[j] - 1) * G;
        sum[g[j] - 1] += sz[j];
        if (px) for (int e = pp[j]; e < pp[j + 1]; e++) o[pi[e]] += w[j] * px[e];
        else for (int e = pp[j]; e < pp[j + 1]; e++) o[pi[e]] += w[j];
    }
    for (int q = 0; q < m; q++) {
        double *o = REAL(out) + (size_t)q * G;
        for (int k = 0; k < G; k++) o[k] /= sum[q];
    }
    UNPROTECT(1);
    return out;
}

/* Sums of w by group, from one; NA groups are left out */
SEXP C_sum_by(SEXP group, SEXP w, SEXP groups) {
    const int n = LENGTH(group), m = asInteger(groups), *g = INTEGER(group);
    SEXP out = PROTECT(allocVector(REALSXP, m));
    memset(REAL(out), 0, sizeof(double) * (size_t)m);
    for (int j = 0; j < n; j++) if (g[j] != NA_INTEGER) REAL(out)[g[j] - 1] += REAL(w)[j];
    UNPROTECT(1);
    return out;
}

/* Kernel bodies. Included once per instruction set with these macros defined:
   VL       floats per SIMD vector
   KFN(x)   name mangling
   KTARGET  function attribute selecting the instruction set
   Explicit vector types are used, so speed does not depend on the optimisation
   flags R was configured with. */
#include <math.h>
#include <string.h>
#include "cnmfx.h"

typedef float KFN(vf) __attribute__((vector_size(VL * 4), aligned(4), may_alias));
#define vf KFN(vf)

KTARGET static void KFN(gram)(int m, int k, int P, const float *H, float *T, double *out) {
    const int nv = P / VL;
    memset(out, 0, sizeof(double) * (size_t)k * k);
    /* Sum in blocks so that single precision does not lose accuracy */
    for (int s = 0; s < m; s += 256) {
        const int e = m - s > 256 ? s + 256 : m;
        memset(T, 0, sizeof(float) * (size_t)k * P);
        for (int j = s; j < e; j++) {
            const float *h = H + (size_t)j * P;
            const vf *hv = (const vf *)h;
            for (int a = 0; a < k; a++) {
                const float c = h[a];
                if (c == 0.0f) continue;
                vf *t = (vf *)(T + (size_t)a * P);
                for (int u = 0; u < nv; u++) t[u] += c * hv[u];
            }
        }
        for (int a = 0; a < k; a++)
            for (int r = 0; r < k; r++) out[(size_t)a * k + r] += T[(size_t)a * P + r];
    }
}

/* GCC does not unroll short loops at -O2; clang does */
#if defined(__GNUC__) && !defined(__clang__)
#define UNROLL _Pragma("GCC unroll 8")
#else
#define UNROLL
#endif

/* Rows of a factor are handled in pieces of at most 8 vectors so that they stay
   in registers while the non-zero entries of one cell are read. */
#define BY_WIDTH(CASE)                                                            \
    for (int u0 = 0; u0 < nv; u0 += 8) {                                          \
        switch (nv - u0 < 8 ? nv - u0 : 8) {                                      \
            CASE(1) CASE(2) CASE(3) CASE(4) CASE(5) CASE(6) CASE(7) CASE(8)       \
        }                                                                         \
    }

/* The entries of X are read in order, but the jumps between rows of H hide this
   from the hardware prefetcher, and waiting for X then takes most of the time.
   Ask for the entries needed PF_AHEAD steps later, 16 at a time. Prefetching
   past the end of an array is harmless. */
#define PF_AHEAD 256

/* b = sum_q val[q] * H[idx[q], ] */
#define GATHER(NV)                                                                \
    case NV: {                                                                    \
        vf s[NV];                                                                 \
        memset(s, 0, sizeof(s));                                                  \
        for (int q = q0; q < q1;) {                                               \
            const int qe = q1 - q > 16 ? q + 16 : q1;                             \
            __builtin_prefetch((const char *)(idx + q) + PF_AHEAD * sizeof(*idx)); \
            __builtin_prefetch((const char *)(val + q) + PF_AHEAD * sizeof(*val)); \
            for (; q < qe; q++) {                                                 \
                const vf *h = (const vf *)(H + (size_t)idx[q] * P) + u0;          \
                const float v = val[q];                                           \
                UNROLL for (int u = 0; u < NV; u++) s[u] += v * h[u];             \
            }                                                                     \
        }                                                                         \
        memcpy((vf *)b + u0, s, sizeof(s));                                       \
        break;                                                                    \
    }

/* B[idx[q], ] += val[q] * w */
#define SCATTER(NV)                                                               \
    case NV: {                                                                    \
        vf x[NV];                                                                 \
        memcpy(x, (const vf *)w + u0, sizeof(x));                                 \
        for (int q = q0; q < q1; q++) {                                           \
            vf *o = (vf *)(B + (size_t)idx[q] * P) + u0;                          \
            const float v = val[q];                                               \
            UNROLL for (int u = 0; u < NV; u++) o[u] += v * x[u];                 \
        }                                                                         \
        break;                                                                    \
    }

/* Coordinate descent for one row: min 1/2 w'Gw - b'w, w >= 0. Returns the
   projected-gradient violation seen in the first sweep. */
KTARGET static inline double KFN(descend)(int k, int nv, int P, const float *G, const float *b,
                                          float *w, float *g, int sweeps) {
    vf *gv = (vf *)g;
    double v1 = 0.0;
    /* g = G w - b, kept up to date as w changes */
    for (int u = 0; u < nv; u++) gv[u] = -((const vf *)b)[u];
    for (int t = 0; t < k; t++) {
        const float c = w[t];
        if (c == 0.0f) continue;
        const vf *Gt = (const vf *)(G + (size_t)t * P);
        for (int u = 0; u < nv; u++) gv[u] += c * Gt[u];
    }
    for (int s = 0; s < sweeps; s++) {
        double vi = 0.0;
        for (int t = 0; t < k; t++) {
            const float *Gr = G + (size_t)t * P;
            const float d = g[t], h = Gr[t];
            vi += fabsf(w[t] == 0.0f && d > 0.0f ? 0.0f : d);
            if (h == 0.0f) continue;
            float x = w[t] - d / h;
            if (!(x > 0.0f)) x = 0.0f;
            const float dl = x - w[t];
            if (dl != 0.0f) {
                w[t] = x;
                const vf *Gt = (const vf *)Gr;
                for (int u = 0; u < nv; u++) gv[u] += dl * Gt[u];
            }
        }
        if (s == 0) v1 = vi;
        if (vi <= 1e-3 * v1) break;
    }
    return v1;
}

static void KFN(load_gram)(int k, int P, const double *Gd, double l2, float *G) {
    memset(G, 0, sizeof(float) * (size_t)k * P);
    for (int a = 0; a < k; a++) {
        for (int r = 0; r < k; r++) G[(size_t)a * P + r] = (float)Gd[(size_t)a * k + r];
        G[(size_t)a * P + a] = (float)(Gd[(size_t)a * k + a] + l2);
    }
}

/* One iteration: update all of W, then all of H. The data are read once, cell
   by cell. As soon as a cell is updated, its share of t(X) %*% W is added to B,
   which is as small as H and stays in cache however many cells there are. */
KTARGET static double KFN(iterate)(int n, int m, int k, int P, const int *ptr, const uint16_t *idx,
                                   const float *val, float *W, float *H, double l2w, double l2h,
                                   int sweeps, work_t *ws, const volatile int *cancel) {
    const int nv = P / VL;
    float *G = ws->G, *T = ws->T, *B = ws->B, *b = ws->b, *g = ws->g;
    const size_t mP = (size_t)m * P, kP = (size_t)k * P;
    double viol = 0.0, dot = 0.0;

    KFN(gram)(m, k, P, H, T, ws->GH);
    KFN(load_gram)(k, P, ws->GH, l2w, G);
    memset(ws->Bd, 0, sizeof(double) * mP);
    memset(ws->GW, 0, sizeof(double) * (size_t)k * k);

    for (int s = 0; s < n && !*cancel; s += 512) {
        const int e = n - s > 512 ? s + 512 : n;
        /* Partial sums are kept in single precision for one block of cells */
        memset(B, 0, sizeof(float) * mP);
        memset(T, 0, sizeof(float) * kP);
        for (int i = s; i < e; i++) {
            float *w = W + (size_t)i * P;
            const int q0 = ptr[i], q1 = ptr[i + 1];
            BY_WIDTH(GATHER)
            viol += KFN(descend)(k, nv, P, G, b, w, g, sweeps);
            BY_WIDTH(SCATTER)
            const vf *wv = (const vf *)w;
            for (int a = 0; a < k; a++) {
                const float c = w[a];
                if (c == 0.0f) continue;
                vf *t = (vf *)(T + (size_t)a * P);
                for (int u = 0; u < nv; u++) t[u] += c * wv[u];
            }
        }
        for (size_t j = 0; j < mP; j++) ws->Bd[j] += B[j];
        for (int a = 0; a < k; a++)
            for (int r = 0; r < k; r++) ws->GW[(size_t)a * k + r] += T[(size_t)a * P + r];
    }

    KFN(load_gram)(k, P, ws->GW, l2h, G);
    for (int j = 0; j < m; j++) {
        const double *bd = ws->Bd + (size_t)j * P;
        float *h = H + (size_t)j * P;
        for (int r = 0; r < P; r++) b[r] = (float)bd[r];
        viol += KFN(descend)(k, nv, P, G, b, h, g, sweeps);
        for (int r = 0; r < k; r++) dot += bd[r] * h[r];
    }
    ws->xwh = dot;
    return viol;
}

KTARGET static double KFN(dist2)(const float *a, const float *b, int m) {
    vf s0, s1;
    memset(&s0, 0, sizeof(s0));
    memset(&s1, 0, sizeof(s1));
    int j = 0;
    for (; j + 2 * VL <= m; j += 2 * VL) {
        const vf d0 = *(const vf *)(a + j) - *(const vf *)(b + j);
        const vf d1 = *(const vf *)(a + j + VL) - *(const vf *)(b + j + VL);
        s0 += d0 * d0;
        s1 += d1 * d1;
    }
    s0 += s1;
    double out = 0.0;
    for (int u = 0; u < VL; u++) out += s0[u];
    for (; j < m; j++) { const double d = (double)a[j] - b[j]; out += d * d; }
    return out;
}

typedef double KFN(vd) __attribute__((vector_size(VL * 4), aligned(8), may_alias));
typedef int64_t KFN(vi) __attribute__((vector_size(VL * 4), aligned(8), may_alias));

KTARGET static void KFN(mix)(int panels, int k, const double *S, int n, const int *on, const double *u,
                             const double *d, const double *level, double depth, double *change, double *more) {
    enum { NV = 2 * PANEL / VL };
    for (int q = 0; q < panels; q++) {
        KFN(vd) sum[NV], diff[NV];
        memset(sum, 0, sizeof sum);
        memset(diff, 0, sizeof diff);
        for (int a = 0; a < n; a++) {
            const KFN(vd) *s = (const KFN(vd) *)(S + ((size_t)q * k + on[a]) * PANEL);
            const double ua = u[on[a]], da = d[on[a]];
            UNROLL
            for (int v = 0; v < NV; v++) {
                sum[v] += ua * s[v];
                diff[v] += da * s[v];
            }
        }
        const KFN(vd) *l = (const KFN(vd) *)(level + (size_t)q * PANEL);
        KFN(vd) *c = (KFN(vd) *)(change + (size_t)q * PANEL), *m = (KFN(vd) *)(more + (size_t)q * PANEL);
        UNROLL
        for (int v = 0; v < NV; v++) {
            const KFN(vd) r = diff[v] / (sum[v] + l[v]);
            c[v] = r;
            m[v] = (KFN(vd))((KFN(vi))r & (KFN(vi))(r > 0.0)) * sum[v] * depth;
        }
    }
}

#undef BY_WIDTH
#undef GATHER
#undef SCATTER
#undef PF_AHEAD
#undef UNROLL
#undef vf

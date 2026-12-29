#ifndef CNMFX_H
#define CNMFX_H

#include <stddef.h>
#include <stdint.h>
#include "platform.h"

/* ---- numpy-compatible random numbers (legacy RandomState, MT19937) ---- */
typedef struct {
    uint32_t key[624];
    int pos;
    int has_gauss;
    double gauss;
} np_rng;

void np_seed(np_rng *r, uint32_t seed);
uint32_t np_u32(np_rng *r);
double np_double(np_rng *r);
double np_gauss(np_rng *r);
uint32_t np_bounded(np_rng *r, uint32_t range);

/* ---- numeric kernels, one set per instruction set ----
   Factor matrices are stored by row with stride P, the number of programs
   rounded up to a whole number of vectors. */
typedef struct {
    float *G, *T;     /* k x P: Gram matrix in use, partial sums */
    float *B;         /* m x P: partial sums of t(X) %*% W */
    float *b, *g;     /* P: right-hand side and gradient of one row */
    double *Bd;       /* m x P: t(X) %*% W */
    double *GW, *GH;  /* k x k: t(W) %*% W and t(H) %*% H */
    double xwh;       /* sum(X * (W %*% t(H))) after the iteration */
} work_t;

typedef struct {
    const char *name;
    int lanes; /* floats per vector */
    /* out = t(H) %*% H for an m x k matrix; scratch is k x P */
    void (*gram)(int m, int k, int P, const float *H, float *scratch, double *out);
    /* One pass of coordinate descent over W (n x k) and H (m x k) for the sparse
       n x m matrix X, compressed by row. Returns the projected-gradient violation. */
    double (*iterate)(int n, int m, int k, int P, const int *ptr, const uint16_t *idx,
                      const float *val, float *W, float *H, double l2w, double l2h,
                      int sweeps, work_t *ws, const volatile int *cancel);
    double (*dist2)(const float *a, const float *b, int m);
    /* Genes in panels of PANEL, shares stored as PANEL x programs x panels. For
       the usages u and their changes d of the `n` programs `on`:
       change = (S d) / (S u + level), more = max(change, 0) * (S u) * depth */
    void (*mix)(int panels, int k, const double *S, int n, const int *on, const double *u, const double *d,
                const double *level, double depth, double *change, double *more);
} kernel_t;

#define PANEL 16

const kernel_t *kernel_get(void);
extern const kernel_t kernel_base;
#ifdef CNMFX_X86
extern const kernel_t kernel_avx2;
extern const kernel_t kernel_avx512;
#endif

/* ---- thread pool ---- */
typedef void (*job_fn)(void *ctx, int job, const volatile int *cancel);
/* Runs jobs 0..njobs-1. Returns 0 on success, 1 if the user interrupted. */
int pool_run(int njobs, int nthreads, job_fn fn, void *ctx, int verbose, const char *label);

/* 64-byte aligned memory */
void *al_malloc(size_t bytes);
void al_free(void *p);

#endif

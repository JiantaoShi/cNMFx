#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include "cnmfx.h"

/* ---- run-time choice of the instruction set ---- */
static const kernel_t *chosen = NULL;

static const kernel_t *pick(const char *want) {
#ifdef CNMFX_X86
    __builtin_cpu_init();
    const int a512 = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    const int a2 = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    if (a512 && (!want || !strcmp(want, "avx512"))) return &kernel_avx512;
    if (a2 && (!want || !strcmp(want, "avx2"))) return &kernel_avx2;
#endif
    if (!want || !strcmp(want, "base")) return &kernel_base;
    return NULL;
}

const kernel_t *kernel_get(void) {
    if (!chosen) chosen = pick(NULL);
    return chosen;
}

/* NULL restores the automatic choice; returns the name of the active kernel */
SEXP C_simd(SEXP want, SEXP set) {
    if (asLogical(set)) {
        const kernel_t *kn = pick(want == R_NilValue ? NULL : CHAR(STRING_ELT(want, 0)));
        if (!kn) error("instruction set '%s' is not available on this machine", CHAR(STRING_ELT(want, 0)));
        chosen = kn;
    }
    return mkString(kernel_get()->name);
}

/* np.random.seed(seed); np.random.randint(1, 2**31 - 1, n) */
SEXP C_seeds(SEXP seed, SEXP n_) {
    const int n = asInteger(n_);
    SEXP out = PROTECT(allocVector(INTSXP, n));
    np_rng r;
    np_seed(&r, (uint32_t)asInteger(seed));
    for (int i = 0; i < n; i++) INTEGER(out)[i] = 1 + (int)np_bounded(&r, 2147483645U);
    UNPROTECT(1);
    return out;
}

SEXP C_gauss(SEXP seed, SEXP n_) {
    const int n = asInteger(n_);
    SEXP out = PROTECT(allocVector(REALSXP, n));
    np_rng r;
    np_seed(&r, (uint32_t)asInteger(seed));
    for (int i = 0; i < n; i++) REAL(out)[i] = np_gauss(&r);
    UNPROTECT(1);
    return out;
}

SEXP C_nmf(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_nnls(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_knn_density(SEXP, SEXP, SEXP);
SEXP C_dist(SEXP, SEXP);
SEXP C_silhouette(SEXP, SEXP, SEXP, SEXP);
SEXP C_kmeans(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_medians(SEXP, SEXP, SEXP);
SEXP C_gather(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_mu(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

SEXP C_pool_sparse(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_pair_unit(SEXP, SEXP);
SEXP C_pair_genes(SEXP, SEXP, SEXP, SEXP);
SEXP C_pool_dense(SEXP, SEXP);
SEXP C_ratio_dense(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_ratio_sparse(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

SEXP C_csm_classify(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_csm_genes(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_csm_programs(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_csm_scale(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_csm_steps(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_csm_move(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_csm_overlap(SEXP, SEXP, SEXP, SEXP);
SEXP C_csm_rates(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_sum_by(SEXP, SEXP, SEXP);
SEXP C_field_neighbours(SEXP, SEXP, SEXP, SEXP);
SEXP C_field_operators(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_field_gradient(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_field_components(SEXP, SEXP, SEXP);

#define DEF(f, n) {#f, (DL_FUNC)&f, n}
static const R_CallMethodDef calls[] = {
    DEF(C_pool_sparse, 5), DEF(C_pair_unit, 2), DEF(C_pair_genes, 4),
    DEF(C_pool_dense, 2), DEF(C_ratio_dense, 6), DEF(C_ratio_sparse, 8),
    DEF(C_csm_classify, 5), DEF(C_csm_genes, 10), DEF(C_csm_programs, 10),
    DEF(C_csm_scale, 5), DEF(C_csm_steps, 5), DEF(C_csm_move, 6), DEF(C_csm_overlap, 4), DEF(C_csm_rates, 8), DEF(C_sum_by, 3),
    DEF(C_nmf, 13), DEF(C_nnls, 5), DEF(C_knn_density, 3), DEF(C_dist, 2), DEF(C_silhouette, 4),
    DEF(C_kmeans, 6), DEF(C_medians, 3), DEF(C_gather, 5), DEF(C_mu, 7),
    DEF(C_simd, 2), DEF(C_seeds, 2), DEF(C_gauss, 2),
    DEF(C_field_neighbours, 4), DEF(C_field_operators, 8), DEF(C_field_gradient, 6),
    DEF(C_field_components, 3), {NULL, NULL, 0}};

void attribute_visible R_init_cNMFx(DllInfo *dll) {
    R_registerRoutines(dll, NULL, calls, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}

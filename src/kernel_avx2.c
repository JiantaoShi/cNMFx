#include "platform.h"
#ifdef CNMFX_X86
#define VL 8
#define KFN(x) x##_avx2
#define KTARGET __attribute__((target("avx2,fma")))
#include "kernel_impl.h"

const kernel_t kernel_avx2 = {"avx2", VL, gram_avx2, iterate_avx2, dist2_avx2, mix_avx2};
#else
typedef int cnmfx_avx2_unused;
#endif
